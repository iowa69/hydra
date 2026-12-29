"""Downloads: the routes, the reasons shown, and when a host is asked again.

Only a server on 127.0.0.1 is contacted. The Windows-only parts (the system
proxy lookup and PowerShell) are replaced by stand-ins.
"""

import codecs
import http.client
import socket
import ssl
import subprocess
import sys
import threading
import time
import types
import urllib.error
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pytest

from hydra_amr.db import fetch as upstream_fetch
from hydra_amr.db.manager import DatabaseStore
from hydra_amr.typing.organisms import _hinf_nmen_common, ecoli, saureus
from hydra_amr.utils import HydraError
from hydra_win import databases, netfetch


class Clock:
    """time, with sleep() and monotonic() on a clock the test moves."""

    def __init__(self):
        self.now = 1000.0

    def monotonic(self):
        return self.now

    def sleep(self, seconds):
        self.now += seconds

    def __getattr__(self, name):
        return getattr(time, name)


@pytest.fixture
def clock(monkeypatch):
    fake = Clock()
    monkeypatch.setattr(netfetch, "time", fake)
    monkeypatch.setattr(upstream_fetch, "time", fake)
    return fake


@pytest.fixture
def net(monkeypatch, clock):
    """Fresh netfetch state on "Windows", with no working route until a test adds one."""
    for name in ("_route", "_dead", "_dead_reason", "_proxy_cache"):
        monkeypatch.setattr(netfetch, name, {})
    for name in ("http_proxy", "https_proxy", "all_proxy", "no_proxy"):
        monkeypatch.delenv(name, raising=False)
        monkeypatch.delenv(name.upper(), raising=False)
    monkeypatch.setattr(netfetch, "WINDOWS", True)
    monkeypatch.setattr(netfetch, "_system_proxy", lambda url: None)
    monkeypatch.setattr(netfetch, "_via_windows", failing("the remote name was not resolved"))
    return monkeypatch


@pytest.fixture
def installed(net):
    """install() run for real, and undone afterwards."""
    fake = types.ModuleType("truststore")
    fake.inject_into_ssl = lambda: None
    net.setitem(sys.modules, "truststore", fake)
    net.setattr(netfetch, "_installed", False)
    net.setattr(netfetch, "_truststore", False)
    for module, name in ((saureus, "_get"), (_hinf_nmen_common, "download"),
                         (ecoli, "_download")):
        net.setattr(module, name, getattr(module, name))

    def install(direct):
        net.setattr(upstream_fetch, "_get_once", direct)
        net.setattr(netfetch, "_direct", direct)
        netfetch.install()

    return install


def failing(message, calls=None):
    def windows(url, dest):
        if calls is not None:
            calls.append(url)
        raise HydraError(message)
    return windows


def direct_error(cause, calls=None):
    """A direct route that fails with *cause*, wrapped as upstream wraps it."""
    def direct(url, dest, progress=None):
        if calls is not None:
            calls.append(url)
        raise HydraError(f"could not download {url}: {cause}") from cause
    return direct


def timeout():
    return urllib.error.URLError(socket.timeout("timed out"))


@pytest.fixture
def server():
    """serve(reply) -> address of a local server that answers every request with reply(handler)."""
    running = []

    def serve(reply):
        class Handler(BaseHTTPRequestHandler):
            def do_GET(self):
                httpd.seen.append(self.path)
                self.close_connection = True
                reply(self)

            do_CONNECT = do_GET

            def log_message(self, *args):
                pass

        httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        httpd.seen = []
        threading.Thread(target=httpd.serve_forever, args=(0.01,), daemon=True).start()
        running.append(httpd)
        httpd.address = f"http://127.0.0.1:{httpd.server_port}"
        return httpd

    yield serve
    for httpd in running:
        httpd.shutdown()
        httpd.server_close()


def status(code):
    return lambda handler: handler.send_error(code)


def body(data, length=None):
    def reply(handler):
        handler.send_response(200)
        handler.send_header("Content-Length", str(len(data) if length is None else length))
        handler.end_headers()
        handler.wfile.write(data)
    return reply


def cut_chunks(handler):
    handler.wfile.write(b"HTTP/1.1 200 OK\r\nTransfer-Encoding: chunked\r\n\r\n100\r\nabc")


def not_http(handler):
    handler.wfile.write(b"garbage\r\n\r\n")


# ------------------------------------------------- asking a failed host again
def test_retry_asks_the_network_again(tmp_path, installed, clock):
    calls = []

    def down(url, dest, progress=None):
        clock.now += 60
        direct_error(urllib.error.URLError(socket.gaierror(11001, "getaddrinfo failed")),
                     calls)(url, dest)

    installed(down)
    store = DatabaseStore(tmp_path / "db")
    assert "could not be resolved" in databases.install(store, ["card"])["card"]
    assert len(calls) == netfetch.DEAD_AFTER            # given up on within this download
    databases.install(store, ["card"])
    assert len(calls) == 2 * netfetch.DEAD_AFTER        # and asked again by the next


def test_a_short_outage_does_not_give_up_on_the_host(tmp_path, net, clock):
    calls = []
    down = direct_error(timeout(), calls)
    for _ in range(3 * netfetch.DEAD_AFTER):            # parallel workers, a few seconds
        clock.now += 1
        with pytest.raises(HydraError):
            netfetch.fetch_once("http://db.example/f", tmp_path / "f", _first=down)
    assert len(calls) == 3 * netfetch.DEAD_AFTER

    def up(url, dest, progress=None):
        dest.write_text("data")
        return dest

    netfetch.fetch_once("http://db.example/f", tmp_path / "f", _first=up)
    assert not netfetch._dead


def test_a_host_given_up_on_is_probed_after_a_while(tmp_path, net, clock):
    calls = []
    down = direct_error(timeout(), calls)

    def attempt():
        with pytest.raises(HydraError) as caught:
            netfetch.fetch_once("http://db.example/f", tmp_path / "f", _first=down)
        return str(caught.value)

    for _ in range(netfetch.DEAD_AFTER):
        attempt()
        clock.now += netfetch.DEAD_SECONDS
    calls.clear()
    attempt()                                           # the wait is over: one probe
    assert len(calls) == 1
    assert "timed out" in attempt() and "gave up on db.example" in attempt()
    assert len(calls) == 1
    clock.now += netfetch.DEAD_SECONDS
    attempt()
    assert len(calls) == 2


# ----------------------------------------------------- what the proxy answered
@pytest.mark.parametrize("code", [403, 404, 503])
def test_an_answer_through_the_proxy_is_final_and_is_the_reason(tmp_path, net, server, code):
    proxy = server(status(code))
    windows = []
    net.setattr(netfetch, "_system_proxy", lambda url: proxy.address)
    net.setattr(netfetch, "_via_windows", failing("not reached", windows))
    with pytest.raises(HydraError) as caught:
        netfetch.fetch_once("http://db.example/f", tmp_path / "f",
                            _first=direct_error(timeout()))
    reason = netfetch.describe_failure(caught.value)
    assert f"the server answered HTTP {code}" in reason and proxy.address in reason
    assert "timed out" not in reason
    assert f"HTTP Error {code}" in str(caught.value)    # what upstream's retry rule reads
    assert windows == [] and not netfetch._dead
    assert proxy.seen == ["http://db.example/f"]


@pytest.mark.parametrize("url,expected", [
    ("http://db.example/f", "the proxy server requires authentication (HTTP 407)"),
    ("https://db.example/f", "the proxy refused the connection (Tunnel connection failed: 407"),
])
def test_a_proxy_that_wants_a_login_is_named(tmp_path, net, server, url, expected):
    proxy = server(status(407))
    net.setattr(netfetch, "_system_proxy", lambda url: proxy.address)
    with pytest.raises(HydraError) as caught:
        netfetch.fetch_once(url, tmp_path / "f", _first=direct_error(timeout()))
    reason = netfetch.describe_failure(caught.value)
    assert reason.startswith(f"through the proxy {proxy.address}: {expected}")
    assert "without the proxy: no answer within" in reason
    assert "Windows' own downloader failed: the remote name was not resolved" in reason


def test_a_site_blocked_by_the_proxy_is_said_to_be():
    blocked = urllib.error.URLError(OSError("Tunnel connection failed: 403 Forbidden"))
    assert netfetch.describe_failure(blocked) == (
        "the proxy refused the connection (Tunnel connection failed: 403 Forbidden)")


# --------------------------------------------------------- the reason in full
def test_the_certificate_advice_reaches_the_user(tmp_path, installed):
    installed(direct_error(urllib.error.URLError(ssl.SSLCertVerificationError(
        1, "[SSL: CERTIFICATE_VERIFY_FAILED] certificate verify failed: self-signed "
           "certificate in certificate chain (_ssl.c:1010)"))))
    store = DatabaseStore(tmp_path / "db")
    reason = databases.install(store, ["card"])["card"]
    assert "root certificate must be in the Windows certificate store" in reason
    assert "Windows' own downloader failed" in reason
    row = next(r for r in databases.status(store) if r["name"] == "card")
    assert row["reason"] == reason


def test_a_web_page_instead_of_the_archive_is_explained(tmp_path, installed):
    def block_page(url, dest, progress=None):
        dest.write_text("<html>Access denied</html>")
        return dest

    installed(block_page)
    reason = databases.install(DatabaseStore(tmp_path / "db"), ["card"])["card"]
    assert "not a complete archive" in reason and "web page" in reason


# ----------------------------------------------------- transfers that break off
@pytest.mark.parametrize("reply,expected", [
    (body(b"x" * 400, length=1000), "the connection was cut after 400 of 1000 bytes"),
    (cut_chunks, "the connection was cut before the download was complete"),
    (not_http, "the answer was not valid HTTP (garbage)"),
])
def test_a_broken_transfer_goes_on_to_the_next_route(tmp_path, net, server, reply, expected):
    proxy = server(reply)
    net.setattr(netfetch, "_system_proxy", lambda url: proxy.address)

    def windows(url, dest):
        dest.write_text("complete")
        return dest

    broken = direct_error(timeout())
    with net.context() as patch:
        patch.setattr(netfetch, "_via_windows", windows)
        got = netfetch.fetch_once("http://db.example/f", tmp_path / "f", _first=broken)
        assert got.read_text() == "complete" and netfetch._route["db.example"] == "windows"
    netfetch.reset()
    with pytest.raises(HydraError) as caught:
        netfetch.fetch_once("http://db.example/f", tmp_path / "f", _first=broken)
    assert expected in netfetch.describe_failure(caught.value)


def test_a_complete_transfer_through_the_proxy_is_kept(tmp_path, net, server):
    proxy = server(body(b"x" * 100_000))
    net.setattr(netfetch, "_system_proxy", lambda url: proxy.address)
    got = netfetch.fetch_once("http://db.example/f", tmp_path / "f",
                              _first=direct_error(timeout()))
    assert got.stat().st_size == 100_000 and netfetch._route["db.example"] == "proxy"


@pytest.mark.parametrize("windows", [True, False])
def test_an_http_error_on_the_direct_route_is_retried(tmp_path, installed, net, windows):
    calls = []

    def direct(url, dest, progress=None):
        calls.append(url)
        dest.write_bytes(b"half")
        raise http.client.IncompleteRead(b"half")

    installed(direct)
    net.setattr(netfetch, "WINDOWS", windows)
    with pytest.raises(HydraError, match="cut before the download was complete"):
        upstream_fetch._get("http://db.example/f", tmp_path / "f")
    assert len(calls) == 4
    assert not (tmp_path / "f").exists()                # half a file is not left as the file


# ------------------------------------------------------ PowerShell's own words
def test_an_accented_windows_error_is_readable(tmp_path, monkeypatch):
    text = "Exception lors de l'appel de « DownloadFile » : (407) Authentification proxy exigée"
    real_popen = subprocess.Popen

    def oem(name):                                      # the codec exists only on Windows
        return codecs.lookup("cp850") if name == "oem" else None

    def popen(command, **kwargs):
        kwargs.pop("creationflags")
        kwargs.pop("env", None)
        script = f"import sys; sys.stderr.buffer.write({text.encode('cp850')!r}); sys.exit(1)"
        return real_popen([sys.executable, "-c", script], **kwargs)

    if sys.platform != "win32":
        codecs.register(oem)
    monkeypatch.setattr(netfetch.subprocess, "Popen", popen)
    try:
        with pytest.raises(HydraError) as caught:
            netfetch._via_windows("http://db.example/f", tmp_path / "f")
    finally:
        if sys.platform != "win32":
            codecs.unregister(oem)
    if sys.platform != "win32":
        assert str(caught.value) == text
    assert "(407)" in str(caught.value)


# --------------------------------------------------- the organism typing sets
@pytest.mark.parametrize("key", databases.ORGANISM_DOWNLOADS)
def test_every_first_launch_organism_download_uses_the_routes(tmp_path, installed, net, key):
    direct, windows = [], []
    net.setattr(urllib.request, "urlopen",
                lambda *args, **kwargs: pytest.fail("bypassed netfetch"))
    installed(direct_error(timeout(), direct))
    net.setattr(netfetch, "_via_windows", failing("(407) proxy login", windows))
    errors = databases.install_organisms(DatabaseStore(tmp_path / "db"), [key])
    assert direct and windows
    assert "timed out" in errors[key] and "(407) proxy login" in errors[key]


def test_an_organism_file_comes_through_the_proxy(tmp_path, installed, net, server):
    proxy = server(body(b">r01\nACGT\n"))
    installed(direct_error(timeout()))
    net.setattr(netfetch, "_system_proxy", lambda url: proxy.address)
    for index, get in enumerate((saureus._get, _hinf_nmen_common.download, ecoli._download)):
        dest = tmp_path / "new" / f"{index}.fasta"
        get("http://spa.example/r.fasta", dest)
        assert dest.read_text() == ">r01\nACGT\n"
    assert not list(tmp_path.rglob("*.part"))


def test_a_refused_organism_file_is_asked_for_once(tmp_path, net, server):
    refusing = server(status(403))
    net.setattr(netfetch, "_via_windows", lambda url, dest: pytest.fail("not tried"))
    net.setattr(upstream_fetch, "_get_via_tool", lambda url, dest: pytest.fail("not tried"))
    with pytest.raises(HydraError, match="HTTP 403"):
        netfetch._organism_get(f"{refusing.address}/f", tmp_path / "f")
    assert refusing.seen == ["/f"]


def test_a_busy_server_is_asked_again_for_an_organism_file(tmp_path, net, server):
    replies = [status(503), status(429), body(b"data")]
    busy = server(lambda handler: replies.pop(0)(handler))
    netfetch._organism_get(f"{busy.address}/f", tmp_path / "f")
    assert (tmp_path / "f").read_text() == "data" and len(busy.seen) == 3


def test_half_an_organism_file_is_not_taken_for_the_file(tmp_path, net, server):
    cut = server(body(b"x" * 20_000, length=50_000))
    with pytest.raises(HydraError, match="cut after 20000 of 50000 bytes"):
        netfetch._organism_get(f"{cut.address}/f", tmp_path / "f")
    assert list(tmp_path.iterdir()) == []


def test_a_file_cut_short_on_the_direct_route_is_asked_for_again(tmp_path, net, server):
    whole = b">card\n" + b"ACGT" * 5_000
    replies = [body(whole[:9_000], length=len(whole)), body(whole)]
    cutting = server(lambda handler: replies.pop(0)(handler))
    with pytest.raises(HydraError, match=f"cut after 9000 of {len(whole)} bytes"):
        upstream_fetch._get_once(f"{cutting.address}/card", tmp_path / "card")
    assert upstream_fetch._get_once(f"{cutting.address}/card", tmp_path / "card").read_bytes() \
        == whole


def test_a_download_cut_off_by_closing_the_window_is_not_a_database(tmp_path, net):
    spa = databases.organisms.get("saureus")
    root = tmp_path / "organisms"
    dest = spa.root(root) / "spa" / "sparepeats.fasta"
    seen = []

    def closed(url, part, _first=None):
        part.write_bytes(b">r01")                      # as left when the process ends here
        seen.extend(spa.files_for("spa", root))
        raise KeyboardInterrupt

    net.setattr(netfetch, "fetch_once", closed)
    with pytest.raises(KeyboardInterrupt):
        netfetch._organism_get("http://spa.example/r.fasta", dest)
    assert seen == []


def test_a_malformed_url_gets_the_same_guidance_as_a_failed_download(tmp_path):
    """`hydra db download --url notaurl` used to print a traceback: urlopen raises
    ValueError for a URL it cannot parse, and only URLError was caught. The user
    should get the same message and the same offline advice as any other failure."""
    from hydra_amr.db.manager import download_bundle
    from hydra_amr.utils import HydraError
    with pytest.raises(HydraError, match="could not download notaurl"):
        download_bundle("notaurl", tmp_path / "bundle.tar.gz")
