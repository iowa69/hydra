"""Downloads that work where the user's browser works, and say why when they do not.

Only CARD and three organism typing sets (the Ridom spa database, hicap's cap
database, ShigEiFinder) are downloaded on the user's PC; everything else,
including the PubMLST MLST schemes, ships in the zip. Upstream's fetcher
(:mod:`hydra_amr.db.fetch`) uses plain ``urllib``, which on a hospital network
typically fails in one of three ways a browser does not:

* **TLS inspection** - the network re-signs HTTPS with its own root certificate,
  installed in the Windows certificate store but unknown to Python. With
  ``truststore``, Python verifies certificates through Windows itself, exactly
  as the browser does.
* **Proxy auto-configuration (PAC/WPAD)** - ``urllib`` reads a fixed proxy from
  the registry but cannot evaluate a PAC script. Windows is asked which proxy it
  would use for each host (``WebRequest.GetSystemWebProxy``), and that is used.
* **Authenticating proxies** (NTLM/Kerberos) - ``urllib`` cannot answer the
  proxy's challenge. As a last resort the file is fetched by Windows' own
  ``WebClient`` with the system proxy and the user's logon credentials.

Every failure is reduced to one plain reason - an HTTP status, an untrusted
certificate, a timeout, a proxy refusal, a name that does not resolve - which is
logged and recorded per database (:mod:`hydra_win.databases`).
"""

from __future__ import annotations

import atexit
import contextlib
import http.client
import logging
import os
import socket
import ssl
import subprocess
import tarfile
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path
from urllib.parse import urlsplit

from hydra_amr.db import fetch as upstream_fetch
from hydra_amr.utils import HydraError

LOG = logging.getLogger("hydra")

#: Seconds without data before a connection is given up (per socket operation).
TIMEOUT = upstream_fetch.TIMEOUT
_installed = False
_truststore = False
_proxy_cache: dict[str, str | None] = {}
#: host -> the route that last worked ("direct", "proxy", "windows"). A PubMLST
#: install is over a thousand files from one host; once the direct route has
#: timed out and another worked, the rest go straight to the one that works.
_route: dict[str, str] = {}
#: host -> (attempts in a row for which every route failed, when the first of them
#: failed, when the host may be asked again; 0 while it has not been given up on).
#: A host is given up on after DEAD_AFTER such attempts spread over DEAD_SECONDS:
#: three parallel workers failing in the same moment are one short outage. Later
#: files then fail with the reason and without a request, except for one attempt
#: every DEAD_SECONDS to see whether the host is back.
_dead: dict[str, tuple[int, float, float]] = {}
_dead_reason: dict[str, str] = {}
_dead_lock = threading.Lock()
DEAD_AFTER = 3
DEAD_SECONDS = 30.0
#: The Windows-only routes are tried only on Windows (a flag so tests can set it).
WINDOWS = os.name == "nt"


class DownloadError(HydraError):
    """A failed download. ``reason`` is the finished text for the user."""

    def __init__(self, url: str, reason: str, detail: str = "", status: int = 0):
        super().__init__(f"could not download {url}: {reason}{detail}")
        self.reason = reason
        self.status = status


def reset() -> None:
    """Forget which hosts and routes failed: the network may have changed since."""
    with _dead_lock:
        _dead.clear()
        _dead_reason.clear()
    _route.clear()
    _proxy_cache.clear()


def install() -> None:
    """Route upstream's downloads through this module.

    Called at the start of every batch of downloads, so a retry asks the network
    again; the patching itself is done once.
    """
    global _installed, _truststore
    reset()
    if _installed:
        return
    _installed = True
    # Every platform, not just Windows: a managed macOS or Linux machine
    # re-signs HTTPS the same way, and truststore reads the Keychain and the
    # system OpenSSL paths as well as the Windows store. It is a declared
    # dependency, so failing to import it is worth saying out loud rather than
    # leaving the user with a bare CERTIFICATE_VERIFY_FAILED later.
    try:
        import truststore  # noqa: PLC0415

        truststore.inject_into_ssl()
        _truststore = True
    except Exception as exc:  # noqa: BLE001 - fall back to Python's own store
        LOG.warning("could not verify certificates through the operating system "
                    "(%s); falling back to Python's own certificate list, which a "
                    "network that inspects TLS will reject", exc)
    original = upstream_fetch._get_once

    def get_once(url: str, dest: Path, progress=None) -> Path:
        try:
            return fetch_once(url, dest, progress, _first=original)
        except BaseException:
            # Upstream takes an MLST file that exists for a complete one.
            with contextlib.suppress(OSError):
                dest.unlink(missing_ok=True)
            raise

    upstream_fetch._get_once = get_once
    # The modules with a first-launch download have download helpers of their own.
    from hydra_amr.typing.organisms import (  # noqa: PLC0415
        _hinf_nmen_common, ecoli, saureus)

    saureus._get = _organism_get
    _hinf_nmen_common.download = _organism_get
    ecoli._download = lambda url, dest: _organism_get(url, dest, attempts=1)


def _organism_get(url: str, dest: Path, attempts: int = 4) -> Path:
    """The organism modules' download helper, with their retry rules, over every route."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    # The modules take a file that exists for a complete one, and any file in the
    # folder of a database for that database: a part left behind must be outside it.
    part = dest.parent.with_name(f".{dest.name}.part")
    try:
        for attempt in range(attempts):
            try:
                fetch_once(url, part, _first=_direct)
                break
            except DownloadError as exc:
                throttled = exc.status == 429
                if attempt + 1 == attempts or (400 <= exc.status < 500 and not throttled):
                    raise
                time.sleep((5.0 if throttled else 1.5) * (attempt + 1))
        part.replace(dest)
    finally:
        with contextlib.suppress(OSError):
            part.unlink(missing_ok=True)
    return dest


def _direct(url: str, dest: Path, progress=None) -> Path:
    """Plain urllib. Unlike upstream's fetcher it takes a refusal (403) as the answer."""
    try:
        return _save(urllib.request.build_opener(), url, dest)
    except (urllib.error.URLError, OSError) as exc:
        raise HydraError(f"could not download {url}: {exc}") from exc


def describe_failure(exc: BaseException) -> str:
    """One plain-language reason for a failed download."""
    seen = set()
    while (isinstance(exc, HydraError) and not isinstance(exc, DownloadError)
           and exc.__cause__ is not None and id(exc) not in seen):
        seen.add(id(exc))
        exc = exc.__cause__
    if isinstance(exc, DownloadError):
        return exc.reason
    if isinstance(exc, urllib.error.HTTPError):
        if exc.code == 407:
            return "the proxy server requires authentication (HTTP 407)"
        return f"the server answered HTTP {exc.code} {exc.reason or ''}".rstrip()
    reason = exc.reason if isinstance(exc, urllib.error.URLError) else exc
    if isinstance(reason, ssl.SSLCertVerificationError) or (
            isinstance(reason, ssl.SSLError) and "CERTIFICATE_VERIFY_FAILED" in str(reason)):
        return ("the server's TLS certificate is not trusted (" + _short(reason) + "); if this "
                "network inspects HTTPS traffic, its root certificate must be in the Windows "
                "certificate store")
    if isinstance(reason, ssl.SSLError):
        return f"TLS connection failed ({_short(reason)})"
    if isinstance(reason, (socket.timeout, TimeoutError)):
        return f"no answer within {TIMEOUT} s (timed out)"
    if isinstance(reason, socket.gaierror):
        return "the server name could not be resolved (no internet access, or DNS blocked)"
    if isinstance(reason, ConnectionRefusedError):
        return "the connection was refused"
    if isinstance(reason, ConnectionResetError):
        return "the connection was reset (often a firewall or proxy)"
    if isinstance(reason, OSError) and ("proxy" in str(reason).lower()
                                        or "tunnel connection failed" in str(reason).lower()):
        return f"the proxy refused the connection ({_short(reason)})"
    if isinstance(reason, http.client.IncompleteRead):
        return "the connection was cut before the download was complete"
    if isinstance(reason, http.client.HTTPException):
        return f"the answer was not valid HTTP ({_short(reason) or type(reason).__name__})"
    if isinstance(reason, (tarfile.TarError, EOFError)):
        return ("the downloaded file is not a complete archive; the download was cut short, or a "
                "firewall or proxy sent a web page instead of the file")
    if isinstance(reason, HydraError):
        return _short(reason)
    return _short(reason) or type(reason).__name__


def _short(exc) -> str:
    text = str(getattr(exc, "reason", None) or exc).strip()
    return text.splitlines()[0][:200] if text else ""


#: The PowerShell processes at work, which must not outlive HYDRA-Win.
_children: set[subprocess.Popen] = set()
_children_lock = threading.Lock()
_quitting = False


def _run_child(command: list[str], timeout: float, **kwargs) -> subprocess.CompletedProcess:
    """subprocess.run() for a child that ends when HYDRA-Win does. The time limit is kept
    by this process: without it, a download goes on for as long as data arrives."""
    with _children_lock:  # so that quitting finds every child that was started
        if _quitting:
            raise HydraError("HYDRA-Win is closing")
        process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                   **kwargs)
        _children.add(process)
    try:
        with process:
            try:
                out, err = process.communicate(timeout=timeout)
            except subprocess.TimeoutExpired:
                process.kill()
                process.communicate()  # Windows: lets the threads reading its output end
                raise
            except BaseException:  # Ctrl+C
                process.kill()
                raise
    finally:
        with _children_lock:
            _children.discard(process)
    return subprocess.CompletedProcess(command, process.returncode, out, err)


@atexit.register
def _end_children() -> None:
    """Downloads run in daemon threads, which stop where they are when the program ends."""
    global _quitting
    with _children_lock:
        _quitting = True
        for process in _children:
            with contextlib.suppress(OSError):
                process.kill()


def _system_proxy(url: str) -> str | None:
    """The proxy Windows would use for *url* (PAC and WPAD included), or None."""
    if not WINDOWS:
        return None
    host = urlsplit(url).netloc
    if host in _proxy_cache:
        return _proxy_cache[host]
    script = ("$p=[System.Net.WebRequest]::GetSystemWebProxy();"
              f"$u=[Uri]'{url}';$r=$p.GetProxy($u);"
              "if($r.AbsoluteUri -ne $u.AbsoluteUri){$r.AbsoluteUri}")
    proxy = None
    try:
        out = _run_child(["powershell", "-NoProfile", "-NonInteractive", "-Command", script],
                         encoding="oem", errors="replace", timeout=30,
                         stdin=subprocess.DEVNULL, creationflags=0x08000000)
        proxy = (out.stdout or "").strip() or None
    except (OSError, subprocess.SubprocessError, HydraError) as exc:
        LOG.debug("could not ask Windows for its proxy: %s", exc)
    _proxy_cache[host] = proxy
    if proxy:
        LOG.info("using the Windows system proxy %s for %s", proxy, host)
    return proxy


def _via_proxy(url: str, dest: Path, proxy: str) -> Path:
    opener = urllib.request.build_opener(urllib.request.ProxyHandler(
        {"http": proxy, "https": proxy}))
    return _save(opener, url, dest)


def _save(opener: urllib.request.OpenerDirector, url: str, dest: Path) -> Path:
    request = urllib.request.Request(url, headers={"User-Agent": upstream_fetch.USER_AGENT})
    with opener.open(request, timeout=TIMEOUT) as response, open(dest, "wb") as handle:
        while True:
            block = response.read(1 << 16)
            if not block:
                break
            handle.write(block)
        expected = response.headers.get("Content-Length")
    size = dest.stat().st_size
    # http.client does not report a connection closed early when read in blocks.
    if expected and expected.isdigit() and size != int(expected):
        raise HydraError(f"the connection was cut after {size} of {expected} bytes")
    if size == 0:
        raise HydraError(f"{url} returned an empty file")
    return dest


def _via_windows(url: str, dest: Path) -> Path:
    """Windows' own downloader: system proxy, PAC and the user's logon credentials."""
    script = ("$ProgressPreference='SilentlyContinue';"
              "[Net.ServicePointManager]::SecurityProtocol=[Net.SecurityProtocolType]::Tls12;"
              "$w=New-Object System.Net.WebClient;"
              "$w.Proxy=[System.Net.WebRequest]::GetSystemWebProxy();"
              "$w.Proxy.Credentials=[System.Net.CredentialCache]::DefaultNetworkCredentials;"
              f"$w.Headers.Add('User-Agent','{upstream_fetch.USER_AGENT}');"
              "$w.DownloadFile($env:HYDRA_URL,$env:HYDRA_DEST)")
    env = dict(os.environ, HYDRA_URL=url, HYDRA_DEST=str(dest))
    # PowerShell writes its errors in the OEM code page, not in UTF-8.
    out = _run_child(["powershell", "-NoProfile", "-NonInteractive", "-Command", script],
                     encoding="oem", errors="replace", timeout=TIMEOUT * 3, env=env,
                     stdin=subprocess.DEVNULL, creationflags=0x08000000)
    if out.returncode != 0 or not dest.exists() or dest.stat().st_size == 0:
        message = (out.stderr or out.stdout or "").strip().splitlines()
        raise HydraError(message[0] if message else f"exit code {out.returncode}")
    return dest


def _given_up(host: str) -> bool:
    """Whether to leave *host* alone for now. After each wait one caller may try it again."""
    now = time.monotonic()
    with _dead_lock:
        count, since, retry_at = _dead.get(host, (0, 0.0, 0.0))
        if now < retry_at:
            return True
        if retry_at:
            _dead[host] = (count, since, now + DEAD_SECONDS)
        return False


def _all_routes_failed(host: str, reason: str) -> None:
    now = time.monotonic()
    with _dead_lock:
        count, since, _ = _dead.get(host, (0, now, 0.0))
        count += 1
        dead = count >= DEAD_AFTER and now - since >= DEAD_SECONDS
        _dead[host] = (count, since, now + DEAD_SECONDS if dead else 0.0)
        _dead_reason[host] = reason


def fetch_once(url: str, dest: Path, progress=None, *, _first=None) -> Path:
    """One download attempt: urllib, then the Windows proxy, then Windows itself."""
    first = _first or upstream_fetch._get_once
    host = urlsplit(url).netloc
    if _given_up(host):
        raise DownloadError(url, _dead_reason.get(host, "unreachable"),
                            f" (gave up on {host} for now after repeated failures)")
    reason = ""
    if _route.get(host, "direct") == "direct":
        try:
            result = first(url, dest, progress)
            _route[host] = "direct"
            _dead.pop(host, None)
            return result
        except (HydraError, http.client.HTTPException) as exc:
            reason = describe_failure(exc)
            cause = exc.__cause__
            if isinstance(cause, urllib.error.HTTPError) and cause.code != 407:
                # The server answered: a different route would get the same answer.
                raise DownloadError(url, reason, f" ({cause})", cause.code) from exc
            if not WINDOWS:
                raise DownloadError(url, reason) from exc
            LOG.debug("direct download of %s failed (%s); trying the Windows network "
                      "settings", url, reason)
    dest.parent.mkdir(parents=True, exist_ok=True)
    proxy = _system_proxy(url)
    if proxy and _route.get(host) in (None, "direct", "proxy"):
        try:
            result = _via_proxy(url, dest, proxy)
            _route[host] = "proxy"
            _dead.pop(host, None)
            return result
        except (urllib.error.URLError, OSError, HydraError, http.client.HTTPException) as exc:
            answer = f"through the proxy {proxy}: {describe_failure(exc)}"
            LOG.debug("%s", answer)
            if isinstance(exc, urllib.error.HTTPError) and exc.code != 407:
                # As above: the server answered.
                raise DownloadError(url, answer, f" ({exc})", exc.code) from exc
            reason = f"{answer}; without the proxy: {reason}" if reason else answer
    try:
        result = _via_windows(url, dest)
        if _route.get(host) != "windows":
            LOG.info("downloading from %s through Windows' own downloader", host)
        _route[host] = "windows"
        _dead.pop(host, None)
        return result
    except (OSError, subprocess.SubprocessError, HydraError) as exc:
        windows = "timed out" if isinstance(exc, subprocess.TimeoutExpired) else _short(exc)
        windows = f"Windows' own downloader failed: {windows}"
        reason = f"{reason}; {windows}" if reason else windows
        _all_routes_failed(host, reason)
        _route.pop(host, None)
        raise DownloadError(url, reason) from exc


def environment() -> dict:
    """What the download path will use, for --db-status and the log."""
    return {"truststore": _truststore,
            "proxies": {k: v for k, v in urllib.request.getproxies().items()
                        if k in ("http", "https")},
            "timeout_s": TIMEOUT}
