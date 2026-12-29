"""Everything released together carries one version number."""

from __future__ import annotations

import re
from pathlib import Path

import hydra_amr
import hydra_win

ROOT = Path(__file__).resolve().parent.parent


def test_every_file_that_states_a_version_states_the_same_one():
    version = hydra_amr.__version__
    assert hydra_win.__version__ == version
    for name, pattern in (("pyproject.toml", r'^version = "(.+)"'),
                          ("conda-recipe/meta.yaml", r'set version = "(.+)"'),
                          ("CITATION.cff", r"^version: (.+)$")):
        found = re.search(pattern, (ROOT / name).read_text(encoding="utf-8"), re.MULTILINE)
        assert found and found.group(1) == version, f"{name} does not say {version}"


def test_the_download_links_name_this_version():
    version = hydra_amr.__version__
    # Python's tools write 1.5.0beta as 1.5.0b0 in the names of the files they build.
    in_files = re.sub(r"beta(\d*)$", lambda found: "b" + (found[1] or "0"), version)
    for name in ("README.md", "packaging/RELEASE_NOTES.md"):
        text = (ROOT / name).read_text(encoding="utf-8")
        named = set(re.findall(r"hydra_amr-(\d+\.\d+\.\d+[a-z0-9]*)", text))
        assert named == {in_files}, f"{name} names {sorted(named)}"
    for name in ("README.md", "docs/windows.md", "packaging/RELEASE_NOTES.md"):
        text = (ROOT / name).read_text(encoding="utf-8")
        tags = set(re.findall(r"hydra/(?:releases/download|blob)/v([^/]+)/", text))
        assert tags <= {version}, f"{name} links to {sorted(tags)}"
        # GitHub's "latest" is never a beta.
        assert "beta" not in version or "releases/latest" not in text, name


def test_nothing_sends_users_to_the_repository_that_was_merged_in():
    old = "iowa69/" + "HYDRA-Win"
    files = [ROOT / "README.md", *(ROOT / "docs").rglob("*.md"),
             *(ROOT / "src").rglob("*.py"), *(ROOT / "packaging").glob("*"),
             *(ROOT / ".github").rglob("*.yml")]
    assert [str(p.relative_to(ROOT)) for p in files
            if p.is_file() and old in p.read_text(encoding="utf-8")] == []


def test_the_windows_button_points_at_the_release_page():
    """The zip carries its version, so no fixed file name can be linked for ever;
    the release page is what stays valid."""
    for name in ("README.md", "docs/windows.md"):
        text = (ROOT / name).read_text(encoding="utf-8")
        assert "releases/latest/download/HYDRA-Win" not in text, f"{name} links a fixed zip name"
        assert "releases/latest" in text, f"{name} does not link the release page"


def test_the_packaging_spec_can_read_the_version():
    """The spec names the download folder HYDRA-Win-v<version>, and nothing else
    in the suite executes it: PyInstaller reads it, and a failure there fails the
    Windows build with no test to catch it. src/hydra_win/__init__.py imports its
    version rather than stating one, so a regex for an assignment finds nothing."""
    text = (ROOT / "packaging" / "hydra-win.spec").read_text(encoding="utf-8")
    found = re.search(r"VERSION = re\.search\(\s*r?'([^']+)',\s*\n?\s*\(SRC / \"(\w+)\"",
                      text)
    assert found, "the spec no longer reads the version the way this test checks"
    pattern, package = found.group(1), found.group(2)
    source = (ROOT / "src" / package / "__init__.py").read_text(encoding="utf-8")
    match = re.search(pattern, source)
    assert match, f"the spec's regex finds no version in src/{package}/__init__.py"
    assert match[1] == hydra_amr.__version__
