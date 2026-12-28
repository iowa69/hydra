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
    for name in ("README.md", "packaging/RELEASE_NOTES.md"):
        text = (ROOT / name).read_text(encoding="utf-8")
        named = set(re.findall(r"hydra_amr-(\d+\.\d+\.\d+)", text))
        assert named == {version}, f"{name} names {sorted(named)}"


def test_nothing_sends_users_to_the_repository_that_was_merged_in():
    old = "iowa69/" + "HYDRA-Win"
    files = [ROOT / "README.md", *(ROOT / "docs").rglob("*.md"),
             *(ROOT / "src").rglob("*.py"), *(ROOT / "packaging").glob("*"),
             *(ROOT / ".github").rglob("*.yml")]
    assert [str(p.relative_to(ROOT)) for p in files
            if p.is_file() and old in p.read_text(encoding="utf-8")] == []
