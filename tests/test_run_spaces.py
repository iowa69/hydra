"""A space in the name or folder of an assembly, on a drive without 8.3 short names."""

from __future__ import annotations

import gzip
from pathlib import Path
from types import SimpleNamespace

import pytest
from openpyxl import load_workbook

from hydra_amr import utils
from hydra_amr.pipeline import Pipeline
from hydra_amr.records import SpeciesCall, TypingResult
from hydra_amr.typing.organisms import registry
from hydra_win import core, winsafe

FASTA = ">c1 from the assembler\n" + "ACGTTGCATG" * 30 + "\n>c2\n" + "GGATCCTTAA" * 20 + "\n"


@pytest.fixture
def run(tmp_path, monkeypatch):
    """core.analyse with upstream's own pipeline, an organism module that only builds an
    index of the assembly, and a makeblastdb that refuses what the real one refuses.

    ``run.given`` holds the (-in, -out) of each call.
    """
    given: list[tuple[str, str]] = []

    def makeblastdb(cmd, *, cwd, **_):
        assert cmd[0] == "makeblastdb"
        source, target = cmd[cmd.index("-in") + 1], cmd[cmd.index("-out") + 1]
        given.append((source, target))
        error = ""
        if not winsafe.is_safe(target):
            error = "BLAST options error: Please provide a database name using -out"
        elif not winsafe.is_safe(source) or not (Path(cwd) / source).is_file():
            error = f"BLAST options error: File {source.split()[0]} does not exist"
        elif (Path(cwd) / source).read_text() != FASTA:
            error = "BLAST options error: not the assembly"
        return SimpleNamespace(returncode=int(bool(error)), stdout="", stderr=error)

    def module(assembly, db_dir, *, threads=1, workdir=None):
        workdir.mkdir(parents=True, exist_ok=True)
        utils.run(["makeblastdb", "-in", assembly, "-dbtype", "nucl",
                   "-out", workdir / "assembly"])
        return [TypingResult(scheme="spa", call="t008")]

    def identify(self, batch, assemblies, results, workdir):
        for result in results.values():
            result.species = SpeciesCall("Staphylococcus aureus", "Staphylococcus", "aureus",
                                         confidence="strong")
        return {}

    monkeypatch.setattr(utils.subprocess, "run", makeblastdb)
    monkeypatch.setattr(registry.get("saureus").module, "run", module)
    monkeypatch.setattr(Pipeline, "_identify", identify)
    monkeypatch.setattr(Pipeline, "_screen_assemblies", lambda *_: None)
    markers = tmp_path / "db" / "organisms" / "saureus" / "markers" / "markers.fna"
    markers.parent.mkdir(parents=True)
    markers.write_text(">x\nACGT\n")

    monkeypatch.setattr(winsafe, "short_path", lambda path: None)
    # What winsafe.install() and set_anchor() change is put back after the test.
    monkeypatch.setattr(utils, "RUN_HOOK", None)
    monkeypatch.setattr(registry, "type_assembly", registry.type_assembly)
    monkeypatch.setattr(winsafe, "_anchor", None)
    monkeypatch.setattr(winsafe, "_anchor_cwd", None)
    winsafe.set_anchor(tmp_path)
    winsafe.install()
    monkeypatch.setattr(core.runtime, "prepare", lambda: SimpleNamespace(
        db_root=tmp_path / "db", work_root=tmp_path / "work"))
    monkeypatch.setattr(core.mashlite, "install", lambda: None)
    monkeypatch.setattr(core, "ensure_databases", lambda **_: {})
    monkeypatch.setattr(core.databases, "require_core", lambda store: None)

    def analyse(*inputs, **options):
        return core.analyse(inputs, tmp_path / "out", **options)
    analyse.given = given
    return analyse


def assembly(path: Path, text: str = FASTA) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(text.encode()) if path.suffix == ".gz" else text.encode())
    return path


@pytest.mark.parametrize("file, name", [
    ("in/S aureus 5.fasta", "S aureus 5"),
    ("in/S aureus 5.fna.gz", "S aureus 5"),
    ("in/Stämme_5.fasta", "Stämme_5"),
    ("my genomes/S_aureus_5.fasta", "S_aureus_5"),
    ("my genomes/S_aureus_5.fasta.gz", "S_aureus_5"),
])
def test_a_space_in_the_path_does_not_lose_the_organism_typing(run, tmp_path, file, name):
    path = assembly(tmp_path / file)
    result = run(path)
    [sample] = result.results
    assert run.given and not [w for w in sample.warnings if "typing failed" in w]
    assert [(t.scheme, t.call) for t in sample.typing] == [("spa", "t008")]
    # What the user sees still names the genome and the file.
    assert (sample.sample, sample.inputs) == (name, [str(path)])
    assert result.workbooks == {name: tmp_path / "out" / name / f"{name}.xlsx"}
    summary = load_workbook(result.workbooks[name])["Summary"]
    assert summary["A1"].value == f"HYDRA-Win report: {name}"
    assert ("Input file", path.name) in summary.iter_rows(max_col=2, values_only=True)
    assert not list((tmp_path / "work").iterdir())


def test_a_space_in_the_name_with_a_shortest_contig_set(run, tmp_path, monkeypatch):
    monkeypatch.setitem(globals(), "FASTA", FASTA.split(">c2")[0])
    path = assembly(tmp_path / "in" / "S aureus 5.fasta", FASTA + ">c2\nACGT\n")
    [sample] = run(path, settings=core.Settings(min_contig=100)).results
    assert [t.call for t in sample.typing] == ["t008"]
    assert (sample.sample, sample.inputs) == ("S aureus 5", [str(path)])


def test_the_log_and_the_events_keep_the_name(run, tmp_path, caplog):
    caplog.set_level("INFO", logger="hydra")
    events = []
    run(assembly(tmp_path / "in" / "S aureus 5.fasta"), on_genome=events.append)
    assert "S aureus 5: organism typing with Staphylococcus aureus" in caplog.messages
    assert "no hits for 1 of 1 sample(s): S aureus 5" in caplog.messages
    assert not [m for m in caplog.messages if "genome-" in m]
    assert {e.genome.name for e in events} == {"S aureus 5"} and events[-1].status == "done"


def test_an_assembly_at_a_safe_path_is_not_copied(run, tmp_path, monkeypatch):
    monkeypatch.setattr(core.shutil, "copyfile", lambda *_: pytest.fail("copied"))
    [sample] = run(assembly(tmp_path / "in" / "S1.fasta")).results
    [(source, target)] = run.given
    assert Path(source) == Path("in/S1.fasta")
    assert Path(target).parts[-4:] == ("organisms", "S1", "saureus", "assembly")
    assert [t.call for t in sample.typing] == ["t008"]


def test_an_unreadable_file_is_named_by_its_own_path(run, tmp_path):
    path = assembly(tmp_path / "in" / "S aureus 5.fasta", "")
    [(name, error)] = run(path).failed.items()
    assert name == "S aureus 5" and error.endswith(f"input file is empty: {path}")


def test_each_genome_name_gets_a_typing_folder_of_its_own(monkeypatch, tmp_path):
    monkeypatch.setattr(utils, "RUN_HOOK", None)
    monkeypatch.setattr(registry, "type_assembly", lambda *_, workdir=None: workdir)
    winsafe.install()
    winsafe.install()  # a second time changes nothing
    folders = [registry.type_assembly("a.fna", "db", workdir=tmp_path / name)
               for name in ("S 1", "S 2", "S 1", "S1")]
    assert folders[0] == folders[2] != folders[1] and folders[3] == tmp_path / "S1"
    assert all(f.parent == tmp_path and winsafe.is_safe(f.name) for f in folders)
    assert registry.type_assembly("a.fna", "db") is None
