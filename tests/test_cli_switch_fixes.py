"""Command-line switches that were accepted and then ignored.

Every test goes through ``cli.main`` with real BLAST+ searches against the installed
databases; each is skipped where those are not installed.
"""

from __future__ import annotations

import csv
import io
import json
import random
import shutil

import pytest

# hydra_amr.cli imports the report writer, which needs pandas. The Windows build
# installs neither it nor the databases these tests search, so it skips the file.
pytest.importorskip("pandas")

from hydra_amr import cli  # noqa: E402
from hydra_amr.db.manager import DatabaseStore  # noqa: E402
from hydra_amr.config import default_db_dir  # noqa: E402
from hydra_amr.seqio import read_fasta  # noqa: E402
from hydra_amr.utils import LOG  # noqa: E402

STORE = DatabaseStore(default_db_dir())
GYRA = "WP_001281243.1"  # E. coli GyrA, the reference gyrA_S83L is catalogued against

#: One codon per amino acid is enough: the translated search reads the protein back.
CODONS = dict(zip("ACDEFGHIKLMNPQRSTVWY*",
                  "GCG TGC GAT GAA TTT GGC CAT ATT AAA CTG ATG AAC CCG CAG CGT AGC ACC "
                  "GTG TGG TAT TAA".split()))


@pytest.fixture(autouse=True)
def restore_logging():
    before = LOG.handlers[:], LOG.level, LOG.propagate
    yield
    LOG.handlers[:], LOG.level, LOG.propagate = before


@pytest.fixture(autouse=True)
def no_banner(monkeypatch):
    monkeypatch.setenv("HYDRA_NO_BANNER", "1")


def _need(*names):
    missing = [n for n in names if not STORE.is_installed(n)]
    if missing or not shutil.which("blastn"):
        pytest.skip(f"needs BLAST+ and the databases {', '.join(names)}")


def _spacer(seed: int, length: int = 1500) -> str:
    return "".join(random.Random(seed).choice("ACGT") for _ in range(length))


def _write(path, *inserts):
    sequence = _spacer(0)
    for index, insert in enumerate(inserts, start=1):
        sequence += insert + _spacer(index)
    path.write_text(f">contig1\n{sequence}\n")
    return path


def _gyra_s83l() -> str:
    handle = STORE.handle("protein")
    wanted = {name for name, meta in handle.meta.items() if meta.get("accession") == GYRA}
    protein = next(seq for name, seq in read_fasta(handle.fasta)
                   if name.split()[0] in wanted).rstrip("*")
    assert protein[82] == "S"
    protein = protein[:82] + "L" + protein[83:]
    return "".join(CODONS.get(aa, "GCG") for aa in protein) + "TAA"


@pytest.fixture
def mutant(tmp_path):
    _need("protein", "ncbi")
    tem = next(seq for name, seq in read_fasta(STORE.handle("ncbi").fasta)
               if STORE.handle("ncbi").meta_for(name.split()[0]).get("gene") == "blaTEM-1")
    return _write(tmp_path / "mutant.fasta", _gyra_s83l(), tem)


@pytest.fixture
def empty(tmp_path):
    return _write(tmp_path / "empty.fasta")


@pytest.fixture
def ecoli(tmp_path):
    """Allele 1 of each Achtman locus, so MLST names the species with nothing stubbed."""
    _need("ncbi", "pubmlst")
    scheme = STORE.root / "mlst" / "pubmlst" / "ecoli_achtman_4"
    if not scheme.is_dir():
        pytest.skip("needs the ecoli_achtman_4 scheme")
    alleles = [next(seq for _, seq in read_fasta(path)) for path in sorted(scheme.glob("*.tfa"))]
    return _write(tmp_path / "ecoli.fasta", *alleles)


def _store_without_protein(root):
    """A database directory holding ncbi alone."""
    _need("ncbi")
    entry = STORE.installed()["ncbi"]
    (root / entry["path"]).parent.mkdir(parents=True)
    (root / entry["path"]).symlink_to(STORE.root / entry["path"], target_is_directory=True)
    manifest = {**STORE.manifest(), "databases": {"ncbi": entry}}
    (root / "manifest.json").write_text(json.dumps(manifest))
    return root


def _run(capsys, *argv):
    code = cli.main([*map(str, argv)])
    captured = capsys.readouterr()
    return code, captured.out, captured.err


def _rows(capsys, *argv):
    code, out, err = _run(capsys, *argv, "--stdout", "-f", "tsv", "-t", "2")
    assert code == 0, err
    return list(csv.DictReader(io.StringIO(out), delimiter="\t")), err


def _warnings(err):
    return "\n".join(line for line in err.splitlines() if "WARNING" in line)


# ------------------------------------------------------- screen --point-mutations
def test_screen_point_mutations_reports_the_mutation(mutant, capsys):
    rows, _ = _rows(capsys, "screen", mutant, "-O", "Escherichia", "--point-mutations")
    assert "gyrA_S83L" in {row["mutation"] for row in rows}
    # Point mutations were asked for, not the translated gene search.
    assert {row["resolution"] for row in rows if row["database"] == "protein"} == {"POINT"}


def test_screen_without_the_flag_reports_no_mutation(mutant, capsys):
    rows, _ = _rows(capsys, "screen", mutant, "-O", "Escherichia")
    assert not [row for row in rows if row["database"] == "protein"]


def test_run_without_protein_database_selected_does_not_add_mutations_unasked(mutant, capsys):
    rows, _ = _rows(capsys, "run", mutant, "-O", "Escherichia", "-d", "ncbi", "--no-mlst",
                    "--no-typing")
    assert not [row for row in rows if row["database"] == "protein"]


def test_screen_point_mutations_without_the_protein_database_warns(tmp_path, empty, capsys):
    db = _store_without_protein(tmp_path / "db")
    _, err = _rows(capsys, "screen", empty, "--db-dir", db, "-O", "Escherichia",
                   "--point-mutations")
    assert "point mutations were not checked" in _warnings(err)


def test_screen_point_mutations_without_an_organism_warns(empty, capsys):
    _need("protein", "ncbi")
    _, err = _rows(capsys, "screen", empty, "--point-mutations", "--no-auto-organism")
    assert "point mutations were not checked: no organism" in _warnings(err)


def test_screen_point_mutations_from_reads_alone_is_said(tmp_path, capsys):
    _need("ncbi")
    reads = tmp_path / "s_R1.fastq"
    reads.write_text(f"@r1\n{_spacer(0, 100)}\n+\n{'I' * 100}\n")
    _, err = _rows(capsys, "screen", "-1", reads, "--point-mutations")
    assert "point mutations were not checked: from reads" in _warnings(err)


# ------------------------------------------------------------- screen -d protein
def test_screen_db_protein_runs_the_translated_search(mutant, capsys):
    rows, _ = _rows(capsys, "screen", mutant, "-O", "Escherichia", "-d", "protein")
    assert any(row["database"] == "protein" and row["gene"].startswith("blaTEM") for row in rows)
    # Point mutations stay off in screen until they are asked for.
    assert "gyrA_S83L" not in {row["mutation"] for row in rows}


def test_no_point_mutations_leaves_out_the_protein_mutations(mutant, capsys):
    rows, _ = _rows(capsys, "run", mutant, "-O", "Escherichia", "-d", "protein", "--no-mlst",
                    "--no-typing", "--no-point-mutations")
    assert not [row for row in rows if row["resolution"] == "POINT"]


def test_screen_db_protein_still_obeys_no_protein(mutant, capsys):
    rows, _ = _rows(capsys, "screen", mutant, "-O", "Escherichia", "-d", "ncbi,protein",
                    "--no-protein")
    assert not [row for row in rows if row["database"] == "protein"]


# ------------------------------------------------- organism typing with typing off
@pytest.mark.parametrize("command", (["screen"], ["run", "-d", "ncbi"]))
def test_organism_typing_with_no_typing_is_refused_aloud(command, empty, capsys):
    _need("ncbi")
    for asked in (["--organism-typing"], ["--organism-module", "ecoli"]):
        _, err = _rows(capsys, *command, empty, "--no-typing", *asked)
        assert "organism typing was not run: --no-typing" in _warnings(err)


def test_organism_module_that_contradicts_no_organism_typing_is_said(empty, capsys):
    _need("ncbi")
    _, err = _rows(capsys, "screen", empty, "--no-organism-typing", "--organism-module", "ecoli")
    assert "organism typing was not run: --no-organism-typing" in _warnings(err)


@pytest.mark.parametrize("asked", (["--organism-typing"], ["--organism-module", "ecoli"]))
def test_screen_runs_the_organism_typing_it_was_asked_for(asked, ecoli, capsys):
    _, err = _rows(capsys, "screen", ecoli, "--mlst", *asked)
    assert "organism typing with" in err


def test_organism_typing_that_no_module_applies_to_is_said(empty, capsys):
    _need("ncbi")
    _, err = _rows(capsys, "screen", empty, "--organism-module", "ecoli")
    assert "organism typing was not run: module ecoli does not apply" in _warnings(err)


def test_organism_typing_of_reads_alone_is_said(tmp_path, capsys):
    _need("ncbi")
    reads = tmp_path / "s_R1.fastq"
    reads.write_text(f"@r1\n{_spacer(0, 100)}\n+\n{'I' * 100}\n")
    _, err = _rows(capsys, "screen", "-1", reads, "--organism-typing")
    assert "organism typing was not run: it needs an assembly" in _warnings(err)


# ------------------------------------------------------- the databases searched
def test_the_no_hits_warning_names_the_databases_searched(empty, capsys):
    _need("card", "vfdb")
    _, err = _rows(capsys, "screen", empty, "-d", "card,vfdb")
    assert "databases searched: card, vfdb (" in err


def test_the_no_hits_warning_does_not_name_a_search_that_was_off(empty, capsys):
    _need("card", "protein")
    _, err = _rows(capsys, "run", empty, "-d", "card,protein", "--no-protein", "--no-mlst",
                   "--no-typing")
    assert "databases searched: card (" in err


# --------------------------------------------------------- db list / db check
def test_db_list_honours_the_name(capsys):
    _need("ncbi", "card")
    code, out, _ = _run(capsys, "db", "list", "ncbi")
    listed = [line.split()[0] for line in out.splitlines()[3:] if line.strip()]
    assert code == 0 and listed == ["ncbi"]


def test_db_list_and_check_of_a_missing_database_say_so(tmp_path, capsys):
    db = _store_without_protein(tmp_path / "db")
    for action in ("list", "check"):
        code, out, _ = _run(capsys, "db", action, "protein", "--db-dir", db)
        assert code == 1 and "protein" in out and "not installed" in out
        assert "ncbi" not in out.replace("not installed", "")


def test_db_check_honours_the_name(capsys):
    _need("ncbi", "card")
    code, out, _ = _run(capsys, "db", "check", "ncbi")
    assert code == 0 and "ok      ncbi" in out and "card" not in out


@pytest.mark.parametrize("action", ("list", "check"))
def test_db_list_and_check_reject_an_unknown_name(action, capsys):
    _need("ncbi")
    code, _, err = _run(capsys, "db", action, "nonsense")
    assert code == 1 and "unknown database 'nonsense'" in err


# ------------------------------------------------------------------ help texts
def _help(capsys, command):
    with pytest.raises(SystemExit):
        cli.main([command, "--help"])
    return " ".join(capsys.readouterr().out.split())


def test_screen_help_states_its_own_min_coverage(capsys):
    text = _help(capsys, "screen")
    assert "(default: 0 with screen's 'genes' preset, deliberately permissive" in text
    assert "covered (default: 60)" in _help(capsys, "run")


def test_min_contig_length_help_says_what_it_filters(capsys):
    text = _help(capsys, "run")
    assert "assembly QC, the Mash species sketch and organism typing still read" in text


# ---------------------------------------------------------------- range checks
@pytest.mark.parametrize("option, value", (("--min-contig-length", "-1"),
                                           ("--min-base-quality", "-1"),
                                           ("--min-base-quality", "94")))
def test_out_of_range_values_are_refused(option, value, empty, capsys):
    code, _, err = _run(capsys, "run", empty, "--stdout", f"{option}={value}")
    assert code == 1 and f"{option} must be" in err and f"got {value}" in err


def test_bare_db_usage_lists_update(capsys):
    code, _, err = _run(capsys, "db")
    assert code == 1 and "update" in err


# ------------------------------------------- a preset that turned the search off
def test_run_honours_an_explicit_protein_database_over_a_preset(mutant, capsys):
    """`--preset fast` switches the translated search off. Naming the database on
    the command line asks for it, as it already does on `screen`."""
    rows, _ = _rows(capsys, "run", mutant, "-O", "Escherichia", "--preset", "fast",
                    "-d", "protein", "--no-mlst", "--no-typing")
    assert [row for row in rows if row["database"] == "protein"]


def test_run_with_a_preset_still_obeys_no_protein(mutant, capsys):
    rows, _ = _rows(capsys, "run", mutant, "-O", "Escherichia", "--preset", "fast",
                    "-d", "ncbi,protein", "--no-protein", "--no-mlst", "--no-typing")
    assert not [row for row in rows if row["database"] == "protein"]


# ------------------------------------------------------------- db and --no-banner
@pytest.mark.parametrize("action", ("list", "check"))
def test_the_db_commands_accept_no_banner(action, capsys):
    """Every other command takes it, and a script that passes it everywhere
    used to die on `db` with "unrecognized arguments"."""
    _need("ncbi")
    code, _out, _err = _run(capsys, "db", action, "--no-banner")
    assert code == 0


# --------------------------------------------- a negative value reads as an option
def test_a_negative_threshold_says_how_to_write_it(capsys):
    """-1 is the short form of --r1, so argparse reads it as an option and said
    only "expected one argument"."""
    with pytest.raises(SystemExit):
        cli.main(["run", "x.fasta", "--min-contig-length", "-1"])
    err = capsys.readouterr().err
    assert "--min-contig-length=-1" in err
