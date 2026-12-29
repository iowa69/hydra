"""The analysis both front ends share: inputs -> upstream pipeline -> workbooks.

The GUI and ``HYDRA-Win.exe --cli`` call :func:`analyse` with the same
arguments; neither has any analysis logic of its own.
"""

from __future__ import annotations

import contextlib
import itertools
import logging
import math
import os
import re
import shutil
import threading
import time
import traceback
from collections import Counter
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Callable, Iterable, Sequence

from hydra_amr.config import Config, Thresholds
from hydra_amr.db.manager import DatabaseStore
from hydra_amr.db.registry import DATABASES
from hydra_amr.pipeline import Pipeline, RunOptions
from hydra_amr.records import SampleResult
from hydra_amr.seqio import read_fasta, validate_fasta
from hydra_amr.typing.lineage import esbl_alleles
from hydra_amr.utils import HydraError, cpu_count

from . import (APP_NAME, REPO_URL, __version__, calls, databases, excel, mashlite, netfetch,
               reserve, runtime, winsafe)

LOG = logging.getLogger("hydra")

FASTA_SUFFIXES = (".fasta", ".fa", ".fna", ".fas")
COMPRESSED = (".gz",)
FASTQ_SUFFIXES = (".fastq", ".fq")
READ_COMPRESSED = (".gz", ".bz2", ".xz", ".zst")

#: progress(fraction or None for "busy", message)
ProgressFn = Callable[[float | None, str], None]

SPECIES_NOTE = ("Species: Mash distance to Kleborate's Enterobacterales sketch (as upstream "
                f"Hydra) and to {APP_NAME}'s clinical sketch of "
                f"{databases.clinical_sketch_summary().get('species', 0)} other species "
                "(NCBI RefSeq), "
                f"computed by {APP_NAME}'s built-in re-implementation of 'mash dist' because "
                "Mash has no Windows build. A genome within neither (distance 0.05 or more) is "
                "named from its MLST scheme.")
NO_SPECIES_NOTE = ("Species: named from the MLST scheme only; the Mash sketches were not "
                   "installed for this run.")
READS_NOTE = (f"{APP_NAME} analyses assemblies (FASTA) only: reads (FASTQ) and "
              "heteroresistance analysis are not part of the Windows version.")


# ------------------------------------------------------------------- inputs
def _strip(name: str, suffixes: Sequence[str]) -> str:
    for suffix in suffixes:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


#: How macOS names the companion file it writes beside every real one on USB
#: sticks, network shares and in zip archives.
_MAC_COMPANION = "._"


def is_fasta_name(path: Path | str) -> bool:
    name = _strip(Path(path).name.lower(), COMPRESSED)
    return name.endswith(FASTA_SUFFIXES) and not name.startswith(_MAC_COMPANION)


def is_fastq_name(path: Path | str) -> bool:
    name = _strip(Path(path).name.lower(), READ_COMPRESSED)
    return name.endswith(FASTQ_SUFFIXES) and not name.startswith(_MAC_COMPANION)


@dataclass
class Intake:
    """What a set of dropped/selected paths contains."""

    assemblies: list[Path] = field(default_factory=list)
    #: FASTQ read files: never analysed, reported back to the user.
    fastq: list[Path] = field(default_factory=list)
    #: Files named explicitly that are neither FASTA nor FASTQ. Other files
    #: inside a dropped folder are ignored without comment.
    other: list[Path] = field(default_factory=list)
    missing: list[Path] = field(default_factory=list)
    #: Named like a sequence file, or named explicitly, but the system will not
    #: say what it is: no permission, or a link Windows cannot follow.
    unreadable: list[Path] = field(default_factory=list)
    #: Named pipes and devices. Never opened: that can wait for ever.
    special: list[Path] = field(default_factory=list)

    def rejection_message(self) -> str:
        """One sentence (or two) about what was not added, or ''."""
        parts = []
        n = len(self.fastq)
        if n:
            parts.append(f"{n} FASTQ read file{'s were' if n != 1 else ' was'} not added. "
                         f"{APP_NAME} analyses assembled genomes (FASTA) only; reads are not "
                         "analysed by the Windows version. Assemble the reads first, or use "
                         "the hydra command on Linux or macOS for read analysis.")
        n = len(self.other)
        if n:
            parts.append(f"{n} other file{'s were' if n != 1 else ' was'} not added: not a FASTA "
                         "assembly (.fasta .fa .fna .fas, optionally .gz).")
        n = len(self.missing)
        if n:
            parts.append(f"{n} path{'s' if n != 1 else ''} could not be found.")
        n = len(self.unreadable)
        if n:
            them = "them" if n != 1 else "it"
            what = f"file{'s' if n != 1 else ''}"
            if not all(is_fasta_name(p) or is_fastq_name(p) for p in self.unreadable):
                what += f" or folder{'s' if n != 1 else ''}"
            parts.append(f"{n} {what} could not be read "
                         f"({', '.join(p.name for p in self.unreadable[:3])}"
                         f"{', ...' if n > 3 else ''}). Check that you can open {them}, "
                         f"then add {them} again.")
        n = len(self.special)
        if n:
            what = ("they are pipes or devices, not files. Save their output to files and add "
                    "those" if n != 1 else
                    "it is a pipe or a device, not a file. Save its output to a file and add that")
            parts.append(f"{n} input{'s were' if n != 1 else ' was'} not added "
                         f"({', '.join(p.name for p in self.special[:3])}"
                         f"{', ...' if n > 3 else ''}): {what}.")
        return " ".join(parts)


#: Folders Windows keeps on every drive, which nobody means to add.
_SYSTEM_FOLDERS = {"$recycle.bin", "system volume information"}


def _is_junction(path: Path | str) -> bool:
    return getattr(os.path, "isjunction", lambda _: False)(path)  # Python 3.12


def scan_inputs(paths: Iterable[Path | str]) -> Intake:
    """Files and folders -> assemblies, plus what was left out (folders recurse)."""
    intake = Intake()
    seen: set[str] = set()

    def add(bucket: list[Path], path: Path) -> None:
        key = os.path.normcase(str(path.resolve()))
        if key not in seen:
            seen.add(key)
            bucket.append(path)

    for raw in paths:
        path = Path(raw)
        try:
            is_dir, is_file = path.is_dir(), path.is_file()
        except OSError:
            intake.unreadable.append(path)
            continue
        if is_dir:
            children = []

            def skipped(exc: OSError, root=path) -> None:
                # Documents holds locked junctions, such as My Music, that nobody can open.
                if not _is_junction(exc.filename or root):
                    intake.unreadable.append(Path(exc.filename or root))

            # Only names are looked at here: on a network drive each question about a
            # file takes a moment, and a folder can hold thousands of other files.
            for folder, folders, names in os.walk(path, onerror=skipped):
                folders[:] = [f for f in folders if f.lower() not in _SYSTEM_FOLDERS]
                children += [Path(folder, name) for name in names
                             if is_fasta_name(name) or is_fastq_name(name)]
            for child in sorted(children):
                bucket = intake.assemblies if is_fasta_name(child) else intake.fastq
                try:
                    if child.is_file():
                        add(bucket, child)
                    elif os.path.exists(child):
                        add(intake.special if bucket is intake.assemblies else bucket, child)
                except OSError:  # one bad entry must not lose the rest of the folder
                    intake.unreadable.append(child)
        elif is_file:
            if is_fasta_name(path):
                add(intake.assemblies, path)
            elif is_fastq_name(path):
                add(intake.fastq, path)
            else:
                add(intake.other, path)
        elif os.path.exists(path):
            add(intake.fastq if is_fastq_name(path) else intake.special, path)
        else:
            intake.missing.append(path)
    return intake


def expand_inputs(paths: Iterable[Path | str]) -> list[Path]:
    """Files and folders -> assembly files, logging whatever was left out.

    A path that does not exist is not logged: analyse() reports it as a failed genome.
    """
    intake = scan_inputs(paths)
    if intake.fastq:
        LOG.warning("not analysing %d FASTQ read file(s) (%s%s): %s analyses assemblies "
                    "only", len(intake.fastq), ", ".join(p.name for p in intake.fastq[:3]),
                    ", ..." if len(intake.fastq) > 3 else "", APP_NAME)
    for path in intake.other:
        LOG.warning("skipping %s: not a FASTA assembly (.fasta/.fa/.fna/.fas[.gz])", path.name)
    for path in intake.unreadable:
        LOG.warning("not analysing %s: it cannot be read", path)
    for path in intake.special:
        LOG.warning("skipping %s: it is a pipe or a device, not a file. Save its output to a file "
                    "and analyse that", path)
    return intake.assemblies


_RESERVED = {"CON", "PRN", "AUX", "NUL", *(f"COM{i}" for i in range(1, 10)),
             *(f"LPT{i}" for i in range(1, 10))}
#: Names already used in the results folder by the run itself.
_TAKEN_BY_RUN = {"cumulative_results.xlsx", "hydra-win.log"}


def genome_name(path: Path | str) -> str:
    """A file-system-safe genome name from an assembly file name."""
    name = Path(path).name
    for suffix in COMPRESSED:
        if name.lower().endswith(suffix):
            name = name[: -len(suffix)]
    for suffix in FASTA_SUFFIXES:
        if name.lower().endswith(suffix):
            name = name[: -len(suffix)]
            break
    return _safe_name(name)


def _safe_name(name: str, end: str = "") -> str:
    """*name*, then *end*, as a folder name Windows takes, of at most 100 characters.

    A longer one loses its middle: the start tells the run, and the end the sample.
    """
    name = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "_", name).strip(" .")
    if not name:
        name = "genome"
    if name.upper().split(".")[0] in _RESERVED:
        name = f"_{name}"
    room = 100 - len(end)
    if len(name) > room:
        half = room // 2
        name = f"{name[:half - 2].rstrip(' .')}..{name[-half:].lstrip(' .')}"
    return name.rstrip(" .") + end


@dataclass(frozen=True)
class Genome:
    """One assembly in a run and the name its folder and workbook get."""

    name: str
    path: Path
    #: The name derived from the file name alone.
    base: str
    #: Its real path when the run started. Looked up once: a link or a network drive
    #: that goes away during the run would change it.
    source: str = field(default="", compare=False)

    @property
    def renamed(self) -> bool:
        return self.name != self.base


def _folders(path: Path) -> list[str]:
    """The folders *path* is in, from the drive down."""
    parts = Path(os.path.abspath(path)).parent.parts
    return [name for part in parts if (name := part.strip(":/\\"))]


def _depths(paths: Sequence[tuple[str, ...]]) -> list[int]:
    """How many parts, counted from the end, tell each path from the others."""
    ends = Counter(path[-n:] for path in set(paths) for n in range(1, len(path) + 1))
    return [next(n for n in range(1, len(path) + 1) if ends[path[-n:]] == 1 or n == len(path))
            for path in paths]


def _folder_names(path: Path, base: str, depth: int = 1) -> list[str]:
    """Names for *path* made of *depth* of its folders and *base*, then of one more, ..."""
    folders = _folders(path)
    return [_safe_name("_".join([*folders[-n:], base])) for n in range(depth, len(folders) + 1)]


def _first_free(names: Sequence[str], free: Callable[[str], bool]) -> str:
    """The first of *names* that is free; when none is, the first one with a number."""
    numbered = (_safe_name(names[0], f"_{n}") for n in itertools.count(2))
    return next(name for name in itertools.chain(names, numbered) if free(name))


def _path_order(path: Path) -> str:
    return os.path.normcase(os.path.abspath(path))


def plan_genomes(files: Sequence[Path | str], used: Iterable[str] = ()) -> list[Genome]:
    """Name every assembly after its file, and after its folder too where several files
    have one name: S1/contigs.fasta and S2/contigs.fasta are S1_contigs and S2_contigs.

    A name has as many folders as it takes to tell the files apart, and a number where
    folders cannot, such as x.fasta and x.fna in one folder. The order of *files* does
    not matter. Names are compared case-insensitively because Windows folders are.
    *used* holds more names that are taken, in lower case.
    """
    files = [Path(path) for path in files]
    bases = [genome_name(path) for path in files]
    keys = [tuple(part.lower() for part in (*_folders(path), base))
            for path, base in zip(files, bases)]
    depths = _depths(keys)
    used = set(used)
    taken = {*_TAKEN_BY_RUN, *used}
    names: dict[int, str] = {}
    first: dict[tuple, str] = {}  # of the files only a number tells apart, the first one's name

    def name_file(i: int, options: Sequence[str]) -> None:
        names[i] = _first_free(options, lambda name: name.lower() not in taken)
        taken.add(names[i].lower())
        first.setdefault(keys[i], names[i])

    order = sorted(range(len(files)), key=lambda i: _path_order(files[i]))
    for i in order:  # a file whose name is its own keeps it
        if depths[i] == 1 and bases[i].lower() not in taken:
            name_file(i, [bases[i]])
    for i in order:
        if i in names:
            continue
        options = [first.get(keys[i], bases[i])]  # for one that only a number tells apart
        if keys[i] not in first and (depths[i] > 1 or bases[i].lower() in used):
            options = _folder_names(files[i], bases[i], max(1, depths[i] - 1)) or options
        name_file(i, options)
    return [Genome(name=names[i], path=path, base=bases[i]) for i, path in enumerate(files)]


def shown_files(files: Sequence[Path]) -> list[str]:
    """The name of each file, with its folder where the name alone fits several."""
    parts = [Path(os.path.abspath(path)).parts for path in files]
    depths = _depths([tuple(part.lower() for part in path) for path in parts])
    return [str(Path(*path[-depth:])) for path, depth in zip(parts, depths)]


def name_genomes(files: Sequence[Path]) -> dict[str, Path]:
    return {g.name: g.path for g in plan_genomes(files)}


def plan_inputs(inputs: Iterable[Genome | Path | str]) -> list[Genome]:
    """The genomes of a run. A Genome keeps its name; paths are named here.

    A path that does not exist is planned in its place, so that no other file
    takes its name, and fails when its turn comes.
    """
    inputs = list(inputs)
    named = [item for item in inputs if isinstance(item, Genome)]
    paths = [Path(item) for item in inputs if not isinstance(item, Genome)]
    files = expand_inputs(paths)
    files += [p for p in dict.fromkeys(paths) if not os.path.exists(p) and p not in files]
    place = {path: i for i, path in reversed(list(enumerate(paths)))}
    files.sort(key=lambda file: min((place[p] for p in (file, *file.parents) if p in place),
                                    default=len(paths)))
    used = {g.name.lower() for g in named}
    return named + plan_genomes(files, used)


# ----------------------------------------------------------------- settings
class SettingsError(ValueError):
    """A setting the user typed cannot be used; the message says why."""


AUTO_WORDS = ("", "auto", "automatic", "default")
#: Upstream's global nucleotide defaults (hydra_amr.config.Thresholds).
DEFAULT_IDENTITY = Thresholds().min_identity
DEFAULT_COVERAGE = Thresholds().min_coverage
MAX_THREADS = 256


def parse_percent(text, label: str) -> float | None:
    """'' / 'Automatic' -> None, otherwise a number from 0 to 100 (upstream's range).

    Above 0, up to and including 1, it is taken for a fraction (1 is 100%) and refused.
    """
    if text is None:
        return None
    if isinstance(text, (int, float)):
        value = float(text)
    else:
        cleaned = str(text).strip().rstrip("%").strip()
        if cleaned.lower() in AUTO_WORDS:
            return None
        try:
            value = float(cleaned.replace(",", "."))
        except ValueError:
            raise SettingsError(f"{label} must be a number from 0 to 100, or Automatic "
                                f"(got {str(text).strip()!r})") from None
    if math.isnan(value) or not 0.0 <= value <= 100.0:
        raise SettingsError(f"{label} must be between 0 and 100% (got {value:g})")
    if 0.0 < value <= 1.0:
        percent = f"{100 * value:g}"
        raise SettingsError(f"{label} is a percentage: {value:g} would mean {value:g}%. "
                            + (f"For {percent}%, enter {percent}" if float(percent) > 1.0
                               else "Enter 0, or a number above 1 and up to 100"))
    return value


def parse_threads(text) -> int | None:
    if text is None:
        return None
    cleaned = str(text).strip()
    if cleaned.lower() in AUTO_WORDS:
        return None
    try:
        value = int(cleaned)
    except ValueError:
        raise SettingsError(f"Threads must be a whole number of at least 1, or Automatic "
                            f"(got {cleaned!r})") from None
    if not 1 <= value <= MAX_THREADS:
        raise SettingsError(f"Threads must be between 1 and {MAX_THREADS} (got {value})")
    return value


def _short(db: str) -> str:
    return {"plasmidfinder": "PlasmidFinder", "ecoh": "EcOH", "ncbi": "NCBI",
            "card": "CARD", "vfdb": "VFDB", "resfinder": "ResFinder", "argannot": "ARG-ANNOT",
            "megares": "MEGARes", "ecoli_vf": "E. coli VF"}.get(db, db)


def database_defaults(kind: str, dbs: Sequence[str] = databases.SCREEN) -> list[tuple[str, float]]:
    """Databases whose own cut-off replaces the global one under Automatic."""
    default = DEFAULT_IDENTITY if kind == "identity" else DEFAULT_COVERAGE
    out = []
    for name in dbs:
        spec = DATABASES.get(name)
        value = getattr(spec, f"default_{kind}", None) if spec is not None else None
        if value is not None and float(value) != default:
            out.append((_short(name), float(value)))
    return out


def automatic_text(kind: str, dbs: Sequence[str] = databases.SCREEN) -> str:
    """What Automatic means for 'identity' or 'coverage', in upstream's terms."""
    default = DEFAULT_IDENTITY if kind == "identity" else DEFAULT_COVERAGE
    special = database_defaults(kind, dbs)
    text = f"{default:g}%"
    if special:
        text += " (" + ", ".join(f"{name} {value:g}%" for name, value in special) + ")"
    return text


def explain_automatic() -> str:
    """The window's explanation of Automatic, built from upstream's own values."""
    t = Thresholds()
    stricter = {}
    for kind in ("identity", "coverage"):
        for name, value in database_defaults(kind):
            stricter.setdefault(name, []).append(f"{value:g}% {kind}")
    special = "; ".join(f"{name} {' and '.join(parts)}" for name, parts in stricter.items())
    return (f"Automatic uses upstream Hydra's own thresholds: a gene hit must reach "
            f"{t.min_identity:g}% identity over {t.min_coverage:g}% of the reference gene, "
            f"except where a database sets a stricter default ({special}). A value you enter "
            "replaces these for every nucleotide database, exactly like upstream's "
            "--min-identity / --min-coverage. The AMRFinderPlus protein search keeps "
            "AMRFinderPlus's own rule: the curated cut-off NCBI sets for each gene family "
            f"({t.protein_min_identity:g}% identity where it sets none) over "
            f"{t.protein_min_coverage:g}% of the protein, and a gene is named by its allele "
            "only on an exact match. Point mutations and MLST/typing keep their own rules. "
            "Threads change speed, never results. Under Automatic the Summary "
            f"counts an AMR gene only as a confident call: >= {calls.CONFIDENT_IDENTITY:g}% "
            f"identity (the family's curated cut-off in the protein search) over >= "
            f"{calls.CONFIDENT_COVERAGE:g}% of the gene, complete, and only where the "
            "AMRFinderPlus protein search calls it too: a gene only other catalogues report "
            "is listed apart, not counted; every other hit is listed as 'to check' with the "
            "reason. These are the rules AMRFinderPlus itself applies. If you change what "
            "counts, every workbook says so.")


#: The nucleotide databases of resistance genes, whose search follows the
#: counting rule (see Settings.cutoff). Virulence, plasmid and serotype
#: databases keep their own cut-offs.
AMR_DATABASES = ("ncbi", "card", "resfinder", "argannot", "megares")
NUCLEOTIDE = tuple(name for name in databases.SCREEN if name != "protein")
MAX_CONTIG_LENGTH = 1_000_000

#: Database cut-offs other widely used tools apply, as (identity, coverage).
#: Automatic's own are ResFinder's (80/60) and PlasmidFinder's web service's
#: (95/60). Sources: docs/how-it-works.md, "Settings".
PRESETS = {
    "Automatic (recommended)": (None, None),
    "abricate (80% / 80%)": (80.0, 80.0),
    "staramr (98% / 60%)": (98.0, 60.0),
}
CUSTOM_PRESET = "Custom"


def parse_length(text) -> int | None:
    """'' / 'Automatic' -> None, otherwise a contig length in bases."""
    cleaned = str(text if text is not None else "").strip()
    if cleaned.lower() in AUTO_WORDS:
        return None
    try:
        value = int(cleaned)
    except ValueError:
        value = -1
    if not 0 <= value <= MAX_CONTIG_LENGTH:
        raise SettingsError(f"Shortest contig must be a whole number of bases from 0 to "
                            f"{MAX_CONTIG_LENGTH}, or Automatic (got {cleaned!r})")
    return value


#: Percentage settings: Settings field -> the name messages and workbooks use.
PERCENT_LABELS = {
    "min_identity": "Minimum identity", "min_coverage": "Minimum coverage",
    "gene_identity": "Counted gene: identity", "gene_coverage": "Counted gene: coverage",
    "partial_coverage": "Partial gene: coverage",
    "mutation_identity": "Point mutation: identity",
    "mutation_coverage": "Point mutation: coverage",
}


@dataclass
class Settings:
    """User-adjustable options; ``None`` means Automatic.

    Automatic is what the standard tools do, not a number of HYDRA-Win's own:
    NCBI AMRFinderPlus's rules decide which genes count, and each database is
    searched at the cut-off its own tool uses. A setting left Automatic follows
    the ones that are set: see :meth:`cutoff` and :meth:`resolved`.
    """

    #: Search cut-offs for every nucleotide database.
    min_identity: float | None = None
    min_coverage: float | None = None
    threads: int | None = None
    #: What a gene must reach to be counted (``amrfinder -i``, and its 90%
    #: "complete" coverage).
    gene_identity: float | None = None
    gene_coverage: float | None = None
    #: Also count genes AMRFinderPlus does not report.
    count_other: bool = False
    #: Least coverage at which a protein match is listed as partial
    #: (``amrfinder -c``).
    partial_coverage: float | None = None
    mutation_identity: float | None = None
    mutation_coverage: float | None = None
    #: Contigs shorter than this (bases) are not searched.
    min_contig: int | None = None
    #: database -> (identity, coverage) for that database alone.
    per_database: dict[str, tuple[float | None, float | None]] = field(default_factory=dict)

    @classmethod
    def parse(cls, identity="", coverage="", threads="", gene_identity="", gene_coverage="",
              count_other=False, partial_coverage="", mutation_identity="",
              mutation_coverage="", min_contig="", per_database=None) -> Settings:
        def percent(name, text):
            return parse_percent(text, PERCENT_LABELS[name])
        own = {}
        for name, (own_identity, own_coverage) in (per_database or {}).items():
            if name not in NUCLEOTIDE:
                raise SettingsError(f"no database called {name!r}; the databases with a cut-off "
                                    f"of their own are {', '.join(NUCLEOTIDE)}")
            pair = (parse_percent(own_identity, f"{_short(name)} identity"),
                    parse_percent(own_coverage, f"{_short(name)} coverage"))
            if pair != (None, None):
                own[name] = pair
        settings = cls(min_identity=percent("min_identity", identity),
                       min_coverage=percent("min_coverage", coverage),
                       threads=parse_threads(threads),
                       gene_identity=percent("gene_identity", gene_identity),
                       gene_coverage=percent("gene_coverage", gene_coverage),
                       count_other=bool(count_other),
                       partial_coverage=percent("partial_coverage", partial_coverage),
                       mutation_identity=percent("mutation_identity", mutation_identity),
                       mutation_coverage=percent("mutation_coverage", mutation_coverage),
                       min_contig=parse_length(min_contig), per_database=own)
        settings.check()
        return settings

    def check(self) -> None:
        """Values that are each valid but contradict one another."""
        if self.partial_coverage is not None \
                and self.partial_coverage > self.resolved("gene_coverage"):
            raise SettingsError(
                f"{PERCENT_LABELS['partial_coverage']} ({self.partial_coverage:g}%) cannot be "
                f"above the coverage of a counted gene ({self.resolved('gene_coverage'):g}%)")

    @property
    def automatic(self) -> bool:
        """Whether every setting that can change a result is Automatic."""
        return replace(self, threads=None) == Settings()

    def resolved_threads(self) -> int:
        return self.threads or cpu_count()

    def resolved(self, name: str) -> float:
        """The value *name* takes, whether set or Automatic."""
        value = getattr(self, name)
        if value is not None:
            return value
        t = Thresholds()
        if name == "partial_coverage":
            # Never above the counting rule: a gene that counts must be found.
            return min(t.protein_partial_coverage, self.resolved("gene_coverage"))
        return {"min_identity": t.min_identity, "min_coverage": t.min_coverage,
                "gene_identity": calls.CONFIDENT_IDENTITY,
                "gene_coverage": calls.CONFIDENT_COVERAGE,
                "mutation_identity": t.mutation_min_identity,
                "mutation_coverage": t.mutation_min_coverage, "min_contig": 0}[name]

    def cutoff(self, database: str, kind: str) -> tuple[float, str]:
        """(value, where it comes from) for one nucleotide database.

        In order: its own value, the value for every database, its Automatic
        default. That default drops with the counting rule: counting genes from
        70% identity is pointless if the search stops at 80%.
        """
        index = ("identity", "coverage").index(kind)
        own = self.per_database.get(database, (None, None))[index]
        if own is not None:
            return own, "own"
        shared = (self.min_identity, self.min_coverage)[index]
        if shared is not None:
            return shared, "all"
        spec = DATABASES.get(database)
        default = getattr(spec, f"default_{kind}", None) if spec is not None else None
        value = float(default) if default is not None else (DEFAULT_IDENTITY,
                                                            DEFAULT_COVERAGE)[index]
        counted = (self.gene_identity, self.gene_coverage)[index]
        if database in AMR_DATABASES and counted is not None and counted < value:
            return counted, "counted"
        return value, "automatic"

    def bar(self) -> calls.Bar:
        """What a gene must reach to be counted."""
        searched = {}
        for name in NUCLEOTIDE:
            pair = tuple(value if source in ("own", "all") else None
                         for value, source in (self.cutoff(name, "identity"),
                                               self.cutoff(name, "coverage")))
            if pair != (None, None):
                searched[name] = pair
        return calls.Bar(identity=self.gene_identity, coverage=self.resolved("gene_coverage"),
                         other_catalogues=self.count_other,
                         coverage_set=self.gene_coverage is not None, searched=searched)

    def thresholds(self) -> Thresholds:
        """The engine's thresholds; all Automatic, exactly upstream's own."""
        thresholds = Thresholds()
        for name, target in (("min_identity", "min_identity"), ("min_coverage", "min_coverage"),
                             ("mutation_identity", "mutation_min_identity"),
                             ("mutation_coverage", "mutation_min_coverage")):
            value = getattr(self, name)
            if value is not None:
                thresholds.set_explicit(target, value)
        # The counting rule itself is applied by calls.judge. The search is only
        # ever loosened to meet it: tightened, it would drop the genes that fall
        # short instead of leaving them to be listed to check.
        if self.gene_identity is not None:
            thresholds.protein_identity_cap = self.gene_identity
        if self.gene_coverage is not None:
            for target in ("protein_min_coverage", "partial_coverage"):
                thresholds.set_explicit(target, min(getattr(thresholds, target),
                                                    self.gene_coverage))
        if self.partial_coverage is not None or self.gene_coverage is not None:
            thresholds.set_explicit("protein_partial_coverage", self.resolved("partial_coverage"))
        for name in NUCLEOTIDE:
            pair = tuple(value if source in ("own", "counted") else None
                         for value, source in (self.cutoff(name, "identity"),
                                               self.cutoff(name, "coverage")))
            if pair != (None, None):
                thresholds.per_database[name] = pair
        try:
            thresholds.validate()
        except HydraError as exc:
            raise SettingsError(str(exc)) from None
        return thresholds

    def changed(self) -> list[str]:
        """'counted genes ≥ 95% identity', ... for each setting not Automatic."""
        out = []
        for name, text in (("gene_identity", "counted genes ≥ {:g}% identity"),
                           ("gene_coverage", "counted genes ≥ {:g}% coverage"),
                           ("partial_coverage", "partial genes ≥ {:g}% coverage"),
                           ("mutation_identity", "mutations ≥ {:g}% identity"),
                           ("mutation_coverage", "mutations ≥ {:g}% coverage"),
                           ("min_contig", "contigs ≥ {} bp")):
            value = getattr(self, name)
            if value is not None:
                out.append(text.format(value))
        if self.count_other:
            out.append("other catalogues' genes counted")
        for name, pair in self.per_database.items():
            out.append(f"{_short(name)} " + " / ".join(
                "Automatic" if v is None else f"{v:g}%" for v in pair))
        return out

    def summary(self) -> str:
        def show(value, unit="%"):
            return "Automatic" if value is None else f"{value:g}{unit}"
        threads = (f"Automatic ({cpu_count()})" if self.threads is None else str(self.threads))
        return " · ".join([f"identity {show(self.min_identity)}",
                           f"coverage {show(self.min_coverage)}", *self.changed(),
                           f"threads {threads}"])

    def cli_flags(self) -> list[str]:
        """The equivalent upstream ``hydra run`` flags."""
        flags = []
        for name, flag in (("min_identity", "--min-identity"),
                           ("min_coverage", "--min-coverage"),
                           ("min_contig", "--min-contig-length")):
            value = getattr(self, name)
            if value is not None:
                # A length is an integer, which {:g} can write as 1e+06.
                flags += [flag, str(value) if name == "min_contig" else f"{value:g}"]
        return flags

    def moved(self, dbs: Sequence[str]) -> list[tuple[str, str, float, str]]:
        """(database, kind, cut-off, source) where one of *dbs* keeps neither the value
        for every database nor its Automatic default."""
        out = []
        for name in dbs:
            if name not in NUCLEOTIDE:
                continue
            for kind in ("identity", "coverage"):
                value, source = self.cutoff(name, kind)
                if source in ("own", "counted"):
                    out.append((name, kind, value, source))
        return out

    def describe(self, dbs: Sequence[str] = databases.SCREEN) -> dict[str, str]:
        """Rows for the workbooks' Summary sheets: what was actually used."""
        moved = self.moved(dbs)

        def threshold(value, kind):
            but = ", ".join(f"{_short(name)} {own:g}%" for name, k, own, _ in moved if k == kind)
            if value is None:
                usual = [name for name in dbs if self.cutoff(name, kind)[1] == "automatic"]
                return (f"Automatic: {automatic_text(kind, usual)}"
                        + (f", except {but}" if but else ""))
            return (f"{value:g}% (set by user; applies to every nucleotide database"
                    + (f" except {but}" if but else "") + ", replacing the database defaults)")

        def one(name, automatic):
            value = getattr(self, name)
            return (f"Automatic: {automatic}" if value is None else f"{value:g}% (set by user)")
        threads = (f"{cpu_count()} (Automatic: all CPU cores)" if self.threads is None
                   else f"{self.threads} (set by user)")
        flags = " ".join(self.cli_flags()) or "none (upstream defaults)"
        # Upstream has no flag for these, so the line above would mislead alone.
        # A cut-off of 0 is a set value, and equals False.
        beyond = [text for name, text in (
            ("gene_identity", "counted-gene identity"),
            ("gene_coverage", "counted-gene coverage"),
            ("count_other", "counting other catalogues' genes"),
            ("partial_coverage", "partial-gene coverage"),
            ("mutation_identity", "mutation identity"),
            ("mutation_coverage", "mutation coverage"),
            ("per_database", "cut-offs of single databases"))
            if (value := getattr(self, name)) is not None and value is not False and value != {}]
        if beyond:
            flags += f" (upstream has no flag for: {', '.join(beyond)})"
        rows = {"Minimum identity (%)": threshold(self.min_identity, "identity"),
                "Minimum coverage (%)": threshold(self.min_coverage, "coverage"),
                "Counted gene: identity": one("gene_identity", (
                    "NCBI's curated cut-off for each gene family, "
                    f"{calls.CONFIDENT_IDENTITY:g}% where it sets none")),
                "Counted gene: coverage": one("gene_coverage",
                                              f"{calls.CONFIDENT_COVERAGE:g}%"),
                "Genes only other catalogues report": (
                    "counted (set by user)" if self.count_other
                    else "Automatic: listed, not counted"),
                "Partial gene: coverage": one("partial_coverage",
                                              f"{self.resolved('partial_coverage'):g}%"),
                "Point mutation: identity / coverage": " / ".join(
                    f"{self.resolved(n):g}%" + ("" if getattr(self, n) is None
                                               else " (set by user)")
                    for n in ("mutation_identity", "mutation_coverage")),
                "Shortest contig searched": ("Automatic: every contig" if self.min_contig is None
                                             else f"{self.min_contig} bp (set by user)")}
        if moved:
            why = {"own": "set by user", "counted": "follows the counted-gene rule"}
            rows["Cut-offs of single databases"] = "; ".join(
                f"{_short(name)} {kind} {value:g}% ({why[source]})"
                for name, kind, value, source in moved)
        rows["Threads"] = threads
        rows["Equivalent upstream flags"] = flags
        return rows


# ----------------------------------------------------------------- progress
class _BlastProgress:
    """Turns the stream of BLAST calls into a progress fraction.

    The protein search takes longer than the other *expected* calls together, so it
    gets half of the span.
    """

    def __init__(self, expected: int, progress: Callable[[float, str], None] | None,
                 start: float, stop: float):
        self.expected = max(1, expected)
        self.done = 0
        self.running = 0  # the share of the call under way
        self.progress = progress
        self.start = start
        self.stop = stop

    def __call__(self, cmd: list[str]) -> None:
        program = Path(cmd[0]).stem if cmd else ""
        if program not in ("blastn", "blastx", "tblastn", "blastp"):
            return
        target = ""
        if "-db" in cmd:
            db = Path(cmd[cmd.index("-db") + 1].strip('"'))
            target = db.parent.name if db.parent.name not in ("blast", "") else db.parent.parent.name
            if db.parent.name == "dna":
                target = f"{db.stem.replace('_', ' ')} mutation reference"
        self.done += self.running
        longest = program == "blastx" and target == "protein"
        self.running = self.expected if longest else 1
        share = min(1.0, self.done / (2 * self.expected))
        if self.progress:
            self.progress(self.start + (self.stop - self.start) * share,
                          f"Searching {target or 'reference'} ({program})"
                          + (", the longest step" if longest else ""))


# -------------------------------------------------------------- the analysis
@dataclass
class GenomeEvent:
    """Per-genome news for the caller: running (with progress), done or failed."""

    genome: Genome
    status: str
    fraction: float = 0.0
    result: SampleResult | None = None
    workbook: Path | None = None
    error: str | None = None
    #: Why a genome that is "done" has no workbook, usually because the last
    #: run's is open in Excel.
    workbook_error: str = ""


GenomeFn = Callable[[GenomeEvent], None]


@dataclass
class AnalysisResult:
    outdir: Path
    results: list[SampleResult]
    workbooks: dict[str, Path]
    cumulative: Path | None
    log_path: Path | None
    databases: list[str]
    missing_databases: list[str] = field(default_factory=list)
    genomes: list[Genome] = field(default_factory=list)
    failed: dict[str, str] = field(default_factory=dict)
    settings: Settings = field(default_factory=Settings)
    #: database -> what this run could not do without it (never a negative result).
    missing_analyses: dict[str, str] = field(default_factory=dict)
    #: Why Cumulative_results.xlsx was not written ("" when it was, or was not
    #: asked for): skipped when fewer than two genomes were analysed, otherwise it
    #: could not be saved. The genomes' own workbooks are unaffected.
    cumulative_error: str = ""
    #: genome -> why its workbook could not be saved. It was analysed, and it is in
    #: the cumulative workbook.
    workbook_errors: dict[str, str] = field(default_factory=dict)


#: Seconds for which a run does not repeat a failed first-launch download: behind a
#: firewall it takes minutes to fail. The start of the app and Retry download
#: do not wait.
RETRY_AFTER = 4 * 3600


def _failed_lately(store: DatabaseStore) -> dict[str, dict]:
    """The recorded download failures of the last RETRY_AFTER seconds."""
    lately = {}
    for name, failure in databases.load_failures(store).items():
        with contextlib.suppress(KeyError, TypeError, ValueError, OverflowError):
            when = time.mktime(time.strptime(failure["when"], "%Y-%m-%d %H:%M:%S"))
            if 0 <= time.time() - when < RETRY_AFTER:
                lately[name] = failure
    return lately


def _add_clinical_sketch(store: DatabaseStore) -> None:
    try:
        databases.install_clinical_sketch(store)
    except OSError as exc:
        # Without it species outside the Enterobacterales are named from
        # their MLST scheme, as before: worth a warning, never a failed run.
        LOG.warning("could not install the clinical species sketch: %s", exc)


def ensure_databases(progress: ProgressFn | None = None, offline: bool = False,
                     retry: bool = True) -> dict[str, str]:
    """Download whatever first-launch database is missing. Returns failures.

    Without *retry*, a first-launch download that failed lately is not tried again.
    """
    netfetch.install()
    rt = runtime.prepare()
    store = DatabaseStore(rt.db_root)
    try:
        # An install made before the stop codon was stripped from the protein
        # references keeps lengths that are one too long, and every protein
        # coverage is divided by them. The repair is local - the installed
        # AMRProt.fa is the copy they came from - so it costs no download and
        # runs once, because a repaired store no longer meets the condition.
        store.repair_protein_lengths()
    except (OSError, HydraError) as exc:
        # A run on slightly biased coverages is better than no run; the next
        # database download fixes it anyway.
        LOG.warning("could not repair the protein reference lengths: %s", exc)
    todo = databases.missing(store)
    wanted = todo + [f"typing-{key}" for key in databases.organism_missing(store)]
    if wanted:
        reused = databases.adopt(store, wanted, [r for r in runtime.legacy_db_roots()
                                                 if r != rt.db_root])
        todo = [name for name in todo if name not in reused]
    _add_clinical_sketch(store)
    organism_todo = databases.organism_missing(store)
    if not todo and not organism_todo:
        return {}
    if offline:
        skipped = todo + [f"typing-{k}" for k in organism_todo]
        LOG.warning("offline mode: not downloading %s", ", ".join(skipped))
        return {name: "offline" for name in skipped}
    failures: dict[str, str] = {}
    lately = {} if retry else _failed_lately(store)
    again = {name: name for name in todo if name not in databases.BUNDLED}
    again |= {f"typing-{key}": f"the {databases.organisms.get(key).title} typing data"
              for key in organism_todo}
    for name in [name for name in again if name in lately]:
        failures[name] = str(lately[name].get("reason", ""))
        LOG.warning("not downloading %s again: it failed at %s (%s). To try now, use Retry "
                    "download under Databases…, or --fetch-db", again[name],
                    lately[name]["when"], failures[name])
    todo = [name for name in todo if name not in failures]
    organism_todo = [key for key in organism_todo if f"typing-{key}" not in failures]
    if todo:
        LOG.info("first launch: downloading %d database(s): %s",
                 len(todo), ", ".join(todo))
        failures.update(databases.install(store, todo, progress=progress))
        _add_clinical_sketch(store)  # the species database may just have arrived
    if organism_todo:
        # The organism typing data the zip may not carry: the Ridom spa
        # database, hicap's GPL-3.0 cap set and ShigEiFinder's gene sets. The
        # PubMLST data is in the zip now - its terms permit redistributing the
        # pre-2025 snapshot an anonymous download returns. Each module fetches
        # and verifies its own.
        LOG.info("first launch: downloading organism typing data for %s",
                 ", ".join(organism_todo))
        failures.update({f"typing-{k}": reason for k, reason in
                         databases.install_organisms(store, organism_todo,
                                                     progress=progress).items()})
    return failures


def _run_info(store: DatabaseStore, used: Sequence[str], missing: Sequence[str],
              config: Config, settings: Settings) -> excel.RunInfo:
    installed = store.installed()
    db_text = ", ".join(f"{name} ({databases.version_text(name, installed.get(name, {}))})"
                        for name in list(used) + [n for n in ("pubmlst", "lineage", "species", "sccmec")
                                                  if store.is_installed(n)])
    t = config.thresholds
    moved = settings.moved(used)
    if settings.min_identity is None and settings.min_coverage is None:
        nucleotide = (f"nucleotide >= {t.min_identity:g}% identity / {t.min_coverage:g}% "
                      "coverage (per-database defaults apply)")
    else:
        usual = {kind: [name for name in used if settings.cutoff(name, kind)[1] == "automatic"]
                 for kind in ("identity", "coverage")}
        identity = (automatic_text("identity", usual["identity"])
                    if settings.min_identity is None else f"{t.min_identity:g}% (set by user)")
        coverage = (automatic_text("coverage", usual["coverage"])
                    if settings.min_coverage is None else f"{t.min_coverage:g}% (set by user)")
        nucleotide = f"nucleotide >= {identity} identity / {coverage} coverage"
        if not moved:
            nucleotide += "; a value set by the user applies to every nucleotide database"
    if moved:
        nucleotide += ", except " + ", ".join(f"{_short(name)} {kind} {value:g}%"
                                              for name, kind, value, _ in moved)
    thresholds = (f"{nucleotide}; protein: NCBI's curated identity cut-off for each gene "
                  f"family ({t.protein_min_identity:g}% where it sets none) / "
                  f"{t.protein_min_coverage:g}% coverage"
                  + (", as AMRFinderPlus applies it" if t.protein_min_coverage >= 90
                     else ", lowered from the 90% AMRFinderPlus applies to match "
                          "the coverage set by the user") + "; "
                  ) + (
                  "" if settings.gene_identity is None else
                  f"no family's cut-off above the {settings.gene_identity:g}% set by user; ") + (
                  "point mutations >= "
                  f"{t.mutation_min_identity:g}% / {t.mutation_min_coverage:g}%; "
                  "AMRFinderPlus --plus elements on. Confident call (counted on the "
                  f"Summary): {calls.rule_text(settings.bar())}")
    return excel.RunInfo(
        app_version=__version__,
        upstream=f"Hydra {__version__} ({REPO_URL})",
        date=time.strftime("%Y-%m-%d %H:%M:%S"),
        databases=db_text,
        missing_databases=", ".join(missing),
        thresholds=thresholds,
        notes=f"{SPECIES_NOTE if store.is_installed('species') else NO_SPECIES_NOTE} "
              f"{READS_NOTE}",
        settings=settings.describe(used),
        missing_analyses=databases.missing_analyses(store),
    )


#: Written beside each workbook: the full path of the assembly it is about.
SOURCE_FILE = "hydra-win-source.txt"


def _workbook_path(outdir: Path, name: str) -> Path:
    return outdir / name / f"{name}.xlsx"


def _report_source(outdir: Path, name: str) -> str | None:
    """The assembly that has *name* in the results folder, for its report or for a run
    that is still going: None when the name is free, "" when the assembly is not
    recorded (reports made before 1.5.0)."""
    source = ""
    with contextlib.suppress(OSError):  # blank after a power cut or on a full disk
        source = (outdir / name / SOURCE_FILE).read_text(
            encoding="utf-8", errors="surrogateescape").strip("\0\n")
    return source or ("" if os.path.exists(_workbook_path(outdir, name)) else None)


def _source(genome: Genome) -> str:
    return genome.source or os.path.realpath(genome.path)


def _is_about(source: str | None, genome: Genome) -> bool:
    return bool(source) and os.path.normcase(source) == os.path.normcase(_source(genome))


def _claim(outdir: Path, name: str, genome: Genome) -> bool:
    """Take *name* in the results folder for *genome*; False when it is another file's.

    The note is only ever created, never overwritten, so that of two runs that start
    together one gets the name.
    """
    if _report_source(outdir, name) is None:
        note = outdir / name / SOURCE_FILE
        try:
            note.parent.mkdir(parents=True, exist_ok=True)
            # A blank note is one that another run is writing now, or a damaged one.
            with contextlib.suppress(FileNotFoundError):
                if time.time() - note.stat().st_mtime > 60:
                    note.unlink()
            _write_note(note, genome)
            return True
        except FileExistsError:
            pass  # another run was faster
        except OSError:
            return True  # saving the workbook says what is wrong with the folder
    return _is_about(_report_source(outdir, name), genome)


def _write_note(note: Path, genome: Genome) -> None:
    """Write the note, unless there is one. A blank one would keep the name taken."""
    handle = open(note, "x", encoding="utf-8", errors="surrogateescape")  # noqa: SIM115
    try:
        with handle:
            handle.write(_source(genome) + "\n")
    except OSError:
        note.unlink(missing_ok=True)
        raise


def _release(outdir: Path, genome: Genome) -> None:
    """Give the name of a genome that got no report back, and leave no folder behind."""
    path = _workbook_path(outdir, genome.name)
    if not os.path.exists(path) and _is_about(_report_source(outdir, genome.name), genome):
        with contextlib.suppress(OSError):
            path.with_name(SOURCE_FILE).unlink()
            path.parent.rmdir()


def _own_reports(outdir: Path) -> dict[str, list[str]]:
    """assembly -> the names of its reports in the results folder."""
    own: dict[str, list[str]] = {}
    for note in outdir.glob(f"*/{SOURCE_FILE}"):
        name = note.parent.name
        if os.path.exists(_workbook_path(outdir, name)):
            own.setdefault(os.path.normcase(_report_source(outdir, name) or ""), []).append(name)
    return own


def _keep_reports(genomes: Sequence[Genome], outdir: Path) -> list[Genome]:
    """*genomes* with the names their reports get, each taken in *outdir*.

    A file that has a report there keeps its name. Another file never gets it:
    assemblers call every result contigs.fasta, and the next patient's report would
    replace the last one's. The order of *genomes* does not matter.
    """
    genomes = [replace(genome, source=_source(genome)) for genome in genomes]
    own = _own_reports(outdir)
    taken = set(_TAKEN_BY_RUN)
    names: dict[int, str] = {}

    def take(i: int, name: str) -> bool:
        if name.lower() in taken or not _claim(outdir, name, genomes[i]):
            return False
        taken.add(name.lower())
        names[i] = name
        return True

    order = sorted(range(len(genomes)), key=lambda i: _path_order(genomes[i].path))
    for i in order:
        planned = genomes[i].name.lower()
        mine = own.get(os.path.normcase(_source(genomes[i])), [])
        for name in sorted(mine, key=lambda name: (name.lower() != planned, len(name), name)):
            if take(i, name):
                break
    for i in order:
        if i not in names:
            take(i, genomes[i].name)
    for i in order:
        if i in names:
            continue
        genome = genomes[i]
        folders = [os.path.normcase(os.path.dirname(path)) for path in (
            _report_source(outdir, genome.name) or "", _source(genome))]
        options = _folder_names(genome.path, genome.base) if folders[0] != folders[1] else []
        _first_free(options or [genome.name], lambda name, i=i: take(i, name))
    for i, genome in enumerate(genomes):
        if names[i] == genome.base:
            continue
        why = f"another file of this run is called {genome.base} too"
        if names[i] != genome.name:
            source = _report_source(outdir, genome.name)
            why = ("its report in the results folder has that name"
                   if source is None or _is_about(source, genome) else
                   f"the results folder already holds {genome.name} for "
                   f"{source or 'an unknown file'}")
        LOG.warning("%s is written as %s: %s", os.path.abspath(genome.path), names[i], why)
    return [replace(genome, name=names[i]) for i, genome in enumerate(genomes)]


def _partial(path: Path) -> Path:
    """The temporary name of a workbook, another one for each run that is going on. It is
    shorter than that of the note beside the workbook: the path may be at the limit."""
    return path.with_name(f"~{os.getpid():x}.part")


#: Whether a file in use cannot be replaced (a flag so tests can set it).
WINDOWS = os.name == "nt"


def _put_in_place(partial: Path, path: Path) -> None:
    """Rename *partial* to *path*. On Windows a virus scanner or OneDrive can have one of
    them open for a moment; Excel keeps it open for longer than this waits."""
    for wait in (0.2, 0.8, 2.0) if WINDOWS else ():
        try:
            os.replace(partial, path)
            return
        except PermissionError:
            time.sleep(wait)
    os.replace(partial, path)


def _stamp(path: Path) -> int | None:
    """When *path* was last written; None when it is not there."""
    try:
        return os.stat(path).st_mtime_ns
    except OSError:
        return None


def _save(path: Path, write, content, info: excel.RunInfo, **options) -> int | None:
    """Save a workbook under a temporary name, then put it in place: a full disk or a
    lost network share must not destroy the workbook that is there.

    Returns the :func:`_stamp` of the workbook it replaced.
    """
    partial = _partial(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        write(content, partial, info, **options)
        replaced = _stamp(path)
        _put_in_place(partial, path)
        for old in path.parent.glob("~*.part"):  # left by runs that were killed
            with contextlib.suppress(OSError):
                if time.time() - old.stat().st_mtime > 86400:
                    old.unlink()
        return replaced
    except BaseException as exc:
        # The failed writer still has the file open, and Windows deletes no open file.
        traceback.clear_frames(exc.__traceback__)
        with contextlib.suppress(OSError):
            partial.unlink()
        raise


def _not_saved(path: Path, exc: OSError) -> str:
    text = f"{path.name} was NOT updated ({exc.strerror or exc})"
    if isinstance(exc, PermissionError):
        text += ". If it is open in Excel, close it and run again"
    return text


def _check_length(path: Path) -> None:
    """Raise if the system refuses a path this long: before the analysis, not after it."""
    note = path.with_name(SOURCE_FILE)
    length = max(len(os.path.abspath(path)), len(os.path.abspath(note)))
    if length < 240:  # Windows' limits are 248 for a folder and 260 for a file
        return
    # As long as the longer one of the two.
    probe = path.with_name("~" * max(len(path.name), len(note.name)))
    try:
        probe.parent.mkdir(parents=True, exist_ok=True)
        probe.touch()
        probe.unlink()
    except PermissionError:
        return  # not about the length; saving reports it
    except OSError:
        raise HydraError(f"the path of its report is too long ({length} characters). Choose a "
                         "results folder with a shorter path, or give the file and its folder "
                         "shorter names") from None


def _clear_old_runs(work_root: Path) -> None:
    """Remove the scratch folders of runs that never ended, such as when the window
    was closed. Only after a week without a change: another window may be running, on
    a PC that slept. Folders called run-* are from versions that also kept some on
    request."""
    for folder in work_root.glob("scratch-*"):
        with contextlib.suppress(OSError):
            if time.time() - folder.stat().st_mtime > 7 * 86400:
                shutil.rmtree(folder, ignore_errors=True)


def analyse(inputs: Sequence[Genome | Path | str], outdir: Path | str, *, cumulative: bool = False,
            threads: int | None = None, offline: bool = False,
            progress: ProgressFn | None = None, keep_temp: bool = False,
            settings: Settings | None = None, on_genome: GenomeFn | None = None) -> AnalysisResult:
    """Run the full assembly analysis and write the workbooks.

    Genomes are analysed one after another, each with upstream's pipeline, so
    *on_genome* hears about each one as it starts, progresses and finishes, and
    a genome that fails does not take the others with it.
    """
    settings = settings or Settings()
    if threads is not None:
        settings = replace(settings, threads=threads)
    settings.thresholds()  # validate before anything slow happens
    rt = runtime.prepare()
    mashlite.install()
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    log_path = outdir / "hydra-win.log"
    file_handler = logging.FileHandler(log_path, mode="a", encoding="utf-8")
    file_handler.setFormatter(logging.Formatter("[%(asctime)s] %(levelname)s %(message)s",
                                                "%Y-%m-%d %H:%M:%S"))
    file_handler.setLevel(logging.INFO)
    LOG.addHandler(file_handler)
    try:
        with runtime.using_databases(rt.db_root):
            return _analyse(rt, inputs, outdir, cumulative, settings, offline, progress,
                            keep_temp, log_path, on_genome)
    except Exception as exc:
        # The caller logs this too, but only after this file is closed. Written
        # to the file alone, so the console and the window show it once.
        trace = None if isinstance(exc, HydraError) else (type(exc), exc, exc.__traceback__)
        file_handler.handle(LOG.makeRecord(LOG.name, logging.ERROR, __file__, 0,
                                           "analysis failed: %s", (exc,), trace))
        raise
    finally:
        LOG.removeHandler(file_handler)
        file_handler.close()


def _unreadable_sketches(store: DatabaseStore) -> dict[str, str]:
    """An entry for RunInfo.missing_analyses when a species sketch cannot be read, else {}."""
    entry = store.installed().get("species")
    if not entry or not store.is_installed("species"):
        return {}
    folder = store.root / entry["path"]
    sketches = {*folder.glob("*.msh"), *(folder / name for name in entry.get("sketches", []))}
    damaged = mashlite.unreadable(sorted(sketches))
    if not damaged:
        return {}
    for path, reason in damaged.items():
        LOG.warning("the species sketch %s cannot be read (%s): species are named without it. To "
                    "repair it, delete the folder %s and start %s again", path.name, reason,
                    folder, APP_NAME)
    names = ", ".join(path.name for path in damaged)
    if len(damaged) == len(sketches):
        return {"species": f"species named from the MLST scheme only ({names} cannot be read; "
                           "the log says how to repair it)"}
    return {"species": f"species named without {names}, which cannot be read: a species that "
                       "only this file holds is named from its MLST scheme, which can be wrong "
                       "(the log says how to repair it)"}


def _blast_input(path: Path, workdir: Path) -> Path:
    """*path*, or a copy of it in *workdir* when makeblastdb cannot take the path.

    It refuses a path with a space, and not every drive has the 8.3 short names winsafe
    would use instead. The file's own name counts too: the engine unpacks a .gz under it.
    """
    if winsafe.is_safe(path.name) and winsafe.is_safe(winsafe.safe_path(str(path))):
        return path
    try:
        validate_fasta(path)
    except HydraError:
        return path  # the engine refuses it too, and its message names the user's file
    workdir.mkdir(parents=True, exist_ok=True)
    copy = workdir / f"assembly{path.suffix}"
    shutil.copyfile(path, copy)
    return copy


def _run_genome(pipeline: Pipeline, genome: Genome, shortest: int | None,
                workdir: Path) -> SampleResult:
    """The engine's result for one genome.

    The engine applies its limit on contig length to the BLAST searches alone. So
    with a limit set, every step gets a copy without the shorter contigs.
    """
    if not shortest:
        [result] = pipeline.run({genome.name: _blast_input(genome.path, workdir)}, {}, workdir)
        result.inputs = [str(genome.path)]
        return result
    validate_fasta(genome.path)
    workdir.mkdir(parents=True, exist_ok=True)
    copy = workdir / "long_contigs.fasta"
    kept, left_out = 0, []
    # Encoded as the engine reads it, so that the contigs keep their names.
    with open(copy, "w", errors="replace") as handle:
        for header, sequence in read_fasta(genome.path):
            sequence = "".join(sequence.split())
            if len(sequence) >= shortest:
                kept += 1
                handle.write(f">{header}\n{sequence}\n")
            elif sequence:
                left_out.append(len(sequence))
    if not kept:
        raise HydraError(f"every contig is shorter than the {shortest} bp set as Shortest contig "
                         f"searched (the longest has {max(left_out)} bp). Lower that setting "
                         "(--min-contig on the command line)")
    [result] = pipeline.run({genome.name: copy}, {}, workdir)
    result.inputs = [str(genome.path)]
    if left_out:
        note = (f"contigs shorter than {shortest} bp left out of every analysis and of the "
                f"assembly figures: {len(left_out)} of {kept + len(left_out)} "
                f"({sum(left_out)} bp in all)")
        LOG.info("%s: %s", genome.name, note)
        result.warnings.append(note)
    return result


def _typing_text(result: SampleResult) -> str:
    """What organism typing concluded, or why it concluded nothing."""
    return (excel.typing_headline(result)
            or "; ".join(w for w in result.warnings if "typing failed" in w)
            or excel.organism_typing_absence(result))


def reserve_text(result: SampleResult) -> str:
    """The last-line antibiotics this genome's markers bear on, agent by agent."""
    return "; ".join(f"{flag.agent} ({flag.determinant})"
                     for flag in reserve.fired(result, excel.counted_hits(result)))


def log_reserve_alerts(result: SampleResult) -> str:
    """Put the Reserve alerts in the log, where the run can be read back, and
    return them so the window can mark the row."""
    text = reserve_text(result)
    if text:
        # INFO, beside the other findings lines, not WARNING: a warning here means
        # the run needs attention (a database missing, a report replaced), and an
        # MRSA is not a problem with the run. The red Summary block and the tinted
        # table row are what make the finding stand out.
        LOG.info("%s: Reserve alerts: %s", result.sample, text)
    return text


def _analyse(rt, inputs, outdir: Path, cumulative: bool, settings: Settings, offline, progress,
             keep_temp, log_path, on_genome) -> AnalysisResult:
    def report(fraction, message):
        if progress:
            progress(fraction, message)

    def notify(event: GenomeEvent) -> None:
        if on_genome:
            on_genome(event)

    LOG.info("%s %s", APP_NAME, __version__)
    genomes = plan_inputs(inputs)
    if not genomes:
        raise HydraError("no FASTA assemblies found among the inputs "
                         "(.fasta, .fa, .fna, .fas, optionally .gz)")

    failures = ensure_databases(progress=lambda f, m: report(None, m), offline=offline,
                                retry=False)
    store = DatabaseStore(rt.db_root)
    databases.require_core(store)
    used = [name for name in databases.SCREEN if store.is_installed(name)]
    missing = [name for name in databases.ALL if not store.is_installed(name)]
    if missing:
        LOG.warning("databases not available for this run: %s%s", ", ".join(missing),
                    "" if not failures else " (not downloaded: see above)")
        for name, impact in databases.missing_analyses(store).items():
            LOG.warning("not performed (%s missing): %s", name, impact)
    LOG.info("screening against: %s", ", ".join(used))
    organism_rows = databases.organism_status(store)
    ready = [r["title"] for r in organism_rows if r["installed"] and not r["missing"]]
    partial = [f"{r['title']} (without {', '.join(r['missing'])})"
               for r in organism_rows if r["installed"] and r["missing"]]
    absent = [r["title"] for r in organism_rows if not r["installed"]]
    LOG.info("organism typing available for: %s", ", ".join(ready) or "nothing")
    if partial:
        LOG.info("organism typing partly available: %s; the calls that need the "
                 "missing data read 'not determined'", "; ".join(partial))
    if absent:
        # Not a warning: it only matters if a genome in this run is that
        # organism, and the pipeline records that against the sample itself.
        LOG.info("organism typing data not installed for: %s", ", ".join(absent))

    config = Config(db_dir=rt.db_root, databases=used, threads=settings.resolved_threads(),
                    plus=True, auto_organism=True, keep_temp=keep_temp,
                    thresholds=settings.thresholds())
    LOG.info("settings: %s", settings.summary())
    options = RunOptions(databases=used, mlst=True, typing=True, protein=True,
                         point_mutations=True, reads_genes=False, reads_mlst=False,
                         reads_variants=False, heteroresistance=False, assemble_reads=False,
                         min_contig_length=settings.min_contig or 0)
    info = _run_info(store, used, missing, config, settings)
    info.missing_analyses.update(_unreadable_sketches(store))
    pipeline = Pipeline(config, store, options)

    run_id = (f"{'kept' if keep_temp else 'scratch'}-{time.strftime('%Y%m%d-%H%M%S')}-"
              f"{os.getpid()}-{threading.get_ident() % 10000}")
    _clear_old_runs(rt.work_root)
    workdir = rt.work_root / run_id
    nucl = [n for n in used if n != "protein"]
    total = len(genomes)
    tail = 0.04 if cumulative and total > 1 else 0.0
    span = (0.98 - 0.02 - tail) / total
    results: list[SampleResult] = []
    workbooks: dict[str, Path] = {}
    workbook_errors: dict[str, str] = {}
    failed: dict[str, str] = {}
    genomes = _keep_reports(genomes, outdir)
    before = {g.name: _stamp(_workbook_path(outdir, g.name)) for g in genomes}
    LOG.info("%d assembl%s: %s", len(genomes), "y" if len(genomes) == 1 else "ies",
             ", ".join(g.name for g in genomes))
    try:
        for index, genome in enumerate(genomes):
            start = 0.02 + span * index
            prefix = f"[{index + 1}/{total}] {genome.name}: " if total > 1 else f"{genome.name}: "

            def step(fraction, message, genome=genome, start=start, prefix=prefix):
                report(fraction, prefix + message)
                notify(GenomeEvent(genome, "running", fraction=(fraction - start) / span))

            notify(GenomeEvent(genome, "running"))
            report(start, prefix + "preparing")
            tracker = _BlastProgress(expected=len(nucl) + 5, progress=step, start=start,
                                     stop=start + 0.92 * span)
            winsafe.add_listener(tracker)
            path = _workbook_path(outdir, genome.name)
            workbook_error = ""
            try:
                if not genome.path.exists():
                    raise HydraError(f"cannot find {genome.path}")
                _check_length(path)
                result = _run_genome(pipeline, genome, settings.min_contig, workdir / f"g{index}")
                result.hydra_win_bar = settings.bar()
                excel.score_counted_genes(result, esbl_alleles(store.root))
                step(start + 0.95 * span, f"writing {genome.name}.xlsx")
                try:
                    # Again, in case the folder was deleted during the analysis.
                    if not _claim(outdir, genome.name, genome):
                        raise OSError("another assembly has its name in the results folder")
                    replaced = _save(path, excel.write_genome_workbook, result, info,
                                     databases=databases.SCREEN)
                    if replaced not in (None, before[genome.name]):
                        LOG.warning("%s changed while this run was going on: another run probably "
                                    "analysed the same file into this folder. The report there is "
                                    "now this run's (%s). To keep both, give each run its own "
                                    "results folder", path.name, settings.summary())
                    # A second window with the same file gives the name back if it is closed.
                    with contextlib.suppress(OSError):
                        _write_note(path.with_name(SOURCE_FILE), genome)
                except OSError as exc:
                    # The analysis is good: keep it for the cumulative workbook.
                    workbook_error = _not_saved(path, exc)
            except Exception as exc:  # noqa: BLE001 - one bad genome must not stop the rest
                LOG.error("%s failed: %s", genome.name, exc)
                LOG.debug("traceback", exc_info=True)
                failed[genome.name] = str(exc) or type(exc).__name__
                notify(GenomeEvent(genome, "failed", error=failed[genome.name]))
                continue
            finally:
                winsafe.remove_listener(tracker)
                if not keep_temp:
                    shutil.rmtree(workdir / f"g{index}", ignore_errors=True)
            results.append(result)
            primary = [h for h in result.hits if h.primary]
            if workbook_error:
                workbook_errors[genome.name] = workbook_error
                LOG.error("%s: %s", genome.name, workbook_error)
            else:
                workbooks[genome.name] = path
                LOG.info("wrote %s", path)
            LOG.info("%s: %s, %s ST%s, %d primary calls", result.sample, result.species.name,
                     result.mlst.scheme, result.mlst.sequence_type, len(primary))
            LOG.info("%s: point mutations / disruptions: %s", result.sample,
                     "; ".join(excel.mutation_lines(result)) or "none")
            LOG.info("%s: organism typing: %s", result.sample, _typing_text(result))
            log_reserve_alerts(result)
            notify(GenomeEvent(genome, "done", fraction=1.0, result=result,
                               workbook=workbooks.get(genome.name),
                               workbook_error=workbook_error))
    finally:
        for genome in genomes:
            _release(outdir, genome)
        if not keep_temp:
            shutil.rmtree(workdir, ignore_errors=True)

    cumulative_path, cumulative_error = None, ""
    if cumulative:
        target = outdir / "Cumulative_results.xlsx"
        if len(results) > 1:
            report(0.98 - tail / 2, "Writing Cumulative_results.xlsx")
            # Upstream orders samples by name; so does the comparison workbook.
            ordered = sorted(results, key=lambda r: r.sample)
            try:
                _save(target, excel.write_cumulative_workbook, ordered, info)
                cumulative_path = target
                LOG.info("wrote %s", cumulative_path)
            except OSError as exc:
                # Most often the last run's file, still open in Excel. Every
                # genome is analysed and written by now: do not lose the run.
                cumulative_error = _not_saved(target, exc)
                LOG.error("%s", cumulative_error)
        else:
            cumulative_error = (f"{target.name} needs at least two analysed genomes, so this run "
                                "has none")
            if target.exists():
                cumulative_error += ". The one in the folder is from an earlier run"
            LOG.warning("%s", cumulative_error)
    if failed:
        LOG.warning("%d of %d genome(s) failed: %s", len(failed), total, ", ".join(failed))
    report(1.0, "Done" if not failed else f"Done, {len(failed)} of {total} failed")
    return AnalysisResult(outdir=outdir, results=results, workbooks=workbooks,
                          cumulative=cumulative_path, log_path=log_path, databases=used,
                          missing_databases=missing, genomes=genomes, failed=failed,
                          settings=settings, missing_analyses=dict(info.missing_analyses),
                          cumulative_error=cumulative_error, workbook_errors=workbook_errors)
