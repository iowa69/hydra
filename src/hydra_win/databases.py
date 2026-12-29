"""Which reference databases HYDRA-Win uses, and how each one reaches the user.

Two routes:

* **bundled** - built in CI from the upstream source and shipped inside the
  release zip. That covers every source whose licence allows redistribution,
  and, at the owner's request, the five sources that state no licence at all
  (VFDB, ARG-ANNOT, MEGARes, E. coli VF, EcOH), which abricate's public
  repository has redistributed for years; DATABASES.txt says so and invites a
  rights holder to ask for removal;
* **first launch** - downloaded from the upstream source on the user's machine,
  because the source's terms withhold redistribution (CARD). These can also be
  imported from a folder copied from another PC (:func:`import_folder`).

PubMLST moved from the second route to the first. Its terms say that "All data
submitted on or before 31 December 2024 may continue to be downloaded, used, and
redistributed without restriction, subject only to proper scientific citation
and acknowledgement", and that "Anonymous (non-logged in) users may view only
pre 2025 data" -- so an unauthenticated fetch returns exactly the data the terms
let us ship. The snapshot is built with no API key and no other credential, and
:func:`hydra_amr.db.fetch.verify_pubmlst_is_pre_2025` asks the server to confirm
that nothing post-2024 was reachable. Adding a credential would pull post-2024
data and with it the clause forbidding redistribution, so none must ever be
added. Bundling it is what makes MLST, and every call derived from a sequence
type, work with no network at all.

Building uses upstream Hydra's own fetchers and importers
(:meth:`hydra_amr.db.manager.DatabaseStore.download`), so the database is
exactly what ``hydra db download`` would install. The four abricate-only
sources that upstream can only *import* (ARG-ANNOT, MEGARes, E. coli VF, EcOH)
are fetched from abricate's repository at a pinned commit and passed through
the same importer.
"""

from __future__ import annotations

import json
import logging
import os
import re
import shutil
import time
from contextlib import contextmanager, suppress
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

from hydra_amr.db import fetch as upstream_fetch
from hydra_amr.db.manager import DatabaseStore
from hydra_amr.db.registry import DATABASES, spec_for
from hydra_amr.typing.organisms import registry as organisms
from hydra_amr.utils import HydraError

from . import REPO_URL, runtime

LOG = logging.getLogger("hydra")

#: abricate repository commit the abricate-only databases are taken from.
ABRICATE_COMMIT = "e2064df7d193ad783d4c188d4ce79706faf9eb75"
ABRICATE_URL = ("https://raw.githubusercontent.com/tseemann/abricate/"
                f"{ABRICATE_COMMIT}/db/{{name}}/sequences")
ABRICATE_ONLY = ("argannot", "megares", "ecoli_vf", "ecoh")

#: Kleborate release the lineage loci and species sketches are taken from.
#: Upstream follows GitHub's "latest release"; Kleborate v3.3.0b2 (2026-11-15)
#: dropped the species sketches that upstream's fetcher expects, so the
#: release is pinned to upstream's own known-good fallback for reproducible builds.
KLEBORATE_RELEASE = upstream_fetch.KLEBORATE_FALLBACK


def _pin_kleborate() -> None:
    upstream_fetch._kleborate_release_url = lambda: KLEBORATE_RELEASE


@dataclass(frozen=True)
class Route:
    name: str
    route: str          # "bundled" | "first launch"
    licence: str
    why: str


NO_LICENCE = ("the source states no licence or terms; shipped under the project owner's "
              "policy (no stated terms: ship; expressly restrictive terms: download on first "
              "launch), which is not a licence from the source; a rights holder can ask for "
              "removal (see DATABASES.txt)")

#: Every database HYDRA-Win installs, in install order (protein first: the
#: nucleotide importers borrow its drug-class annotation).
ROUTES: tuple[Route, ...] = (
    Route("protein", "bundled", "public domain (NCBI AMRFinderPlus)",
          "US-government work, freely redistributable"),
    Route("ncbi", "bundled", "public domain (NCBI AMRFinderPlus)",
          "US-government work, freely redistributable"),
    Route("resfinder", "bundled", "Apache-2.0 (CGE ResFinder)", "redistribution permitted"),
    Route("plasmidfinder", "bundled", "Apache-2.0 (CGE PlasmidFinder)", "redistribution permitted"),
    Route("sccmec", "bundled", "Apache-2.0 (CGE SCCmecFinder)", "redistribution permitted"),
    Route("lineage", "bundled", "GPL-3.0 (Kleborate modules)",
          "redistribution permitted with the licence text and source location"),
    Route("species", "bundled", "GPL-3.0 (Kleborate species Mash sketches); HYDRA-Win's "
                                "clinical sketch: public domain (NCBI RefSeq)",
          "redistribution permitted with the licence text and source location"),
    Route("vfdb", "bundled", "VFDB core set: no licence stated by the source", NO_LICENCE),
    Route("argannot", "bundled", "ARG-ANNOT: no licence stated by the source", NO_LICENCE),
    Route("megares", "bundled", "MEGARes: no licence stated by the source", NO_LICENCE),
    Route("ecoli_vf", "bundled", "E. coli VF: no licence stated by the source", NO_LICENCE),
    Route("ecoh", "bundled", "EcOH: no licence stated by the source", NO_LICENCE),
    Route("pubmlst", "bundled", "PubMLST terms of use (pre-2025 data: redistribution "
                                "permitted with citation and acknowledgement)",
          "fetched anonymously with no API key, so only data submitted on or before "
          "2024-12-31 is returned, and the terms place exactly that data outside every "
          "restriction: \"All data submitted on or before 31 December 2024 may continue to "
          "be downloaded, used, and redistributed without restriction, subject only to "
          "proper scientific citation and acknowledgement.\" Cite Jolley, Bray & Maiden "
          "2018, Wellcome Open Res 3:124, and acknowledge PubMLST (see DATABASES.txt)"),
    Route("card", "first launch", "CARD terms of use (academic/non-commercial)",
          "CARD's terms forbid redistribution without McMaster University's written consent"),
)

#: What is missing from a run when a database is not installed, in words.
#: A missing database must never read as a negative result.
IMPACT = {
    "protein": "no AMRFinderPlus protein search and no point mutations (required)",
    "ncbi": "NCBI AMRFinderPlus nucleotide genes not screened (required)",
    "resfinder": "ResFinder genes not screened",
    "plasmidfinder": "no plasmid replicon typing (PlasmidFinder not installed)",
    "sccmec": "no SCCmec typing (SCCmecFinder not installed)",
    "lineage": "no lineage/virulence-locus typing (Kleborate modules not installed)",
    "species": "species named from the MLST scheme only (Mash sketches not installed)",
    "vfdb": "VFDB virulence genes not screened",
    "argannot": "ARG-ANNOT genes not screened",
    "megares": "MEGARes genes not screened",
    "ecoli_vf": "E. coli virulence factors (ecoli_vf) not screened",
    "ecoh": "E. coli O/H serotype loci not screened (EcOH not installed)",
    "pubmlst": ("NO MLST: the PubMLST schemes are not installed, so no sequence type was "
                "determined; an empty ST is not a negative result"),
    "card": "CARD not screened: genes only CARD lists were not looked for",
}

#: Display names.
TITLES = {"protein": "AMRFinderPlus proteins, point mutations", "ncbi": "AMRFinderPlus genes (NCBI)",
          "resfinder": "ResFinder", "plasmidfinder": "PlasmidFinder", "sccmec": "SCCmecFinder",
          "lineage": "Kleborate lineage modules", "species": "Species sketches (Kleborate, clinical)",
          "vfdb": "VFDB (core)", "argannot": "ARG-ANNOT", "megares": "MEGARes",
          "ecoli_vf": "E. coli VF", "ecoh": "EcOH", "pubmlst": "PubMLST (MLST schemes)",
          "card": "CARD"}

#: Last download outcome per database, kept next to the manifest.
STATUS_FILE = "download-status.json"

BUNDLED = tuple(r.name for r in ROUTES if r.route == "bundled")
FIRST_LAUNCH = tuple(r.name for r in ROUTES if r.route == "first launch")
ALL = BUNDLED + FIRST_LAUNCH

#: Gene-screening databases, in the order the Pivot sheet shows them. This is
#: upstream's ``-d all`` minus vfdb_full (predicted genes on top of the VFDB core
#: set, and the slowest search by far).
SCREEN = ("ncbi", "protein", "card", "resfinder", "argannot", "megares",
          "vfdb", "ecoli_vf", "plasmidfinder", "ecoh")

ProgressFn = Callable[[float, str], None]


def source_url(name: str) -> str:
    if name in ABRICATE_ONLY:
        return ABRICATE_URL.format(name=name)
    return spec_for(name).url


#: HYDRA-Win's own Mash sketch of the clinical species Kleborate's sketch does
#: not cover (tools/clinical_species.tsv; built by tools/build_species_sketch.py
#: from NCBI RefSeq, public domain). It ships with the program and is copied
#: next to Kleborate's, where upstream's species identifier reads every .msh.
DATA_DIR = Path(__file__).resolve().parent / "data"
CLINICAL_SKETCH = DATA_DIR / "clinical_species.msh"
CLINICAL_SOURCES = DATA_DIR / "clinical_species_sources.tsv"


def install_clinical_sketch(store: DatabaseStore) -> Path | None:
    """Put the clinical sketch in the species folder. Returns its path, or None.

    Idempotent, and a copy left by an older release is replaced. The species
    entry in the manifest is not touched, so Kleborate's version and date stay
    as they were recorded.
    """
    entry = store.installed().get("species")
    if not entry or not store.is_installed("species") or not CLINICAL_SKETCH.is_file():
        return None
    folder = store.root / entry["path"]
    for source in (CLINICAL_SOURCES, CLINICAL_SKETCH):  # the sketch last: it is what is read
        if not source.is_file():
            continue
        target = folder / source.name
        data = source.read_bytes()
        if not target.is_file() or target.read_bytes() != data:
            partial = target.with_name(target.name + ".part")
            partial.write_bytes(data)
            partial.replace(target)
            LOG.info("installed %s in %s", source.name, folder)
    return folder / CLINICAL_SKETCH.name


def clinical_sketch_summary() -> dict:
    """{'genomes', 'species', 'retrieved'} of the packaged sketch, from its table."""
    if not CLINICAL_SOURCES.is_file():
        return {}
    genomes, species, retrieved = 0, set(), ""
    for line in CLINICAL_SOURCES.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            found = re.search(r"retrieved (\d{4}-\d{2}-\d{2})", line)
            retrieved = retrieved or (found.group(1) if found else "")
            continue
        fields = line.split("\t")
        if len(fields) > 1 and fields[1] == "sketch":
            genomes += 1
            species.add(fields[0])
    return {"genomes": genomes, "species": len(species), "retrieved": retrieved}


def version_text(name: str, entry: dict) -> str:
    """A database's version for a reader, never upstream's placeholder "unknown".

    Where the source states no version, what identifies the copy is where it
    came from and when: the pinned abricate commit and the retrieval date.
    """
    version = (entry.get("version") or "").strip()
    retrieved = (entry.get("installed") or "")[:10]
    if version and version != "unknown":
        return f"{version}, retrieved {retrieved}" if retrieved else version
    parts = ["not stated by the source"]
    if name in ABRICATE_ONLY:
        parts.append(f"abricate commit {ABRICATE_COMMIT[:7]}")
    if retrieved:
        parts.append(f"retrieved {retrieved}")
    return "; ".join(parts)


#: Locked by the copy of the program that is changing the databases, apart from the
#: start-up (runtime._seed), which has a lock of its own. Its date is the last sign
#: of life of that copy.
LOCK_FILE = ".install.lock"
#: Seconds without one after which that copy is taken to be stuck. One download can
#: last minutes on a slow line, and longer while a blocked site is tried again.
STUCK = 600
#: Seconds to wait for it where nothing on the screen can say why.
SHORT_WAIT = 5
WAITING = ("Waiting for another HYDRA-Win that is working on the databases. "
           "If it is stuck, close it")
BUSY = ("another HYDRA-Win is working on the databases; try again when it has finished, "
        "or close it if it is stuck")


class FolderUnavailable(HydraError):
    """The database folder cannot be written to, by this account or at the moment. That
    is not recorded as a failed download, which a run would not try again for hours."""


@contextmanager
def _alone(store: DatabaseStore, progress: ProgressFn | None = None, patient: bool = False):
    """Keep other copies of the program from changing the databases meanwhile.

    One that was waited for has usually done the work: what is missing must be looked
    up inside. Not to be nested: the second lock would wait for the first.
    """
    try:
        store.root.mkdir(parents=True, exist_ok=True)
        handle = open(store.root / LOCK_FILE, "a+b")
    except OSError as exc:
        raise FolderUnavailable(f"cannot write to the database folder {store.root} "
                                f"({exc.strerror or exc})") from exc
    with handle:
        started, told = time.monotonic(), False
        while not runtime._try_lock(handle):
            if not told:
                LOG.info("another HYDRA-Win is working on the databases; waiting for it")
                told = True
            if time.monotonic() - started > SHORT_WAIT and not (patient and _is_alive(store)):
                raise FolderUnavailable(BUSY)
            if progress:  # every time: it is also how a run learns that the window was closed
                progress(0.0, WAITING)
            time.sleep(0.5)
        _sign_of_life(store)
        store.manifest(refresh=True)
        try:
            yield
        finally:
            shutil.rmtree(store.root / ".download", ignore_errors=True)


def _sign_of_life(store: DatabaseStore) -> None:
    now = time.time()
    with suppress(OSError):
        os.utime(store.root / LOCK_FILE, (now, now))


def _is_alive(store: DatabaseStore) -> bool:
    try:
        return abs(time.time() - (store.root / LOCK_FILE).stat().st_mtime) < STUCK
    except OSError:
        return False


def _staging(store: DatabaseStore) -> DatabaseStore:
    """An empty store to build a database in, before it takes its place whole."""
    # Whatever is there was left by a copy that was killed: this one has the lock.
    shutil.rmtree(store.root / ".download", ignore_errors=True)
    return DatabaseStore(store.root / ".download" / str(os.getpid()))


def _record(store: DatabaseStore, name: str, **fields) -> None:
    """store.record(), also while another copy is reading the manifest (Windows)."""
    runtime._patiently(lambda: store.record(name, **fields))


def missing(store: DatabaseStore, names: tuple[str, ...] = ALL) -> list[str]:
    return [name for name in names if not store.is_installed(name)]


#: The FASTA a database of each kind is searched through, inside its folder.
SEARCHED_FASTA = {"nucl": "sequences.fna", "prot": "AMRProt.fa",
                  "mlst": "blast/mlst.fna", "typing": "blast/alleles.fna"}

#: The DNA point-mutation references: part of 'protein', but outside its folder.
MUTATION_DIR = "mutation/dna"


def _has_data(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def _lacking(root: Path, name: str, entry: dict) -> str:
    """What a copy of database *name* under *root* lacks, "" when it is whole."""
    kind = spec_for(name).kind
    folder = root / entry["path"]
    fasta = SEARCHED_FASTA.get(kind, "")
    needed = [folder / sketch for sketch in entry.get("sketches", [])]
    needed += [folder / module / "alleles.fna" for module in entry.get("modules", [])]
    if fasta:
        index = f"{fasta}.{'p' if kind == 'prot' else 'n'}"
        parts = ["hr", "in", "sq"]
        if (folder / f"{index}db").exists():  # BLAST+ 2.10 and later write four more
            parts += ["db", "ot", "tf", "to"]
        needed += [folder / fasta] + [folder / (index + part) for part in parts]
    if kind in ("nucl", "prot"):
        needed.append(folder / "meta.tsv")
    if kind == "prot":
        needed += [folder / "fam.tsv", folder / "AMRProt-mutation.tsv"]
        needed += [root / MUTATION_DIR / f"{organism}{suffix}"
                   for organism in entry.get("organisms", []) for suffix in (".fna", ".tsv")]
        if not any((root / MUTATION_DIR).glob("*.fna")):
            return MUTATION_DIR
    for path in needed:
        if not _has_data(path):
            return path.relative_to(root).as_posix()
    if fasta and isinstance(entry.get("sequences"), int):
        with open(folder / fasta, "rb") as handle:
            found = sum(block.count(b">") for block in iter(lambda: handle.read(1 << 20), b""))
        if found != entry["sequences"]:
            return f"part of {(folder / fasta).relative_to(root).as_posix()}"
    if kind == "mlst":
        schemes = {path.parent for path in (folder / "pubmlst").glob("*/*.tfa")}
        if len(schemes) < entry.get("schemes", 1):
            return f"part of {entry['path']}/pubmlst"
    return ""


def _database_files(root: Path, name: str, entry: dict) -> list[Path]:
    """Every file of database *name* under *root*."""
    def fail(exc: OSError) -> None:
        raise exc  # os.walk skips a folder it cannot read

    folders = [root / entry["path"]] + ([root / MUTATION_DIR] if name == "protein" else [])
    return [Path(parent) / file for folder in folders if folder.is_dir()
            for parent, _dirs, files in os.walk(folder, onerror=fail, followlinks=True)
            for file in files]


def _typing_files(store: DatabaseStore, other: DatabaseStore, key: str) -> list[Path]:
    """The files in *other* of the typing sets of module *key* that *store* lacks."""
    entry, root = organisms.get(key), organism_root(other)
    lacks, absent = _missing_sets(store, key), _missing_sets(other, key)
    files = [path for name in lacks if name not in absent
             for path in entry.files_for(name, root)]
    if files:
        # The completion stamp only goes with a module that is now whole.
        whole = not set(lacks) & set(absent)
        files += [path for path in entry.provenance_files(root, complete=whole)
                  if not (store.root / path.relative_to(other.root)).exists()]
    return list(dict.fromkeys(files))


def _typing_parts(key: str, files: list[Path], root: Path) -> list[Path]:
    """What to move to put *files* of module *key* in place: the folder of a set that
    has one, which changes in one step, otherwise the file itself."""
    entry = organisms.get(key)
    folders = [entry.root(root) / pattern for patterns in entry.layout().values()
               for pattern in patterns if pattern.endswith("/")]
    return list(dict.fromkeys(next((folder for folder in folders if folder in path.parents), path)
                              for path in files))


def _is_present(store: DatabaseStore, name: str) -> bool:
    """Whether nothing of *name* is left to import. Organism typing data is judged
    by its files: what the zip carries of it has no manifest entry."""
    key = organisms.key_from_database(name)
    if key is not None:
        return not _missing_sets(store, key)
    if name == "protein" and not store.mutation_organisms():
        return False  # imported by a version that left them out
    return store.is_installed(name)


def _copy_database(store: DatabaseStore, other: DatabaseStore, name: str, entry: dict) -> bool:
    """Copy *name* from *other*, putting it in place only once the copy is whole.

    False when *other* does not have it; an error says why it cannot be used.
    """
    key = organisms.key_from_database(name)
    if key is not None:
        files = _typing_files(store, other, key)
        if not files and entry:
            raise HydraError("the copy is incomplete, without "
                             + ", ".join(_missing_sets(store, key)))
    elif entry.get("path") and other.is_installed(name):
        for root in (other.root, store.root):
            if Path(os.path.abspath(root)) not in \
                    Path(os.path.abspath(root / entry["path"])).parents:
                raise HydraError("its manifest entry points outside the database folder")
        files = _database_files(other.root, name, entry)
    else:
        files = []
    if not files:
        return False
    staging = store.root / f".import-{name}"
    shutil.rmtree(staging, ignore_errors=True)
    try:
        relative = [path.relative_to(other.root) for path in files]
        for path in relative:
            (staging / path).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(other.root / path, staging / path)
        lacking = _lacking(staging, name, entry) if key is None else ""
        if lacking:
            raise HydraError(f"the copy is incomplete, without {lacking}")
        if key is None:
            parts = [entry["path"]] + (["mutation"] if name == "protein" else [])
        else:
            parts = [path.relative_to(other.root)
                     for path in _typing_parts(key, files, organism_root(other))]
        runtime._swap_in([(staging / part, store.root / part) for part in parts])
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    return True


def _record_copy(store: DatabaseStore, name: str, entry: dict) -> None:
    """store.record(), but keeping the date the data was retrieved: the workbooks
    state it, and it identifies a copy whose source gives no version."""
    _record(store, name, **entry)
    if entry.get("installed"):
        store.manifest()["databases"][name]["installed"] = entry["installed"]
        runtime._patiently(store._save_manifest)


def adopt(store: DatabaseStore, names, sources,
          problems: dict[str, str] | None = None) -> list[str]:
    """Copy databases an earlier install already downloaded into another folder.

    v0.1.0 kept its databases in ``%LOCALAPPDATA%\\Hydra-win`` (or another
    fallback home) when its own folder was not writable; a newer version
    unzipped somewhere writable reuses them instead of downloading again.

    A gene database is copied whole, over any remains of it here. Of a typing
    module, part zip and part download, only the sets missing here are copied:
    an old copy never replaces what a newer zip brought. *problems* receives
    name -> reason for what a source has but could not be copied.

    While another copy of the program is at work, nothing is copied: it looks in the
    same places, and install() waits for it.
    """
    if not any(os.path.exists(Path(root) / "manifest.json") for root in sources):
        return []
    try:
        with _alone(store):
            return _adopt(store, names, sources, {} if problems is None else problems)
    except FolderUnavailable as exc:
        LOG.info("databases of an earlier version are not reused now: %s", exc)
        return []


def _adopt(store: DatabaseStore, names, sources, problems: dict[str, str]) -> list[str]:
    adopted: list[str] = []
    for root in sources:
        root = Path(root)
        try:
            if not (root / "manifest.json").exists() or root.resolve() == store.root.resolve():
                continue
            other = DatabaseStore(root)
            entries = other.installed()
        except (OSError, HydraError):
            problems["manifest.json"] = "it cannot be read"
            continue
        for name in names:
            if name in adopted or _is_present(store, name):
                continue
            entry = dict(entries.get(name, {}))
            try:
                if not _copy_database(store, other, name, entry):
                    continue
            except (OSError, HydraError) as exc:
                LOG.warning("could not reuse %s from %s: %s", name, root, exc)
                problems[name] = str(exc)
                continue
            problems.pop(name, None)
            if entry:
                _record_copy(store, name, entry)
            LOG.info("reused %s from %s (downloaded by an earlier version)", name, root)
            adopted.append(name)
    if adopted:
        _refresh_notice(store)
    return adopted


def status(store: DatabaseStore) -> list[dict]:
    rows = []
    installed = store.installed()
    failures = load_failures(store)
    for route in ROUTES:
        entry = installed.get(route.name, {})
        ok = store.is_installed(route.name)
        failure = failures.get(route.name, {}) if not ok else {}
        rows.append({
            "name": route.name, "title": TITLES.get(route.name, route.name),
            "route": route.route, "licence": route.licence,
            "installed": ok,
            "version": entry.get("version", ""),
            "sequences": entry.get("sequences", entry.get("schemes", "")),
            "installed_on": entry.get("installed", ""),
            "source": entry.get("source", ""),
            "reason": failure.get("reason", "" if ok else "not installed yet"),
            "failed_at": failure.get("when", ""),
            "error": failure.get("reason", ""),
            "impact": "" if ok else IMPACT.get(route.name, f"{route.name} not available"),
        })
    return rows


def missing_analyses(store: DatabaseStore, names: tuple[str, ...] = ALL) -> dict[str, str]:
    """name -> what the run cannot do because that database is not installed."""
    return {name: IMPACT.get(name, f"{name} not available")
            for name in names if not store.is_installed(name)}


# ----------------------------------------------------------- failure record
def load_failures(store: DatabaseStore) -> dict[str, dict]:
    try:
        data = json.loads((store.root / STATUS_FILE).read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def record_outcome(store: DatabaseStore, name: str, reason: str | None) -> None:
    """Remember why *name* failed (or forget a failure once it installs)."""
    data = load_failures(store)
    if reason:
        data[name] = {"reason": reason, "when": time.strftime("%Y-%m-%d %H:%M:%S")}
    else:
        data.pop(name, None)
    try:
        path = store.root / STATUS_FILE
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(data, indent=1), encoding="utf-8")
    except OSError as exc:
        LOG.debug("could not record the download outcome of %s: %s", name, exc)


# ------------------------------------------------------- import from a folder
def _candidate_roots(folder: Path) -> list[Path]:
    """A database root inside *folder*: the folder itself, its db/, or the db/ of an
    unzipped app folder. 1.5.0 and earlier unzipped to ``HYDRA-Win``; from 1.5.1 the
    folder carries the version, and a copy made on either still imports."""
    folder = Path(folder)
    app_folders = sorted(folder.glob("HYDRA-Win-v*"))
    out = []
    for root in (folder, folder / "db", folder / "HYDRA-Win" / "db",
                 *(app / "db" for app in app_folders)):
        if (root / "manifest.json").exists():
            out.append(root)
    return out


def import_folder(store: DatabaseStore, folder: Path | str,
                  names: tuple[str, ...] = ALL) -> tuple[list[str], str]:
    """Install missing databases from a copy made on another PC.

    *folder* can be HYDRA-Win's ``db`` folder copied from a PC where the
    download worked, the whole HYDRA-Win folder, or an upstream Hydra database
    (``~/.hydra/db``). Returns (imported names, message).
    """
    roots = _candidate_roots(Path(folder))
    if not roots:
        return [], (f"{folder} is not a database folder: it has no manifest.json (copy the whole "
                    "'db' folder that sits next to HYDRA-Win.exe on the other PC)")
    # The organism typing data travels the same way: it is in the other PC's
    # manifest under typing-<key>, with its own path under organisms/.
    names = tuple(names) + tuple(name for name in organism_db_names()
                                 if name not in names)
    if all(_is_present(store, name) for name in names):
        return [], "every database is already installed"
    try:
        with _alone(store):
            return _import(store, folder, roots, names)
    except FolderUnavailable as exc:
        return [], str(exc)


def _import(store: DatabaseStore, folder: Path | str, roots: list[Path],
            names: tuple[str, ...]) -> tuple[list[str], str]:
    wanted = [name for name in names if not _is_present(store, name)]
    if not wanted:
        return [], "every database is already installed"
    problems: dict[str, str] = {}
    imported = _adopt(store, wanted, roots, problems)
    for name in imported:
        if _is_present(store, name):
            record_outcome(store, name, None)
        if name in store.installed():
            _record_copy(store, name, {**store.installed()[name],
                                       "imported_from": str(Path(folder))})
    still = [name for name in wanted if name not in problems and not _is_present(store, name)]
    if imported:
        message = f"imported {', '.join(imported)} from {folder}"
    elif problems:
        message = f"nothing was imported from {folder}"
    else:
        return [], f"{folder} holds none of the missing databases ({', '.join(wanted)})"
    if problems:
        message += "; could not be imported: " + "; ".join(
            f"{name} ({why})" for name, why in problems.items())
    if still:
        message += f"; still missing: {', '.join(still)}"
    if problems:
        message += ". If the copy is incomplete, copy the whole 'db' folder again"
    return imported, message


def _download_abricate(store: DatabaseStore, name: str) -> None:
    work = store.root / ".download" / name
    if work.exists():
        shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)
    try:
        upstream_fetch._get(ABRICATE_URL.format(name=name), work / "sequences")
        store.import_one(spec_for(name), work)
    finally:
        shutil.rmtree(work, ignore_errors=True)


def _ncbi_version(store: DatabaseStore) -> str:
    """The AMRFinderPlus release, which upstream's fetcher does not record."""
    target = store.root / ".download" / "ncbi-version.txt"
    try:
        upstream_fetch._get(f"{upstream_fetch.NCBI_LATEST}/version.txt", target)
        return target.read_text(encoding="utf-8").strip().splitlines()[0]
    except Exception:  # noqa: BLE001 - a missing version stamp is cosmetic
        return ""
    finally:
        target.unlink(missing_ok=True)


def _download(store: DatabaseStore, name: str) -> None:
    """Download and import *name*, and swap it in whole: neither a run nor the next
    start ever finds a part of a database where a database belongs."""
    staged = _staging(store)
    if name != "protein":  # the importers copy the drug classes from that one
        staged._class_lookup_cache = store._class_lookup()
    if name in ABRICATE_ONLY:
        _download_abricate(staged, name)
    else:
        staged.download(name, force=True)
    # The staging path recorded upstream is a scratch directory; the
    # source worth recording is where the data came from.
    fields = {**staged.installed()[name], "source": source_url(name)}
    if name in ("protein", "ncbi"):
        fields["version"] = _ncbi_version(staged) or fields.get("version", "")
    parts = [fields["path"]] + (["mutation"] if name == "protein" else [])
    runtime._swap_in([(staged.root / part, store.root / part) for part in parts])
    _record(store, name, **fields)
    if name == "protein":
        store._class_lookup_cache = None


def install(store: DatabaseStore, names: list[str], progress: ProgressFn | None = None,
            stop_on_error: bool = False, force: bool = False) -> dict[str, str]:
    """Download and import *names* in order. Returns name -> reason for failures.

    What is installed already, by another copy of the program for example, is left
    alone unless *force* is given.
    """
    from . import netfetch  # noqa: PLC0415

    netfetch.install()
    _pin_kleborate()
    order = [name for name in ALL if name in names] + [n for n in names if n not in ALL]
    try:
        with _alone(store, progress, patient=True):
            order = [name for name in order if force or not store.is_installed(name)]
            return _install(store, order, progress, stop_on_error)
    except FolderUnavailable as exc:
        LOG.error("could not install %s: %s", ", ".join(order), exc)
        if stop_on_error:
            raise
        return dict.fromkeys(order, str(exc))


def _install(store: DatabaseStore, order: list[str], progress: ProgressFn | None,
             stop_on_error: bool) -> dict[str, str]:
    errors: dict[str, str] = {}
    for index, name in enumerate(order):
        if progress:
            progress(index / max(1, len(order)), f"Downloading {name} ({index + 1}/{len(order)})")
        LOG.info("downloading database %s from %s", name, source_url(name))
        started = time.time()
        _sign_of_life(store)
        try:
            _download(store, name)
            record_outcome(store, name, None)
            LOG.info("installed %s in %.0fs", name, time.time() - started)
        except Exception as exc:  # noqa: BLE001 - one source must not sink the rest
            from .netfetch import describe_failure  # noqa: PLC0415

            errors[name] = describe_failure(exc)
            LOG.error("could not install %s from %s: %s", name, source_url(name), errors[name])
            LOG.debug("details: %s", exc)
            record_outcome(store, name, errors[name])
            if stop_on_error:
                raise
    if progress:
        progress(1.0, "Databases ready" if not errors else
                 f"{len(errors)} database(s) could not be downloaded")
    _refresh_notice(store)
    return errors


LICENCE_TEXTS = {
    "Apache-2.0.txt": "https://www.apache.org/licenses/LICENSE-2.0.txt",
}


def build_bundle(db_root: Path, names: tuple[str, ...] = BUNDLED) -> Path:
    """Build the redistributable part of the database (CI)."""
    db_root = Path(db_root)
    store = DatabaseStore(db_root)
    _pin_kleborate()
    # A source server that is briefly unreachable from CI is retried, never
    # replaced by an older copy: the build fails if a source stays down.
    pending = list(names)
    for attempt in range(3):
        errors = install(store, pending, force=True)
        # The others copy their drug classes from the protein database: without it they
        # were built without any, and are built again.
        pending = list(names) if "protein" in errors else [n for n in pending if n in errors]
        if not pending:
            break
        LOG.warning("bundle build: retrying %s in %ds", ", ".join(pending), 60 * (attempt + 1))
        time.sleep(60 * (attempt + 1))
    if pending:
        raise HydraError(f"could not build the bundled databases {', '.join(pending)}: "
                         + "; ".join(f"{n}: {load_failures(store).get(n, {}).get('reason')}"
                                     for n in pending))
    for name in (STATUS_FILE, LOCK_FILE):
        (db_root / name).unlink(missing_ok=True)

    licences = db_root / "licences"
    licences.mkdir(parents=True, exist_ok=True)
    for filename, url in LICENCE_TEXTS.items():
        upstream_fetch._get(url, licences / filename)
    kleborate = upstream_fetch._kleborate_release_url()
    tag = re.search(r"/tags/([^/]+)\.tar\.gz$", kleborate)
    tag_name = tag.group(1) if tag else "main"
    upstream_fetch._get(f"https://raw.githubusercontent.com/klebgenomics/Kleborate/"
                        f"{tag_name}/LICENSE", licences / "Kleborate-GPL-3.0.txt")
    for name in ("lineage", "species"):
        if store.is_installed(name):
            store.record(name, source=kleborate, version=tag_name)
    if install_clinical_sketch(store) is None:
        raise HydraError("could not bundle the clinical species sketch: the species database "
                         f"is not installed or {CLINICAL_SKETCH} is missing")
    sizes = build_organism_bundle(db_root)
    LOG.info("organism typing data bundled: %.2f MB in total",
             sum(sizes.values()) / 1e6)
    write_notice(db_root, kleborate_source=kleborate)
    return db_root


def _refresh_notice(store: DatabaseStore) -> None:
    """Add what was downloaded or imported to the DATABASES.txt the zip brought."""
    if (store.root / "DATABASES.txt").is_file():
        try:
            write_notice(store.root)
        except Exception as exc:  # noqa: BLE001 - a text file must not stop a start or a download
            LOG.warning("could not update DATABASES.txt: %s", exc)


def write_notice(db_root: Path, kleborate_source: str = "") -> None:
    store = DatabaseStore(db_root)
    installed = store.installed()
    kleborate_source = kleborate_source or installed.get("lineage", {}).get("source", "")
    lines = [
        "HYDRA-Win reference databases",
        "=============================",
        "",
        "Each database keeps its own terms. Databases marked 'bundled' were built from",
        "the upstream source by the HYDRA-Win release workflow on the date shown and",
        "ship inside the zip; databases marked 'first launch' are not redistributed and",
        "are downloaded from their source on your computer (or imported from a copy",
        "made on another PC: HYDRA-Win.exe --import-db FOLDER).",
        "",
        "Which databases ship follows the project owner's policy: a source that states",
        "no licence or terms is shipped in the zip; a source that expressly restricts",
        "redistribution (CARD) is downloaded on first launch. PubMLST is shipped because",
        "its terms expressly permit redistribution of the pre-2025 data an anonymous",
        "download returns, and that is all this zip contains. VFDB, ARG-ANNOT,",
        "MEGARes, E. coli VF and EcOH state no licence at all, so they are shipped. That",
        "is the owner's decision, not a licence granted by those sources. If you hold",
        "rights in one of them and want it removed from the zip, open an issue at",
        "https://github.com/iowa69/hydra/issues and it will be moved back to a",
        "first-launch download.",
        "",
    ]
    for route in ROUTES:
        spec = DATABASES.get(route.name)
        entry = installed.get(route.name, {})
        lines.append(f"{route.name:14s} {route.route:13s} {route.licence}")
        lines.append(f"{'':14s} source:   {source_url(route.name)}")
        if route.name in ABRICATE_ONLY:
            lines.append(f"{'':14s} copy:     abricate repository, commit {ABRICATE_COMMIT}")
        if entry.get("version") or entry.get("installed"):
            version = entry.get("version")
            if not version or version == "unknown":
                version = "not stated by the source"
            lines.append(f"{'':14s} version:  {version}; retrieved {entry.get('installed', '')[:10]}")
        if spec and spec.citation:
            lines.append(f"{'':14s} citation: {spec.citation}")
        lines.append("")
    if kleborate_source:
        lines += ["The 'lineage' and 'species' databases are derived from the Kleborate",
                  "modules (GPL-3.0,",
                  "licences/Kleborate-GPL-3.0.txt). Corresponding source:",
                  f"  {kleborate_source}", ""]
    clinical = clinical_sketch_summary()
    if clinical:
        lines += ["The 'species' folder also holds clinical_species.msh, HYDRA-Win's Mash",
                  f"sketch of {clinical['genomes']} genomes of {clinical['species']} species "
                  "outside the",
                  "Enterobacterales (which Kleborate's sketch covers), so that they are",
                  "identified by whole-genome distance and not by their MLST scheme alone.",
                  f"Built from NCBI RefSeq (public domain) on {clinical['retrieved']} by",
                  "tools/build_species_sketch.py: every genome passed NCBI's ANI taxonomy",
                  "check. Accessions and checks: clinical_species_sources.tsv, next to it.",
                  "Validation on held-out genomes: docs/species_sketch_validation.md in",
                  f"{REPO_URL}.", ""]
    lines += ["ResFinder, PlasmidFinder and SCCmecFinder data: Apache-2.0,",
              "licences/Apache-2.0.txt. Sources are listed above.", ""]
    lines += organism_notice_lines(db_root)
    (Path(db_root) / "DATABASES.txt").write_text("\n".join(lines), encoding="utf-8")


# ---------------------------------------------------------------- organisms
#: Organism-specific typing data, one entry per upstream module. Which of a
#: module's declared databases ships inside the zip follows the owner's policy
#: applied to the ``redistribution`` field the module author recorded:
#:
#:   * ``permitted`` or ``unstated`` -> bundled. A source that states no terms
#:     at all is shipped, which is the owner's decision and not a licence from
#:     that source; DATABASES.txt says so and invites a removal request.
#:   * ``restricted`` -> downloaded on the user's own machine on first launch.
#:
#: with two deliberate exceptions, both GPL-3.0 data inside an MIT zip. hicap's
#: *cap* database and ShigEiFinder's gene sets may be redistributed under the
#: GPL, but only under the GPL -- so they are downloaded rather than mixed into
#: this zip, which keeps the licence question from arising at all.
@dataclass(frozen=True)
class OrganismRoute:
    key: str
    #: Declared database names shipped inside the zip.
    bundled: tuple[str, ...]
    #: Declared database names fetched on the user's machine at first launch.
    download: tuple[str, ...]
    #: What works offline, and what has to wait for the download.
    offline: str
    #: Why anything is downloaded rather than shipped.
    why: str = ""


ORGANISM_ROUTES: tuple[OrganismRoute, ...] = (
    OrganismRoute(
        "saureus", bundled=("markers", "mlst"), download=("spa",),
        offline="agr group, SCCmec, PVL, tst, enterotoxins, haemolysins, hlb "
                "and the prophage that interrupts it, capsule serotype locus, "
                "immune evasion cluster, ACME and blaZ all work offline, and so "
                "does the clonal complex, because the sequence type it is "
                "derived from now comes from the bundled PubMLST snapshot. Only "
                "the spa type needs the Ridom download",
        why="the Ridom spaServer policy expressly limits use of a copy of the "
            "database: \"Copies of the SpaServer database may not be used without "
            "permission to produce database driven web server or any other product "
            "or service\", and permits non-commercial use by individuals who "
            "download it themselves - which is what the first-launch download is"),
    OrganismRoute(
        "spyogenes", bundled=("emm", "panel"), download=(),
        offline="everything: emm type and cluster, virulence and superantigen "
                "repertoire, prophage content, regulatory loci, adhesins"),
    OrganismRoute(
        "sagalactiae",
        bundled=("cps", "panel", "surface_targets", "alp_alleles"), download=(),
        offline="everything: capsular serotype, Alp type, surface proteins, "
                "pilus islands, marker genes, PBP2X substitutions"),
    OrganismRoute(
        "spneumoniae",
        bundled=("cps", "cdc-serotype-probes", "cdc-pbp", "cdc-resistance-probes"),
        download=(),
        offline="everything: capsular serotype, PBP type and its reference MIC "
                "where the triplet is in the CDC table, resistance determinants, "
                "pilus islets"),
    OrganismRoute(
        "hinfluenzae", bundled=("ftsI", "bla", "mlst"), download=("cap",),
        offline="the PBP3 (ftsI) substitution pattern, its rPBP3 group, the "
                "beta-lactam interpretation and the sequence type all work "
                "offline; only the capsule type needs the download",
        why="the cap reference set is package data of hicap, which is GPL-3.0: "
            "redistributable, but only under the GPL, so it is not mixed into "
            "this MIT zip. The MLST data is the pre-2025 PubMLST snapshot, which "
            "may be redistributed, and its allele sets are not shipped twice: "
            "the bundled pubmlst database holds them, and only this module's "
            "profile table travels with the module"),
    OrganismRoute(
        "nmeningitidis",
        bundled=("capsule", "peptides", "mlst", "amr", "antigens"), download=(),
        offline="everything: serogroup from the capsule locus and the lesions "
                "that disrupt it, PorA/FetA fine type, BAST and the MenDeVAR "
                "vaccine-reactivity index, sequence type and clonal complex, "
                "and the penicillin and ciprofloxacin resistance alleles",
        why=""),
    OrganismRoute(
        "salmonella",
        bundled=("antigens", "serovars", "spi", "markers", "mlst"), download=(),
        offline="everything: serovar from the antigenic formula, subspecies, H2 "
                "locus, pathogenicity islands, virulence plasmid, typhoidal "
                "markers, ST and eBurst group",
        why="nothing is downloaded. The MLST allele sets are not shipped twice "
            "either: the bundled pubmlst database holds the Achtman scheme and "
            "only this module's profile table, which carries the eBurst group, "
            "travels with the module"),
    OrganismRoute(
        "ecoli", bundled=("fimtyper", "stxtyper", "virulencefinder"),
        download=("shigeifinder",),
        offline="phylogroup, fimH allele, ST131 subclone, Shiga toxin subtype, "
                "pathotype, intimin subtype and the ExPEC/UPEC virulence panel "
                "work offline; the Shigella/EIEC cluster call needs the download",
        why="ShigEiFinder's gene sets are GPL-3.0: redistributable, but only "
            "under the GPL, so they are not mixed into this MIT zip"),
)

ORGANISM_BY_KEY = {route.key: route for route in ORGANISM_ROUTES}

#: Organism modules with anything to download on the user's machine.
ORGANISM_DOWNLOADS = tuple(r.key for r in ORGANISM_ROUTES if r.download)


def organism_root(store: DatabaseStore) -> Path:
    return store.root / organisms.DB_SUBDIR


def organism_db_names() -> tuple[str, ...]:
    """The ``hydra db`` names of the organism typing databases."""
    return tuple(f"typing-{r.key}" for r in ORGANISM_ROUTES)


def organism_bundled_files(route: OrganismRoute, root: Path) -> list[Path]:
    """Every file of *route* that belongs inside the zip.

    A module whose zip copy is deliberately incomplete does not get its
    completion stamp: the module's own ``fetch()`` returns at once when it
    finds one, so a stamped partial copy would never pick up the databases a
    licence kept out of the zip. Windows CI caught exactly that - the
    *H. influenzae* data shipped with its ``version.json``, and the
    first-launch download then skipped the *cap* and MLST sets for ever.

    The MLST allele sets three modules download are a second copy of schemes
    the bundled ``pubmlst`` database already holds, so they are left out here
    and the zip carries one copy: see :func:`shared_pubmlst_copies`.
    """
    entry = organisms.get(route.key)
    out: list[Path] = []
    shared = shared_pubmlst_copies(route.key, root)
    for name in route.bundled:
        out.extend(path for path in entry.files_for(name, root) if path not in shared)
    out.extend(entry.provenance_files(root, complete=not route.download))
    return out


def shared_pubmlst_copies(key: str, root: Path) -> set[Path]:
    """Files of module *key* that the bundled ``pubmlst`` database already holds.

    Four modules want a sequence type and all four ask Hydra for its own MLST
    call first, typing the loci themselves only when there is none. With
    ``pubmlst`` in the zip there always is one, so their own allele sets are
    dead weight -- the largest part of three of these trees. Upstream declares
    which files those are, per module, in
    :data:`hydra_amr.typing.organisms.registry.DB_SHARED_WITH_PUBMLST`, and the
    profile tables are deliberately not among them: they carry the clonal
    complex and the eBurst group, which Hydra's scheme-agnostic MLST call does
    not, so they stay with the module.

    Returns an empty set unless ``pubmlst`` is one of the bundled databases,
    because without the shared copy these files are the only copy there is.
    """
    if "pubmlst" not in BUNDLED:
        return set()
    module_root = organisms.get(key).root(root)
    out: set[Path] = set()
    for _scheme, pattern in organisms.shared_with_pubmlst(key):
        out.update(path for path in module_root.glob(pattern) if path.is_file())
    return out


#: The files of each download set. A module fetches them one after the other, so
#: one of them being there does not mean that the download was finished.
DOWNLOAD_FILES = {
    "spa": ("spa/sparepeats.fasta", "spa/spatypes.txt"),
    "cap": ("cap/cap_genes.fna", "cap/IS1016.fna", "cap/cap_proteins.faa"),
    "shigeifinder": ("shigeifinder/genes.fasta", "shigeifinder/genes.json"),
}


def _is_data(path: Path) -> bool:
    """Whether a file of a download set holds what it should, and not the page a
    web filter sent in its place, with the status of a successful download."""
    if not _has_data(path):
        return False
    if path.suffix == ".json":
        try:
            table = json.loads(path.read_text(encoding="utf-8"))
        except ValueError:
            return False
        return isinstance(table, dict) and any(isinstance(v, dict) for v in table.values())
    with open(path, "rb") as handle:
        start = handle.read(4096).lstrip()
    if path.suffix == ".txt":  # Ridom's table: t001,26-30-17-34-17-20-17-12-17-16
        return re.search(rb"^t\d+,\d", start, re.MULTILINE) is not None
    return start.startswith(b">")


def _missing_sets(store: DatabaseStore, key: str) -> list[str]:
    """The typing sets of module *key* that are absent, partly there or not data."""
    entry, root = organisms.get(key), organism_root(store)
    return [db.name for db in entry.databases
            if not entry.files_for(db.name, root)
            or not all(_is_data(entry.root(root) / path)
                       for path in DOWNLOAD_FILES.get(db.name, ()))]


def organism_status(store: DatabaseStore) -> list[dict]:
    """One row per organism typing module, for the GUI and the log."""
    root = organism_root(store)
    failures = load_failures(store)
    rows = []
    for route in ORGANISM_ROUTES:
        entry = organisms.get(route.key)
        missing_dbs = _missing_sets(store, route.key)
        failure = failures.get(f"typing-{route.key}", {}) if missing_dbs else {}
        rows.append({
            "name": f"typing-{route.key}",
            "title": f"{entry.title} typing",
            "route": "bundled" if route.bundled and not route.download else
                     "first launch" if not route.bundled else "bundled + first launch",
            "licence": " | ".join(
                f"{db.name}: {db.redistribution}" for db in entry.databases),
            "installed": entry.installed(root),
            "complete": not missing_dbs,
            "missing": missing_dbs,
            "offline": route.offline,
            "why": route.why,
            "reason": failure.get("reason", "not installed yet" if missing_dbs else ""),
            "failed_at": failure.get("when", ""),
            "error": failure.get("reason", ""),
            "impact": "" if entry.installed(root) else
                      f"no {entry.title} typing: its data is not installed "
                      f"(not a negative result)",
        })
    return rows


def organism_missing(store: DatabaseStore) -> list[str]:
    """Modules with a typing set left to fetch: their first-launch download, or
    what an interrupted one left out."""
    return [route.key for route in ORGANISM_ROUTES if _missing_sets(store, route.key)]


def _remove_remains(store: DatabaseStore, key: str) -> bool:
    """Delete what is there of the sets that are not whole: fetch() would keep it,
    and a run would type with it. True when some of it was not data."""
    entry, root = organisms.get(key), organism_root(store)
    not_data = False
    for name in _missing_sets(store, key):
        files = [entry.root(root) / path for path in DOWNLOAD_FILES.get(name, ())]
        not_data |= any(_has_data(path) and not _is_data(path) for path in files)
        for path in entry.files_for(name, root):
            path.unlink()
    return not_data


def _fetch_missing(store: DatabaseStore, key: str) -> None:
    """Download the typing sets module *key* lacks, and check that they are data.

    They are built in a copy of the module's folder and moved over whole: a capsule
    set without its BLAST index stops every other call of the module.
    """
    from .netfetch import DownloadError  # noqa: PLC0415

    entry, staged = organisms.get(key), _staging(store)
    here, root = entry.root(organism_root(store)), organism_root(staged)
    lacks = _missing_sets(store, key)
    _remove_remains(store, key)
    if here.is_dir():
        shutil.copytree(here, entry.root(root))
    # With its completion stamp there, fetch() would do nothing.
    for stamp in entry.stamp_files(root):
        stamp.unlink()
    failure: Exception | None = None
    try:
        if lacks == ["cap"]:
            # This module's fetch() does not look at what is there: it would ask
            # two more servers for what the zip has brought.
            entry.root(root).mkdir(parents=True, exist_ok=True)
            entry.module._fetch_cap(entry.root(root))
        else:
            entry.fetch(root)
    except Exception as exc:  # noqa: BLE001 - raised below, if anything is missing
        failure = exc
    left = _missing_sets(staged, key)
    files = [path for name in lacks if name not in left for path in entry.files_for(name, root)]
    if not left:
        files += entry.provenance_files(root)
    runtime._swap_in([(part, here / part.relative_to(entry.root(root)))
                      for part in _typing_parts(key, files, root)])
    if not left:
        if failure:
            LOG.warning("%s typing data is complete; asking again for what the zip holds "
                        "failed: %s", entry.title, failure)
        return
    # The capsule set is written once its genes have been read from the downloads,
    # which are not kept: if they all arrived and nothing was written, they had none.
    no_genes = ("cap" in left and not entry.files_for("cap", root)
                and isinstance(failure, HydraError) and not isinstance(failure, DownloadError))
    if _remove_remains(staged, key) or no_genes:
        raise HydraError("a web page arrived instead of the data; a web filter on this "
                         "network probably blocks the site")
    raise failure or HydraError(f"nothing arrived for {', '.join(left)}")


def install_organisms(store: DatabaseStore, keys: list[str],
                      progress: ProgressFn | None = None) -> dict[str, str]:
    """Fetch what each module lacks on the user's machine. Returns failures."""
    from . import netfetch  # noqa: PLC0415

    netfetch.install()
    ordered = [r.key for r in ORGANISM_ROUTES if r.key in keys]
    try:
        with _alone(store, progress, patient=True):
            ordered = [key for key in ordered if _missing_sets(store, key)]
            return _install_organisms(store, ordered, progress)
    except FolderUnavailable as exc:
        LOG.error("could not install the typing data of %s: %s", ", ".join(ordered), exc)
        return dict.fromkeys(ordered, str(exc))


def _install_organisms(store: DatabaseStore, ordered: list[str],
                       progress: ProgressFn | None) -> dict[str, str]:
    errors: dict[str, str] = {}
    for index, key in enumerate(ordered):
        entry = organisms.get(key)
        if progress:
            progress(index / max(1, len(ordered)),
                     f"Downloading {entry.title} typing data "
                     f"({index + 1}/{len(ordered)})")
        started = time.time()
        _sign_of_life(store)
        try:
            _fetch_missing(store, key)
            # What store.install_organism() records after a fetch() of everything.
            _record(
                store, f"typing-{key}", kind="organism", path=f"{organisms.DB_SUBDIR}/{key}",
                version="; ".join(f"{db.name}: {db.version}" for db in entry.databases),
                source="; ".join(f"{db.name}: {db.source}" for db in entry.databases),
                licence=" | ".join(f"{db.name}: {db.licence}" for db in entry.databases),
                redistribution=", ".join(f"{db.name}={db.redistribution}"
                                         for db in entry.databases),
                databases=[db.name for db in entry.databases], missing=[], sequences="-")
            record_outcome(store, f"typing-{key}", None)
            LOG.info("installed %s typing data in %.0fs", entry.title,
                     time.time() - started)
        except Exception as exc:  # noqa: BLE001 - one module must not sink the rest
            from .netfetch import describe_failure  # noqa: PLC0415

            errors[key] = describe_failure(exc)
            LOG.error("could not install %s typing data: %s", entry.title, errors[key])
            record_outcome(store, f"typing-{key}", errors[key])
    _refresh_notice(store)
    return errors


def build_organism_bundle(db_root: Path) -> dict[str, int]:
    """Build every module's data, then keep only what the zip may carry (CI).

    The modules build all of their own data in one pass, so the restricted
    parts are fetched here and then deleted: nothing a licence withholds leaves
    this machine. The download caches go too - 12 MB of RefSeq protein FASTA
    that nothing reads at run time.
    """
    root = organism_root(DatabaseStore(db_root))
    root.mkdir(parents=True, exist_ok=True)
    sizes: dict[str, int] = {}
    for route in ORGANISM_ROUTES:
        entry = organisms.get(route.key)
        if not route.bundled:
            LOG.info("%s: nothing may be bundled; it is a first-launch download",
                     entry.title)
            shutil.rmtree(entry.root(root), ignore_errors=True)
            sizes[route.key] = 0
            continue
        last: Exception | None = None
        for attempt in range(3):
            try:
                entry.fetch(root)
                last = None
                break
            except Exception as exc:  # noqa: BLE001
                last = exc
                LOG.warning("%s typing data: attempt %d failed (%s); retrying in %ds",
                            entry.title, attempt + 1, exc, 30 * (attempt + 1))
                time.sleep(30 * (attempt + 1))
        if last is not None:
            raise HydraError(f"could not build the {entry.title} typing data: {last}")
        keep = {p.resolve() for p in organism_bundled_files(route, root)}
        for path in sorted(entry.root(root).rglob("*")):
            if path.is_file() and path.resolve() not in keep:
                path.unlink()
        for directory in sorted(entry.root(root).rglob("*"), reverse=True):
            if directory.is_dir() and not any(directory.iterdir()):
                directory.rmdir()
        sizes[route.key] = sum(p.stat().st_size for p in entry.root(root).rglob("*")
                               if p.is_file())
        LOG.info("%s: bundled %s (%.2f MB); %s downloaded on first launch",
                 entry.title, ", ".join(route.bundled), sizes[route.key] / 1e6,
                 ", ".join(route.download) or "nothing")
    return sizes


def organism_notice_lines(db_root: Path) -> list[str]:
    """The organism typing section of DATABASES.txt."""
    store = DatabaseStore(db_root)
    installed = store.installed()
    # The manifest dates the gene databases, and only the typing data fetched on
    # this PC. The rest of that data was fetched by the build, like those.
    dates = [installed[name].get("installed", "") for name in BUNDLED if name in installed]
    built = max((date[:10] for date in dates), key=[date[:10] for date in dates].count, default="")
    lines = [
        "",
        "Organism-specific typing data",
        "-----------------------------",
        "",
        "One set per organism, built by the upstream module that uses it. The same",
        "policy decides the route: a source that states no licence or terms is shipped",
        "in the zip, a source that expressly restricts redistribution is downloaded on",
        "your own computer at first launch. Two sets are downloaded although their",
        "licence would permit redistribution: hicap's cap database and ShigEiFinder's",
        "gene sets are GPL-3.0, which is copyleft, and this zip is MIT.",
        "",
        "PubMLST data is fetched anonymously and no API key is ever used. Anonymous",
        "access returns only data submitted on or before 31 December 2024, which",
        "PubMLST's terms allow to be 'downloaded, used, and redistributed without",
        "restriction, subject only to proper scientific citation and acknowledgement'.",
        "A sequence type assigned after that date therefore reads 'not determined',",
        "with that reason given, rather than being guessed.",
        "",
        "If you hold rights in any of these and want it removed from the zip, open an",
        "issue at https://github.com/iowa69/hydra/issues and it will be moved to a",
        "first-launch download.",
        "",
        "'fetched' is the day this copy was downloaded. A version 'as checked on' a day",
        "is what the source held then, when the typing module was written.",
        "",
    ]
    for route in ORGANISM_ROUTES:
        entry = organisms.get(route.key)
        absent = _missing_sets(store, route.key)
        here = installed.get(f"typing-{route.key}", {}).get("installed", "")
        lines.append(f"{entry.title} (typing-{route.key})")
        lines.append(f"{'':2s}bundled in the zip: {', '.join(route.bundled) or 'nothing'}")
        lines.append(f"{'':2s}downloaded at first launch: "
                     f"{', '.join(route.download) or 'nothing'}")
        if route.why:
            for chunk in _wrap(route.why, 86):
                lines.append(f"{'':4s}{chunk}")
        lines.append(f"{'':2s}works offline:")
        for chunk in _wrap(route.offline, 86):
            lines.append(f"{'':4s}{chunk}")
        for db in entry.databases:
            where = "bundled" if db.name in route.bundled else "first launch"
            lines.append(f"{'':2s}- {db.name} [{where}]")
            version = re.sub(r"\bretrieved (?=\d{4}-\d\d-\d\d)", "as checked on ", db.version)
            fetched = here if db.name in route.download or not route.download and here else built
            fields = [("source", db.source), ("version", version),
                      *([("fetched", fetched[:10])] if fetched and db.name not in absent else []),
                      ("licence", db.licence),
                      ("the source states redistribution is", db.redistribution)]
            if db.notes:
                fields.append(("notes", db.notes))
            ref = next((r for r in entry.references if r.key == db.reference), None)
            if ref is not None:
                doi = f" doi:{ref.doi}" if ref.doi else ""
                pmid = f" PMID:{ref.pmid}" if ref.pmid else ""
                fields.append(("citation", f"{ref.authors} ({ref.year}) {ref.title}. "
                                           f"{ref.journal}.{doi}{pmid}"))
            # Wrapped, with a hanging indent: this file is read in Notepad, and
            # a quoted licence can run to several hundred characters.
            for label, value in fields:
                chunks = _wrap(value, 76)
                if len(label) > 9:
                    lines.append(f"{'':6s}{label}:")
                    for chunk in chunks:
                        lines.append(f"{'':16s}{chunk}")
                    continue
                lines.append(f"{'':6s}{label + ':':<10s}{chunks[0]}")
                for chunk in chunks[1:]:
                    lines.append(f"{'':16s}{chunk}")
        lost = [name for name in absent if name in route.bundled]
        if lost:
            lines.append(f"{'':2s}not present in this copy: {', '.join(lost)}")
        lines.append("")
    return lines


def _wrap(text: str, width: int) -> list[str]:
    import textwrap  # noqa: PLC0415

    return textwrap.wrap(" ".join(str(text).split()), width=width) or [""]


def require_core(store: DatabaseStore) -> None:
    if not store.is_installed("protein") or not store.is_installed("ncbi"):
        raise HydraError(
            f"the bundled databases are missing from {store.root}; re-extract the "
            "HYDRA-Win zip (the 'db' folder must sit next to HYDRA-Win.exe)")
