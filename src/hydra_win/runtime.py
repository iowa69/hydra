"""Where things live: the application folder, the database, scratch space, BLAST+.

Layout of an unzipped release::

    HYDRA-Win/
      HYDRA-Win.exe
      _internal/          Python runtime (PyInstaller)
      blast/bin/          NCBI BLAST+ executables and DLLs
      db/                 Hydra database (bundled part + first-launch downloads)
      work/               scratch space for runs, emptied after each one

The application folder is the "home" when it is writable, which is the normal
case for a portable app unzipped into Downloads or onto the Desktop. When it is
not (for example under Program Files), the home moves to
``%LOCALAPPDATA%\\Hydra-win`` and the bundled databases are copied there, again
for each one that a newer version brings.

Environment overrides, used by tests and CI:
``HYDRA_WIN_HOME`` (home), ``HYDRA_WIN_DB`` (database root),
``HYDRA_WIN_BLAST`` (directory holding blastn/blastx/makeblastdb).
"""

from __future__ import annotations

import errno
import json
import logging
import os
import re
import shutil
import sys
import threading
import time
from contextlib import contextmanager, suppress
from dataclasses import dataclass
from pathlib import Path

from . import winsafe

LOG = logging.getLogger("hydra")

#: Folder name under %LOCALAPPDATA% (and the other fallbacks) for the home when
#: the application folder is not writable. Kept as v0.1.0 spelled it so the
#: databases a previous version downloaded there are found again.
DATA_DIR_NAME = "Hydra-win"


def is_frozen() -> bool:
    return bool(getattr(sys, "frozen", False))


def app_dir() -> Path:
    """Folder holding the executable (frozen) or the repository root (source)."""
    if is_frozen():
        return Path(sys.executable).resolve().parent
    return Path(__file__).resolve().parents[2]


def _writable(path: Path) -> bool:
    try:
        path.mkdir(parents=True, exist_ok=True)
        probe = path / f".write-test-{os.getpid()}"
        probe.write_text("ok")
        probe.unlink()
        return True
    except OSError:
        return False


def _user_data_dir() -> Path:
    if os.name == "nt":
        base = os.environ.get("LOCALAPPDATA") or str(Path.home() / "AppData" / "Local")
        return Path(base) / DATA_DIR_NAME
    base = os.environ.get("XDG_DATA_HOME") or str(Path.home() / ".local" / "share")
    return Path(base) / "hydra-win"


@dataclass
class Runtime:
    home: Path
    db_root: Path
    work_root: Path
    blast_dir: Path | None
    bundled_db: Path | None
    blast_cwd: Path | None = None

    def describe(self) -> str:
        return (f"home={self.home} (BLAST runs from {self.blast_cwd}) db={self.db_root} "
                f"work={self.work_root} blast={self.blast_dir or 'PATH'}")


_current: Runtime | None = None
_prepare_lock = threading.Lock()


def _home_candidates() -> list[Path]:
    env = os.environ.get("HYDRA_WIN_HOME")
    if env:
        return [Path(os.path.abspath(env))]
    out = []
    if is_frozen():
        out.append(app_dir())
    out.append(_user_data_dir())
    if os.name == "nt":
        # ASCII-only fallbacks for accounts whose profile path is not ASCII and
        # whose drive has no 8.3 short names.
        out.append(Path(os.environ.get("PROGRAMDATA", r"C:\ProgramData")) / DATA_DIR_NAME)
        out.append(Path(os.environ.get("PUBLIC", r"C:\Users\Public")) / DATA_DIR_NAME)
    return out


def legacy_db_roots() -> list[Path]:
    """Database folders of the fallback homes, where an earlier version may have
    downloaded databases (see :func:`hydra_win.databases.adopt`)."""
    if os.environ.get("HYDRA_WIN_HOME") or os.environ.get("HYDRA_WIN_DB"):
        return []
    homes = _home_candidates()
    if is_frozen():
        homes = homes[1:]  # the application folder itself
    return [home / "db" for home in homes]


def _resolve_home() -> tuple[Path, Path]:
    """(home, the spelling of home BLAST+ runs from).

    The first writable candidate with a BLAST-safe spelling wins. When none has
    one, the first writable candidate is used as it is.
    """
    first_writable = None
    for candidate in _home_candidates():
        if not _writable(candidate / "work"):
            continue
        first_writable = first_writable or candidate
        alias = winsafe.blast_alias(candidate)
        if alias is not None:
            return candidate, alias
    if first_writable is None:
        raise OSError("no writable folder for HYDRA-Win's databases and scratch files")
    return first_writable, first_writable


def _find_blast() -> Path | None:
    env = os.environ.get("HYDRA_WIN_BLAST")
    if env:
        return Path(env)
    candidate = app_dir() / "blast" / "bin"
    return candidate if candidate.is_dir() else None


@contextmanager
def _locked(path: Path):
    """Keep other HYDRA-Win processes out. The system frees the lock of one that dies."""
    with open(path, "a+b") as handle:
        waiting = False
        while not _try_lock(handle):
            if not waiting:
                LOG.info("another HYDRA-Win is preparing the databases; waiting for it")
                waiting = True
            time.sleep(0.2)
        yield


def _try_lock(handle) -> bool:
    try:
        if os.name == "nt":
            import msvcrt  # noqa: PLC0415 - Windows only

            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl  # noqa: PLC0415 - not on Windows

            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except (BlockingIOError, PermissionError):
        return False
    except OSError:  # a disk without file locks: carry on as if alone
        return True
    return True


@contextmanager
def using_databases(db_root: Path):
    """Held while a run reads the databases. Another version of the app that brings
    newer ones does not replace them meanwhile: a run would look up what it finds in
    the new files in the lists it read from the old ones."""
    marker = db_root / f".in-use-{os.getpid()}-{threading.get_ident()}"
    handle = None
    with suppress(OSError):  # a folder this account cannot write to: run without it
        with _locked(db_root / ".seeding.lock"):  # let a replacement under way finish
            _in_use(db_root)  # clears what killed runs left
            handle = open(marker, "a+b")  # noqa: SIM115 - closed below
            _try_lock(handle)
    try:
        yield
    finally:
        if handle is not None:
            handle.close()
            with suppress(OSError):
                marker.unlink()


def _in_use(db_root: Path) -> bool:
    for marker in db_root.glob(".in-use-*"):
        try:
            with open(marker, "a+b") as handle:
                if not _try_lock(handle):
                    return True
            marker.unlink()  # its run was killed
        except OSError:
            continue
    return False


def _patiently(action, *args) -> None:
    """Run *action*, again for a few seconds while Windows refuses it: a virus
    scanner or the search indexer holds files open that were just written."""
    for wait in (0.2, 0.5, 1.0, 2.0, None):
        try:
            action(*args)
            return
        except PermissionError:
            if wait is None or os.name != "nt":
                raise
            time.sleep(wait)


def _swap_in(pairs: list[tuple[Path, Path]]) -> None:
    """Move finished copies to their places, or leave every place as it was."""
    moved: list[tuple[Path, Path]] = []
    try:
        for new, target in pairs:
            old = new.with_name(new.name + "-old")
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.is_dir():  # a file is replaced in one step
                _patiently(os.replace, target, old)
            moved.append((old, target))
            _patiently(os.replace, new, target)
    except OSError:
        for old, target in moved:
            if old.exists():
                shutil.rmtree(target, ignore_errors=True)
                _patiently(os.replace, old, target)
        raise
    for old, _target in moved:
        shutil.rmtree(old, ignore_errors=True)


def _same_files(source: Path, target: Path) -> bool:
    """Whether *target* holds every file of *source*, at its size."""
    for path in source.rglob("*"):
        if path.is_file():
            copy = target / path.relative_to(source)
            if not copy.is_file() or copy.stat().st_size != path.stat().st_size:
                return False
    return True


def _names_there(source: Path, target: Path, skip: tuple[str, ...] = ()) -> bool:
    """Whether *target* has every file of *source*, but for the folders in *skip*. Only the
    lists of the folders are compared: looking at each file would slow every start down."""
    for folder, folders, files in os.walk(source):
        if folder == str(source):
            folders[:] = [name for name in folders if name not in skip]
        try:
            there = os.listdir(target / os.path.relpath(folder, source)) if files else []
            if not set(map(os.path.normcase, files)).issubset(map(os.path.normcase, there)):
                return False
        except (FileNotFoundError, NotADirectoryError):
            return False
        except OSError:  # not readable at the moment: no sign of a loss
            continue
    return True


def _record(store, entries: dict, **fields) -> None:
    """Add to the manifest of *store*, keeping the dates of *entries*."""
    if store.manifest_path.exists():
        store.manifest(refresh=True)
    store.manifest()["databases"].update(entries)
    store.manifest().update(fields)
    _patiently(store._save_manifest)


def _cut_short(manifest: Path) -> bool:
    """Whether a manifest was read and is not JSON. One that cannot be read at the
    moment, because another program has it open, is not a damaged one."""
    try:
        json.loads(manifest.read_bytes())
    except ValueError:
        return True
    except OSError:
        pass
    return False


#: Days ahead of the PC's clock beyond which a date is noted as one that may be wrong. A
#: clock that is behind by less than this makes no database look like that.
AHEAD = 365


def _now() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(time.time()))


def _is_ahead(home, date: str, built: str, days: int = 0) -> bool:
    """Whether *date* is more than *days* ahead of the PC's clock. A clock that is behind
    the date of a zip, this one or one that was copied here, is wrong and cannot tell."""
    limit = time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(time.time() + days * 86400))
    return date > limit and _now() >= max(built, home.manifest().get("seeded", ""))


def _date(home, name: str, built: str) -> str:
    """The date of a database here, to compare with the zip's.

    A date far ahead of the PC's clock was written while the clock was ahead, or the
    clock is behind now: nothing here can tell which. The database is not replaced then,
    but the day is noted. While the date lies in the future, that day counts instead: the
    database was there by then, so a zip built later has a newer one. Once the clock has
    reached the date, it was right.
    """
    date = home.installed().get(name, {}).get("installed", "")
    note = home.manifest().get("future_dates", {}).get(name, {})
    if note.get("installed") == date and _is_ahead(home, date, built):
        return note["noticed"]
    return date


def _to_note(home, carried: dict[str, str], built: str) -> dict:
    """The notes to add for :func:`_date`, on what the zip has as well (*carried*)."""
    notes, entries = home.manifest().get("future_dates", {}), home.installed()
    return {name: {"installed": entries[name]["installed"], "noticed": _now()}
            for name, theirs in carried.items()
            if entries.get(name, {}).get("installed", "") not in ("", theirs)
            and _is_ahead(home, entries[name]["installed"], built, AHEAD)
            and (notes.get(name, {}).get("installed") != entries[name]["installed"]
                 or _is_ahead(home, notes[name]["noticed"], built, AHEAD))}


def _is_older(home, name: str, entry: dict, built: str) -> bool:
    """Whether the zip has a newer copy of a database than the one here."""
    theirs = entry.get("installed", "")
    return _date(home, name, built) < theirs and not _is_ahead(home, theirs, built)


def _is_seeded(home, in_zip: dict, built: str, organism_folders: list[Path]) -> bool:
    """Whether nothing of the zip is newer than, or missing from, what is here."""
    from hydra_amr.utils import HydraError  # noqa: PLC0415

    try:
        seeded = home.manifest().get("seeded", "")
        return (bool(seeded) and seeded >= built
                and all((home.root / folder).is_dir() for folder in organism_folders)
                and all(home.is_installed(name) and not _is_older(home, name, entry, built)
                        for name, entry in in_zip.items()))
    except HydraError:
        return False


def _is_whole(bundled: Path, home, in_zip: dict, built: str) -> bool:
    """Whether a home that is seeded still has every file that was copied from the zip.

    A database downloaded later than the zip was built has files of its own. Of a typing
    module like that, only a whole set that is missing can be told, and copied.
    """
    from hydra_amr.typing.organisms import registry as organisms  # noqa: PLC0415

    from . import databases  # noqa: PLC0415

    entries = home.installed()
    for name, entry in in_zip.items():
        if entries[name].get("installed", "") == entry.get("installed", "") and not all(
                _names_there(bundled / part, home.root / part) for part in _parts(bundled, entry)):
            return False
    if home.manifest().get("seeded", "") > built:  # by a newer version, with other files
        return True
    for route in databases.ORGANISM_ROUTES:
        source, target = (organisms.get(route.key).root(root / organisms.DB_SUBDIR)
                          for root in (bundled, home.root))
        if not source.is_dir():
            continue
        if _organism_date(home, route, built) > built:
            if _sets_to_add(bundled, home, route):
                return False
        elif not _names_there(source, target, skip=route.download):
            return False
    return True


def _is_installing(db_root: Path) -> bool:
    """Whether another copy is changing the databases: the files of one that it is putting
    in place do not match the manifest for a moment."""
    from . import databases  # noqa: PLC0415

    try:
        with open(db_root / databases.LOCK_FILE, "r+b") as handle:
            return not _try_lock(handle)
    except OSError:
        return False


def _disk_full(exc: OSError) -> bool:
    """Whether the disk, or this account's share of it, is full. copytree() reports the
    errors of single files as text; 39, 112 and 1295 are Windows' own numbers for it."""
    return re.search(rf"\[(Errno ({errno.ENOSPC}|{errno.EDQUOT})|WinError (39|112|1295))\]",
                     str(exc)) is not None


def _free(path: Path) -> int:
    try:
        return shutil.disk_usage(path).free
    except OSError:  # a disk that does not tell: copying shows whether there is enough
        return sys.maxsize


def _size(path: Path) -> int:
    """Bytes a file or folder takes on a disk, which gives out 4 KB at a time."""
    files = [path] if path.is_file() else [file for file in path.rglob("*") if file.is_file()]
    return sum(-(-file.stat().st_size // 4096) * 4096 for file in files)


def _space_needed(bundled: Path, home, in_zip: dict, built: str) -> int:
    """The free space it takes to copy what is still to be copied. Each copy is made
    before the one that it replaces is deleted."""
    from hydra_amr.typing.organisms import registry as organisms  # noqa: PLC0415

    from . import databases  # noqa: PLC0415

    needed = taken = 0
    for name, entry in in_zip.items():
        if not _is_current(bundled, home, name, entry, built):
            size = sum(_size(bundled / part) for part in _parts(bundled, entry))
            needed = max(needed, taken + size)
            taken += size - sum(_size(home.root / part) for part in _parts(bundled, entry))
    for route in databases.ORGANISM_ROUTES:
        source, target = (organisms.get(route.key).root(root / organisms.DB_SUBDIR)
                          for root in (bundled, home.root))
        date = _organism_date(home, route, built)
        if source.is_dir() and not (date > built and target.is_dir()) and not (
                date == built and _same_files(source, target)):
            needed = max(needed, taken + _size(source))
            taken += _size(source) - sum(_size(target / part.name) for part in source.iterdir()
                                         if part.name not in route.download)
    return needed + 20_000_000  # the manifest, the licences, and what a disk needs itself


def _is_usable(home, in_zip: dict, organism_folders: list[Path]) -> bool:
    """Whether the home has all that the zip has, if older, and whole: a run would try to
    download what is missing, and find nothing with half a database."""
    from . import databases  # noqa: PLC0415

    entries = home.installed()
    return (all((home.root / folder).is_dir() for folder in organism_folders)
            and all(home.is_installed(name) and entries[name].get("path")
                    and not databases._lacking(home.root, name, entries[name])
                    for name in in_zip))


def _seed(bundled: Path, db_root: Path) -> None:
    """Bring a home outside the application folder up to date with the zip.

    A database is copied under a temporary name, swapped in whole and only then
    recorded in the manifest, so a copy that was interrupted is never taken for
    a database and the next start finishes it. Replaced are databases older than
    the zip's, and those of the same date that lack some of its files (a file that
    was lost, or the copy of an earlier version, cut short). What the zip does not
    carry stays, and so does a database downloaded after the zip was built. When the
    disk is too full for the new databases, the old ones are used, and the next start
    tries again. Files that were lost and cannot be copied do not stop a start.
    """
    from hydra_amr.db.manager import DatabaseStore  # noqa: PLC0415
    from hydra_amr.typing.organisms import registry as organisms  # noqa: PLC0415
    from hydra_amr.utils import HydraError, human_bytes  # noqa: PLC0415

    from . import databases  # noqa: PLC0415

    try:
        in_zip = DatabaseStore(bundled).installed()
    except HydraError as exc:
        raise HydraError(f"the databases in {bundled} are damaged; extract the HYDRA-Win "
                         "zip again") from exc
    built = max((entry.get("installed", "") for name, entry in in_zip.items()
                 if name in databases.BUNDLED), default="")
    # Organism typing data is judged by its files, below.
    in_zip = {name: entry for name, entry in in_zip.items() if not name.startswith("typing-")}
    # What a date in the manifest of the home speaks for (see _organism_date).
    carried = {f"typing-{route.key}": built for route in databases.ORGANISM_ROUTES
               if not route.download
               and organisms.get(route.key).root(bundled / organisms.DB_SUBDIR).is_dir()}
    carried.update({name: entry.get("installed", "") for name, entry in in_zip.items()})
    folders = [organisms.get(route.key).root(Path(organisms.DB_SUBDIR))
               for route in databases.ORGANISM_ROUTES]
    folders = [folder for folder in folders if (bundled / folder).is_dir()]
    db_root.mkdir(parents=True, exist_ok=True)
    lock = db_root / ".seeding.lock"
    # Before the lock is taken: this account may not be able to write here.
    home = DatabaseStore(db_root)
    whole = (_is_seeded(home, in_zip, built, folders)
             and _is_whole(bundled, home, in_zip, built))
    if whole and not _to_note(home, carried, built):
        return
    try:
        open(lock, "a+b").close()
    except OSError as exc:
        if whole:
            return
        home = DatabaseStore(db_root)
        if all(home.is_installed(name) for name in in_zip):
            LOG.warning("the databases in %s are incomplete or not those of this version, and "
                        "this account cannot replace them (%s); using them as they are", db_root,
                        exc.strerror or exc)
            return
        raise HydraError(f"cannot write to {db_root} ({exc.strerror or exc}), where the "
                         "databases have to be copied. Extract the HYDRA-Win zip into a folder "
                         "of your own, such as Documents") from exc
    with _locked(lock):
        home = DatabaseStore(db_root)
        for wait in (0.5, 1.0, 2.0, None):
            try:
                home.manifest()
                break
            except HydraError as exc:
                if _cut_short(home.manifest_path):
                    # By an interrupted copy: what the zip holds is copied again.
                    _patiently(os.replace, home.manifest_path, db_root / "manifest.json.damaged")
                    home = DatabaseStore(db_root)
                    break
                if wait is None:
                    raise HydraError(f"cannot read {home.manifest_path}. Close the program that "
                                     "has it open and start HYDRA-Win again") from exc
                time.sleep(wait)
        _note_dates(home, carried, built)
        repair = _is_seeded(home, in_zip, built, folders)
        if repair:
            if _is_whole(bundled, home, in_zip, built):
                return
            if _in_use(db_root) or _is_installing(db_root):
                LOG.warning("files are missing from the databases in %s. Another HYDRA-Win is "
                            "using them: when it has finished, close it and start HYDRA-Win "
                            "again, which copies the files from the zip", db_root)
                return
            LOG.warning("files are missing from the databases in %s; copying them from the zip "
                        "again", db_root)
        if _in_use(db_root):
            raise HydraError("another HYDRA-Win is analysing genomes with the databases of an "
                             "earlier version. Start this one again when it has finished")
        # "seeded": the date of the newest zip copied here completely.
        seeded = home.manifest().get("seeded", "")
        work = db_root / ".seeding"
        shutil.rmtree(work, ignore_errors=True)
        if work.exists():  # a leftover that cannot be deleted must not be in the way
            work = db_root / f".seeding-{os.getpid()}-{time.time_ns()}"
        LOG.info("copying the databases of this version to %s", db_root)
        try:
            if (_free(db_root) < _space_needed(bundled, home, in_zip, built)
                    and (repair or _is_usable(home, in_zip, folders))):
                # Found out by copying, it would fill the disk at every start.
                raise OSError(errno.ENOSPC, os.strerror(errno.ENOSPC))
            for name, entry in in_zip.items():
                _seed_database(bundled, home, name, entry, built, work)
            for route in databases.ORGANISM_ROUTES:
                _seed_organism(bundled, home, route, built, work)
            _copy_notices(bundled, db_root)
            if set(home.installed()) - set(in_zip):  # what was downloaded on this PC
                databases._refresh_notice(home)
            _record(home, {}, seeded=max(seeded, built))
        except (OSError, HydraError) as exc:
            # copytree collects one (source, target, reason) per file.
            errors = exc.args[0] if isinstance(exc, shutil.Error) and exc.args else None
            reason = errors[0][-1] if isinstance(errors, list) and errors else exc
            full = _disk_full(exc)
            if full:
                shutil.rmtree(work, ignore_errors=True)  # it would count as space that is used
                needed, free = _space_needed(bundled, home, in_zip, built), _free(db_root)
                reason = (f"the disk is too full. That needs {human_bytes(needed)} of free space"
                          + (f", and {human_bytes(free)} is free" if free < needed else ""))
            if repair:
                LOG.warning("the files that are missing from the databases in %s could not be "
                            "copied from the zip: %s. HYDRA-Win starts without them, so results "
                            "that need them can be missing or wrong. %s and start it again",
                            db_root, reason, "Free some disk space" if full else
                            "Close other programs that use this folder, or extract the "
                            "HYDRA-Win zip again,")
                return
            if isinstance(exc, HydraError):
                raise
            if full:
                problem = (f"the databases of this version were not all copied to {db_root}: "
                           f"{reason}")
                if _is_usable(home, in_zip, folders):
                    LOG.warning("%s. HYDRA-Win works with the databases that were already there. "
                                "Free some disk space and start it again to get the new ones",
                                problem)
                    return
                raise HydraError(f"{problem}. Free some disk space and start HYDRA-Win "
                                 "again") from exc
            raise HydraError(f"could not copy the databases to {db_root} ({reason}). Close any "
                             "other HYDRA-Win and start it again") from exc
        finally:
            shutil.rmtree(work, ignore_errors=True)


def _note_dates(home, carried: dict[str, str], built: str) -> None:
    """Note dates in the future, see :func:`_date`. The databases are not touched."""
    from hydra_amr.utils import HydraError  # noqa: PLC0415

    notes = _to_note(home, carried, built)
    if not notes:
        return
    LOG.warning("the date of some databases (%s) is more than a year ahead of this PC's clock. "
                "Check the date of this PC: it is wrong now, or was when they were installed. "
                "They are used as they are until a newer HYDRA-Win brings its own",
                ", ".join(notes))
    try:
        _record(home, {}, future_dates={**home.manifest().get("future_dates", {}), **notes})
    except (OSError, HydraError) as exc:  # the next start does it
        LOG.debug("could not note the dates: %s", exc)


def _copy_notices(bundled: Path, db_root: Path) -> None:
    try:
        if (bundled / "licences").is_dir():
            shutil.copytree(bundled / "licences", db_root / "licences", dirs_exist_ok=True)
        if (bundled / "DATABASES.txt").exists():
            shutil.copy2(bundled / "DATABASES.txt", db_root / "DATABASES.txt")
    except OSError as exc:  # open in another program: no reason to stop
        LOG.warning("could not copy the database notices: %s", exc)


def _parts(bundled: Path, entry: dict) -> list[str]:
    """The folders of a database in the zip."""
    # The DNA point-mutation references belong to 'protein' but live beside it.
    parts = [entry["path"]] + (["mutation"] if entry.get("kind") == "prot" else [])
    parts = [part for part in parts if (bundled / part).is_dir()]
    return parts if entry["path"] in parts else []


def _is_current(bundled: Path, home, name: str, entry: dict, built: str) -> bool:
    if not home.is_installed(name):
        return False
    if home.installed()[name].get("installed", "") != entry.get("installed", ""):
        return not _is_older(home, name, entry, built)
    return all(_same_files(bundled / part, home.root / part) for part in _parts(bundled, entry))


def _seed_database(bundled: Path, home, name: str, entry: dict, built: str, work: Path) -> None:
    parts = _parts(bundled, entry)
    if not parts or _is_current(bundled, home, name, entry, built):
        return
    LOG.info("copying database %s", name)
    pairs = [(work / name / str(index), home.root / part) for index, part in enumerate(parts)]
    for part, (new, _target) in zip(parts, pairs):
        shutil.copytree(bundled / part, new)
    _swap_in(pairs)
    _record(home, {name: entry})


def _organism_date(home, route, built: str) -> str:
    """The date of one organism's typing data in *home*, as far as the zip carries it."""
    date = home.manifest().get("seeded", "")
    if not route.download:
        # Only a download records a module in the manifest. For a module that
        # is part zip, part download, that date says nothing about the zip's part.
        date = max(date, _date(home, f"typing-{route.key}", built))
    return date


def _sets_to_add(bundled: Path, home, route) -> list[Path]:
    """The files of the zip's typing sets that a module downloaded later lacks."""
    from hydra_amr.db.manager import DatabaseStore  # noqa: PLC0415

    from . import databases  # noqa: PLC0415

    return databases._typing_files(home, DatabaseStore(bundled), route.key)


def _seed_organism(bundled: Path, home, route, built: str, work: Path) -> None:
    """The zip's part of one organism's typing data. The databases downloaded on
    this PC (spa, cap, ShigEiFinder) are folders beside it and are not touched."""
    from hydra_amr.db.manager import DatabaseStore  # noqa: PLC0415
    from hydra_amr.typing.organisms import registry as organisms  # noqa: PLC0415

    from . import databases  # noqa: PLC0415

    entry = organisms.get(route.key)
    theirs, ours = bundled / organisms.DB_SUBDIR, home.root / organisms.DB_SUBDIR
    source, target = entry.root(theirs), entry.root(ours)
    if not source.is_dir():
        return
    date = _organism_date(home, route, built)
    if date > built and target.is_dir():
        # What was downloaded stays. A set that it lacks is added, but not to the home of
        # a newer version, which would take the older set for its own.
        if (home.manifest().get("seeded", "") <= built and databases._copy_database(
                home, DatabaseStore(bundled), f"typing-{route.key}", {})):
            LOG.info("copied the missing part of the %s typing data", entry.title)
        return
    if date == built and _same_files(source, target):
        return
    LOG.info("copying %s typing data", entry.title)
    staged = work / route.key
    shutil.copytree(source, staged)
    pairs = [(staged, target)]
    if route.download:
        pairs = [(staged / part.name, target / part.name) for part in source.iterdir()
                 if part.name not in route.download or not (target / part.name).exists()]
    _swap_in(pairs)
    mine = home.installed().get(f"typing-{route.key}", {})
    if not route.download and mine.get("installed", "") > built:
        # A date in the future, of a download that is now replaced.
        _record(home, {f"typing-{route.key}": {**mine, "installed": built}})


def prepare() -> Runtime:
    """Resolve the layout, put BLAST+ on PATH and install the subprocess hook.

    Safe to call from several threads: the first call does the work, which can
    include copying the databases, and the others wait for it.
    """
    global _current
    with _prepare_lock:
        if _current is None:
            _current = _prepare()
        return _current


def _prepare() -> Runtime:
    home, blast_cwd = _resolve_home()
    home.mkdir(parents=True, exist_ok=True)

    bundled = app_dir() / "db"
    bundled = bundled if (bundled / "manifest.json").exists() else None
    env_db = os.environ.get("HYDRA_WIN_DB")
    if env_db:
        db_root = Path(os.path.abspath(env_db))
    else:
        db_root = home / "db"
        if bundled is not None and db_root.resolve() != bundled.resolve():
            # Home moved off the application folder: the bundled databases go
            # there, next to the first-launch downloads.
            _seed(bundled, db_root)
    db_root.mkdir(parents=True, exist_ok=True)

    work_root = home / "work"
    work_root.mkdir(parents=True, exist_ok=True)

    blast_dir = _find_blast()
    if blast_dir is not None:
        os.environ["PATH"] = str(blast_dir) + os.pathsep + os.environ.get("PATH", "")
    # BLAST+ reads configuration from these; a stray one on the user's machine
    # must not redirect database lookups.
    os.environ.pop("BLASTDB", None)
    # makeblastdb maps its LMDB index at a default size of hundreds of GB; on a
    # machine short of address space or commit charge that mapping fails with
    # "Database memory map file error". Hydra's indexes are a few MB at most.
    os.environ.setdefault("BLASTDB_LMDB_MAP_SIZE", "1000000000")
    os.environ["HYDRA_DB"] = str(db_root)

    winsafe.set_anchor(home, blast_cwd)
    winsafe.install()
    return Runtime(home=home, db_root=db_root, work_root=work_root,
                   blast_dir=blast_dir, bundled_db=bundled, blast_cwd=blast_cwd)


def reset() -> None:
    """Forget the resolved layout (tests)."""
    global _current
    _current = None
    winsafe.set_anchor(None)
