"""Headless entry: ``HYDRA-Win.exe --cli <fasta...> --out DIR [--cumulative]``.

It calls exactly the same :func:`hydra_win.core.analyse` as the window does.
Maintenance switches used by the release workflow live here too.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from pathlib import Path

from . import APP_NAME, __version__

LOG = logging.getLogger("hydra")


def attach_console() -> None:
    """Give a windowed (no-console) executable somewhere to print.

    When the parent redirected our output (CI, scripts) the inherited handles
    already work. When started from cmd.exe or PowerShell they do not, so
    attach to the parent's console instead. A stream that was redirected on
    its own (``> status.json``) is left alone.
    """
    if os.name != "nt" or (sys.stdout is not None and sys.stderr is not None):
        return
    try:
        import ctypes  # noqa: PLC0415

        if ctypes.windll.kernel32.AttachConsole(-1):  # ATTACH_PARENT_PROCESS
            console = open("CONOUT$", "w", encoding="utf-8", buffering=1)  # noqa: SIM115
            if sys.stdout is None:
                sys.stdout = console
            if sys.stderr is None:
                sys.stderr = console
    except Exception:  # noqa: BLE001 - output is a convenience, never a requirement
        pass


def _printable_stdout() -> None:
    """Never let a genome name stop the result table.

    Run from source on Windows, a redirected stdout has the ANSI code page and
    raises on any other character. The packaged exe always writes UTF-8.
    """
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding=None if sys.stdout.isatty() else "utf-8",
                               errors="backslashreplace")


def setup_logging(verbose: bool, extra_log: Path | None) -> None:
    LOG.setLevel(logging.DEBUG if verbose else logging.INFO)
    LOG.propagate = False
    formatter = logging.Formatter("[%(asctime)s] %(levelname)s %(message)s", "%H:%M:%S")
    LOG.handlers[:] = []

    def add(handler: logging.Handler) -> None:
        handler.setFormatter(formatter)
        handler.setLevel(logging.DEBUG if verbose else logging.INFO)
        # Download progress is chatty at DEBUG; keep it out.
        handler.addFilter(lambda r: r.levelno > logging.DEBUG or not r.getMessage().endswith("%"))
        LOG.addHandler(handler)

    if sys.stderr is not None:
        add(logging.StreamHandler(sys.stderr))
    if extra_log is not None:
        try:
            extra_log.parent.mkdir(parents=True, exist_ok=True)
            add(logging.FileHandler(extra_log, mode="a", encoding="utf-8"))
        except OSError as exc:
            LOG.warning("cannot write the log file %s (%s); continuing without it",
                        extra_log, exc.strerror or exc)


def _arm_hang_dump(log_path: Path | None) -> None:
    """With HYDRA_WIN_HANG_DUMP=SECONDS, write every thread's stack periodically.

    A diagnostic for headless runs that stall: the stacks land next to the log.

    Not faulthandler.dump_traceback_later: its watchdog walks the frames without
    holding the GIL, so it reads frames the main thread is replacing. Churning
    through Python frames then kills the process - 0xC0000005 on Windows, SIGSEGV
    here - and leaves the dump cut off mid-frame, so the diagnostic becomes the
    fault. A Python thread holds the GIL while it formats, and the frames cannot
    change underneath it.
    """
    seconds = os.environ.get("HYDRA_WIN_HANG_DUMP")
    if not seconds or log_path is None:
        return

    import threading  # noqa: PLC0415
    import time  # noqa: PLC0415
    import traceback  # noqa: PLC0415

    stacks = Path(f"{log_path}.stacks.txt")
    partial = Path(f"{log_path}.stacks.part")
    try:
        stacks.write_text("", encoding="utf-8")
    except OSError as exc:
        # Where the log cannot be written either, setup_logging has said so.
        if any(isinstance(handler, logging.FileHandler) for handler in LOG.handlers):
            LOG.warning("cannot write the file %s (%s); continuing without it", stacks,
                        exc.strerror or exc)
        return

    def dump() -> None:
        while True:
            time.sleep(float(seconds))
            lines = [f"Stalled for {seconds}s or more!"]
            for ident, frame in sys._current_frames().items():
                lines.append(f"\nThread 0x{ident:08x} (most recent call last):")
                lines += [line.rstrip() for line in traceback.format_stack(frame)]
            try:
                # Written whole, then moved into place: ci.py reads it while it runs.
                partial.write_text("\n".join(lines) + "\n", encoding="utf-8")
                os.replace(partial, stacks)
            except OSError:
                return

    threading.Thread(target=dump, name="hang-dump", daemon=True).start()


def _setting(parse):
    """argparse type: 'auto' or a valid value, with the GUI's own messages."""
    def convert(text):
        from .core import SettingsError  # noqa: PLC0415

        try:
            return parse(text)
        except SettingsError as exc:
            raise argparse.ArgumentTypeError(str(exc)) from None
    return convert


def _percent(label):
    def parse(text):
        from .core import parse_percent  # noqa: PLC0415

        return parse_percent(text, label)
    return _setting(parse)


def _threads(text):
    from .core import parse_threads  # noqa: PLC0415

    return parse_threads(text)


def settings_from(args):
    """The core.Settings the command line asks for."""
    from . import core  # noqa: PLC0415

    own = {}
    for text in args.db_cutoff:
        name, equals, pair = text.partition("=")
        identity, slash, coverage = pair.partition("/")
        if not equals or not slash:
            raise core.SettingsError(
                f"--db-cutoff takes DATABASE=IDENTITY/COVERAGE, e.g. card=95/80 (got {text!r})")
        own[name.strip().lower()] = (identity, coverage)
    return core.Settings.parse(
        identity=args.min_identity, coverage=args.min_coverage, threads=args.threads,
        gene_identity=args.gene_identity, gene_coverage=args.gene_coverage,
        count_other=args.count_other_databases, partial_coverage=args.partial_coverage,
        mutation_identity=args.mutation_identity, mutation_coverage=args.mutation_coverage,
        min_contig=args.min_contig, per_database=own)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=f"{APP_NAME}.exe --cli",
        description=f"{APP_NAME} headless mode: analyse bacterial genome assemblies (FASTA) "
                    "and write Excel workbooks. Reads (FASTQ) are not analysed. Without --cli "
                    "the window opens.")
    parser.add_argument("--cli", action="store_true", help="run without the window")
    parser.add_argument("inputs", nargs="*", type=Path,
                        help="FASTA assemblies (.fasta .fa .fna .fas, optionally .gz) or folders")
    parser.add_argument("--out", type=Path, help="output folder")
    parser.add_argument("--cumulative", action="store_true",
                        help="also write Cumulative_results.xlsx (more than one genome)")
    settings = parser.add_argument_group(
        "settings (default: Automatic, i.e. upstream Hydra's own thresholds)")
    from .core import NUCLEOTIDE, PERCENT_LABELS, automatic_text, parse_length  # noqa: PLC0415

    settings.add_argument("--min-identity", type=_percent("Minimum identity"), default=None,
                          metavar="PCT",
                          help="minimum % identity for nucleotide database hits. Automatic: "
                               f"{automatic_text('identity')} (upstream's global and "
                               "per-database defaults). A value applies to every nucleotide "
                               "database, as upstream's --min-identity does".replace("%", "%%"))
    settings.add_argument("--min-coverage", type=_percent("Minimum coverage"), default=None,
                          metavar="PCT",
                          help="minimum % of the reference gene covered. Automatic: "
                               f"{automatic_text('coverage')}. A value applies to every "
                               "nucleotide database, as upstream's --min-coverage does"
                               .replace("%", "%%"))
    for flag, name, text in (
            ("--gene-identity", "gene_identity",
             "%% identity a gene needs to be counted. Automatic, for resistance genes: NCBI's "
             "curated cut-off for each gene family (50 to 99), 90 where it sets none. A value "
             "replaces them all, as amrfinder -i does"),
            ("--gene-coverage", "gene_coverage",
             "%% of the reference a gene needs to be counted (Automatic: 90 for resistance genes, "
             "less for virulence genes and plasmids)"),
            ("--partial-coverage", "partial_coverage",
             "least coverage at which a protein match is listed as a partial gene "
             "(Automatic: 50, as amrfinder -c)"),
            ("--mutation-identity", "mutation_identity",
             "%% identity to the reference a gene needs to be read for point mutations "
             "(Automatic: 90)"),
            ("--mutation-coverage", "mutation_coverage",
             "%% of the reference a gene needs to be read for point mutations "
             "(Automatic: 90)")):
        settings.add_argument(flag, type=_percent(PERCENT_LABELS[name]), default=None,
                              metavar="PCT", help=text)
    settings.add_argument("--count-other-databases", action="store_true",
                          help="also count genes AMRFinderPlus does not report "
                               "(Automatic: they are listed, not counted)")
    settings.add_argument("--min-contig", type=_setting(parse_length), default=None,
                          metavar="BP", help="do not search contigs shorter than this "
                                             "(Automatic: search every contig)")
    settings.add_argument("--db-cutoff", action="append", default=[],
                          metavar="DATABASE=IDENTITY/COVERAGE",
                          help="cut-offs for one nucleotide database, over every other setting; "
                               "repeatable. Either side may be auto, e.g. card=95/auto. "
                               f"Databases: {', '.join(NUCLEOTIDE)}")
    settings.add_argument("--threads", type=_setting(_threads), default=None, metavar="N",
                          help="CPU threads (Automatic: all cores)")
    parser.add_argument("--offline", action="store_true",
                        help="do not download missing first-launch databases")
    parser.add_argument("--keep-temp", action="store_true", help="keep the scratch directory")
    parser.add_argument("--log", type=Path, default=None, help="also log to this file")
    parser.add_argument("-v", "--verbose", action="store_true", help="debug logging")
    maintenance = parser.add_argument_group("maintenance")
    maintenance.add_argument("--fetch-db", action="store_true",
                             help="download missing first-launch databases and exit")
    maintenance.add_argument("--db-status", nargs="?", const="-", default=None, metavar="FILE",
                             help="write the database status as JSON (to FILE or stdout) "
                                  "and exit")
    maintenance.add_argument("--import-db", type=Path, metavar="FOLDER",
                             help="install what the first launch downloads (CARD, the Ridom spa "
                                  "database, hicap's cap database, ShigEiFinder) from a 'db' "
                                  "folder copied from another PC where the download worked, "
                                  "and exit")
    maintenance.add_argument("--build-db", type=Path, metavar="DIR",
                             help="build the redistributable (bundled) databases into DIR")
    maintenance.add_argument("--version", action="store_true", help="print the version and exit")
    return parser


def main(argv: list[str] | None = None) -> int:
    attach_console()
    _printable_stdout()
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        setup_logging(args.verbose, args.log)
    except Exception:  # noqa: BLE001 - never let logging set-up hang a headless run
        LOG.handlers[:] = LOG.handlers or [logging.NullHandler()]
    _arm_hang_dump(args.log)

    if args.version:
        print(f"{APP_NAME} {__version__}")
        return 0

    from hydra_amr.utils import HydraError  # noqa: PLC0415

    from . import core, databases, runtime  # noqa: PLC0415

    try:
        if args.build_db:
            target = Path(os.path.abspath(args.build_db))
            os.environ["HYDRA_WIN_DB"] = str(target)
            runtime.prepare()
            databases.build_bundle(target)
            LOG.info("bundled databases built in %s", target)
            return 0

        rt = runtime.prepare()
        LOG.debug("runtime: %s", rt.describe())
        if args.db_status:
            from hydra_amr.db.manager import DatabaseStore  # noqa: PLC0415

            from . import netfetch  # noqa: PLC0415

            netfetch.install()
            rows = databases.status(DatabaseStore(rt.db_root))
            text = json.dumps({"version": __version__, "frozen": runtime.is_frozen(),
                               "utf8_mode": bool(sys.flags.utf8_mode),
                               "home": str(rt.home), "blast_cwd": str(rt.blast_cwd),
                               "db_root": str(rt.db_root), "blast_dir": str(rt.blast_dir),
                               "network": netfetch.environment(),
                               "databases": rows,
                               "organism_typing": databases.organism_status(
                                   DatabaseStore(rt.db_root))}, indent=2)
            if args.db_status == "-":
                print(text)
            else:
                Path(args.db_status).write_text(text, encoding="utf-8")
            return 0
        if args.import_db:
            from hydra_amr.db.manager import DatabaseStore  # noqa: PLC0415

            store = DatabaseStore(rt.db_root)
            imported, message = databases.import_folder(store, args.import_db)
            # Nothing to import is only a failure while something is missing.
            done = bool(imported) or not (databases.missing(store)
                                          or databases.organism_missing(store))
            (LOG.info if done else LOG.error)("%s", message)
            return 0 if done else 1
        if args.fetch_db:
            failures = core.ensure_databases(offline=False)
            for name, error in failures.items():
                LOG.error("%s: %s", name, error)
            return 1 if failures else 0

        if not args.inputs:
            parser.error("no inputs: give FASTA files or folders")
        if args.out is None:
            parser.error("--out DIR is required")
        try:
            settings = settings_from(args)
        except core.SettingsError as exc:
            parser.error(str(exc))
        intake = core.scan_inputs(args.inputs)
        result = core.analyse(args.inputs, args.out, cumulative=args.cumulative,
                              offline=args.offline, keep_temp=args.keep_temp,
                              settings=settings)
        for name, path in result.workbooks.items():
            print(f"{name}\t{path}")
        if result.cumulative:
            print(f"Cumulative_results\t{result.cumulative}")
        # One genome has nothing to be compared with: said, but not a failure.
        too_few = len(result.results) < 2
        if result.cumulative_error:
            print(f"Cumulative_results\t{'NOT WRITTEN' if too_few else 'FAILED'}: "
                  f"{result.cumulative_error}")
        for name, error in [*result.failed.items(), *result.workbook_errors.items()]:
            print(f"{name}\tFAILED: {error}")
        # In a folder, and never planned as a genome: a script must hear of it too.
        planned = {genome.path for genome in result.genomes}
        unreadable = [path for path in intake.unreadable if path not in planned]
        for path in unreadable:
            print(f"{path}\tFAILED: it cannot be read")
        for path in intake.special:
            print(f"{path}\tFAILED: skipped, it is a pipe or a device, not a file")
        for name, impact in result.missing_analyses.items():
            print(f"NOT PERFORMED\t{name}: {impact}")
        return 1 if (result.failed or result.workbook_errors or unreadable or intake.special
                     or (result.cumulative_error and not too_few)) else 0
    except HydraError as exc:
        LOG.error("%s", exc)
        return 1
    except KeyboardInterrupt:
        return 130
    except Exception:  # noqa: BLE001
        # A windowed executable turns an uncaught exception into a modal dialog,
        # which would leave a headless run waiting forever. Log it and exit.
        LOG.exception("unexpected error")
        return 1
