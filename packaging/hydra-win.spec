# PyInstaller spec for HYDRA-Win: one folder, windowed, UTF-8 mode.
# Build from the repository root:  pyinstaller packaging/hydra-win.spec --noconfirm
import re
from pathlib import Path

from PyInstaller.utils.hooks import collect_data_files, collect_dynamic_libs

ROOT = Path(SPECPATH).resolve().parent
SRC = ROOT / "src"
ASSETS = SRC / "hydra_win" / "assets"
# The unzipped folder carries the version, so two releases on one desktop are
# told apart. HYDRA-Win.exe keeps its plain name: the guide tells people to
# double-click it, and tools/ci.py finds it by that name.
# hydra_win/__init__.py imports its version rather than stating one, so read the
# package that states it. A miss here is a TypeError at spec-import time, which
# fails the Windows build; tests/test_versions.py evaluates this expression.
VERSION = re.search(r'__version__ = "([^"]+)"',
                    (SRC / "hydra_amr" / "__init__.py").read_text("utf-8"))[1]

datas = [
    (str(SRC / "hydra_amr" / "data"), "hydra_amr/data"),
    (str(ROOT / "LICENSE"), "hydra_amr"),
    (str(ASSETS), "hydra_win/assets"),  # logo and window icon
    # The clinical species Mash sketch and the table of genomes behind it;
    # databases.install_clinical_sketch() copies the sketch into db\sketch\species.
    (str(SRC / "hydra_win" / "data"), "hydra_win/data"),
]
datas += collect_data_files("tkinterdnd2")
binaries = collect_dynamic_libs("tkinterdnd2")

a = Analysis(
    [str(ROOT / "packaging" / "launcher.py")],
    pathex=[str(SRC)],
    binaries=binaries,
    datas=datas,
    # The organism typing modules are found at run time by name (the registry
    # keeps an explicit list precisely because a frozen build cannot walk the
    # package directory), so PyInstaller cannot see the imports and each one
    # has to be named here.
    hiddenimports=["hydra_amr.db.fetch", "tkinterdnd2", "truststore"] + [
        f"hydra_amr.typing.organisms.{name}" for name in (
            "registry", "base", "strep_common", "_hinf_nmen_common",
            "ecoli", "hinfluenzae", "nmeningitidis", "sagalactiae",
            "salmonella", "saureus", "spneumoniae", "spyogenes")],
    excludes=["pandas", "scipy", "matplotlib", "pysam", "IPython", "pytest",
              "hydra_amr.report", "hydra_amr.cli"],
    noarchive=False,
)
pyz = PYZ(a.pure)
exe = EXE(
    pyz,
    a.scripts,
    [("X utf8", None, "OPTION")],
    exclude_binaries=True,
    name="HYDRA-Win",
    icon=str(ASSETS / "HYDRA-Win.ico"),
    console=False,
    disable_windowed_traceback=False,
    upx=False,
)
coll = COLLECT(exe, a.binaries, a.datas, name=f"HYDRA-Win-v{VERSION}", upx=False)
