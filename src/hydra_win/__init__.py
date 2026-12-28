"""HYDRA-Win: the portable Windows application of Hydra."""

#: One version for everything released together: the engine, the command line and
#: the Windows application.
from hydra_amr import __version__

#: The name users see: window title, executable, workbooks, Windows guide.
APP_NAME = "HYDRA-Win"
AUTHOR = "Giovanni Lorenzin"
ORGANISATION = "IOWA-BioTech"
REPO_URL = "https://github.com/iowa69/hydra"

__all__ = ["__version__", "APP_NAME", "AUTHOR", "ORGANISATION", "REPO_URL"]
