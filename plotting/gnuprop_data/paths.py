"""Where the plotting routines look for generated tables and canonical inputs."""

from __future__ import annotations

from pathlib import Path
from typing import Sequence, Union

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
PLOTTING_ROOT = REPOSITORY_ROOT / "plotting"
DATA_DIRECTORY = REPOSITORY_ROOT / "data"
FIGURE_DIRECTORY = PLOTTING_ROOT / "figures"
TABLE_DIRECTORY = PLOTTING_ROOT / "tables"

# Generated ``.gpd`` files are not committed, so a script has to go looking.
SEARCH_DIRECTORIES = (
    REPOSITORY_ROOT / "build",
    REPOSITORY_ROOT / "build-release",
    REPOSITORY_ROOT / "build-clang",
    REPOSITORY_ROOT,
)

__all__ = [
    "DATA_DIRECTORY",
    "FIGURE_DIRECTORY",
    "PLOTTING_ROOT",
    "REPOSITORY_ROOT",
    "SEARCH_DIRECTORIES",
    "TABLE_DIRECTORY",
    "find_table",
]


def find_table(
    name: Union[str, Path], extra_directories: Sequence[Path] = ()
) -> Path:
    """Resolve a table name against the usual build directories.

    An existing path is returned unchanged, so ``--table`` arguments can be
    either a bare file name or a full path.
    """
    candidate = Path(name)
    if candidate.exists():
        return candidate
    if candidate.is_absolute() or len(candidate.parts) > 1:
        raise FileNotFoundError(f"no such table: {candidate}")

    searched = list(extra_directories) + list(SEARCH_DIRECTORIES) + [Path.cwd()]
    for directory in searched:
        path = Path(directory) / candidate
        if path.exists():
            return path
    locations = "\n  ".join(str(directory) for directory in searched)
    raise FileNotFoundError(
        f"could not find '{candidate}'. Generate it first, or pass a path.\n"
        f"  searched:\n  {locations}"
    )
