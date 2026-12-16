"""Repo locations shared by every tool. scratch/ is gitignored: calibrations, masks, live frames."""
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SCRATCH = REPO / "scratch"
