"""One command: rebuild the tables if needed, then open the workbench.

    python scripts/run_workbench.py
    python scripts/run_workbench.py --rebuild
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
NEEDED = REPO / "outputs" / "stats" / "metrology_summary.csv"


def main() -> None:
    rebuild = "--rebuild" in sys.argv
    if rebuild or not NEEDED.exists():
        subprocess.check_call([sys.executable, "-m", "src.build_outputs"], cwd=REPO)
    subprocess.check_call([sys.executable, "-m", "marimo", "run", "app.py", "--no-token", "--host", "127.0.0.1", "--port", "8765"], cwd=REPO)


if __name__ == "__main__":
    main()
