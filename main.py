"""Convenience entry point: ``python main.py`` runs the bundled demo.

Equivalent to ``hts-lab demo`` once the package is installed.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "src"))

from htslab.cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:] or ["demo"]))
