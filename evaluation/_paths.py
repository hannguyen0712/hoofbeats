"""Puts the repository root and the script folders on sys.path, so a script run from the repository root
(for example python evaluation/eval_ranker.py) can import hoofbeats and the other scripts."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT / "evaluation", ROOT / "pipeline", ROOT):
    if str(p) not in sys.path:
        sys.path.insert(1, str(p))
