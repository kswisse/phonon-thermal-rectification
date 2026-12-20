import sys
from pathlib import Path

# make `src/` importable as the package root for `models`, `topology`, ...
sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
