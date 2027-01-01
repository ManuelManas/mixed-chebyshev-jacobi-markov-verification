"""Use the supplied example values or an explicitly selected manuscript source."""
import os
from pathlib import Path

def read_values():
    default = Path(__file__).resolve().parents[1] / "tables/reference_values.tex"
    return Path(os.environ.get("JACOBI_PAPER_SOURCE", default)).read_text(encoding="utf-8")
