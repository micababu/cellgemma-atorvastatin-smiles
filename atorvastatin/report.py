"""Build the English study report."""
from pathlib import Path
import runpy
if __name__ == "__main__":
    runpy.run_path(str(Path(__file__).resolve().parent / "build_report.py"), run_name="__main__")
