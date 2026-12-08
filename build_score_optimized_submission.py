"""Compatibility entry point for the local-input catalogue exporter."""
from pathlib import Path
import runpy

if __name__ == "__main__":
    runpy.run_path(str(Path(__file__).resolve().parent / "scripts" / "build_score_optimized_submission.py"), run_name="__main__")
