#!/usr/bin/env python3
"""Run the complete Wu et al. (2025) computational reproduction pipeline."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = PROJECT_ROOT / "scripts"


def run(command: list[str]) -> None:
    print("$ " + " ".join(command), flush=True)
    subprocess.run(command, cwd=PROJECT_ROOT, check=True)


def main() -> None:
    python = sys.executable
    run([python, str(SCRIPTS / "01_prepare_microbiome_tables.py")])
    run(
        [
            python,
            str(SCRIPTS / "audit_dataset.py"),
            "--input",
            str(PROJECT_ROOT / "02_derived" / "sample_metadata_bacteria.csv"),
            "--outdir",
            str(PROJECT_ROOT / "02_derived" / "audit_bacteria"),
        ]
    )
    run(
        [
            python,
            str(SCRIPTS / "audit_dataset.py"),
            "--input",
            str(PROJECT_ROOT / "02_derived" / "sample_metadata_fungi.csv"),
            "--outdir",
            str(PROJECT_ROOT / "02_derived" / "audit_fungi"),
        ]
    )
    run([python, str(SCRIPTS / "02_run_statistics.py")])
    run([python, str(SCRIPTS / "03_make_figures.py")])
    run([python, str(SCRIPTS / "04_build_report.py")])
    print("Full reproduction pipeline completed successfully.")


if __name__ == "__main__":
    main()
