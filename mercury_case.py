#!/usr/bin/env python3
"""CPU-style installation and four-stage single-GPU Mercury case entry point."""
from pathlib import Path
import sys

# mercury_gpu confines runtime and changes cwd to tmp; preserve caller semantics.
invocation_dir = Path.cwd()
from mercury_workflow.case import main

if __name__ == "__main__":
    try:
        main(invocation_dir)
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
