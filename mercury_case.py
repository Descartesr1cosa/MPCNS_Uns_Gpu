#!/usr/bin/env python3
"""CPU-style installation and four-stage single-GPU Mercury case entry point."""
from pathlib import Path
import json
import os
import sys

# Resolve the installation BEFORE importing mercury_gpu, which prepares the runtime.
invocation_dir = Path.cwd()
project = Path(__file__).resolve().parent


def select_installation():
    if len(sys.argv) < 2:
        return
    if sys.argv[1] == "run" and len(sys.argv) > 2 and not sys.argv[2].startswith("-"):
        stage = (invocation_dir / Path(sys.argv[2]).expanduser()).resolve()
        if stage.parent.name == "CASE":
            installation = stage.parent.parent
            os.environ["MERCURY_WORK_ROOT"] = str(installation)
            metadata = installation / "installation.json"
            if metadata.exists():
                settings = json.loads(metadata.read_text())
                if settings.get("runtime_build"):
                    os.environ["MERCURY_BUILD_ROOT"] = str(installation / settings["runtime_build"])
                elif settings.get("build"):
                    os.environ["MERCURY_BUILD_ROOT"] = settings["build"]


if __name__ == "__main__":
    try:
        if len(sys.argv) > 1 and sys.argv[1] == "install":
            from mercury_workflow.install import main as install_main
            install_main(sys.argv[2:])
            sys.exit(0)
        select_installation()
        from mercury_workflow.case import main
        main(invocation_dir)
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
