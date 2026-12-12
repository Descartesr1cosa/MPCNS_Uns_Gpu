"""Install case files and native runtime using an already prepared Python environment."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

from mercury_workflow.models import MODELS

PROJECT = Path(__file__).resolve().parents[1]
BUILD = PROJECT / "build"


def binaries_of(model):
    return ("Preprocess/mpcns_pre", MODELS[model]["export"], MODELS[model]["library"])


ALL_BINARIES = tuple(dict.fromkeys(x for model in MODELS for x in binaries_of(model)))
# glibc/loader and the NVIDIA driver belong to the host, never to the bundle.
HOST_LIBS = re.compile(r"^(?:linux-vdso|ld-linux|lib(?:c|m|dl|rt|pthread|resolv|util|anl)\.so|libcuda\.so|libnvidia-)")


def command(args, **kwargs):
    subprocess.run([str(x) for x in args], check=True, **kwargs)


def copy(source, target):
    source, target = Path(source), Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source.resolve(), target)


def record_python(destination, python):
    versions = subprocess.check_output([str(python), "-I", "-B", "-c",
        "import json,sys; from importlib.metadata import distributions; "
        "print(json.dumps({'python':sys.version, 'packages':"
        "{d.metadata['Name']:d.version for d in distributions()}}, indent=2))"], text=True)
    (destination / "python-packages.json").write_text(versions)


def reuse_environment(destination, prefix):
    """Validate without installing/upgrading packages or writing into the prefix."""
    python = prefix / "bin/python"
    if not python.is_file():
        raise ValueError(f"Existing environment has no {python}")
    probe = subprocess.run([str(python), "-I", "-B", "-c",
        "import sys,numpy; from importlib.metadata import version; "
        "assert sys.version_info >= (3,10), 'Python >= 3.10 required'; "
        "v=tuple(map(int,version('numpy').split('.')[:2])); "
        "assert (1,24)<=v<(3,0), 'NumPy >= 1.24 and < 3 required'"],
        capture_output=True, text=True)
    if probe.returncode:
        raise ValueError(f"Existing environment is incompatible: {prefix}\n{probe.stderr.strip()}\n"
                         "It was not modified. Prepare the dependencies in environment.yml, then retry.")
    patchelf = shutil.which("patchelf", path=str(prefix / "bin") + os.pathsep + os.environ.get("PATH", ""))
    if not patchelf:
        raise ValueError("patchelf is required while installing; expose it on PATH. "
                         "The reused Python environment will not be modified.")
    kind = "conda" if (prefix / "conda-meta").is_dir() else (
        "venv" if (prefix / "pyvenv.cfg").is_file() else "python")
    record_python(destination, python)
    print(f"Reusing Python environment: {prefix}; no packages changed.", flush=True)
    return kind, python, Path(patchelf)


def select_environment(destination, args):
    if args.env_path:
        return args.env_path
    metadata = destination / "installation.json"
    if metadata.is_file():
        previous = json.loads(metadata.read_text())
        if previous.get("environment_prefix"):
            return Path(previous["environment_prefix"])
        if previous.get("python"):
            return Path(previous["python"]).parent.parent
    # sys.prefix is the selected interpreter's actual Conda/venv environment.
    # Using it avoids any source-specific or cluster-specific environment path.
    return Path(sys.prefix).resolve()


def bundle_native(destination, patchelf, environment_prefix, model):
    names = binaries_of(model)
    runtime = destination / "runtime"
    lib = runtime / "lib"
    lib.mkdir(parents=True, exist_ok=True)
    binaries = []
    for name in names:
        target = runtime / "bin" / name
        copy(BUILD / name, target)
        binaries.append(target)
    cuda = Path((BUILD / "cuda-home.txt").read_text().strip())
    cudart = next((q for q in (cuda / "lib64/libcudart.so",
                              cuda / "targets/x86_64-linux/lib/libcudart.so") if q.is_file()), None)
    if cudart is None:
        raise ValueError(f"CUDA runtime libcudart.so is missing under {cuda}")
    target = runtime / "cuda/lib64/libcudart.so"
    copy(cudart, target)
    binaries.append(target)
    queue = [BUILD / name for name in names] + [cudart]
    copied, visited, plugin_dirs = {}, set(), set()
    skipped_plugins = {}
    mpi_text = (BUILD / "mpi-home.txt").read_text().strip()
    mpi_root = Path(mpi_text) if mpi_text else None
    dependency_env = os.environ.copy()
    dependency_env["LD_LIBRARY_PATH"] = ":".join(filter(None, [
        str(cuda / "lib64"), str(mpi_root / "lib") if mpi_root else "",
        dependency_env.get("LD_LIBRARY_PATH", "")]))
    while queue:
        source = Path(queue.pop()).resolve()
        if source in visited:
            continue
        visited.add(source)
        output = subprocess.check_output(["ldd", str(source)], text=True, env=dependency_env)
        if "not found" in output:
            raise ValueError(f"Unresolved dependency of {source}:\n{output}")
        for line in output.splitlines():
            match = re.match(r"\s*(\S+)\s+=>\s+(/.+?)\s+\(0x[0-9a-fA-F]+\)", line)
            if not match:
                continue
            soname, filename = match.groups()
            original = Path(filename).resolve()
            if HOST_LIBS.match(soname):
                continue
            if soname not in copied:
                target = lib / soname
                copy(original, target)
                copied[soname] = str(original)
                binaries.append(target)
                queue.append(original)
            # Libraries such as MPI/UCX load plugins not listed by ldd.
            for dirname in ("openmpi", "openmpi3", "pmix", "prte", "ucx"):
                plugin = original.parent / dirname
                if not plugin.is_dir() or plugin in plugin_dirs:
                    continue
                plugin_dirs.add(plugin)
                plugin_target = (runtime / "mpi/lib/openmpi" if dirname.startswith("openmpi")
                                 else lib / dirname)
                for member in plugin.rglob("*"):
                    if member.is_file() and ".so" in member.name:
                        installed = plugin_target / member.relative_to(plugin)
                        plugin_deps = subprocess.check_output(
                            ["ldd", str(member)], text=True, env=dependency_env)
                        if "not found" in plugin_deps:
                            # Optional MPI/UCX transports may already be unusable on
                            # the build host (e.g. XPMEM kernel support is absent).
                            skipped_plugins[str(member)] = plugin_deps
                            if installed.is_file():
                                installed.unlink()
                            continue
                        copy(member, installed)
                        binaries.append(installed)
                        queue.append(member)
        if mpi_root is None:
            mpi_library = next((Path(v) for k, v in copied.items()
                                if k.startswith("libmpi.so")), None)
            if mpi_library and mpi_library.parent.name in ("lib", "lib64"):
                mpi_root = mpi_library.parent.parent
    if mpi_root:
        for name in ("share/openmpi", "share/pmix", "share/prte", "etc"):
            directory = mpi_root / name
            # Never copy a system-wide /etc tree.
            if directory.is_dir() and not (name == "etc" and mpi_root in (Path("/usr"), Path("/"))):
                shutil.copytree(directory, runtime / "mpi" / name, dirs_exist_ok=True)
    # Remove compiler-machine RPATHs. Launchers set the copied library directories.
    for binary in binaries:
        command([patchelf, "--remove-rpath", binary])
    (runtime / "dependencies.json").write_text(json.dumps({
        "libraries": copied, "unavailable_optional_plugins": skipped_plugins,
        "host_dependencies": ["Linux glibc/loader", "NVIDIA driver"],
        "python_environment": str(environment_prefix),
    }, indent=2) + "\n")
    return binaries


def launcher(environment_prefix):
    environment = shlex.quote(str(environment_prefix))
    return """#!/usr/bin/env bash
set -euo pipefail
STAGE="$(cd "$(dirname "$0")" && pwd -P)"
INSTALL="$(cd "$STAGE/../.." && pwd -P)"
export MERCURY_WORK_ROOT="$INSTALL"
export MERCURY_BUILD_ROOT="$INSTALL/runtime/bin"
PYTHON_ENV=@PYTHON_ENV@\nexport MERCURY_PYTHON="$PYTHON_ENV/bin/python"
export MERCURY_MPI_ROOT="$INSTALL/runtime/mpi"
export CUDA_HOME="$INSTALL/runtime/cuda"
export LD_LIBRARY_PATH="$INSTALL/runtime/lib:$PYTHON_ENV/lib"
export PATH="$PYTHON_ENV/bin:/usr/local/bin:/usr/bin:/bin"
unset PYTHONHOME PYTHONPATH
source "$INSTALL/runtime/app/tools/environment.sh"
mercury_prepare_environment
exec "$MERCURY_PYTHON" -B "$INSTALL/runtime/app/mercury_case.py" run "$STAGE" "$@"
""".replace("@PYTHON_ENV@", environment)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Reuse a prepared Python environment; build once, then create multiple cases.")
    parser.add_argument("destination", nargs="?", default=str(PROJECT / "run"))
    parser.add_argument("model", nargs="?", choices=sorted(MODELS),
                        help="one model per case directory; default: the installed one, else Mercury")
    parser.add_argument("--env-path", type=Path,
                        help="reuse this Conda/venv prefix; default: selected Python environment (previous choice on reinstall)")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--skip-build", action="store_true", help="require an existing source/build")
    group.add_argument("--rebuild", action="store_true", help="update source/build before installation")
    args = parser.parse_args(argv)
    if sys.version_info < (3, 10):
        raise ValueError("Python >= 3.10 is required to run this installer")
    if sys.platform != "linux":
        raise ValueError("This CUDA installer supports Linux and Windows via WSL2")
    destination = Path(args.destination).expanduser().resolve()
    if destination == PROJECT or destination.is_relative_to(BUILD) or PROJECT.is_relative_to(destination):
        raise ValueError("Choose a separate runtime directory, such as <source>/run")
    if args.env_path:
        args.env_path = args.env_path.expanduser().resolve()
    previous = destination / "installation.json"
    installed = json.loads(previous.read_text()).get("model", "Mercury") if previous.is_file() else None
    model = args.model or installed or "Mercury"
    if installed and model != installed:
        raise ValueError(f"{destination} holds a {installed} case; install {model} into another directory")
    environment_prefix = select_environment(destination, args)
    runtime = destination / ".runtime"
    for name in ("home", "cache", "mpi", "shm"):
        (runtime / name).mkdir(parents=True, exist_ok=True)
    os.environ.update(MERCURY_WORK_ROOT=str(destination), MERCURY_BUILD_ROOT=str(BUILD),
                      TMPDIR=str(runtime), TMP=str(runtime), TEMP=str(runtime),
                      HOME=str(runtime / "home"), XDG_CACHE_HOME=str(runtime / "cache"),
                      PYTHONDONTWRITEBYTECODE="1")
    kind, python, patchelf = reuse_environment(destination, environment_prefix)
    built = all((BUILD / x).is_file() for x in (*ALL_BINARIES, "cuda-home.txt", "mpi-home.txt"))
    if args.rebuild or not built:
        if args.skip_build:
            raise ValueError(f"Missing build files in {BUILD}; run bash tools/build.sh first")
        command(["bash", PROJECT / "tools/build.sh"])
    else:
        print(f"Reusing {BUILD}; no compilation. Use --rebuild after changing source.", flush=True)
    binaries = bundle_native(destination, patchelf, environment_prefix, model)
    app = destination / "runtime/app"
    headers = sorted({h for spec in MODELS.values() for h in spec["headers"]})
    for name in ("mercury_case.py", "mercury_gpu.py", "tools/environment.sh", *headers):
        copy(PROJECT / name, app / name)
    for file in (PROJECT / "mercury_workflow").glob("*.py"):
        copy(file, app / "mercury_workflow" / file.name)
    case = destination / "CASE"
    template = PROJECT / "case_template" / model
    for source in template.rglob("*"):
        if source.is_file():
            target = case / source.relative_to(template)
            if not target.exists():
                copy(source, target)
    stages = MODELS[model]["stages"]
    for folder, (_, program) in stages.items():
        for name in (program, "run.sh"):
            target = case / folder / name
            target.write_text(launcher(environment_prefix))
            target.chmod(0o755)
    check_env = os.environ.copy()
    check_env["LD_LIBRARY_PATH"] = ":".join(str(x) for x in (
        destination / "runtime/lib", environment_prefix / "lib"))
    for binary in binaries:
        output = subprocess.check_output(["ldd", str(binary)], env=check_env, text=True)
        if "not found" in output:
            raise ValueError(f"Installed dependency check failed for {binary}:\n{output}")
        for line in output.splitlines():
            match = re.match(r"\s*(\S+)\s+=>\s+(/.+?)\s+\(0x[0-9a-fA-F]+\)", line)
            if match and not HOST_LIBS.match(match[1]):
                if not any(Path(match[2]).resolve().is_relative_to(p) for p in (destination, environment_prefix)):
                    raise ValueError(f"Installed dependency escaped its prefix: {line.strip()}")
    (destination / "installation.json").write_text(json.dumps({
        "project": str(PROJECT), "source_build": str(BUILD), "model": model,
        "case": str(case), "build": str(destination / "runtime/bin"), "runtime_build": "runtime/bin",
        "python": str(python), "python_environment": kind,
        "environment_prefix": str(environment_prefix), "python_environment_mode": "existing",
        "installed_at": datetime.now(timezone.utc).isoformat(),
        "backend": "single GPU CUDA float64", "work_root": str(destination),
        "runtime": str(runtime), "independent_of_source": not environment_prefix.is_relative_to(PROJECT),
    }, indent=2) + "\n")
    run_stage = next(name for name in stages if name.startswith("02_"))
    command([case / run_stage / MODELS[model]["program"], "--dry-run"], stdout=subprocess.DEVNULL)
    print(f"\nInstalled {model} {case}\nPython environment: reused/{kind} ({python})\n"
          "No simulation started. Begin with:\n"
          f"cd {case / '01_Meshgen'}\n./mpcns_pre", flush=True)
