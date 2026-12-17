"""Read the CPU project's flat config.yml and typed text parameter format."""
from pathlib import Path
import math
import shlex

PATH_KEYS = {"geometry_dir", "output_dir", "init_fields", "coarse_dir",
             "coarse_fields", "cost_profile", "restart_checkpoint"}
# File parameters that are part of the physics: resolved like paths, but still handed to the native adapter.
MODEL_FILE_KEYS = {"Crustal_Dipoles_File", "sw_wave_table", "lunar_crustal_file"}
CONTROL_KEYS = PATH_KEYS | {
    "output_times_s", "max_Time_s",
    "task", "nproc", "proc_num", "device", "max_Time", "max_Nstep", "log_every",
    "output_step", "restart_step", "write_vtk", "write_fields", "write_profile",
    "mpi_launcher", "mpi_args",
}


def _unquote(value):
    if len(value) >= 2 and value[0] == value[-1] and value[0] in "'\"":
        return value[1:-1]
    return value


def load_config(path, overrides=()):
    """Later txt files win, then yml entries, then command-line key=value."""
    path = Path(path).resolve()
    own, settings, sources = {}, [], {}
    for lineno, line in enumerate(path.read_text().splitlines(), 1):
        lexer = shlex.shlex(line, posix=True)
        lexer.whitespace_split = True
        lexer.commenters = "#"
        tokens = list(lexer)
        if not tokens or tokens == ["---"]:
            continue
        # Retain quoted multi-word values and empty strings.
        key, sep, _ = line.partition(":")
        if not sep or not key.strip() or key[:1].isspace():
            raise ValueError(f"{path}:{lineno}: expected flat key: value")
        value = " ".join(tokens)
        _, sep, value = value.partition(":")
        if not sep:
            raise ValueError(f"{path}:{lineno}: expected key: value")
        key, value = key.strip(), value.strip()
        if key == "settings":
            if not value.startswith("[") or not value.endswith("]"):
                raise ValueError(f"{path}:{lineno}: settings must be [a.txt, b.txt]")
            # shlex has removed quotes; CPU templates use paths without commas.
            settings = [_unquote(x.strip()) for x in value[1:-1].split(",") if x.strip()]
        else:
            own[key] = _unquote(value)
            sources[key] = f"{path}:{lineno}"

    values, provenance = {}, {}
    for name in settings:
        file = (path.parent / name).resolve()
        block = False
        for lineno, line in enumerate(file.read_text().splitlines(), 1):
            if "/*" in line:
                block = True
            if block:
                if "*/" in line:
                    block = False
                continue
            line = line.split("//", 1)[0].strip()
            if not line:
                continue
            parts = line.split(None, 2)
            if parts[0] in {"int", "double", "bool", "string"}:
                if len(parts) != 3:
                    raise ValueError(f"{file}:{lineno}: expected type name value")
                _, key, value = parts
            else:
                key, _, value = line.partition(" ")
            values[key] = _unquote(value.strip())
            provenance[key] = f"{file}:{lineno}"
    values.update(own)
    provenance.update(sources)
    for arg in overrides:
        key, sep, value = arg.partition("=")
        if not sep or not key.strip():
            raise ValueError(f"Expected key=value, received {arg!r}")
        values[key.strip()] = _unquote(value.strip())
        provenance[key.strip()] = "command line"
    for key in PATH_KEYS | MODEL_FILE_KEYS:
        if values.get(key):
            values[key] = str((path.parent / values[key]).expanduser().resolve())
    return values, provenance


def number(values, key, default=None, *, integer=False, minimum=None):
    value = float(values.get(key, default))
    if not math.isfinite(value) or (integer and not value.is_integer()):
        raise ValueError(f"{key} must be a finite {'integer' if integer else 'number'}")
    if minimum is not None and value < minimum:
        raise ValueError(f"{key} must be >= {minimum}")
    return int(value) if integer else value


def boolean(values, key, default=False):
    value = str(values.get(key, int(default))).lower()
    if value not in {"0", "1", "false", "true", "no", "yes"}:
        raise ValueError(f"{key} must be 0/1 or false/true")
    return value in {"1", "true", "yes"}
