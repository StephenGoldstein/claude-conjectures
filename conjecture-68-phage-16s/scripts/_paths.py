"""Shared portable path, binary, and zstd helpers for Conjecture #68 scripts.

Checks the archived repository `data/` directory first, then the cache directory
specified by `C68_CACHE` (defaulting to `<conjecture>/cache`).
"""
from contextlib import contextmanager
import io
import os
import shutil
import subprocess

SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
CONJ_DIR = os.path.dirname(SCRIPTS_DIR)
DATA_DIR = os.path.join(CONJ_DIR, "data")
DEFAULT_CACHE = os.path.join(CONJ_DIR, "cache")


def get_cache_dir() -> str:
    return os.environ.get("C68_CACHE") or DEFAULT_CACHE


def resolve_file(filename: str) -> str:
    """Return path to `filename` in data/ first, then C68_CACHE / cache/."""
    for d in (DATA_DIR, get_cache_dir()):
        p = os.path.join(d, filename)
        if os.path.exists(p):
            return p
    return os.path.join(get_cache_dir(), filename)


def resolve_binary(name: str) -> str:
    """Locate a compiled C scanner in C68_CACHE, cwd, conjecture dir, scripts/, or PATH."""
    candidates = [
        os.path.join(get_cache_dir(), name),
        os.path.abspath(name),
        os.path.join(CONJ_DIR, name),
        os.path.join(SCRIPTS_DIR, name),
    ]
    for p in candidates:
        if os.path.isfile(p) and os.access(p, os.X_OK):
            return p
    found = shutil.which(name)
    if found:
        return found
    raise FileNotFoundError(
        f"Compiled binary '{name}' not found in {get_cache_dir()}, cwd, {CONJ_DIR}, or PATH. "
        f"Compile it first (e.g., clang -O3 conjecture-68-phage-16s/scripts/{name}.c -o {name})."
    )


@contextmanager
def open_zstd_text(source):
    """Open a local .zst path or raw zstd bytes as a text stream (Python 3.10–3.14+).

    Uses stdlib `compression.zstd` on Python 3.14+, falling back to `zstandard`
    if installed, or the `zstd -dc` CLI binary.
    """
    try:
        import compression.zstd as _zstd  # Python 3.14+ (PEP 784)
        inp = io.BytesIO(source) if isinstance(source, (bytes, bytearray)) else source
        with _zstd.open(inp, "rt") as fh:
            yield fh
        return
    except ImportError:
        pass

    try:
        import zstandard as _zstd_pkg  # optional third-party fallback
        dctx = _zstd_pkg.ZstdDecompressor()
        if isinstance(source, (bytes, bytearray)):
            with dctx.stream_reader(io.BytesIO(source)) as reader:
                yield io.TextIOWrapper(reader, encoding="utf-8", errors="replace")
        else:
            with open(source, "rb") as raw, dctx.stream_reader(raw) as reader:
                yield io.TextIOWrapper(reader, encoding="utf-8", errors="replace")
        return
    except ImportError:
        pass

    zstd_bin = shutil.which("zstd")
    if not zstd_bin:
        raise RuntimeError(
            "Decompressing .zst files requires Python 3.14+ (compression.zstd), "
            "the `zstandard` Python package, or the `zstd` CLI on PATH."
        )
    if isinstance(source, (bytes, bytearray)):
        proc = subprocess.Popen(
            [zstd_bin, "-dc"],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        out, err = proc.communicate(bytes(source))
        if proc.returncode != 0:
            raise RuntimeError(f"zstd -dc failed: {err.decode('utf-8', 'replace')}")
        yield io.StringIO(out.decode("utf-8", errors="replace"))
    else:
        proc = subprocess.Popen(
            [zstd_bin, "-dc", str(source)],
            stdout=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1 << 20,
        )
        assert proc.stdout is not None
        try:
            yield proc.stdout
        finally:
            proc.stdout.close()
            proc.wait()
