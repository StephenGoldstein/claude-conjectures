#!/usr/bin/env python3
"""
Engineering and reproducibility verifier for claude-conjectures audits.

Checks:
1. Strict RFC 8259 JSON in results/*.json (rejects NaN, Infinity, -Infinity).
2. Zero hardcoded personal paths (/Users/, /home/) in scripts/, results/, README.md, METHODS.md, explainer.html.
3. Zero broken local Markdown/HTML links and image references.
4. Valid JS syntax in explainer.html (<script> block) via `node --check` (if node is available).
5. Zero stray build/OS artifacts (__pycache__, .DS_Store, *.pyc).
6. METHODS.md script count & make_figures.py / scripts/*.py LOC parity (advisory warning on older audits, error if --strict).
7. Single cache env-var consistency warning (flags mixed C<NN>_CACHE and C<NN>_CACHE_DIR).

Usage:
  python3 scripts/verify_audit.py conjecture-278-bacterial-zdna-za
  python3 scripts/verify_audit.py --all
"""
from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from urllib.parse import unquote

PERSONAL_PATH_RE = re.compile(r"(/Users/[A-Za-z0-9._-]+|/home/[A-Za-z0-9._-]+)")
MD_LINK_RE = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
HTML_REF_RE = re.compile(r'(?:src|href)=["\']([^"\']+)["\']')
LOC_TABLE_RE = re.compile(r"`(scripts/[A-Za-z0-9_.-]+)`\s*\|\s*[^|]*\(\s*([0-9,]+)\s*\)")


def _check_local_target(base_dir: Path, raw: str, src_name: str, errors: list[str]) -> None:
    target = raw.strip().split()[0]
    if target.startswith(("http://", "https://", "mailto:", "#", "data:", "javascript:")):
        return
    clean = unquote(target.split("#", 1)[0].split("?", 1)[0])
    if not clean:
        return
    p = (base_dir / clean).resolve()
    if not p.exists():
        errors.append(f"{src_name}: broken local reference -> {target}")


def verify_dir(conj_dir: Path, strict: bool = False) -> int:
    errors: list[str] = []
    warnings: list[str] = []

    # 1. Strict RFC 8259 JSON + personal paths
    res_dir = conj_dir / "results"
    if res_dir.is_dir():
        for jp in sorted(res_dir.glob("*.json")):
            txt = jp.read_text(encoding="utf-8", errors="replace")
            try:
                json.loads(
                    txt,
                    parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant {c}")),
                )
            except Exception as exc:
                errors.append(f"results/{jp.name}: invalid strict JSON ({exc})")
            if PERSONAL_PATH_RE.search(txt):
                errors.append(f"results/{jp.name}: contains hardcoded personal path")

    # 2. Scripts: personal paths + cache env var consistency
    scripts_dir = conj_dir / "scripts"
    cache_vars: set[str] = set()
    actual_py_locs: dict[str, int] = {}
    if scripts_dir.is_dir():
        for sp in sorted(scripts_dir.iterdir()):
            if sp.name == "__pycache__" or sp.suffix in {".pyc", ".pyo"}:
                errors.append(f"scripts/{sp.name}: stray bytecode artifact")
                continue
            if not sp.is_file() or sp.suffix not in {".py", ".sh", ".c"}:
                continue
            txt = sp.read_text(encoding="utf-8", errors="replace")
            if PERSONAL_PATH_RE.search(txt):
                errors.append(f"scripts/{sp.name}: contains hardcoded personal path")
            if sp.suffix == ".py":
                actual_py_locs[f"scripts/{sp.name}"] = len(txt.splitlines())
            for m in re.findall(r"\bC\d+_CACHE(?:_DIR)?\b", txt):
                cache_vars.add(m)

    if len(cache_vars) > 1:
        msg = f"scripts/: inconsistent cache env vars {sorted(cache_vars)} (prefer single C<NN>_CACHE)"
        (errors if strict else warnings).append(msg)

    # 3. Markdown & HTML: personal paths + local links
    for md_name in ("README.md", "METHODS.md"):
        mp = conj_dir / md_name
        if not mp.exists():
            errors.append(f"{md_name}: missing")
            continue
        txt = mp.read_text(encoding="utf-8")
        if PERSONAL_PATH_RE.search(txt):
            errors.append(f"{md_name}: contains hardcoded personal path")
        # Ignore links inside fenced code blocks and inline code spans
        no_code = re.sub(r"```.*?```", "", txt, flags=re.S)
        no_code = re.sub(r"`[^`\n]+`", "", no_code)
        for m in MD_LINK_RE.finditer(no_code):
            _check_local_target(conj_dir, m.group(1), md_name, errors)

    exp = conj_dir / "explainer.html"
    if exp.exists():
        txt = exp.read_text(encoding="utf-8")
        if PERSONAL_PATH_RE.search(txt):
            errors.append("explainer.html: contains hardcoded personal path")
        for m in HTML_REF_RE.finditer(txt):
            _check_local_target(conj_dir, m.group(1), "explainer.html", errors)
        # 4. JS syntax check
        scripts = re.findall(r"<script[^>]*>(.*?)</script>", txt, flags=re.S | re.I)
        if scripts and shutil.which("node"):
            for idx, js in enumerate(scripts, 1):
                if not js.strip():
                    continue
                with tempfile.NamedTemporaryFile("w", suffix=".js", delete=False, encoding="utf-8") as tf:
                    tf.write(js)
                    tmp_js = Path(tf.name)
                try:
                    proc = subprocess.run(["node", "--check", str(tmp_js)], capture_output=True, text=True)
                    if proc.returncode != 0:
                        errors.append(f"explainer.html script#{idx}: JS syntax error: {proc.stderr.strip()}")
                finally:
                    tmp_js.unlink(missing_ok=True)

    # 5. Stray OS artifacts anywhere in folder
    for p in conj_dir.rglob(".DS_Store"):
        errors.append(f"stray OS artifact: {p.relative_to(conj_dir)}")

    # 6. METHODS.md LOC manifest parity
    methods = conj_dir / "METHODS.md"
    if methods.exists() and actual_py_locs:
        mtxt = methods.read_text(encoding="utf-8")
        listed_locs = {m.group(1): int(m.group(2).replace(",", "")) for m in LOC_TABLE_RE.finditer(mtxt)}
        for rel, loc in sorted(actual_py_locs.items()):
            if rel not in listed_locs:
                (errors if strict else warnings).append(f"METHODS.md: {rel} ({loc} LOC) missing from manifest table")
            elif listed_locs[rel] != loc:
                (errors if strict else warnings).append(
                    f"METHODS.md: {rel} listed as {listed_locs[rel]} LOC, actual is {loc}"
                )

    print(f"=== Verify audit: {conj_dir.name} ===")
    for w in warnings:
        print(f"  WARN: {w}")
    for e in errors:
        print(f"  FAIL: {e}")
    if not errors and not warnings:
        print("  PASS: all engineering & reproducibility checks passed")
    elif not errors:
        print(f"  PASS WITH {len(warnings)} WARNING(S)")
    return 1 if errors else 0


def main() -> int:
    args = sys.argv[1:]
    strict = "--strict" in args
    args = [a for a in args if a != "--strict"]
    repo_root = Path(__file__).resolve().parent.parent
    if "--all" in args:
        targets = sorted(p for p in repo_root.glob("conjecture-*") if p.is_dir())
    elif args:
        targets = [Path(a).resolve() for a in args]
    else:
        print("Usage: verify_audit.py [--strict] (--all | <conjecture-dir> [...])", file=sys.stderr)
        return 2
    rc = 0
    for t in targets:
        if not t.is_dir():
            print(f"Not a directory: {t}", file=sys.stderr)
            return 2
        rc = max(rc, verify_dir(t, strict=strict))
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
