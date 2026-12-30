#!/usr/bin/env python3
"""Hygiene, manifest, math-balance, and leak-scan gate checker for PC-2305."""

import os
import sys

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

import argparse
import hashlib
import json
import re
from pathlib import Path

from tamper_tests import check_balanced_math


LEAK_PATTERNS = [
    r"/global/homes/",
    r"/pscratch/",
    r"/global/cfs/",
    r"\bxhuang6\b",
    r"\blogin0\d\b",
    r"alumni\.emory\.edu",
    r"AKIA[0-9A-Z]{16}",
    r"ghp_[A-Za-z0-9]{30,}",
    r"sk-[A-Za-z0-9]{20,}",
]

FORBIDDEN_EXTS = {".pdf", ".tex", ".aux", ".bbl", ".blg", ".pyc", ".pyo", ".o"}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def iter_repo_files(repo: Path):
    for root, dirs, files in os.walk(repo):
        dirs[:] = sorted(d for d in dirs if d != ".git")
        for name in sorted(files):
            yield Path(root) / name


def build_manifest(repo: Path):
    entries = {}
    for p in iter_repo_files(repo):
        rel = p.relative_to(repo).as_posix()
        if rel in ("manifest.json", "SHA256SUMS", "verify_cpp"):
            continue
        entries[rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
    manifest = {"problem": "PC-2305", "file_count": len(entries), "files": entries}
    (repo / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    sums = [f"{meta['sha256']}  {rel}" for rel, meta in sorted(entries.items())]
    (repo / "SHA256SUMS").write_text("\n".join(sums) + "\n", encoding="utf-8")
    return manifest


def check_repo(repo: Path):
    pyc_count = 0
    pycache_count = 0
    forbidden = []
    leak_hits = []
    math_bad = []

    for root, dirs, files in os.walk(repo):
        if ".git" in dirs:
            dirs.remove(".git")
        for d in dirs:
            if d == "__pycache__":
                pycache_count += 1
        for name in files:
            p = Path(root) / name
            rel = p.relative_to(repo).as_posix()
            if p.suffix.lower() in (".pyc", ".pyo"):
                pyc_count += 1
            if p.suffix.lower() in FORBIDDEN_EXTS:
                forbidden.append(rel)
            if p.name == "verify_cpp":
                continue
            if p.suffix.lower() in (".md", ".py", ".cpp", ".json", ".jsonl", ".sbatch", ".txt", ".gitignore") or p.name in ("SHA256SUMS", "LICENSE"):
                text = p.read_text(encoding="utf-8", errors="replace")
                if rel != "check_gates.py":
                    for pat in LEAK_PATTERNS:
                        if re.search(pat, text):
                            leak_hits.append({"file": rel, "pattern": pat})
                if p.suffix.lower() == ".md":
                    if not check_balanced_math(text):
                        math_bad.append(rel)

    manifest_path = repo / "manifest.json"
    manifest_ok = False
    if manifest_path.exists():
        m = json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest_ok = True
        for rel, meta in m["files"].items():
            fp = repo / rel
            if not fp.exists() or sha256_file(fp) != meta["sha256"]:
                manifest_ok = False
                break

    print(f"PYC_COUNT={pyc_count} PYCACHE_COUNT={pycache_count} LEAK_HITS={len(leak_hits)} "
          f"FORBIDDEN={len(forbidden)} MATH_BAD={len(math_bad)} MANIFEST_OK={manifest_ok}")
    if leak_hits:
        print("LEAKS:", leak_hits)
    if forbidden:
        print("FORBIDDEN:", forbidden)
    if math_bad:
        print("MATH_BAD:", math_bad)
    ok = (pyc_count == 0 and pycache_count == 0 and len(leak_hits) == 0 and len(forbidden) == 0 and len(math_bad) == 0 and manifest_ok)
    if not ok:
        sys.exit(1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write-manifest", action="store_true")
    parser.add_argument("--repo", default=".")
    args = parser.parse_args()
    repo = Path(args.repo).resolve()
    if args.write_manifest:
        m = build_manifest(repo)
        print(f"Wrote manifest.json ({m['file_count']} files) and SHA256SUMS")
    check_repo(repo)


if __name__ == "__main__":
    main()
