"""Shared helpers of check/quick.py and check/full.py: file integrity of the package and of data/ (standard library).

integrity(root) returns (ok, lines): every file of the package except SHA256SUMS is listed in SHA256SUMS exactly once
with its SHA-256, nothing listed is missing, nothing unlisted is present, and data/PROVENANCE.json lists exactly the
files in data/ (searched recursively) with their SHA-256. Folders named __pycache__ are ignored and reported.
"""
import hashlib
import json
from pathlib import Path


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def integrity(root):
    root = Path(root)
    problems, ignored = [], []
    sums = root / "SHA256SUMS"
    listed = {}
    if not sums.is_file():
        return False, ["INTEGRITY_FAIL SHA256SUMS missing"]
    for n, line in enumerate(sums.read_text(encoding="utf-8").splitlines(), 1):
        parts = line.split("  ", 1)
        if len(parts) != 2 or len(parts[0]) != 64:
            problems.append(f"line {n} of SHA256SUMS unreadable")
            continue
        digest, name = parts
        if name in listed:
            problems.append("listed twice: " + name)
        listed[name] = digest
    present = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        if "__pycache__" in p.relative_to(root).parts:
            ignored.append(rel)
            continue
        if rel != "SHA256SUMS":
            present.append(rel)
    for rel in present:
        if rel not in listed:
            problems.append("unlisted file " + rel)
        elif sha256(root / rel) != listed[rel]:
            problems.append("digest mismatch " + rel)
    for rel in listed:
        if rel not in present:
            problems.append("missing file " + rel)
    prov_path = root / "data" / "PROVENANCE.json"
    if prov_path.is_file():
        prov = json.loads(prov_path.read_bytes())
        named = sorted(e["file"] for e in prov.get("files", []))
        actual = sorted(p.relative_to(root).as_posix() for p in (root / "data").rglob("*")
                        if p.is_file() and p.name != "PROVENANCE.json"
                        and "__pycache__" not in p.relative_to(root).parts)
        if named != actual:
            problems.append("data/PROVENANCE.json does not list exactly the files in data/")
        for e in prov.get("files", []):
            f = root / e["file"]
            if f.is_file() and sha256(f) != e["sha256"]:
                problems.append("provenance digest mismatch " + e["file"])
    else:
        problems.append("data/PROVENANCE.json missing")
    lines = []
    if problems:
        lines.append(f"INTEGRITY_FAIL {len(listed)} files listed; {len(problems)} problems")
        lines.extend("  " + p for p in problems[:20])
    else:
        lines.append(f"INTEGRITY_OK {len(present)} files")
    if ignored:
        lines.append(f"  ignored {len(ignored)} files under __pycache__ (run Python with -B)")
    return not problems, lines
