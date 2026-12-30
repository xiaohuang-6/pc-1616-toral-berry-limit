"""Deterministic SHA-256 manifest builder and verifier for PC-1616."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as C  # noqa: E402

SKIP_DIRS = {".git", "__pycache__"}
SKIP_FILES = {"manifest.json"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files(root: Path) -> list[Path]:
    out: list[Path] = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root)
        if any(part in SKIP_DIRS for part in rel.parts):
            continue
        if rel.name in SKIP_FILES or rel.suffix == ".pyc" or rel.name == "crosscheck_bin":
            continue
        out.append(p)
    return out


def build(root: Path) -> dict[str, object]:
    files = {}
    for p in collect_files(root):
        rel = p.relative_to(root).as_posix()
        files[rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
    manifest = {"schema": "pc-manifest/1", "file_count": len(files), "files": files}
    C.write_json(root / "manifest.json", manifest)
    return manifest


def verify(root: Path) -> int:
    mpath = root / "manifest.json"
    C.require(mpath.exists(), "manifest.json missing")
    data = json.loads(mpath.read_text(encoding="utf-8"))
    expected = data["files"]
    actual_paths = {p.relative_to(root).as_posix(): p for p in collect_files(root)}
    extra = sorted(set(actual_paths) - set(expected))
    missing = sorted(set(expected) - set(actual_paths))
    C.require(not extra, f"Untracked files not in manifest: {extra}")
    C.require(not missing, f"Files missing from disk: {missing}")
    for rel, meta in sorted(expected.items()):
        p = actual_paths[rel]
        got_sha = sha256_file(p)
        got_bytes = p.stat().st_size
        C.require(got_sha == meta["sha256"], f"SHA-256 mismatch on {rel}: {got_sha} != {meta['sha256']}")
        C.require(got_bytes == meta["bytes"], f"Byte-size mismatch on {rel}: {got_bytes} != {meta['bytes']}")
    return len(expected)


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "verify"
    if mode == "build":
        m = build(C.REPO_ROOT)
        print(f"MANIFEST BUILT: {m['file_count']} files")
    elif mode == "verify":
        n = verify(C.REPO_ROOT)
        print(f"MANIFEST VERIFIED: {n} files")
    else:
        raise SystemExit(f"Unknown mode: {mode}")


if __name__ == "__main__":
    main()
