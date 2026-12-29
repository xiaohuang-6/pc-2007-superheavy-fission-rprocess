#!/usr/bin/env python3
"""SHA-256 manifest builder and verifier for PC-2007 repository."""

import hashlib
import json
import os
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    raise SystemExit("REFUSED: verification must not run with -O or PYTHONOPTIMIZE")

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "manifest.json"
EXCLUDE_FILES = {"manifest.json", "check_output.txt", "src/rprocess_fission_solver", "src/nuclide_rprocess_solver"}
EXCLUDE_DIRS = {".git", "__pycache__"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files():
    out = {}
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = sorted(d for d in dirnames if d not in EXCLUDE_DIRS)
        for fn in sorted(filenames):
            if fn.endswith((".pyc", ".pyo")):
                raise SystemExit(f"FORBIDDEN_BYTECODE: {fn}")
            full = Path(dirpath) / fn
            rel = full.relative_to(ROOT).as_posix()
            if rel in EXCLUDE_FILES:
                continue
            out[rel] = {"bytes": full.stat().st_size, "sha256": sha256_file(full)}
    return dict(sorted(out.items()))


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "--verify"
    files = collect_files()
    if mode == "--build":
        doc = {"schema": "pc2007-manifest/1", "file_count": len(files), "files": files}
        MANIFEST.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
        print(f"MANIFEST_BUILT files={len(files)}")
    elif mode == "--verify":
        if not MANIFEST.exists():
            raise SystemExit("MANIFEST_MISSING")
        doc = json.loads(MANIFEST.read_text(encoding="utf-8"))
        expected = doc.get("files", {})
        if set(files.keys()) != set(expected.keys()):
            missing = sorted(set(expected) - set(files))
            extra = sorted(set(files) - set(expected))
            raise SystemExit(f"MANIFEST_KEYS_MISMATCH missing={missing} extra={extra}")
        for rel, meta in expected.items():
            if files[rel]["sha256"] != meta["sha256"] or files[rel]["bytes"] != meta["bytes"]:
                raise SystemExit(f"MANIFEST_HASH_MISMATCH: {rel}")
        print(f"MANIFEST_OK={len(files)}/{len(files)}")
    else:
        raise SystemExit(f"Unknown mode: {mode}")


if __name__ == "__main__":
    main()
