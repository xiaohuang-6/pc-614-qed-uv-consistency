"""Build deterministic SHA-256 manifest.json for every tracked file in the PC-614 repo."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import REPO_ROOT, enforce_no_optimize, write_json  # noqa: E402

enforce_no_optimize()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def list_repo_files() -> list[Path]:
    # Enumerate deterministically without scanning parent directories
    if (REPO_ROOT / ".git").exists():
        res = subprocess.run(
            ["git", "ls-files"],
            cwd=REPO_ROOT,
            check=True,
            capture_output=True,
            text=True,
        )
        rels = [line.strip() for line in res.stdout.splitlines() if line.strip()]
        # Also include untracked non-ignored files? Only tracked files plus explicit files!
        paths = [REPO_ROOT / r for r in rels if r != "manifest.json" and (REPO_ROOT / r).is_file()]
    else:
        paths = []
        for p in REPO_ROOT.rglob("*"):
            rel = p.relative_to(REPO_ROOT).as_posix()
            if not p.is_file() or rel == "manifest.json" or rel.startswith(".git/") or "__pycache__" in rel or rel.endswith(".pyc"):
                continue
            paths.append(p)
    paths.sort(key=lambda p: p.relative_to(REPO_ROOT).as_posix())
    return paths


def main() -> None:
    files = list_repo_files()
    entries = {}
    for p in files:
        rel = p.relative_to(REPO_ROOT).as_posix()
        entries[rel] = {
            "sha256": sha256_file(p),
            "bytes": p.stat().st_size,
        }
    manifest = {
        "schema": "pc-manifest/1",
        "problem": "PC-614",
        "file_count": len(entries),
        "files": entries,
    }
    write_json(REPO_ROOT / "manifest.json", manifest)
    print(f"MANIFEST BUILT: {len(entries)} files")


if __name__ == "__main__":
    main()
