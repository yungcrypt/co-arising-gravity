"""Prepare a single-request GitHub Git Tree payload for the Buddha's Void workspace.

Builds a clean JSON payload for:
  gh api -X POST repos/yungcrypt/buddhas-void-research/git/trees --input <output.json>

Usage:
    ./scripts/run.sh scripts/push_to_github.py /tmp/bv_tree_payload.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]

SKIP_EXTS = {
    ".tar.gz", ".gz", ".pdf", ".eps", ".ps", ".png", ".jpg", ".jpeg",
    ".pyc", ".pyo", ".tmp", ".aux", ".log", ".bbl", ".blg", ".sty", ".cls", ".bst",
}
SKIP_PREFIXES = (
    "data/reproducibility/raw/xcop/eckert2019/",
    "data/reproducibility/raw/udg/iodice2020/",
    "data/reproducibility/raw/udg/gannon2022/",
    ".git/",
    "__pycache__/",
    ".venv/",
    "venv/",
)


def should_include(rel_path: str) -> bool:
    for pref in SKIP_PREFIXES:
        if rel_path.startswith(pref):
            return False
    lower = rel_path.lower()
    for ext in SKIP_EXTS:
        if lower.endswith(ext):
            return False
    if "/__pycache__/" in rel_path or rel_path.endswith(".DS_Store"):
        return False
    return True


def main() -> None:
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/tmp/bv_tree_payload.json")
    tree_entries = []
    total_bytes = 0

    for p in sorted(WORKSPACE_ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(WORKSPACE_ROOT).as_posix()
        if not should_include(rel):
            continue
        try:
            text = p.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            text = p.read_text(encoding="latin-1")
        total_bytes += len(text.encode("utf-8"))
        mode = "100755" if rel.endswith(".sh") else "100644"
        tree_entries.append(
            {
                "path": rel,
                "mode": mode,
                "type": "blob",
                "content": text,
            }
        )

    out_path.write_text(json.dumps({"tree": tree_entries}), encoding="utf-8")
    print(f"Built tree payload: {len(tree_entries)} files ({total_bytes / 1024:.1f} KB) -> {out_path}")


if __name__ == "__main__":
    main()
