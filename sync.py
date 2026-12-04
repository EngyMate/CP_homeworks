"""Two-way sync between outside folders and folders in your Git repo."""
import configparser
import hashlib
import json
import re
import shutil
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CONFIG = HERE / "sync_paths.ini"     # your local paths (add to .gitignore)
STATE = HERE / ".sync_state.json"    # what both sides looked like last sync
BACKUP = HERE / ".sync_backup"       # copies of overwritten or deleted files
SKIP = {".git", "__pycache__", ".sync_state.json", ".sync_backup",
        "sync_paths.ini"}
TEMPLATE = """# One section per folder pair. Each section needs a unique name.
# No quotes needed. A relative path starts from the folder containing sync.py.
[shared]
outside =
inside = shared
"""


def load_pairs():
    """Read every folder pair from the config file."""
    if not CONFIG.exists():
        CONFIG.write_text(TEMPLATE, encoding="utf-8")
        sys.exit(f"Created {CONFIG}. Fill in the paths and run again.")
    parser = configparser.ConfigParser(interpolation=None)
    parser.read(CONFIG, encoding="utf-8-sig")
    pairs, used = [], []
    for name in parser.sections():
        paths = []
        for key in ("outside", "inside"):
            value = parser.get(name, key, fallback="").strip().strip("\"'")
            if not value:
                sys.exit(f"Set '{key}' under [{name}] in {CONFIG}")
            path = (HERE / Path(value).expanduser()).resolve()
            for other in used:
                if path == other or path in other.parents or other in path.parents:
                    sys.exit(f"[{name}] folders overlap: {path} and {other}")
            used.append(path)
            paths.append(path)
        pairs.append((name, *paths))
    if not pairs:
        sys.exit(f"No folder pairs found in {CONFIG}")
    return pairs


def scan(root):
    """Return {relative path: content hash} for every file under root."""
    files = {}
    for p in root.rglob("*"):
        rel = p.relative_to(root)
        if p.is_file() and not SKIP.intersection(rel.parts):
            files[rel.as_posix()] = hashlib.sha256(p.read_bytes()).hexdigest()
    return files


def apply(src_root, dst_root, rel, side, stamp):
    """Make dst match src for one file (copy, or delete if src is gone)."""
    src, dst = src_root / rel, dst_root / rel
    if dst.exists():
        saved = BACKUP / stamp / side / rel
        saved.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(dst, saved)
    if src.exists():
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        print(f"copied  -> {side}: {rel}")
    else:
        dst.unlink()
        print(f"deleted in {side}: {rel}")


def sync_pair(name, outside, inside, state, stamp):
    """Sync one folder pair. Return True if it finished without problems."""
    print(f"[{name}]")
    paths = [str(outside), str(inside)]
    saved = state.get(name, {})
    # New or changed paths start fresh, so old history can't cause deletions
    first_run = saved.get("paths") != paths
    if not outside.is_dir():
        print(f"SKIPPED, folder not found: {outside}")
        return False
    if first_run:
        inside.mkdir(parents=True, exist_ok=True)
    elif not inside.is_dir():
        print(f"SKIPPED, folder not found: {inside}")
        return False

    base = {} if first_run else saved["files"]
    out, ins = scan(outside), scan(inside)
    if base and (not out or not ins):
        print("SKIPPED, one folder is empty. If this is intended, remove "
              f"the \"{name}\" entry from {STATE.name}.")
        return False

    backup = f"{stamp}/{re.sub(r'[^A-Za-z0-9_-]', '_', name)}"
    new_files, conflicts = {}, []
    for rel in sorted(set(base) | set(out) | set(ins)):
        o, i, b = out.get(rel), ins.get(rel), base.get(rel)
        if o == i:                      # already the same
            result = o
        elif o == b:                    # only the repo side changed
            apply(inside, outside, rel, "outside", backup)
            result = i
        elif i == b:                    # only the outside side changed
            apply(outside, inside, rel, "repo", backup)
            result = o
        else:                           # both changed: don't guess
            conflicts.append(rel)
            result = b
        if result:
            new_files[rel] = result

    state[name] = {"paths": paths, "files": new_files}
    STATE.write_text(json.dumps(state, indent=2))
    for rel in conflicts:
        print(f"CONFLICT (differs on both sides, not touched): {rel}")
    return not conflicts


def main():
    pairs = load_pairs()
    state = json.loads(STATE.read_text()) if STATE.exists() else {}
    stamp = time.strftime("%Y%m%d-%H%M%S")
    results = [sync_pair(*pair, state, stamp) for pair in pairs]
    if all(results):
        print("Sync finished.")
    else:
        sys.exit("Sync finished with problems, see messages above.")


if __name__ == "__main__":
    main()
