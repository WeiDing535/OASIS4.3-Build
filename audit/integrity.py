"""Offline inventory for a stationary workspace."""
import hashlib
import json
import os
from pathlib import Path
import stat
import sys
from datetime import datetime, timezone


def check_partition(universe, work, holdout, feedback):
    groups = []
    for values in (universe, work, holdout, feedback):
        items = list(values)
        ids = set(items)
        if len(ids) != len(items):
            raise ValueError("duplicate IDs")
        groups.append(ids)
    full, train, test, used = groups
    if not train or not test or train & test or train | test != full:
        raise ValueError("invalid partition")
    if not used <= train:
        raise ValueError("feedback contains non-work IDs")
    return tuple(map(len, groups))


def inventory(root):
    records = {}

    def visit(folder):
        for path in sorted(folder.iterdir()):
            if path == root / "audit":
                continue
            name = path.relative_to(root).as_posix()
            mode = path.lstat().st_mode
            if stat.S_ISLNK(mode):
                records[name] = {"link": os.readlink(path)}
            elif stat.S_ISDIR(mode):
                records[name] = {"directory": True}
                visit(path)
            elif stat.S_ISREG(mode):
                digest = hashlib.sha256()
                with path.open("rb") as stream:
                    for block in iter(lambda: stream.read(1 << 20), b""):
                        digest.update(block)
                records[name] = {"sha256": digest.hexdigest()}
            else:
                raise ValueError(f"unsupported file type at {name}")
    visit(root)
    return records


def unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate JSON key")
    return result


def run(action, folder):
    manifest = folder / "baseline.json"
    current = inventory(folder.parent)
    if action == "snapshot":
        with manifest.open("x") as stream:
            json.dump(current, stream, indent=2, sort_keys=True)
            stream.write("\n")
        return 0, {"entries": len(current)}
    if action != "check":
        raise ValueError("expected snapshot or check")
    if not stat.S_ISREG(manifest.lstat().st_mode):
        raise ValueError("expected regular manifest")
    old = json.loads(manifest.read_text(), object_pairs_hook=unique)
    if not isinstance(old, dict):
        raise ValueError("invalid manifest")
    diff = {"added": sorted(current.keys() - old.keys()),
            "missing": sorted(old.keys() - current.keys()),
            "changed": sorted(k for k in old.keys() & current.keys()
                              if old[k] != current[k])}
    return int(any(diff.values())), diff


if __name__ == "__main__":
    action = sys.argv[1] if len(sys.argv) == 2 else ""
    try:
        code, details = run(action, Path(__file__).resolve().parent)
    except (OSError, ValueError) as error:
        code, details = 2, {"error": str(error)}
    print(json.dumps(dict(time=datetime.now(timezone.utc).isoformat(),
                          action=action, exit_code=code, details=details)))
    sys.exit(code)
