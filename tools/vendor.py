"""Copy the core's headers into a package and record where they came from

    python tools/vendor.py <dest_dir>            copy include/hypercom/*.h to dest_dir, write dest_dir/CORE_REF
    python tools/vendor.py --check <dest_dir>    exit 1 unless dest_dir's headers match its CORE_REF

R: dest_dir = HyperCom/src/core; Python: HyperCom-py/csrc/core. CORE_REF holds the core commit (with "+dirty" when the core has
uncommitted changes, "none" before its first commit) and the MD5 of each header (R checks them with tools::md5sum; a guard against
edits in the copy, not a security check). A changed header in a package is changed in the core first, then vendored again.
"""
import argparse
import hashlib
import pathlib
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
SOURCE = ROOT / "include" / "hypercom"


def md5_file(path):
    return hashlib.md5(path.read_bytes()).hexdigest()


def core_commit():
    try:
        head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    except subprocess.CalledProcessError:
        return "none"
    dirty = subprocess.run(["git", "status", "--porcelain", "--", "include"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    return head + ("+dirty" if dirty else "")


def read_ref(dest):
    files = {}
    commit = None
    for line in (dest / "CORE_REF").read_text(encoding="utf-8").splitlines():
        key, value = line.split(" ", 1)
        if key == "commit":
            commit = value
        else:
            files[key] = value
    return commit, files


def vendor(dest):
    dest.mkdir(parents=True, exist_ok=True)
    for old in dest.glob("*.h"):
        old.unlink()
    headers = sorted(SOURCE.glob("*.h"))
    lines = ["commit " + core_commit()]
    for h in headers:
        shutil.copyfile(h, dest / h.name)
        lines.append(h.name + " " + md5_file(h))
    with open(dest / "CORE_REF", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print("vendored", len(headers), "headers into", dest, "at", lines[0])


def check(dest):
    commit, files = read_ref(dest)
    present = {h.name for h in dest.glob("*.h")}
    bad = sorted(name for name, md5 in files.items() if name not in present or md5_file(dest / name) != md5)
    extra = sorted(present - set(files))
    if bad or extra:
        print("core headers differ from CORE_REF (" + commit + "):", ", ".join(bad + extra), "; re-run tools/vendor.py")
        return 1
    print("core headers match CORE_REF", commit)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("dest")
    args = parser.parse_args()
    dest = pathlib.Path(args.dest)
    if args.check:
        sys.exit(check(dest))
    vendor(dest)


if __name__ == "__main__":
    main()
