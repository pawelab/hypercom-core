"""Copy the core's headers into a package and record where they came from

    python tools/vendor.py <dest_dir>            delete dest_dir/*.h, copy include/hypercom/*.h there, write CORE_REF
    python tools/vendor.py --gpu <dest_dir>      delete dest_dir/hypercom/*.h and gpu/*.cuh there, copy the GPU kernels (gpu/*.cuh)
                                                 and keys.h to dest_dir/hypercom/, write dest_dir/CORE_REF (Python only: the
                                                 port's package data, compiled by NVRTC)
    python tools/vendor.py --check [--gpu] <dest_dir>    exit 1 unless dest_dir's files match its CORE_REF; warn when CORE_REF is
                                                         not the core's HEAD (and name the headers that differ from it)

R: dest_dir = HyperCom/src/core; Python: HyperCom-py/csrc/core, and --gpu HyperCom-py/src/hypercom/cuda. The headers land flat in
dest_dir (they include each other by file name); the GPU files keep hypercom/ (they include "hypercom/..."). CORE_REF holds the core
commit (with "+dirty" when the core has uncommitted changes, "none" before its first commit or without git) and the MD5 of each
header (R checks them with tools::md5sum; a guard against edits in the copy, not a security check). A changed header in a package is
changed in the core first, then vendored again.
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
    except FileNotFoundError:
        print("warning: git not found, so the core's commit is recorded as none (install git or put it on PATH)", file=sys.stderr)
        return "none"
    dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all", "--", "include"], check=False, cwd=ROOT, capture_output=True,
                           text=True).stdout.strip()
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


def gpu_files():
    """The GPU set: keys.h and gpu/*.cuh, as paths relative to include/"""
    return [pathlib.Path("hypercom") / "keys.h"] + sorted(pathlib.Path("hypercom") / "gpu" / p.name for p in (SOURCE / "gpu").glob("*.cuh"))


def vendor(dest, gpu=False):
    dest.mkdir(parents=True, exist_ok=True)
    lines = ["commit " + core_commit()]
    if gpu:
        for old in list(dest.glob("hypercom/*.h")) + list(dest.glob("hypercom/gpu/*.cuh")):
            old.unlink()
        files = gpu_files()
        for rel in files:
            (dest / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(SOURCE.parent / rel, dest / rel)
            lines.append(rel.as_posix() + " " + md5_file(dest / rel))
        with open(dest / "CORE_REF", "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(lines) + "\n")
        print("vendored", len(files), "GPU files into", dest, "at", lines[0])
        return
    for old in dest.glob("*.h"):
        old.unlink()
    headers = sorted(SOURCE.glob("*.h"))
    for h in headers:
        shutil.copyfile(h, dest / h.name)
        lines.append(h.name + " " + md5_file(h))
    with open(dest / "CORE_REF", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print("vendored", len(headers), "headers into", dest, "at", lines[0])


def check(dest, gpu=False):
    commit, files = read_ref(dest)
    if gpu:
        present = {p.relative_to(dest).as_posix() for p in list(dest.glob("hypercom/*.h")) + list(dest.glob("hypercom/gpu/*.cuh"))}
    else:
        present = {h.name for h in dest.glob("*.h")}
    bad = sorted(name for name, md5 in files.items() if name not in present or md5_file(dest / name) != md5)
    extra = sorted(present - set(files))
    if bad or extra:
        print("core headers differ from CORE_REF (" + commit + "):", ", ".join(bad + extra), "; re-run tools/vendor.py")
        return 1
    print("core headers match CORE_REF", commit)
    head = core_commit()
    if commit != head:
        core = {rel.as_posix() for rel in gpu_files()} if gpu else {h.name for h in SOURCE.glob("*.h")}
        base = SOURCE.parent if gpu else SOURCE
        stale = sorted(name for name in files if name not in core or md5_file(base / name) != files[name])
        stale += sorted(core - set(files))
        print("warning: CORE_REF is " + commit + ", the core is at " + head + ";",
              ("these headers differ from the core's: " + ", ".join(stale)) if stale else "the headers are the core's",
              "(re-run tools/vendor.py to update CORE_REF)")
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--gpu", action="store_true")
    parser.add_argument("dest")
    args = parser.parse_args()
    dest = pathlib.Path(args.dest)
    if args.check:
        sys.exit(check(dest, args.gpu))
    vendor(dest, args.gpu)


if __name__ == "__main__":
    main()
