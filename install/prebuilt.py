# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Pack or unpack the programs that install.sh otherwise builds with a compiler.

    python prebuilt.py pack FOLDER      from the active environment into FOLDER
    python prebuilt.py unpack FOLDER    from FOLDER into the active environment

FOLDER is prebuilt/osx-arm64 here, for Apple Silicon. It holds programs.tar.xz (IRAF,
xgterm, RVSAO and SNID) and PyRAF as a wheel, which install.sh lets pip find.
Without the folder, install.sh builds everything from source.

To renew it, make an environment without the folder, activate it, and pack.
"""
import io
import os
import subprocess
import sys
import tarfile
from pathlib import Path

PREFIX = os.environ["CONDA_PREFIX"]
MARK = b"@CONDA_PREFIX@"      # stands for the folder of the environment in text files


def is_text(data):
    return b"\0" not in data


def our_files(env):
    """The files and folders in the environment that the scripts here have built."""
    yield from (env / "lib/iraf", env / "libexec/xgterm", env / "share/xgterm")
    for name in ("xgterm", "snid", "logwave", "plotlnw"):
        yield env / "bin" / name
    for link in sorted((env / "bin").iterdir()):
        if link.is_symlink() and "lib/iraf/" in os.readlink(link):
            yield link
    for name in ("cl", "ecl", "generic", "irafcl", "mkiraf", "mkpkg", "sgidispatch",
                 "xc", "xgterm", "xyacc"):
        yield env / f"share/man/man1/{name}.1"


def pack(folder):
    env = Path(PREFIX)
    old = PREFIX.encode()
    folder.mkdir(parents=True, exist_ok=True)
    fixed = []

    with tarfile.open(folder / "programs.tar.xz", "w:xz") as tar:
        def add(path):
            info = tar.gettarinfo(path, arcname=path.relative_to(env))
            info.uid = info.gid = 0
            info.uname = info.gname = ""
            if info.issym() and info.linkname.startswith(PREFIX):
                info.linkname = os.path.relpath(info.linkname, path.parent)
            if info.isdir():
                tar.addfile(info)
                for child in sorted(path.iterdir()):
                    add(child)
            elif info.isreg():
                data = path.read_bytes()
                if old in data and is_text(data):
                    data = data.replace(old, MARK)
                elif old in data:
                    fixed.append(info.name)
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
            else:
                tar.addfile(info)

        for path in our_files(env):
            add(path)
    if fixed:
        print("These programs contain the folder of this environment, and may not "
              "work in another one:", *fixed, sep="\n    ")

    version = subprocess.run(
        [sys.executable, "-c", "import importlib.metadata as m; print(m.version('pyraf'))"],
        check=True, capture_output=True, text=True).stdout.strip()
    subprocess.run([sys.executable, "-m", "pip", "wheel", "--quiet", "--no-deps",
                    "--wheel-dir", folder, f"pyraf=={version}"], check=True)


def unpack(folder):
    new = PREFIX.encode()
    with tarfile.open(folder / "programs.tar.xz") as tar:
        for info in tar:
            path = Path(PREFIX, info.name)
            if not info.isdir() and (path.is_symlink() or path.exists()):
                path.unlink()
            tar.extract(info, PREFIX, filter="tar")
            if info.isreg() and info.size < 1_000_000:
                data = path.read_bytes()
                if MARK in data and is_text(data):
                    path.write_bytes(data.replace(MARK, new))


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("pack", "unpack"):
        sys.exit(__doc__)
    {"pack": pack, "unpack": unpack}[sys.argv[1]](Path(sys.argv[2]))
