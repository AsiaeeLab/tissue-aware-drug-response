"""POSIX durability for local E11 output on Linux. Errors propagate to R."""
import os
import sys
from pathlib import Path


def sync_dir(directory):
    fd = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def ensure_dir(directory):
    # Sync each new directory entry in its parent, including on a mkdir race.
    if not directory.is_dir():
        ensure_dir(directory.parent)
        directory.mkdir(exist_ok=True)
    sync_dir(directory.parent)
    sync_dir(directory)


if __name__ == "__main__":
    op, name = sys.argv[1:]
    path = Path(name)
    if op == "mkdir":
        ensure_dir(path)
    elif op == "fsync-file":
        with path.open("rb") as stream:
            os.fsync(stream.fileno())
    elif op == "fsync-dir":
        sync_dir(path)
    else:
        sys.exit("expected mkdir, fsync-file or fsync-dir")
