"""
Copy a resource file (local path or http(s)/ftp URL) to its place under
resources/, decompressing gzip. With --bed, the file is cleaned for LOCATE:
header/track lines are dropped and every line gets at least 4 columns
(LOCATE's BED reader needs a 4th column and lines under 1024 characters).
"""

import argparse
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile

REMOTE = re.compile(r"^(https?|ftp)://")


def fetch(src, tmpdir):
    if not REMOTE.match(src):
        return src
    local = os.path.join(tmpdir, os.path.basename(src.split("?")[0]) or "download")
    print(f"Downloading {src}", file=sys.stderr)
    subprocess.run(
        ["curl", "-fsSL", "--retry", "5", "--retry-delay", "10", "-o", local, src],
        check=True,
    )
    return local


def is_gzip(path):
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def open_text(path):
    if is_gzip(path):
        return gzip.open(path, "rt")
    return open(path)


def clean_bed(src, dst):
    kept = padded = 0
    with open_text(src) as fin, open(dst, "w") as fout:
        for line in fin:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 3:
                sys.exit(f"Not a BED line (fewer than 3 columns): {line.strip()}")
            if len(cols) < 4:
                cols.append(".")
                padded += 1
            out = "\t".join(cols)
            if len(out) >= 1000:  # LOCATE reads BED lines into a 1024-byte buffer
                out = "\t".join(cols[:6])[:1000]
            fout.write(out + "\n")
            kept += 1
    print(f"{kept} BED lines written ({padded} padded to 4 columns)", file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bed", action="store_true", help="clean up as a BED file")
    p.add_argument("src")
    p.add_argument("dst")
    a = p.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(a.dst)), exist_ok=True)
    with tempfile.TemporaryDirectory(
        dir=os.path.dirname(os.path.abspath(a.dst))
    ) as tmp:
        src = fetch(a.src, tmp)
        if a.bed:
            clean_bed(src, a.dst)
        elif is_gzip(src):
            with gzip.open(src, "rb") as fin, open(a.dst, "wb") as fout:
                shutil.copyfileobj(fin, fout, length=16 << 20)
        else:
            try:  # hard link avoids a second copy of large local files
                os.link(src, a.dst)
            except OSError:
                shutil.copyfile(src, a.dst)
    print(f"{a.src} -> {a.dst}", file=sys.stderr)


if __name__ == "__main__":
    main()
