"""
Download all FASTQ files of one ENA/SRA/DDBJ run accession (ENA mirrors all
three) and concatenate them into one gzipped FASTQ.
"""

import json
import os
import subprocess
import sys
import urllib.parse
import urllib.request

API = "https://www.ebi.ac.uk/ena/portal/api/filereport"


def fastq_urls(acc):
    query = urllib.parse.urlencode(
        {
            "accession": acc,
            "result": "read_run",
            "fields": "run_accession,fastq_ftp,fastq_md5,submitted_ftp",
            "format": "json",
        }
    )
    with urllib.request.urlopen(f"{API}?{query}", timeout=120) as r:
        rows = json.load(r)
    if not rows:
        sys.exit(f"{acc}: not found at ENA")
    row = rows[0]
    urls = [u for u in row.get("fastq_ftp", "").split(";") if u]
    md5s = [m for m in row.get("fastq_md5", "").split(";") if m]
    if not urls:
        sys.exit(
            f"{acc}: ENA has no FASTQ files for this run "
            f"(submitted files: {row.get('submitted_ftp') or 'none'}). "
            "Download the submitted files yourself and give their paths instead."
        )
    return [f"https://{u}" for u in urls], md5s


def main(acc, out):
    urls, md5s = fastq_urls(acc)
    tmp = out + ".part"
    with open(tmp, "wb") as fout:
        for i, url in enumerate(urls):
            part = f"{out}.{i}.tmp"
            print(f"Downloading {url}", file=sys.stderr)
            subprocess.run(
                [
                    "curl",
                    "-fSL",
                    "--retry",
                    "10",
                    "--retry-delay",
                    "30",
                    "-C",
                    "-",
                    "-o",
                    part,
                    url,
                ],
                check=True,
            )
            if i < len(md5s):
                got = subprocess.run(
                    ["md5sum", part], check=True, capture_output=True, text=True
                ).stdout.split()[0]
                if got != md5s[i]:
                    # a resumed download (curl -C -) would keep the bad bytes
                    os.remove(part)
                    sys.exit(f"{url}: md5 {got} != {md5s[i]}; deleted {part}")
            # gzip members can be concatenated
            with open(part, "rb") as fin:
                while chunk := fin.read(16 << 20):
                    fout.write(chunk)
            os.remove(part)
    os.replace(tmp, out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
