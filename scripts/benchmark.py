"""Measure one release run on a synthetic unwrapped chromosome (macOS or Linux)."""
import argparse
import pathlib
import resource
import subprocess
import sys
import tempfile
import time

parser = argparse.ArgumentParser()
parser.add_argument("--mib", type=int, default=128)
parser.add_argument("--binary", default="target/release/chromsplit")
args = parser.parse_args()
if args.mib <= 0:
    parser.error("--mib must be positive")

with tempfile.TemporaryDirectory() as directory:
    root = pathlib.Path(directory)
    source = root / "sample.fa"
    block = b"ACGT" * (1 << 18)
    with source.open("wb") as fasta:
        fasta.write(b">sample\n")
        for _ in range(args.mib):
            fasta.write(block)
        fasta.write(b"\n")
    start = time.perf_counter()
    subprocess.run([args.binary, "-f", source, "-o", root / "out",
                    "--min_length", "5000000", "--max_length", "10000000"],
                   check=True)
    elapsed = time.perf_counter() - start
    rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    rss_mib = rss / (1048576 if sys.platform == "darwin" else 1024)
    end = 0
    for row in (root / "out.cutsite.tsv").read_text().splitlines():
        chrom, left, right = row.split("\t")
        assert chrom == "sample" and int(left) == end + 1 and int(right) >= int(left)
        end = int(right)
    assert end == args.mib * len(block)
    print(f"{args.mib} MiB input, {elapsed:.3f} s, {rss_mib:.2f} MiB peak RSS")
