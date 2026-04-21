#!/usr/bin/env python
import gzip
import sys
from pathlib import Path


def open_maybe_gzip(path, mode):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode)
    return open(path, mode)


def read_record(handle):
    record = [handle.readline() for _ in range(4)]
    if not record[0]:
        return None
    if any(line == "" for line in record):
        raise ValueError("FASTQ file ended in the middle of a record")
    return record


def main():
    if len(sys.argv) != 4:
        raise SystemExit("Usage: split_interleaved_fastq.py IN.fastq[.gz] OUT_R1.fastq.gz OUT_R2.fastq.gz")

    in_path, r1_path, r2_path = sys.argv[1:]
    pairs = 0

    with open_maybe_gzip(in_path, "rt") as source, gzip.open(r1_path, "wt") as r1, gzip.open(r2_path, "wt") as r2:
        while True:
            first = read_record(source)
            if first is None:
                break

            second = read_record(source)
            if second is None:
                raise ValueError("Interleaved FASTQ has an odd number of records")

            r1.writelines(first)
            r2.writelines(second)
            pairs += 1

    if pairs == 0:
        raise ValueError("No read pairs were written")


if __name__ == "__main__":
    main()
