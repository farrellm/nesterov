#!/usr/bin/env python3
"""Fail if a benchmark allocates more than its committed baseline (DESIGN.md §2.8 step 8).

Compares the Allocated column of two tasty-bench CSVs. Allocation depends on
the compiler and the flags, not on the machine, so a baseline from any machine
holds if it was built with the same GHC and CI's flags.

    check-allocation.py BASELINE.csv CURRENT.csv
        [--threshold PERCENT] [--slack BYTES] [--slack-per-ms BYTES]

A benchmark fails when it is over its baseline by more than the threshold *and*
by more than the slack. A benchmark that is in only one of the files fails too.
Leaner is never a failure.

canopy's script, except for the slack, and that canopy's only reports a
benchmark that has no baseline. canopy allows every benchmark the same few
KiB, which would hide a kernel that starts to allocate. The runtime's own
allocation, which the slack is for, grows with the time an iteration takes: on
loops that allocate nothing it was 0 bytes at 2 µs, 6 at 0.2 ms, 2 KB at 2 ms,
19 KB at 22 ms and up to 55 KB at 109 ms. So the slack is 8 bytes, less than any
heap object, or 4 KiB per millisecond of the current run's mean if that is more.
"""

import argparse
import csv
import sys

PS_PER_MS = 1e9


def read(path):
    """Each benchmark's allocation in bytes and mean time in ms."""
    with open(path, newline="") as f:
        rows = csv.DictReader(f)
        if "Allocated" not in (rows.fieldnames or []):
            sys.exit(f"check-allocation: {path} has no Allocated column; was the suite run with +RTS -T?")
        return {r["Name"]: (int(r["Allocated"]), int(r["Mean (ps)"]) / PS_PER_MS) for r in rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("baseline")
    parser.add_argument("current")
    parser.add_argument("--threshold", type=float, default=10.0, help="percent over baseline allowed")
    parser.add_argument("--slack", type=float, default=8, help="bytes over baseline always allowed")
    parser.add_argument("--slack-per-ms", type=float, default=4096, help="or this many per ms of mean time, if more")
    args = parser.parse_args()

    baseline, current = read(args.baseline), read(args.current)
    if not baseline:
        sys.exit(f"check-allocation: {args.baseline} has no benchmarks")
    failed = False
    for name in sorted(baseline.keys() | current.keys()):
        if name not in current:
            print(f"FAIL  in the baseline, not in the run: {name}")
            failed = True
            continue
        now, ms = current[name]
        if name not in baseline:
            print(f"FAIL  {now:,} B, not in the baseline: {name}")
            failed = True
            continue
        base = baseline[name][0]
        slack = max(args.slack, args.slack_per_ms * ms)
        over = now - base > max(slack, base * args.threshold / 100)
        failed |= over
        print(f"{'FAIL' if over else 'ok':4}  {base:,} -> {now:,} B, {ms:.6f} ms: {name}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
