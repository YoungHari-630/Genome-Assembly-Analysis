"""Run the 9–11 read demo with a five-second exhaustive child-process budget."""

import argparse
import json
from math import factorial
from pathlib import Path
from random import Random
import subprocess
import sys
from time import perf_counter

import baseline as b
from benchmark import bench, write_csv

TIMEOUT_S = 5


def condition(read_count):
    reference = b.build_virtual_dna(16 + 8 * (read_count - 1), seed=42)
    reads = [reference[i:i + 16] for i in range(0, len(reference) - 15, 8)]
    Random(1000).shuffle(reads)
    return reference, reads


def run_cutoff():
    rows = []
    for count in (9, 10, 11):
        reference, reads = condition(count)
        case = {"read_count": count, "candidate_orders": factorial(count)}
        start = perf_counter()
        try:
            child = subprocess.run(
                [sys.executable, str(Path(__file__).resolve()), "--child", str(count)],
                text=True, capture_output=True, timeout=TIMEOUT_S, check=True,
            )
            elapsed = (perf_counter() - start) * 1000
            rows.append(dict(**case, method="Exhaustive", status="ok",
                             timeout_s=TIMEOUT_S, process_elapsed_ms=elapsed,
                             **json.loads(child.stdout)))
        except subprocess.TimeoutExpired:
            elapsed = (perf_counter() - start) * 1000
            rows.append(dict(**case, method="Exhaustive", status="timeout",
                             timeout_s=TIMEOUT_S, process_elapsed_ms=elapsed))
        for name, assembler, params in (
            ("Greedy", b.naive_overlap_assembly, {"min_overlap": 4}),
            ("DBG", b.debruijn_assembly, {"k": 9}),
        ):
            stats = bench(assembler, reads, reference, measure_memory=False, **params)
            rows.append(dict(**case, method=name, status="ok", **stats))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/cutoff.csv")
    parser.add_argument("--child", type=int, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.child is not None:
        reference, reads = condition(args.child)
        print(json.dumps(bench(b.exhaustive_overlap_assembly, reads, reference,
                               measure_memory=False)))
        return
    write_csv(args.out, run_cutoff())


if __name__ == "__main__":
    main()
