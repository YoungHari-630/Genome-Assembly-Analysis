"""Measure synthetic assembly benchmarks and score outputs after assembly."""

import argparse
import csv
import platform
from pathlib import Path
import time
import tracemalloc

import baseline as b


def bench(assembler, reads, reference, *, measure_memory=True, **kwargs):
    start = time.perf_counter_ns()
    output = assembler(reads, **kwargs)
    ms = (time.perf_counter_ns() - start) / 1_000_000
    peak = None
    if measure_memory:
        tracemalloc.start()
        try:
            assembler(reads, **kwargs)
            peak = tracemalloc.get_traced_memory()[1] / 1024
        finally:
            tracemalloc.stop()
    contigs = [output] if isinstance(output, str) else output
    longest = max(contigs, key=len, default="")
    return {
        "ms": ms,
        "kib": peak,
        "exact": int(longest == reference),
        "contigs": len(contigs),
        "longest_bp": len(longest),
    }


def diagnostics(reads, reference, k):
    observed = b.kmer_set(reads, k)
    outgoing, incoming = b.debruijn_graph(observed)
    return {
        "missing_reference_kmers": len(b.kmer_set([reference], k) - observed),
        "weak_components": b.weak_component_count(outgoing),
        "branch_nodes": sum(len(children) > 1 or incoming.get(node, 0) > 1
                            for node, children in outgoing.items()),
    }


def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(field for row in rows for field in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run_scaling():
    rows = []
    for length in (500, 1000, 2000, 5000, 10000):
        print(f"Scaling: {length:,} bp", flush=True)
        read_count = length // 5
        for t in range(3):
            reference = b.build_virtual_dna(length, seed=42 + t)
            reads = b.generate_reads(reference, read_count, 100, seed=1000 + t)
            for name, assembler, params in (
                ("Greedy", b.naive_overlap_assembly, {}),
                ("DBG", b.debruijn_assembly, {"k": 31}),
            ):
                stats = bench(assembler, reads, reference, measure_memory=t == 0, **params)
                graph = diagnostics(reads, reference, params["k"]) if params else {}
                rows.append(dict(dna_bp=length, read_count=read_count, coverage_x=20,
                                 seed=42 + t, read_seed=1000 + t, method=name, **params,
                                 **stats, **graph))
    return rows


def run_repeats():
    rows = []
    for repeat in (0, 20, 40, 60, 80, 120, 150):
        print(f"Repeat challenge: {repeat} bp", flush=True)
        for t in range(5):
            reference = b.build_virtual_dna(1000, repeat, 4 if repeat else 0, 42 + t)
            reads = b.generate_reads(reference, 200, 100, seed=1000 + t)
            context = dict(repeat_bp=repeat, dna_bp=1000, read_count=200, coverage_x=20,
                           seed=42 + t, read_seed=1000 + t)
            rows.append(dict(**context, method="Greedy",
                             **bench(b.naive_overlap_assembly, reads, reference)))
            for k in (31, 51, 71, 91):
                rows.append(dict(**context, method=f"DBG k={k}", k=k,
                                 **bench(b.debruijn_assembly, reads, reference, k=k),
                                 **diagnostics(reads, reference, k)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiment", choices=("scaling", "repeats", "all"))
    parser.add_argument("--out", type=Path, default=Path("runs/python"))
    args = parser.parse_args()
    if args.experiment in ("scaling", "all"):
        write_csv(args.out / "scaling.csv", run_scaling())
    if args.experiment in ("repeats", "all"):
        write_csv(args.out / "repeats.csv", run_repeats())
    (args.out / "python_environment.txt").write_text(
        f"{platform.platform()}\n{platform.python_implementation()} {platform.python_version()}\n"
        f"Machine: {platform.machine()}\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
