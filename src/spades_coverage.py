"""Sweep synthetic read coverage with matched SPAdes schedules."""

import argparse
import csv
import hashlib
import shutil
import subprocess
import time
from pathlib import Path
import baseline as b
from spades_comparison import fasta, read_fasta, rc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pilot', action='store_true')
    parser.add_argument('--out', default='coverage_run')
    parser.add_argument('--spades', default='spades.py', help='official SPAdes executable')
    args = parser.parse_args()
    if not shutil.which(args.spades):
        parser.error('SPAdes executable not found. Install from the official release first.')

    coverages = [5, 20] if args.pilot else [5, 10, 15, 20, 40]
    repeats = [0, 40] if args.pilot else [0, 40, 60]
    trials = 1 if args.pilot else 5
    methods = [('SPAdes fixed k=55', '55'), ('SPAdes multi-k', '21,33,55')]
    root = Path(args.out).resolve()
    root.mkdir(parents=True, exist_ok=False)
    version = subprocess.check_output([args.spades, '--version'], text=True)
    (root / 'spades_version.txt').write_text(version)
    fields = ['coverage_x', 'repeat_bp', 'seed', 'read_count', 'method', 'status', 'ms', 'exact', 'contigs', 'longest_bp', 'total_contig_bp', 'contig_set_sha256', 'missing_k21', 'missing_k33', 'missing_k55']
    total = len(coverages) * len(repeats) * trials * 2
    count = 0

    with (root / 'results.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for cov in coverages:
            for rep in repeats:
                for t in range(trials):
                    dna = b.build_virtual_dna(1000, rep, 4 if rep else 0, 42+t)
                    n = cov * 10
                    reads = b.generate_reads(dna, n, 100, 0, 1000+t)
                    case = root / f'cov_{cov}_rep_{rep}_seed_{42+t}'
                    case.mkdir()
                    fasta(case / 'reference.fasta', [dna])
                    fasta(case / 'reads.fasta', reads)
                    missing = {}
                    for k in [21, 33, 55]:
                        truth = {dna[i:i+k] for i in range(len(dna)-k+1)}
                        observed = {r[i:i+k] for r in reads for i in range(len(r)-k+1)}
                        missing[f'missing_k{k}'] = len(truth - observed)
                    for method, ks in methods:
                        count += 1
                        print(f'[{count}/{total}] Coverage={cov}x Repeat={rep}bp {method}', flush=True)
                        name = 'spades_' + ks.replace(',', '_')
                        out = case / name
                        cmd = [args.spades, '--only-assembler', '--s1', str(case / 'reads.fasta'), '-k', ks, '-t', '1', '-m', '4', '-o', str(out)]
                        start = time.perf_counter()
                        with (case / (name + '.log')).open('w') as log:
                            log.write(' '.join(cmd) + '\n')
                            log.flush()
                            try:
                                proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, timeout=300)
                                status = 'ok' if proc.returncode == 0 else f'exit_{proc.returncode}'
                            except subprocess.TimeoutExpired:
                                status = 'timeout'
                        ms = (time.perf_counter() - start) * 1000
                        seqs = read_fasta(out / 'contigs.fasta') if status == 'ok' else []
                        if status == 'ok' and not seqs:
                            status = 'no_contigs'
                        longest = max(seqs, key=len, default='')
                        canonical = '\n'.join(sorted(min(s, rc(s)) for s in seqs))
                        metrics = {}
                        if status in ('ok', 'no_contigs'):
                            metrics = {'exact': int(longest == dna or rc(longest) == dna), 'contigs': len(seqs), 'longest_bp': len(longest), 'total_contig_bp': sum(map(len, seqs)), 'contig_set_sha256': hashlib.sha256(canonical.encode()).hexdigest()}
                        writer.writerow({'coverage_x': cov, 'repeat_bp': rep, 'seed': 42+t, 'read_count': n, 'method': method, 'status': status, 'ms': ms, **metrics, **missing})
                        f.flush()
                        print('Result:', status, metrics.get('exact', 'NA'))
    print('All experiments finished!')
    print(root / 'results.csv')

if __name__ == '__main__':
    main()
