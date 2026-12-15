"""Create shared synthetic inputs, benchmark team code, optionally run official SPAdes.
Run on Linux/WSL with SPAdes on PATH. The original header specified 4.3.0;
the final presentation records actual runs with 3.15.5.
No third-party Python dependencies. Uses the reconstructed baseline and benchmark modules.
The reference is used only to score outputs, never passed to the assembler.
"""
import argparse
import csv
import shutil
import subprocess
import time
from pathlib import Path
import baseline as b
from benchmark import diagnostics, bench

REPS = [0, 20, 40, 60, 80, 120, 150]
KS = [21, 33, 55]


def fasta(path, seqs):
    with path.open('w', encoding='ascii', newline='\n') as f:
        for i, s in enumerate(seqs):
            f.write(f'>seq{i}\n{s}\n')


def read_fasta(path):
    if not path.exists():
        return []
    return [''.join(chunk.splitlines()[1:]).upper() for chunk in path.read_text().split('>')[1:]]


def rc(seq):
    return seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def score(dna, seqs):
    longest = max(seqs, key=len, default='')
    return dict(exact=int(longest == dna or rc(longest) == dna), longest_bp=len(longest), contigs=len(seqs))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--spades', default=None, help='official executable, e.g. spades.py')
    p.add_argument('--out', default='published_runs')
    p.add_argument('--pilot', action='store_true', help='only 0 and 40 bp, one seed')
    a = p.parse_args()
    if a.spades and not shutil.which(a.spades):
        p.error('SPAdes executable not found. Install from official repository first.')
    root = Path(a.out).resolve()
    root.mkdir(parents=True, exist_ok=True)
    rows = []
    if a.spades:
        version = subprocess.run([a.spades, '--version'], capture_output=True, text=True, check=True)
        (root / 'spades_version.txt').write_text(version.stdout + version.stderr)
    for rep in ([0, 40] if a.pilot else REPS):
        for t in range(1 if a.pilot else 5):
            dna = b.build_virtual_dna(1000, rep, 4 if rep else 0, 42+t)
            reads = b.generate_reads(dna, 200, 100, 0, 1000+t)
            case = root / f'repeat_{rep}_seed_{42+t}'
            case.mkdir(exist_ok=True)
            fasta(case / 'reference.fasta', [dna])
            fasta(case / 'reads.fasta', reads)
            for k in KS:
                result = bench(b.debruijn_assembly, reads, dna, k=k)
                rows.append(dict(repeat_bp=rep, seed=42+t, method=f'Team fixed k={k}', status='ok', ms=result['ms'], peak_python_kib=result['kib'], exact=result['exact'], contigs=result['contigs'], longest_bp=result['longest_bp'], **diagnostics(reads, dna, k)))
            if a.spades:
                for label, ks in [('SPAdes fixed k=55', '55'), ('SPAdes multi-k', '21,33,55')]:
                    out = case / ('spades_' + ks.replace(',', '_'))
                    if out.exists():
                        raise SystemExit(f'Output exists: {out}; use a new --out directory')
                    cmd = [a.spades, '--only-assembler', '--s1', str(case / 'reads.fasta'), '-k', ks, '-t', '1', '-m', '4', '-o', str(out)]
                    start = time.perf_counter()
                    with (case / ('log_' + ks.replace(',', '_') + '.txt')).open('w') as log:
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
                    rows.append(dict(repeat_bp=rep, seed=42+t, method=label, status=status, ms=ms, **(score(dna, seqs) if status in ('ok', 'no_contigs') else {})))
            fields = list(dict.fromkeys(k for r in rows for k in r))
            with (root / 'results.csv').open('w', newline='') as f:
                w = csv.DictWriter(f, fieldnames=fields)
                w.writeheader()
                w.writerows(rows)
    print(root / 'results.csv')


if __name__ == '__main__':
    main()
