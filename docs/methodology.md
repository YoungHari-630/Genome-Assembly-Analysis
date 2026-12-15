# Experimental methodology

The experiment asks when repeat length and nominal sequencing depth change the preferred assembly strategy. Each independent trial generates a synthetic linear reference and forward single-end reads. Assemblers receive only reads and method parameters. Reference-dependent metrics are computed separately.

## Experimental design

| Experiment | Inputs and settings | Trial count |
| --- | --- | --- |
| Cutoff | 16 bp reads, stride 8 bp, 9/10/11 reads, greedy minimum overlap 4, DBG k=9, exhaustive child-process budget 5 s | 1 per method and size |
| A · Scaling | 500/1,000/2,000/5,000/10,000 bp, 100 bp reads, 20× nominal depth, DBG k=31 | 3 DNA seeds per size, two methods |
| B · Repeats | 1,000 bp, 200 × 100 bp reads, 0/20/40/60/80/120/150 bp repeat lengths, four copies when present, greedy and DBG k=31/51/71/91 | 5 seeds per length, five methods |
| C · Matched assemblers | Same input protocol as B, team DBG k=21/33/55 and SPAdes k=55 vs. k=21,33,55 | 35 inputs, 175 method runs |
| D · Coverage | 1,000 bp, 100 bp reads, 5/10/15/20/40×, repeat lengths 0/40/60 bp, same two SPAdes schedules | 75 inputs, 150 method runs |

Nominal coverage is read count × read length / reference length. It is an input design parameter. Individual bases can have different depths.

### Reconstruction defaults

- Generate iid bases from A/C/G/T using a dedicated seeded Python `Random`. Generate the repeat motif with the same generator after the background. With repeat count `r`, length `m` and free space `f = DNA length − r*m`, write motif copy `i` at `i*m + floor((i+1)*f/(r+1))`, for `i=0,…,r−1`. This maintains a constant reference length.
- For two or more reads, include one read starting at each endpoint. Sample remaining starts uniformly with replacement and shuffle the full read list using the same read generator. For one read, sample its start uniformly. Experiment error rate is zero. Adding the terminal reads was a reconstruction decision and can change recovery, especially when depth is low.
- Use DNA seeds 42–44 for scaling and 42–46 for repeats and both SPAdes drivers. Use read seeds 1000–1002 or 1000–1004 respectively. The supplied drivers establish the seed pairs for C and D. The slides establish seed counts for A and B. The numeric A and B seeds are reconstruction choices.
- Use DNA seed 42 and shuffle seed 1000 in the cutoff. Each count uses its own DNA length, 16 + 8 × (read count − 1). The presentation gives the stride and method parameters but leaves the exact sequence and seed unspecified.
- Greedy defaults to a minimum overlap of 12 outside the cutoff. Initial unique reads are ordered by decreasing length and then lexicographically. Heap ties use stable contig IDs. DBG adjacency order is lexicographic. Team output ties use the order returned by each assembler, with greedy and DBG sorting by length then sequence.

## Algorithms and cost

For `n` reads, exhaustive search caches `n²` suffix–prefix overlap lengths and scores each of the `n!` read orders. Scoring costs O(n·n!), excluding overlap computation and final spelling. Greedy tests ordered pairs, removes duplicate and initially contained reads, then lazily discards stale heap entries as it merges contigs. It performs O(n²) pair checks and can store O(n²) candidates. Overlap comparisons depend on string lengths and heap updates can add O(log n) per candidate.

The edge-centric DBG takes each distinct k-mer as a directed edge from its (k−1)-prefix to its (k−1)-suffix. Hierholzer's algorithm uses all edges if graph degrees and reachable edges allow it. Otherwise maximal non-branching paths, including isolated cycles, give unitigs. With fixed k the traversal and graph storage scale as O(V+E). With M sampled windows and E distinct k-mers, the current implementation also slices and hashes strings of length k and sorts the distinct k-mers, adding up to O(Mk + kE log E) construction time. Collapsing parallel observations also loses repeat multiplicity.

## Metrics

- **Exact recovery** is equality of the longest returned sequence to the reference. Team methods check the forward strand. SPAdes accepts either strand.
- **Assembly elapsed time** uses Python `perf_counter_ns`, with existing reads and tracing off. Scoring and diagnostics occur outside the timed interval. First-seed scaling peaks come from a separate execution under `tracemalloc` and are reported in KiB. Repeat and matched Python DBG rows record a separate traced peak for each trial. Python tracing measures traced allocations during assembly. Process RSS would capture a different quantity.
- **Cutoff** includes interpreter launch in the exhaustive 5 s budget. The completed `ms` field excludes launch and scoring. A timeout has a blank `ms` and `exact`; observed process elapsed time can exceed the limit slightly during termination.
- **Contig count** and **longest contig (bp)** describe contiguity. Exact recovery independently checks sequence correctness against the synthetic reference.
- **Missing reference k-mers** counts distinct reference words absent from the reads. **Weak components** counts components after ignoring edge directions. A **branch node** has in-degree >1 or out-degree >1.
- **SPAdes process time** includes launch and I/O. The output is `contigs.fasta`. Exit codes, timeouts and empty outputs have explicit statuses. Execution errors are included in planned denominators and leave exact recovery blank on their individual CSV rows. Runtime comparisons use pairs where both schedules returned `ok`. SPAdes memory was unmeasured.

Use the [official SPAdes 3.15.5 documentation](https://github.com/ablab/spades/blob/v3.15.5/README.md) and [release](https://github.com/ablab/spades/releases/tag/v3.15.5) for installation. The two experiment schedules use the same assembly-only options with a single thread and a 4 GB memory limit.

```bash
spades.py --only-assembler --s1 reads.fasta -k 55 -t 1 -m 4 -o single
spades.py --only-assembler --s1 reads.fasta -k 21,33,55 -t 1 -m 4 -o multi
```
