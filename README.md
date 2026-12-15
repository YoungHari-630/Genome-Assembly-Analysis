# Genome Assembly from Short DNA Reads

**When do repeat length and sequencing depth change the best assembly strategy?**

DCCS 309 · Algorithms · Group D-2

**[Watch the presentation video](https://youtu.be/PXLe-Oj0Bms)** · [Original presentation (37-page PDF)](docs/presentation.pdf)

At 10,000 bp, the team's de Bruijn implementation recovered all three clean references and ran 65× faster than heap-based overlap assembly. Raising k from 31 to 51 restored exact recovery in the reported 40 bp repeat case. Higher k also made the graph sensitive to gaps in read support. In the reported SPAdes sweep, multi-k added three exact assemblies at 10× coverage and took about twice as long on successful matched inputs. These results come from controlled synthetic reads. [Presentation, pp. 11–22](docs/presentation.pdf)

The independent rerun recovered every 10,000 bp clean input and reproduced the pattern of small-k repeat ambiguity and large-k fragmentation. Its heap consumed more traced memory than the rerun DBG at 10,000 bp, reversing the reported memory ordering. [New results](results/reproduced/)

## An assembly problem with a known answer

Short-read sequencing observes many short fragments in parallel. In de novo assembly, the input is a collection of reads and the output is one or more contiguous sequences, called contigs. An overlap provides evidence that two reads may be adjacent. Identical repeats can support multiple arrangements and can collapse when they share graph edges. We generated synthetic references so we could score each result against the full known sequence. Assemblers received only the reads and method parameters. [Li and Durbin](https://doi.org/10.1038/s41576-024-00718-w) · [Bentley et al.](https://doi.org/10.1038/nature07517) · [Compeau, Pevzner and Tesler](https://doi.org/10.1038/nbt.2023)

The study asks three questions:

1. How does computational cost scale on clean reads?
2. How do repeat length and k-mer size change exact recovery?
3. At what coverage does a multi-k SPAdes run improve recovery on matched reads?

| Method | What it does | Computational cost |
| --- | --- | --- |
| Exhaustive overlap | Cache directed suffix–prefix overlaps, score every read order, and spell the best-scoring sequence. | O(n·n!) scoring, O(n²) overlap table. |
| Heap-based greedy overlap | Remove duplicate and contained input reads and repeatedly merge the strongest live pair. | O(n²) pair checks and up to O(n²) heap candidates. String comparisons and heap operations add work. |
| Simplified de Bruijn graph (DBG) | Map each distinct k-mer to an edge between two (k−1)-mer vertices. Use an Eulerian trail if it covers every edge, otherwise extract non-branching contigs. | O(V+E) traversal and storage for fixed k. Building and ordering the graph also costs time. |
| SPAdes | Run the published assembler with either k=55 alone or the k=21,33,55 schedule. | Iterative construction can carry useful information across graph sizes. We measure elapsed time as an external process. |

See [methodology](docs/methodology.md) for complexity bounds, seeds, data generation and measurement details.

## 1. Exhaustive search runs out of time

Nine reads yield 362,880 candidate orders; ten yield 3,628,800. The reported exhaustive run took 225 ms and 2,382 ms respectively. In the rerun, it took 91 ms and 1,005 ms. Both implementations exceeded the five-second child-process budget at 11 reads. Greedy and DBG were exact at all three sizes in both studies. The cutoff depends on the implementation and host. [Presentation, pp. 7, 34](docs/presentation.pdf) · [Reported numbers](results/reported/exhaustive.csv) · [New measurements](results/reproduced/cutoff.csv)

![Exhaustive search runtime in the independent reproduction](figures/reproduced/exhaustive_runtime.png)

## 2. DBG scales better on clean reads

In the reported 20× scaling benchmark, mean time rose from 6.87 ms to 2,985.93 ms for greedy and from 1.79 ms to 45.92 ms for k=31 DBG over 500–10,000 bp. In the rerun, the 10,000 bp means were 2,191.34 ms and 19.91 ms, a ratio of about 110×. Both rerun methods were exact on all 15 clean inputs. [Reported statistics](results/reported/scaling.csv) · [New trials](results/reproduced/scaling.csv)

| Measurement at 10,000 bp | Reported greedy / DBG | Rerun greedy / DBG |
| --- | ---: | ---: |
| Time, mean ± sample SD (ms) | 2,985.93 ± 254.71 / 45.92 ± 1.64 | 2,191.34 ± 39.45 / 19.91 ± 1.06 |
| Traced Python peak, first seed (KiB) | 4,886 / 6,312 | 6,133 / 3,586 |
| Exact (of 3) | 3 / 3 | 3 / 3 |

![Mean runtime for Greedy and DBG with sample standard deviations](figures/reproduced/runtime_scaling.png)

The rerun's graph uses less traced peak allocation than the greedy heap at 10,000 bp. The input-dependent candidate count and Python representation affect the measured peaks. Timing also depends on the implementation, Python build, OS and hardware. [Reported runtime](figures/reported/runtime_scaling.png) · [Reported memory](figures/reported/memory_scaling.png) · [Rerun memory](figures/reproduced/memory_scaling.png)

## 3. k changes what the graph can resolve

At 40 bp repeats, k=31 lets words fit entirely inside repeat copies. The rerun graph remained connected and had all reference k-mers, yet averaged 4.2 branch nodes and produced zero exact assemblies. At k=51 it averaged zero branch nodes and recovered all five. The reported experiment had the same recovery counts and averaged 4.4 branch nodes at k=31. At 60 bp, k=71 recovered 3/5 in both experiments. [Presentation, pp. 12–14, 29](docs/presentation.pdf) · [Reported repeat results](results/reported/repeats.csv) · [New repeat trials](results/reproduced/repeats.csv)

![Independent exact recovery by k-mer size and repeat length](figures/reproduced/kmer_recovery.png)

Long k-mers can expose repeat boundaries when the reads span them. At k=91, a 100 bp read contributes only 10 k-mer positions, versus 70 at k=31. Even with zero inserted repeats, k=91 left a mean of 92.4 missing k-mers and 20.4 weak components in the reported graph. The rerun recorded 92.6 and 20.8. Greedy recovered 5/5 at 80 bp in both experiments. For 120 bp it recovered 1/5 in the slides and 0/5 in the rerun, consistent with recovery becoming sensitive to repeat placement, available overlap, and the tie rules. [Reported repeats](figures/reported/repeat_recovery.png) · [Rerun repeats](figures/reproduced/repeat_recovery.png) · [Reported diagnostics](figures/reported/graph_diagnostics.png) · [Rerun diagnostics](figures/reproduced/graph_diagnostics.png)

## 4. SPAdes multi-k has an input-dependent payoff

SPAdes uses information from smaller graphs as it constructs graphs with longer context. The matched 20× comparison used 35 read sets and five methods. Each scheduled SPAdes run was assembly-only, with one thread and a 4 GB memory limit. [Bankevich et al.](https://doi.org/10.1089/cmb.2012.0021) · [SPAdes 3.15.5 manual](https://github.com/ablab/spades/blob/v3.15.5/README.md) · [Presentation, pp. 15–17](docs/presentation.pdf)

| Reported 20× method | Exact / 35 | Mean runtime (ms) | Mean contigs | Mean longest (bp) |
| --- | ---: | ---: | ---: | ---: |
| Team DBG k=21 | 5 | 3.10 | 7.03 | — |
| Team DBG k=33 | 10 | 2.62 | 6.11 | — |
| Team DBG k=55 | 15 | 1.82 | 5.06 | — |
| SPAdes k=55 | 15 | 583.87 | 2.11 | 707.3 |
| SPAdes k=21,33,55 | 15 | 1,249.75 | 2.11 | 707.3 |

The archived comparisons report 35/35 equivalent normalized SPAdes contig sets. With 80 bp repeats, SPAdes averaged two contigs against eight for team k=55. Each method scored 0/5 exact there, showing why contig count alone is insufficient. [Presentation, pp. 17, 23–26, 31](docs/presentation.pdf) · [Reported comparison CSV](results/reported/spades_comparison.csv)

![Reported SPAdes single-k and multi-k recovery by repeat length](figures/reported/spades_recovery.png)

At 10× depth the slides report 0/15 exact for single-k and 3/15 for multi-k. Both schedules had 11 valid matched inputs at that depth. The three additional recoveries were missing 3, 8, and 3 reference k=55 words respectively and had complete k=21 and k=33 word sets. This is consistent with shorter words preserving evidence. The experiment did not track how SPAdes used those words internally. At 15×, 20× and 40× each schedule recovered 10/15 inputs, while neither recovered an exact case at 5×. [Presentation, pp. 19–21, 27](docs/presentation.pdf) · [Reported coverage cells](results/reported/coverage.csv)

![Reported coverage sweep with exact recoveries and separate execution errors](figures/reported/coverage_recovery.png)

The slides report 32 invalid k-mer coverage histogram errors across both schedules, concentrated at 5× and 10×. Across the 59 matched input pairs where both settings returned OK, mean wall time was 564 ms for single-k and 1,190 ms for multi-k. Wall time includes subprocess launch and I/O. The 20× comparison yielded a similar 2.14× ratio. [Reported runtime trade-off](figures/reported/spades_runtime.png) · [Presentation, pp. 21, 24–25, 32](docs/presentation.pdf)

### Independent reproduction

The official upstream Linux binary exited in graph construction during the WSL pilot. The full rerun used Ubuntu's build of **SPAdes 3.15.5** (package `3.15.5+dfsg-7`). All 175 runs completed in the 20× comparison. The three team configurations recovered 5/35, 10/35 and 15/35. Both SPAdes schedules recovered 15/35, averaged 1.23 contigs and had a mean longest contig of 677.77 bp. Single-k averaged 530.52 ms and multi-k averaged 1,207.22 ms (2.28×). The reported comparison had equal recovery counts and averaged 2.11 contigs per SPAdes run. [Reproduced comparison CSV](results/reproduced/spades_comparison.csv) · [Reproduced comparison figure](figures/reproduced/spades_recovery.png) · [Environment](results/reproduced/spades_environment.txt)

| Nominal depth | Exact single / multi (each of 15 planned) | OK single / multi (each of 15 planned) |
| --- | ---: | ---: |
| 5× | 0 / 0 | 2 / 2 |
| 10× | 0 / 2 | 9 / 9 |
| 15× | 10 / 10 | 15 / 15 |
| 20× | 10 / 10 | 15 / 15 |
| 40× | 10 / 10 | 15 / 15 |

The rerun's 10× gain was 2 additional exact recoveries, with 0/15 single-k and 2/15 multi-k. Across all planned depths, exact recovery was 30/75 and 32/75. 112/150 runs returned OK. The other 38 recorded exit code 21, compared with 32 in the presentation. At 10× with a 0 bp repeat and DNA seed 46, both schedules exited with code 21. That input provided the third multi-k-only recovery in the slides. Normalized contig sets matched on 50/56 pairs with OK outputs from both schedules. On those pairs multi-k averaged 1,012 ms, 2.21× the 458 ms single-k mean. Generator defaults, the assembler build and the host can each affect agreement with the reported coverage results. [Reproduced coverage CSV](results/reproduced/spades_coverage.csv) · [Reproduced runtime trade-off](figures/reproduced/spades_runtime.png)

The table records the matched cases with differing exact scores. Counts are distinct reference words absent from the shared reads.

| Depth (×) | Repeat (bp) | DNA seed | Single exact | Multi exact | Missing k=21 | Missing k=33 | Missing k=55 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 0 | 42 | 0 | 1 | 0 | 0 | 3 |
| 10 | 40 | 42 | 0 | 1 | 0 | 0 | 3 |

![Independent coverage sweep showing exact assemblies and execution errors](figures/reproduced/coverage_recovery.png)

## Choosing a strategy

For these clean synthetic inputs, DBG reduced runtime substantially. Greedy stayed competitive on some repeats where the distinct-edge DBG collapsed copies. When k was too large for the read evidence, both missing k-mers and fragmentation rose. Multi-k improved reconstruction only in a narrow observed region of the original coverage grid. A decision should consider the read length, repeat flank support and process failure rates alongside time and exact recovery.

The inputs are short, error-free and single-end, with three to five seeds per condition. Exact recovery is stringent and ignores partial sequence accuracy. Follow-up work could vary errors and uneven depth, add paired-end or long-read observations, use alignment-based correctness and completeness, and measure process RSS. Explaining the histogram failures would require inspecting controlled runs across software builds.

## How to run

Use Python 3.10 or later. The baselines, drivers and tests use the standard library. Install the plotting dependency to regenerate figures.

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python src/cutoff_demo.py --out runs/cutoff.csv
python src/benchmark.py all --out runs/python
python scripts/plot_results.py
```

Use a 64-bit Linux installation with SPAdes 3.15.5 on PATH. Supply an executable path through `--spades` when needed. Run into new output directories. The comparison driver can also run the three reconstructed team methods without `--spades`.

```bash
spades.py --version
python src/spades_comparison.py --pilot --spades spades.py --out runs/comparison-pilot
python src/spades_comparison.py --spades spades.py --out runs/comparison
python src/spades_coverage.py --spades spades.py --out runs/coverage
```

These commands keep new results under `runs/`. The plotting script draws the archived submission figures from the versioned CSVs under `results/`. Regenerate from an independent run by copying the desired CSVs into the corresponding filenames under `results/reproduced/` in a working copy. Driver-generated FASTA, logs and intermediate graphs live under each experiment's output directory.

| Repository path | Contents |
| --- | --- |
| [src/](src/) | Reconstructed baselines, benchmark/cutoff tools and compatible SPAdes drivers |
| [tests/](tests/) | Unit tests for generation, assemblies, diagnostics, I/O and reference isolation |
| [results/reported/](results/reported/) | Presentation-derived aggregates and slide provenance |
| [results/reproduced/](results/reproduced/) | Independent measurements and environment records |
| [figures/](figures/) | Figures for both evidence sets |
| [docs/](docs/) | Presentation, methodology and page-by-page reconstruction notes |
| [scripts/](scripts/) | Figure generation |

## References and attribution

1. Li, H., and Durbin, R. (2024). *Genome assembly in the telomere-to-telomere era*. Nature Reviews Genetics 25, 658–670. [doi:10.1038/s41576-024-00718-w](https://www.nature.com/articles/s41576-024-00718-w)
2. Compeau, P. E. C., Pevzner, P. A., and Tesler, G. (2011). *How to apply de Bruijn graphs to genome assembly*. Nature Biotechnology 29, 987–991. [doi:10.1038/nbt.2023](https://www.nature.com/articles/nbt.2023)
3. Bentley, D. R., et al. (2008). *Accurate whole human genome sequencing using reversible terminator chemistry*. Nature 456, 53–59. [doi:10.1038/nature07517](https://pmc.ncbi.nlm.nih.gov/articles/PMC2581791/)
4. Bankevich, A., et al. (2012). *SPAdes: A New Genome Assembly Algorithm and Its Applications to Single-Cell Sequencing*. Journal of Computational Biology 19, 455–477. [doi:10.1089/cmb.2012.0021](https://pubmed.ncbi.nlm.nih.gov/22506599/)
5. SPAdes developers (2022). *SPAdes 3.15.5 Manual*. [Versioned manual](https://github.com/ablab/spades/blob/v3.15.5/README.md) · [Release](https://github.com/ablab/spades/releases/tag/v3.15.5)
6. Group D-2. *Genome assembly from short DNA reads*. DCCS 309 course presentation. [Original experimental source](docs/presentation.pdf)

Group D-2 conducted the original project. The presentation credits AI assistance with literature searches and slide preparation. OpenAI Codex assisted with this repository's independent implementation, transcription, tests, analysis, figures and documentation. The original slide audit claims and newly generated results are documented in the [reconstruction notes](docs/reconstruction_notes.md).
