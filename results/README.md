# Results and figures

- [reported/](reported/) contains presentation-derived aggregates. The `pdf_pages` columns refer to the [supplied slide deck](../docs/presentation.pdf). The `archived_medians` series in `exhaustive.csv` is approximate chart digitization. The `cutoff` series uses tabulated values. The earlier team demo has its own CSV.
- [reproduced/](reproduced/) contains freshly measured trials from the independent implementation, with measured environment notes. A blank metric denotes an unmeasured field, an inapplicable metric, or an execution without a score. Runtime is elapsed milliseconds; traced peak is KiB. Python uses `kib` for the general benchmark and `peak_python_kib` in the match with SPAdes.
- Figures can be regenerated from these files with `python scripts/plot_results.py`. The underlying data and interpretation are explained in the [methodology](../docs/methodology.md) and [reconstruction notes](../docs/reconstruction_notes.md).
