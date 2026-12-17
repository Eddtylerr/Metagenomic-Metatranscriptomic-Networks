# Figure and table index

| Item | Data | How to inspect or regenerate |
|---|---|---|
| Figure 1 | Sampling design and analysis choices | `python3 scripts/work.py` |
| Figures 2 and 3 | `data/consensus/{influent,effluent}/` | Corrected manuscript SVGs in `figures/`. Use `make networks` for alternative paired renderings |
| Figures 4 and 5 | Virus–non-virus subset of the archived consensus | Original alluvial SVGs. Edge counts and signs independently checked by `verify.py` |
| Figure 6 | Bacterial MAG phylogeny | Original SVG. The bac120 user alignment and rooted tree are under data/trees/bacteria. See [sequence provenance](SEQUENCES.md) |
| Figure 7a–d | `data/trees/` and consensus vOTU IDs | `python3 scripts/draw.py` reads Newick trees, renders four circular panels and writes the tip key |
| Figures S1–S10 | Plain-text exports of S1–S6 in `data/tables/` | `python3 scripts/splots.py` |
| Figures S11–S13 | DNA, RNA and MB GEXFs in `data/gephi/` | `make networks` |
| Tables S1–S13 | [Excel workbook](../reference/Acosta_Tables_S1-S13.xlsx) | Archived results. S7 nulls, S8 sensitivity, S9–S10 viral context, S11–S13 method comparisons |
| Table S14 | [Viral recruitment](../data/recruitment.tsv) | Sample × vOTU counts, coverage and inclusion flags |

## Field names

- `feature_id` is the network key. Prefixes `vmag__`, `marker_DNA__` and `marker_RNA__` distinguish populations and assays. Match by ID, never by display label or row number.
- `source` and `target` denote an unordered pair. The sign of `rho` identifies marginal association direction. `weight` is an absolute magnitude. In GEXF, `beta_MB` describes a symmetrised regression coefficient and cannot be interpreted as a SparCC correlation.
- In the R outputs, `condicion`, `muestras`, `nodos`, `aristas` and `aristas_entre_bloques` denote condition, observations, nodes, edges and cross-block edges. `penalizacion_fija` denotes the prespecified intermediate penalty. `ruta_lambda.tsv` gives the complete penalty path.
- `comparacion.tsv` uses `todas` for all pairs. The column `aristas_consenso_retenidas_mismo_signo` counts archived edges recovered with the same sign. `omision.tsv` records omissions in the sensitivity analysis.
- `build/analysis/edge_check.tsv` gives the coefficient and method agreement for each archived edge. `build/analysis/overlap.tsv` includes the signed and unsigned unions through their component counts.
- The reference workbook, per-module summaries and original SVGs are preserved inputs to the plotting stage. Regenerating a plot does not refit its underlying biological model.
