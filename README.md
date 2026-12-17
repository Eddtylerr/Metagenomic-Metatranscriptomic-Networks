# Multi-omics networks in aerobic granular sludge

Companion analysis for **Integrating multi-omics networks with genome-resolved data in an aerobic granular sludge plant** by E. Acosta, A. Schönle and A.-M. Waldvogel.

How much do microbial associations change when DNA and RNA profiles are analysed together? We compare influent and effluent separately, track which edges survive changes in the analysis and link viral nodes to recovered genomes.

![Separate RNA SparCC networks in influent and effluent](docs/RNA.png)

## Start here

- **Check the paper** with `make verify` from the repository root. This offline check requires Make and Python 3.11 with its standard library.
- **Open the networks** in [Gephi](data/gephi/). There are four graphs per condition. See the [Gephi guide](docs/GEPHI.md) to reproduce positions and styling.
- **Rerun the analyses** using the commands below. Read [Methods and reproducibility](docs/METHODS.md) for the distinction between archived consensus edges and a new joint fit.
- **Find a result** in the [figure and table index](docs/INDEX.md) or inspect the [validation record](docs/VALIDATION.md).

| Analysis | Influent nodes | Influent edges | Effluent nodes | Effluent edges |
|---|---:|---:|---:|---:|
| Joint SparCC consensus | 268 | 13,481 | 328 | 17,965 |
| DNA-only SparCC | 236 | 11,379 | 294 | 15,882 |
| RNA-only SparCC | 32 | 274 | 34 | 216 |
| Two-block SPIEC-EASI, MB boundary fit | 268 | 2,504 | 328 | 2,794 |

Each condition contributes **three weekly observations**. The two assays are paired by replicate identifier. In the two-block analysis all three possible two-observation subsets produced zero selection instability at every penalty. The displayed MB graph is the endpoint of the tested path. Treat individual associations as hypotheses. A network edge cannot establish infection, a host assignment or a treatment effect.

## Run locally

Use a fresh checkout. The reference environment was Python 3.11.15 and R 4.5.3 with SpiecEasi 1.99.4, igraph 2.2.2 and data.table 1.18.2.1. See [R session information](reference/session.txt). Install the R packages in a dedicated environment before running R targets. The Python pins cover the direct plotting dependencies.

```bash
make verify
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make figures
```

For R analyses, run the following targets separately. Outputs go to `build/`.

```bash
make sensitivity    # DNA, RNA, MB, zero-filter tests, comparisons and eight GEXF exports
make refit          # independent joint SparCC fit with a documented seed
make null N=3       # small execution test only
make null N=999     # full stochastic null analysis
```

The check at the end of `make sensitivity` compares signed edges and summary tables against the archived results. Investigate differences before interpreting new fits. `make figures` works from the archived data and does not require R. Original editable artwork for Figures 2–6 is under [figures](figures/).

## Citation

If you use this repository, cite Eduardo Acosta:

> Acosta, E. (2026). *Metagenomic-Metatranscriptomic-Networks*.
> GitHub. https://github.com/Eddtylerr/Metagenomic-Metatranscriptomic-Networks

This repository is part of joint work with A. Schönle and
A.-M. Waldvogel: "Integrating multi-omics networks with
genome-resolved data in an aerobic granular sludge plant"
(in preparation).

Machine-readable citation metadata are in [CITATION.cff](CITATION.cff).

Cite the source sequencing study for the data as well:
Mohamed et al. (2025), https://doi.org/10.1021/acs.est.4c14471.

## Source and attribution

Data originate from [Mohamed et al. (2025)](https://doi.org/10.1021/acs.est.4c14471), [BioProject PRJNA1224817](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1224817). The [run manifest](data/accessions.tsv) links the 12 libraries analysed here.

[Sequence provenance and optional upstream analyses](docs/SEQUENCES.md) cover the duplicate RNA accessions, read manifests, historical cluster jobs, bacterial catalogue, 88 viral representatives and marker alignments. The tested network analysis begins with processed tables and archived support. Complete bacterial MAG FASTAs, raw reads and reference databases are external to this release.
