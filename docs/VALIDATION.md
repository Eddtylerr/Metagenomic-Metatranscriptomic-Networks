# Release validation

Executed locally against the December manuscript data. Run from the repository root with assertions enabled.

| Check | Result |
|---|---|
| Archived support → signed consensus | Exact agreement for 13,481 influent and 17,965 effluent edges |
| Shared features, shared unordered pairs, shared signed pairs | 144, 1,538, 1,244 |
| Positive among virus–non-virus edges | 732/1,215 and 1,469/1,739 |
| DNA-only, RNA-only and two-block refits | Eight GEXF files including the archived joint re-export matched byte for byte in the tested environment |
| Method overlap, recruitment sensitivity and MB summaries | All table fields matched after parsing TSV |
| Figure 7 | Regenerated key matched the archived key, including 28 network matches |
| Null distributions | Checked archived mean modularity using 999 rewired graphs per condition. A separate three-permutation smoke test ran successfully |
| Plot generation | Workflow, four tree panels, S1–S13 and a paired joint rendering generated locally |

## A fresh joint fit changes some edges

The independent seeded refit recovered 13,482 and 18,410 edges, with unsigned Jaccard similarities of 0.962658 and 0.907446 to the archived consensus. These comparisons use a new fit per prevalence and threshold the resulting matrices. The full sequence of historical random draws was unavailable. Differences cannot be attributed solely to the seed. The fixed-endpoint seed comparison in Table S8 is a different experiment.

The historical network files begin with network and edge identifiers. For the new null implementation we select source and target explicitly before constructing the igraph object. The three-permutation test reproduced the rounded observed modularities (0.378 and 0.429). It does not estimate publication P values. A fresh 999-permutation run may change partitions and null means.

## Computational boundary

Python dependencies in `requirements.txt` are direct pins. The R package metadata on the validation machine identified SpiecEasi 1.99.4 at commit `e1a8004db8ce30707ad5a39555ad7a72c19aa0b2` in `bioc/SpiecEasi`. An installation example in a dedicated R library is below. It requires internet access and an appropriate compiler toolchain. Installation on a new operating system has not been tested.

```r
install.packages(c("remotes", "BiocManager"))
options(repos = BiocManager::repositories())
remotes::install_version("igraph", version = "2.2.2", upgrade = "never")
remotes::install_version("data.table", version = "1.18.2.1", upgrade = "never")
remotes::install_github("bioc/SpiecEasi@e1a8004db8ce30707ad5a39555ad7a72c19aa0b2", upgrade = "never")
```

The GitHub workflow checks archived data integrity and numerical invariants. It does not perform computationally expensive refits. All previously generated outputs are kept out of version control under `build/`.

## Sequence checks for the expanded release

The six pairs of current and historical RNA accession records matched by both SRA hashes. The 88 viral FASTA sequences matched the source checksums. The 168 bacterial alignment IDs matched the bacterial tree, with one additional MAG in the catalogue. The three viral protein sets, alignments and inferred tree tip sets agreed. Rebuilding BIONJ from the archived distance matrix recovered the stored topology. The optional read manifest was generated without downloading reads. Historical shell scripts passed syntax checks. Raw-read processing and the optional maximum-likelihood refits have not been rerun for this release.
