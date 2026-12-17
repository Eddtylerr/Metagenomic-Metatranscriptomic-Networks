# Analysis design and reproducibility

## Samples and denominators

Ringsend, Dublin, was sampled on 15, 22 and 29 June 2022. The study design and R1–R3 labels support a working assignment of DNA and RNA to the same weekly event. Run-level dates and common pellet identity were not established independently. Joining the libraries by condition and replicate yields three rows in each fit. The dates describe the sampling series. No date was imputed to an individual accession.

1. The archived tables under `data/inputs/` retain features detected in at least two of six samples with nonzero variance. Historical file names list fungi and protists. Inspect node classes to establish what actually entered the graphs.
2. Viral alignments were appended to the nonviral taxonomic profile before scaling the combined table to one million per sample. The resulting 589 columns include 510 nonviral features. This denominator mixes microbial marker estimates and viral alignment counts. The viral contribution can depend on read depth and representative length.
3. DNA and RNA markers each have separate totals of one million. The 38 DNA and 37 RNA columns have no length correction. These values do not quantify rates or absolute transcription. Only functional markers are available for RNA in this analysis.
4. Sample identifiers are matched explicitly. No unmatched DNA or RNA row is filled with zeros. An unquantifiable marker may nevertheless appear as zero in the upstream tables.

### Viral evidence

The 93 quality-filtered vMAGs yielded 88 vOTUs. Representatives were defined at ≥95% ANI across ≥85% of the shorter sequence. DNA recruitment used representative sequences across their length. Marker proteins in the trees served a separate phylogenetic purpose. Primary alignments required ≥95% identity, ≥100 aligned bases and MAPQ ≥20. Aligned mates were counted individually. A count was retained at ≥75% breadth at onefold coverage. [The audit](../data/recruitment.tsv) preserves 228 retained cases, 199 positive counts below threshold and 101 without qualifying alignments. Co-assembly origin, detection and consensus membership are distinct fields. Magenta rings in Figure 7 identify the 28 exact matches across both networks. Bacterial MAG matches are at genus level only.

## Reconstruction and sensitivity

- **Archived consensus.** The compressed support table records sign agreement and configuration counts for candidate pairs. The verifier retains pairs present in ≥5 of six configurations with a consistent sign and checks every signed pair against the archived TSV and GEXF. Median correlations come from the archived edge table. The support summary alone cannot regenerate six individual correlation matrices.
- **New joint analysis.** `refit.R` selects features in each condition at prevalence ≥2 and ≥3. It ranks by mean abundance within class, using caps of 300 bacteria, 80 archaea, 300 viruses and 200 per marker class. It fits SparCC once per prevalence with seed 20261217, then tests |ρ| ≥0.6, 0.7 and 0.8. An edge requires support in ≥5 configurations and consistent sign. A feature absent at either prevalence cannot meet this rule. The original random states for all historical configurations are unavailable. This new fit measures sensitivity to refitting.
- **Separate assays.** `layers.R` fits all eligible columns of each assay before selecting pairs on the joint consensus endpoints. Fixed-input controls restrict columns before fitting. With those controls all entries are positive and the two prevalence settings coincide.
- **Two blocks.** `mb.R` passes paired DNA and RNA matrices to multi.spiec.easi. The block transformations are separate. Neighbourhood selection uses either regression direction, with sign from the symmetrised coefficient. The script explicitly evaluates all three two-row subsets at 24 penalties from λmax to 0.05 λmax. The StARS rule uses a 0.05 threshold. Its failure to distinguish penalties motivates reporting both the boundary and the fixed comparison near 0.5 λmax. The graphs differ in density and statistical meaning from SparCC.
- **Overlap.** `compare.py` works on unordered pairs. Unsigned Jaccard is intersection divided by union. Signed Jaccard treats opposite signs as distinct. Comparisons within one assay exclude cross-assay edges. Cross-assay comparison is possible only between the joint and two-block fits.
- **Zeros.** `zeros.R` compares a fixed-endpoint fit with alternative recruitment, prevalence and seed choices. It does not replace censored counts with estimated abundances.
- **Nulls.** `null.R` explicitly selects source and target by column name. It rewires positive and negative edges separately, using ten attempts per edge, then combines the sign layers. Opposite signs can occupy the same pair after recombination. Label permutation evaluates a different null. Louvain partitions are stochastic. The module assignments in S2–S3 were recalculated separately from the null analysis. In influent these runs found four and three modules, respectively. Compare each observed graph to its own null distribution.

## Interpretation

High overlap of DNA edges can obscure sensitivity among RNA markers. Three observations give a centred matrix of rank at most two. Biological interaction, regulation, viral host range and process rates all require independent evidence. These comparisons do not support forecasting or formal differential edge tests.
