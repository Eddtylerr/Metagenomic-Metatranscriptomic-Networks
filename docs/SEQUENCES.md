# Sequence provenance and optional upstream analyses

## Read accessions

The primary [accession table](../data/accessions.tsv) contains twelve runs from [PRJNA1224817](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1224817). The historical cluster manifest names six RNA runs from [PRJNA1054024](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1054024). Each matches one primary RNA record by SRA ReadHash, RunHash, library name, spots and bases. The [crosswalk](../data/run_identity.tsv) gives those fields from the two archived SRA RunInfo exports. It establishes agreement of the accession records. It does not check the compressed FASTQ files byte for byte. Use one accession per RNA library.

Run `python3 scripts/prepare_reads.py` from the repository root to prepare twelve input paths and six paired rows under `build/upstream/`. No reads are downloaded by default. The optional `--fetch` flag requires SRA Toolkit, network access and substantial free space for FASTQ and temporary files. Use a fresh working directory and verify downloaded files before analysis. The historical jobs read absolute paths in this generated manifest. Regenerate it after moving the checkout.

## Cluster provenance

The original SLURM jobs are preserved under [cluster_scripts](../scripts/upstream/cluster_scripts/). Their database path defaults were made relative to DATA_ROOT and the coassembly script now stops on a pre-existing temporary folder. The historical manifest builder also describes excess sludge libraries. Use the generated six-pair manifest for this paper. Develop site-specific job submissions in a separate workspace. Set DATA_ROOT to the prepared upstream directory and stage the cluster_scripts folder beneath it. The original scheduling directives, software modules and database paths require site-specific configuration.

| Stage | Historical entry points |
|---|---|
| Input and QC | ags_fastq_qc.sbatch, ags_build_taxa_metaphlan.sbatch, ags_merge_metaphlan_taxa.R |
| Assemblies, predicted genes and mapping | ags_stage1_metagenome_array.sbatch, ags_stage2_metatranscriptome_map_array.sbatch |
| Functional markers | ags_prepare_hmm_tasks.sh, ags_stage3_targeted_hmm_array.sbatch, ags_stage4_combine_markers.sh, ags_prepare_diagnostic_marker_inputs.R |
| Coassembly, coverage, binning, quality control and viral discovery | ags_ares_genome_00 through 05 |
| Viral catalogue and recruitment | ags_prepare_primary_vmag_catalog.sbatch, ags_map_quality_filtered_vmags.sbatch, ags_build_vmag_network_matrix.py |
| Scaling and historical inference | [upstream script notes](../scripts/upstream/README.md) |

The catalogue in data/inputs is a project resource. Consult the retained DNA and RNA feature annotations for the exact marker inventory. Database snapshots, large intermediate files and scheduler environments are external dependencies. These jobs document provenance and have not been tested end to end on a new cluster.

## Genome and tree inventory

- [Bacterial catalogue](../data/trees/bacteria/catalogue.tsv) contains 169 MAGs. The compressed bac120 user alignment and midpoint-rooted tree contain 168 matched identifiers. Influent_bin.78 lacks a placement. Complete bacterial nucleotide bins were unavailable. The user alignment excludes GTDB reference taxa and cannot recreate the original de novo run with the full GTDB alignment.
- [Viral FASTA](../data/trees/viral/representatives.fna) contains the 88 representatives, one per vOTU. [The manifest](../data/trees/viral/representatives.tsv) records unwrapped sequence SHA-256 values, source identifiers and tree labels. Four proviral labels use different underscore conventions. Always join via the manifest. These 88 sequences represent the 93 quality-filtered vMAGs.
- `Rscript --vanilla scripts/bionj.R` requires ape. It rebuilds the unrooted topology from the archived amino-acid 5-mer Jaccard distances and tests agreement with Figure 7a.
- `bash scripts/marker_trees.sh` optionally refits three maximum-likelihood gene trees using selected study and reference proteins. The script requires MAFFT, trimAl and IQ-TREE 3. See [versions](../data/trees/viral/software_versions.tsv). The untrimmed and trimmed alignments, inferred trees and display trees are archived. The optional refit stops before midpoint rooting and does not repeat reference discovery. It expects a fresh target directory.
- `make verify` validates the RNA crosswalk, genome identifiers, sequence hashes and marker tip sets. No new tree inference or network access is required.
