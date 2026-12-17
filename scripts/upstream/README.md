# Historical processing scripts

These scripts document the original interfaces and implementation. They expect additional intermediate files from the research computing environment. The main Makefile starts downstream of these steps. Never point the historical scripts at the archived input directory as an output destination.

1. `ags_build_vmag_network_matrix.py` processes recruitment summaries and breadth filters.
2. `ags_add_vmag_nodes_to_taxa_matrix.py` appends recruited populations to the taxonomic matrix.
3. `ags_normalize_network_inputs.R` records the scaling and prevalence logic. See the accompanying normalization summary and actual marker metadata under data/inputs.
4. `ags_run_five_sparcc_gephi_safe_networks.R` contains historical network variants and configuration options. The manuscript uses the virus-inclusive integrated analysis with SparCC. Historical alternative options are outside this comparison.
5. `ags_build_consensus_backbone_networks.R` consumes separate configuration exports to derive support and median correlations. The bundled support table allows independent verification of the signed selection without these intermediate exports.

These copies are provided for provenance. They have not been retested against raw sequencing or cluster inputs and cannot establish the exact historical random states.
