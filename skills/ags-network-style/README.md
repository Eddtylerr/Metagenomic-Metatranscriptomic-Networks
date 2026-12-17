# AGS network style

Render one or two static, signed, undirected GEXFs using Python. The command-line tool can run independently from Codex. It makes positioned GEXF copies, SVG, PDF, PNG and a TSV audit of node positions and attributes. Use a new output directory.

Run from this directory after installing `python3 -m pip install -r requirements.txt`. Arial is preferred. DejaVu Sans is the fallback.

```bash
python3 scripts/render.py example.gexf --panels Example --title "Signed example" --out demo
```

From the paper repository root use the archived AGS coordinates with exact condition names.

```bash
python3 skills/ags-network-style/scripts/render.py \
  data/gephi/Influent_DNA_SparCC.gexf data/gephi/Effluent_DNA_SparCC.gexf \
  --ags --panels Influent Effluent --title "SparCC   /   DNA only" --out build/dna-demo
```

For another study omit `--ags`. Supply unique node IDs, Gephi viz:position coordinates, node_class and an explicit edge attribute sign (positive or negative). Supported classes are bacteria, archaea, virus, marker_DNA and marker_RNA. Optional metadata include feature_id, phylum, lineage and mag_match. Edges with self-loops or repeated endpoints are rejected. Only use trusted input files.

For optional use with Codex copy this directory, including SKILL.md, scripts and assets, into your skills directory. The scientific analysis can run without installing a skill. The example is synthetic. The AGS positions and genome annotations are specific to the study.
