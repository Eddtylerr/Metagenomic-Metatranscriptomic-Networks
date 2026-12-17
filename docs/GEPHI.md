# Opening and rendering networks

For manuscript reproductions run `make networks`. Open the positioned GEXFs from the latest numbered directory under `build/networks/` in Gephi. Each subdirectory contains two independent files, a paired SVG, PDF and PNG, and a node audit. Keep the saved positions and open as undirected graphs. Do not run a new layout when comparing methods within a condition.

For exploratory analysis open any of the eight files under `data/gephi/`. These original analysis exports do not contain the final layout. Use the explicit sign attribute to colour edges. Positive associations are teal (#005f73) and negative associations are lime (#b9f227). Magenta outlines identify documented MAG matches. The final glyphs, fonts and labels are drawn by Matplotlib. The renderer does not require the Gephi desktop application.

The manuscript layouts for influent and effluent were developed independently. A change in the position of a node between conditions has no biological interpretation. Within a condition, the style module reuses the same coordinate lookup across all four methods. Node size is based on betweenness within each displayed graph. The original individually edited SVGs remain the publication reference for Figures 2 and 3.

See [the standalone module](../skills/ags-network-style/README.md) for a command-line example that does not require Codex.
