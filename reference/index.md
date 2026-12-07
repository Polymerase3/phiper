# Package index

## Alpha diversity

- [`compute_alpha()`](https://polymerase3.github.io/phiper/reference/compute_alpha.md)
  : Compute alpha diversity per sample / group across ranks
- [`compute_alpha_significance()`](https://polymerase3.github.io/phiper/reference/compute_alpha_significance.md)
  : Compute statistical significance of alpha diversity between groups
- [`plot_alpha()`](https://polymerase3.github.io/phiper/reference/plot_alpha.md)
  : Plot alpha diversity (richness/Shannon/Simpson) from precomputed
  results
- [`plot_alpha_interactive()`](https://polymerase3.github.io/phiper/reference/plot_alpha_interactive.md)
  : Plot alpha diversity (precomputed) — interactive (plotly)
- [`plot_alpha_significance()`](https://polymerase3.github.io/phiper/reference/plot_alpha_significance.md)
  : Visualise alpha diversity significance results
- [`plot_enrichment_counts()`](https://polymerase3.github.io/phiper/reference/plot_enrichment_counts.md)
  : Plot enrichment counts per group (and optional interaction)

## Beta diversity

- [`compute_distance()`](https://polymerase3.github.io/phiper/reference/compute_distance.md)
  : Compute Pairwise Sample Distances
- [`compute_pcoa()`](https://polymerase3.github.io/phiper/reference/compute_pcoa.md)
  : Principal Components Analysis (PCoA) on a Distance Matrix
- [`compute_pcoa_feature_associations()`](https://polymerase3.github.io/phiper/reference/compute_pcoa_feature_associations.md)
  : Compute Feature Associations to PCoA Vectors
- [`compute_capscale()`](https://polymerase3.github.io/phiper/reference/compute_capscale.md)
  : Constrained Ordination (db-rda / cap) on Distance Matrix
- [`compute_permanova()`](https://polymerase3.github.io/phiper/reference/compute_permanova.md)
  : PERMANOVA with Global and Post-hoc Tests on Beta Diversity
- [`compute_dispersion()`](https://polymerase3.github.io/phiper/reference/compute_dispersion.md)
  : Test Homogeneity of Dispersion (Beta Dispersion)
- [`compute_tsne()`](https://polymerase3.github.io/phiper/reference/compute_tsne.md)
  : Compute t-SNE Embeddings for Sample Distances
- [`plot_pcoa()`](https://polymerase3.github.io/phiper/reference/plot_pcoa.md)
  : Plot Principal Coordinates Analysis (PCoA)
- [`plot_scree()`](https://polymerase3.github.io/phiper/reference/plot_scree.md)
  : Scree Plot for PCoA Eigenvalues
- [`plot_cap()`](https://polymerase3.github.io/phiper/reference/plot_cap.md)
  : Plot CAP/db-RDA Results (Constrained Ordination)
- [`plot_dispersion()`](https://polymerase3.github.io/phiper/reference/plot_dispersion.md)
  : Plot beta dispersion (distance to centroid)
- [`plot_tsne()`](https://polymerase3.github.io/phiper/reference/plot_tsne.md)
  : Plot t-SNE embeddings

## POP analysis

- [`compute_pop()`](https://polymerase3.github.io/phiper/reference/compute_pop.md)
  : Prevalence comparison by group (POP framework)

- [`scatter_static()`](https://polymerase3.github.io/phiper/reference/scatter_static.md)
  :

  Static scatterplot of percent1 vs percent2 from
  [`compute_pop()`](https://polymerase3.github.io/phiper/reference/compute_pop.md)

- [`scatter_interactive()`](https://polymerase3.github.io/phiper/reference/scatter_interactive.md)
  : Interactive prevalence scatter for prevalence results

- [`volcano_static()`](https://polymerase3.github.io/phiper/reference/volcano_static.md)
  : Static volcano plot (log2 ratio vs -log10 p)

- [`volcano_interactive()`](https://polymerase3.github.io/phiper/reference/volcano_interactive.md)
  : Interactive volcano plot (log2 ratio vs -log10 p)

## Delta analysis

- [`compute_delta()`](https://polymerase3.github.io/phiper/reference/compute_delta.md)
  : Global Shift in Peptide-level Prevalence via Subject-level
  Permutation
- [`compute_delta2()`](https://polymerase3.github.io/phiper/reference/compute_delta2.md)
  : Sample-level Global Shift in Peptide Prevalence: Group, Time and
  Interaction
- [`add_cpm()`](https://polymerase3.github.io/phiper/reference/add_cpm.md)
  : Add per-sample counts per million
- [`deltaplot()`](https://polymerase3.github.io/phiper/reference/deltaplot.md)
  : Delta-prevalence vs Pooled Prevalence
- [`deltaplot_interactive()`](https://polymerase3.github.io/phiper/reference/deltaplot_interactive.md)
  : Interactive Delta-prevalence vs Pooled Prevalence
- [`forestplot()`](https://polymerase3.github.io/phiper/reference/forestplot.md)
  : Forest Plot of Top/Bottom Raw Stouffer T by Rank
- [`forestplot_interactive()`](https://polymerase3.github.io/phiper/reference/forestplot_interactive.md)
  : Interactive Forest Plot of Top/Bottom DELTA/Stouffer Statistics
- [`ecdf_plot()`](https://polymerase3.github.io/phiper/reference/ecdf_plot.md)
  : ECDF of Per-peptide Prevalences for Two Groups
- [`ecdf_plot_interactive()`](https://polymerase3.github.io/phiper/reference/ecdf_plot_interactive.md)
  : ECDF of Per-peptide Prevalence for Two Groups
- [`profile_plot()`](https://polymerase3.github.io/phiper/reference/profile_plot.md)
  : Prevalence Profile Along a Protein

## Plot styling

- [`theme_phip()`](https://polymerase3.github.io/phiper/reference/theme_phip.md)
  :

  Theme `theme_phip`

- [`phip_palette`](https://polymerase3.github.io/phiper/reference/phip_palette.md)
  : PHIP default colour palette

- [`scale_colour_phip()`](https://polymerase3.github.io/phiper/reference/scale_colour_phip.md)
  [`scale_color_phip()`](https://polymerase3.github.io/phiper/reference/scale_colour_phip.md)
  : Discrete colour scale using the PHIP palette

- [`scale_fill_phip()`](https://polymerase3.github.io/phiper/reference/scale_fill_phip.md)
  : Discrete fill scale using the PHIP palette

## Example data

- [`load_example_data()`](https://polymerase3.github.io/phiper/reference/load_example_data.md)
  : Load Example PhIP-Seq Dataset as \<phip_data\>
- [`get_example_path()`](https://polymerase3.github.io/phiper/reference/get_example_path.md)
  : Path to Example PhIP-Seq Datasets
