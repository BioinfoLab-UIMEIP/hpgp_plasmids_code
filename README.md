# hpgp_plasmids_code

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24660800.svg)](https://doi.org/10.5281/zenodo.24660800)

Code and input data for the manuscript *Extensive analysis of plasmids across worldwide
Helicobacter pylori strains reveals insights into plasmid biology in a bacterium that has
coevolved with humans since ancient times*.

Repository: https://github.com/BioinfoLab-UIMEIP/hpgp_plasmids_code

## Contents


| Figure | Script | Input files |
|---|---|---|
| Fig. 1 | `Fig1/Fig1.R` | `Fig1/gene_presence_absence.csv`, `plasmid_metadata.csv` |
| Fig. 2 | `Fig2/Fig2.R` | `Fig2/` (`rep_ani_matrix.tsv`, `mob_ani_matrix.tsv`, `ta_toxin_ani_matrix.tsv`, `c1_ani_matrix.tsv`, `colors.tsv`, `plasmid_types.tsv`) |
| Fig. 3 | iTOL (no script) | `Fig3/` (`plasmid_tree.nwk`, `chromosome_tree.nwk`, `itol/`) |
| Fig. 4 | `Fig4/Fig4.R` | `plasmid_similarity.csv`, `Fig4/countries.csv`, `plasmid_metadata.csv` |
| Fig. 5 | `Fig5/Fig5.R` | `Fig5/chromosome_distance.tsv`, `plasmid_similarity.csv`, `plasmid_metadata.csv` |
| Fig. 6 | `Fig6/Fig6.R` | `Fig6/gwas.tsv`, `Fig6/interactions.tsv` |
| Fig. S1 | `FigS1/FigS1.R` | `FigS1/gene_gc.tsv`, `plasmid_metadata.csv` |
| Fig. S2 | `FigS2/FigS2.R` | `FigS2/genes.tsv`, `FigS2/similarity.csv`, `plasmid_metadata.csv` |
| Fig. S3 | `FigS3/FigS3_structure.tcl` (VMD), then `FigS3/FigS3.R` | `FigS3/md_timeseries.csv`, `FigS3/YafQ_C1.pdb` |
| Fig. S4 | `FigS4/FigS4_structures.tcl` (VMD), then `FigS4/FigS4.R` | `FigS4/structures/`, `FigS4/tmscore.tsv` |
| Fig. S5 | `FigS5/FigS5_structure.tcl` (VMD), then `FigS5/FigS5.R` | `FigS5/md_timeseries.csv`, `FigS5/FicA_FicT.pdb` |
| Fig. S6 | `FigS6/FigS6.R` | `FigS6/pca.csv`, `FigS6/variance.csv` |
| Fig. S7 | iTOL (no script) | `FigS7/` (`tree_a.nwk`, `tree_b.nwk`, `itol/`) |

## Usage

Clone the repository and run each script from the repository root. The output PDF is written to the folder of the figure.

```
git clone https://github.com/BioinfoLab-UIMEIP/hpgp_plasmids_code.git
cd hpgp_plasmids_code
Rscript Fig1/Fig1.R
```

Scripts were tested with R 4.2.3 and ggplot2 3.5.2 (ggplot2 >= 3.5.0 is required). R packages: ComplexHeatmap, circlize, ggplot2 and cowplot (Fig. 1); pheatmap, ggplot2, cowplot, RColorBrewer and png (Fig. 2); geosphere, ggrepel, maps, viridisLite, pheatmap, ggplot2, cowplot and png (Fig. 4); ggplot2, ggrepel, cowplot and png (Fig. 5); ggplot2, ggrepel and cowplot (Fig. 6); ggplot2 and cowplot (Fig. S1); ggplot2, ggnewscale and cowplot (Fig. S2); ggplot2, cowplot and grid (Fig. S3); ggplot2, cowplot and grid (Fig. S4); ggplot2 and cowplot (Fig. S5); ggplot2 (Fig. S6). Figs. S3a, S4a-b and S5c require [VMD](https://www.ks.uiuc.edu/Research/vmd/) 1.9.4 with Tachyon (included with VMD). Run `vmd -dispdev text -e FigS3/FigS3_structure.tcl` (renders `FigS3/FigS3_a.tga`), `vmd -dispdev text -e FigS4/FigS4_structures.tcl` (renders `FigS4/FigS4_a.tga` and `FigS4/FigS4_b.tga`) and `vmd -dispdev text -e FigS5/FigS5_structure.tcl` (renders `FigS5/FigS5_c.tga`) before `FigS3.R`, `FigS4.R` and `FigS5.R`; these images are not tracked by git.


## Citation

Software archive: [10.5281/zenodo.24660800](https://doi.org/10.5281/zenodo.24660800).

See `CITATION.cff` for author and citation metadata.

## License

MIT. See `LICENSE`.
