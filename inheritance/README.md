# CnTV1 inheritance heatmap

This directory contains the R script and four input CSVs used to generate the four-panel inheritance heatmap for Figure 3.

![Figure 3 inheritance heatmap showing mating type, genotype, and CnTV1 status across four crosses](figure3_inheritance.png)

Run from this directory on macOS with Arial installed. The PDF exports use the macOS Quartz graphics device. The script was tested with R 4.6.0, ComplexHeatmap 2.28.0, ragg 1.5.2, and svglite 2.2.2.

```r
install.packages(c("BiocManager", "ragg", "svglite"))
BiocManager::install("ComplexHeatmap")
```

```sh
Rscript --vanilla 20260728_inheritance_noR2_BCstacked_tight.R
```

The script reads the CSVs in `data/` and writes the PDF, TIFF, PNG, and Illustrator-ready PDF and SVG to `output/`.

If this script is helpful in your research, please cite [Huang et al., PNAS](https://www.pnas.org/doi/10.1073/pnas.2632969123). See the [repository citation](../README.md#publication-and-citation) for details.
