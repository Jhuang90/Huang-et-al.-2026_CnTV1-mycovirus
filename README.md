# Huang-etal-2026-CnTV1-mycovirus
Data, analyses, and resources for Huang et al. (2026) on the CnTV1 mycovirus.

<p align="center">
  <a href="assets/RNAi_NUMT_cover.jpg"><img src="assets/RNAi_NUMT_cover.jpg" alt="Cover artwork depicting RNA interference as a gate" width="420"></a>
</p>
<p align="center"><em>Cover artwork submitted to PNAS. It wasn’t selected, but we’re happy to share it here.</em></p>

## Publication and citation

This repository accompanies our [article in PNAS](https://www.pnas.org/doi/10.1073/pnas.2632969123).

**If these scripts are helpful in your research, please cite our article.**

[Huang et al., “An ancestral mitochondrial DNA insertion disrupts RNAi and enables persistence of a novel mycovirus in *Cryptococcus neoformans*,” PNAS](https://www.pnas.org/doi/10.1073/pnas.2632969123). DOI: `10.1073/pnas.2632969123`.

## Analysis tools

- [sRNA_Viewer](sRNA_Viewer/README.md): small RNA-seq coverage visualization by RNA length and strand, with optional GFF3 annotation tracks. Includes the script, documentation, MIT license, and example outputs.
- [smallRNA SAM read-length counter](smallRNA/README.md): Perl utility for counting primary mapped SAM records by read length and biological 5′ nucleotide, with forward/reverse summaries, alignment filtering, and optional contig exclusion.
- [RIBBON RUNNER](ribbonrunner/README.md): automated whole-genome synteny pipeline that runs adjacent-pair MUMmer alignments and produces publication-quality SVG ribbon figures.
- [mosdepth coverage notebook](mosdepth/README.md): paired-end DNA read mapping, 500 bp window depth, and genome-wide coverage plots normalized to each sample's median window depth.
- [Circos NUMT plot](Circos_NUMT/README.md): NRHc5010 mitochondrial annotation, mitochondrial-versus-nuclear BLAST results, complete Circos V2 inputs, and regenerated PNG/SVG output.
- [CnTV1 inheritance heatmap](inheritance/README.md): R script and input data for the four-panel Figure 3 heatmap.
- [Sources and versions](SOURCE.md): origins, pinned commits, authorship, and licenses for all included analysis tools.
