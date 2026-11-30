# Leaderless MSDINs in A. phalloides.
## Github repository contents:
- [Software_S1](https://github.com/LiviaSongster/leaderless_Aphalloides/tree/main/Software_S1): Scripts for MSDIN finding from Park et al. 2026 (leaderless MSDINs) and Drott et al. 2023 (leadered MSDINs); Author: Milton T. Drott 
- [rnaseq_scripts](https://github.com/LiviaSongster/leaderless_Aphalloides/tree/main/rnaseq_scripts): Code related to RNA Seq data analysis and figure generation; Author: Livia D. S. Oster
- [all_msdin_cds.bed](https://github.com/LiviaSongster/leaderless_Aphalloides/blob/main/all_msdin_cds.bed): Genome annotation file of canonical and noncanonical MSDINs in A. phalloides reference genome 10511
- [aphal_msdin_annotations.gff3](https://github.com/LiviaSongster/leaderless_Aphalloides/blob/main/aphal_msdin_annotations.gff3): Genome annotation file of canonical and noncanonical MSDINs in A. phalloides reference genome 10511
- [fasta_files.zip](https://github.com/LiviaSongster/leaderless_Aphalloides/blob/main/fasta_files.zip): fasta files used for MSDIN phylogenies in Park et al. 2026

## Detailed descriptions for [Software S1](https://github.com/LiviaSongster/leaderless_Aphalloides/tree/main/Software%20S1)
Author: Milton T. Drott

This directory contains MSDIN finding scripts from Park et al. 2026 (leaderless MSDINs) and Drott et al. 2023 (leadered MSDINs).
- Please refer to the nested [README_new_v2.txt](https://github.com/LiviaSongster/leaderless_Aphalloides/blob/main/Software_S1/README_new_v2.txt) for detailed information on how to use these scripts and example usage.
- [leadered_v2.zip](https://github.com/LiviaSongster/leaderless_Aphalloides/blob/main/Software_S1/leadered_v2.zip): These scripts were developed by Milton T. Drott for the manuscript entitled <i>[Pangenomics of the death cap mushroom Amanita phalloides, and of Agaricales, reveals dynamic evolution of toxin genes in an invasive range](https://doi.org/10.1038/s41396-023-01432-x)</i>. Please cite accordingly if using this pipeline.
- [leaderless_v2.zip](https://github.com/LiviaSongster/leaderless_Aphalloides/blob/main/Software_S1/leaderless_v2.zip): Scripts have been updated to accommodate leaderless MSDINs by Milton T. Drott for the manuscript entitled <i>[Leaderless RiPPs expand the repertoire of fungal secondary metabolites](https://www.pnas.org/)</i>. Please cite accordingly if using the leaderless portion of the pipeline

<b>CHANGE LOG</b>
December 2026 (V2): -An error causing exceptionally rare issues in the parsing of the terminal codon in the MSDIN_motif_process_runmodes scripts was identified and corrected. The old script has been archived.
                    -The final three scripts were fed to ChatGPT-6 with the prompt to keep identical logic to their original counterparts but to make them run more efficiently. The resulting python3 scripts have now been included in a sub directory. At quick look, these seem to be annoyingly good; they give identical results to the original scripts more than 100x faster. However, these have not been vetted thoroughly and we do not recommend using them without further vetting or at least eventual comparison to the slower original process. Scripts are in archived script folders and late-pipeline results are in 'fast_validation' folder. example usage given below.

## Detailed descriptions for [rnaseq_scripts](https://github.com/LiviaSongster/leaderless_Aphalloides/tree/main/rnaseq_scripts)
Author: Livia D. S. Oster

Code related to RNA Seq data analysis and figure generation for the manuscript by Park et al. 2026 entitled <i>[Leaderless RiPPs expand the repertoire of fungal secondary metabolites]([https://www.pnas.org/](https://doi.org/10.1073/pnas.2529748123))</i>. Please cite accordingly. Hyperlinks will connect to .md markdown files that are rendered in Github. For proper rendering & easier reviewing on your own computer, I recommend you download the [html](https://github.com/LiviaSongster/leaderless_Aphalloides/tree/main/rnaseq_scripts/html) files locally and open them in your .html viewer/browser.
- Script 1 [Add MSDINs to .gff3 gene annotation file](https://github.com/LiviaSongster/leaderless_Aphalloides/blob/main/rnaseq_scripts/Script1_gff.md)
- Script 2 [Read mapping with Hisat2 and Featurecounts](https://github.com/LiviaSongster/leaderless_Aphalloides/blob/main/rnaseq_scripts/Script2_RNAseq_genome_mapping.md)
- Script 3 [Differential expression analysis with DESeq2](https://github.com/LiviaSongster/leaderless_Aphalloides/blob/main/rnaseq_scripts/Script3_DESeq2.md)
- Script 4 [BAM alignment of reads to a leaderless MSDIN gene](https://github.com/LiviaSongster/leaderless_Aphalloides/blob/main/rnaseq_scripts/Script4_leaderless_bam_alignment.md)
