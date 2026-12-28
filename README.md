# Feedlot_Feces_Catch_Basins

This repository contains all of the code required to replicate the analysis in the manuscript "Genetic Potential and Activity Differ Between Feedlot Catch Basins and Feces: *Salmonella* Serovar Composition, Microbial Communities, and Resistomes Assessed by Culture, Metagenomics, and Metatranscriptomics"


Raw sequence reads have been made publically available at NCBI's SRA under the BioProject PRJNA1425094 


### [Bioinformatic_pipeline.md](Bioinformatic_pipeline.md)
Steps used to generate taxonomy, antimicrobial resistance gene (ARG), and functional gene and pathway count tables.

### [Feedlot_CatchBasins_Functional_HUMAnN_Analysis.R](Feedlot_CatchBasins_Functional_HUMAnN_Analysis.R)
R code to generate figures for functional genes and pathways.

### [Feedlot_CatchBasins_Microbiome_Analysis.R](Feedlot_CatchBasins_Microbiome_Analysis.R)
R code to generate figures for microbial taxonomy.

### [Feedlot_CatchBasins_Resistome_Analysis.R](Feedlot_CatchBasins_Resistome_Analysis.R)
R code to generate figures for the resistome (ARGs).

### [Feedlot_CatchBasins_Salmonella_SeroSeq.R](Feedlot_CatchBasins_Salmonella_SeroSeq.R)
R code to generate figures for *Salmonella enterica* serovars.

### [Feedlot_CatchBasins_Salmonella_Fishers.R](Feedlot_CatchBasins_Salmonella_Fishers.R)
R code to perform Fisher's exact tests on *Salmonella enterica* culture status in catch basins (CB) and feces.

### [Feedlot_CatchBasins_Reads_Bioinformatic_Pipeline.R](Feedlot_CatchBasins_Reads_Bioinformatic_Pipeline.R)
R code to summarize read counts obtained at each step of the bioinformatic pipeline.

### [Feedlot_CatchBasins_SequencingDepth_HostRemoval_Figures.R](Feedlot_CatchBasins_SequencingDepth_HostRemoval_Figures.R)
R code to generate figures for sequencing depth and host removal read counts.
