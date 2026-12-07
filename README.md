# Purpose
To complete certain aspects of microbiome amplicon sequencing analysis, namely

1. dealing with pseudoreplicates in the data, 
2. investigating beta diversity by calculating Bray-Curtis dissimilarity, creating NMDS plots, and testing for significant differences using PERMANOVA, and
3. running differential abundance analysis tests with ALDEx2 and creating heatmaps of the significant results.

# Set Up
Analysis will be done in RStudio. We will be using R packages phyloseq, microbiome, vegan, ggplot2, ALDEx2, and pheatmap. Several (phyloseq, microbiome, ALDEx2) of these are already installed in the [name of environment], but the rest will need to be installed prior to the relevant steps. Libraries needed are listed at the top of each script.

# Input
Data consists of root-associated fungal ITS1 sequence data for 16 wheat varieties ("lines") grown in four replicates at two locations (Parker and Spillman), with three subsamples taken from each replicate. Pre-processing, ASV assignment, and taxonomic assignment steps have already been performed, and the data will be imported as a phyloseq object, which consists of 1) an ASV table with counts for the number of times each ASV was observed in each sample, 2) a taxonomy table of the taxonomic information associated with each ASV, and 3) metadata associated with the samples. The phyloseq object has already been filtered to remove off-target DNA sequences, contaminants from the DNA extraction kit, and [something else?]. 

Note: Sometimes the term OTU/OTU table is used in place of ASV/ASV table. ASVs are a specific type of OTUs.

# Usage
Scripts should be run in the following order:
1. average_pseudoreps.R to deal with the pseudoreplicates by averaging them and saving a copy of the averaged dataset, which will be used in subsequent scripts
2. repeated_rarefaction.R to rarefy the averaged dataset (a common method of normalizing microbiome sequencing results like these) and calculate the Bray-Curtis dissimilarity (measures how distinct the samples are from each other) before creating NMDS plots of the Bray-Curtis dissimilarity and testing for differences in Bray-Curtis dissimilarity using a PERMANOVA
3. ALDEx2.R to test for ASV that have significantly greater relative abundance in one condition compared to another
4. heatmaps_ALDEx2.R to create visual representations (heatmaps) of the results of the tests run in the ALDEx2.R script

# Output
Output files:
* average_pseudoreps.R will output a phyloseq object where all of the sets have been averaged within their respective reps, in each wheat line and at each location
* repeated_rarefaction.R will output .png files of the graphs and the results of the PERMANOVAs saved as .txt tables
* ALDEx2.R will output the results of the tests, saved as .txt tables
* heatmaps_ALDEx2.R will output the heatmaps of the ALDEx2 results as .png files
