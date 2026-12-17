# Purpose
To complete certain aspects of microbiome amplicon sequencing analysis, namely

1. dealing with pseudoreplicates in the data, 
2. investigating how different samples are from each other (beta diversity) by calculating Bray-Curtis dissimilarity, creating NMDS plots, and testing for significant differences using PERMANOVA, and
3. testing for ASV (amplicon sequence variants, a taxonomic unit) that are significantly different between groups of interest by running differential abundance analysis tests with ALDEx2 and creating heatmaps of the significant results.

# Set Up
Analysis will be done in RStudio. We will be using R packages phyloseq, microbiome, vegan, ggplot2, ALDEx2, and pheatmap. Several (phyloseq, microbiome, ALDEx2) of these are already installed in the [name of environment], but the rest will need to be installed prior to the relevant steps. Libraries needed are listed at the top of each script. We will use the `conda-env/micro-r45` conda environment.

# Input
Data consists of root-associated fungal ITS1 sequence data for 16 wheat varieties ("lines") grown in four replicates at two locations (Parker and Spillman), with three subsamples taken from each replicate. Pre-processing, ASV assignment, and taxonomic assignment steps have already been performed, and the data will be imported as a phyloseq object, which consists of 1) an ASV table with counts for the number of times each ASV was observed in each sample, 2) a taxonomy table of the taxonomic information associated with each ASV, and 3) metadata associated with the samples. The phyloseq object has already been filtered to remove off-target DNA sequences and contaminants from the DNA extraction kit.
If you'd like to run the scripts with the data, it can be copied from `/BIOL598/final_project/its.ps.all.filtering.23.roots.rds`.

Note: Sometimes the term OTU/OTU table is used in place of ASV/ASV table. ASVs are a specific type of OTUs.

# Usage
Scripts should be run in the following order:
1. 1_average_pseudoreps.R to deal with the pseudoreplicates by averaging them and saving a copy of the averaged dataset, which will be used in subsequent scripts
2. 2_repeated_rarefaction.R to rarefy the averaged dataset (a common method of normalizing microbiome sequencing results like these) and calculate the Bray-Curtis dissimilarity (measures how distinct the samples are from each other) before creating NMDS plots of the Bray-Curtis dissimilarity and testing for differences in Bray-Curtis dissimilarity using a PERMANOVA
3. 3_ALDEx2.R to test for ASV that have significantly greater relative abundance in one condition compared to another
4. 4_heatmaps_ALDEx2.R to create visual representations (heatmaps) of the results of the tests run in the ALDEx2.R script

If you'd like to run the scripts with slurm, you can use the run_Rscripts_all.slurm file. Check the beginning of each of the associated R scripts (file names ending in _slurm.R) for customizable input options. Each of the four R scripts require specification of the data file(s) to use, while other options have defaults set. Run using `sbatch run_Rscripts_all.slurm`.

# Output
Output files:
* average_pseudoreps.R will output a phyloseq object where all of the sets have been averaged within their respective reps, in each wheat line and at each location
* repeated_rarefaction.R will output .png files of the graphs and the results of the PERMANOVAs saved as .txt tables
* ALDEx2.R will output the results of the tests, saved as .txt tables
* heatmaps_ALDEx2.R will output the heatmaps of the ALDEx2 results as .png files

An example NMDS plot showing tolerance (color) and location (shape). Points that are closer together have more similar communities. This graph addresses the most important variables, although the other graphs are interesting too.
![NMDS plot for tolerance and location](tolerance.60133.NMDS.png)

The heatmap for the location differential abundance analysis test showing ASV that are significantly different between the two locations. Only significant (p < 0.05) comparisons are shown.
![Heatmap with ASV that are significantly different between the two locations.](its.loc.root.rounded.aldex.heatmap.reorder.png)

The heatmap for the tolerance differential abundance analysis test showing ASV that are significantly different between tolerant and susceptible plants at one location. There were no significant results at the other location. Only significant (p < 0.05) comparisons are shown.
![Heatmap with ASV that are significantly different between tolerant and susceptible plants at Parker Farm.](its.tolerance.parker.root.rounded.aldex.heatmap.reorder.png)

The heatmap for the habit differential abundance analysis test showing ASV that are significantly different between spring and winter plants when the test is run on both soils combined. Only significant (p < 0.05) comparisons are shown.
![Heatmap with ASV that are significantly different between spring and winter plants.](its.habit.both.root.rounded.aldex.heatmap.reorder.png)

The heatmap for the habit differential abundance analysis test showing ASV that are significantly different between spring and winter plants at Parker Farm only. Only significant (p < 0.05) comparisons are shown.
![Heatmap with ASV that are significantly different between spring and winter plants at Parker Farm.](its.habit.parker.root.rounded.aldex.heatmap.reorder.png)

The heatmap for the habit differential abundance analysis test showing ASV that are significantly different between spring and winter plants at Spillman Farm only. Only significant (p < 0.05) comparisons are shown.
![Heatmap with ASV that are significantly different between spring and winter plants at Spillman Farm.](its.habit.spillman.root.rounded.aldex.heatmap.reorder.png)

The results of the PERMANOVA show that rep, location, tolerance and the location:tolerance interaction all significantly (p < 0.05) affect the fungal community composition of the samples, with location explaining the greatest amount of the variance (51%).
