###Run ALDEx2 tests for the ITS root data set on the averaged data###

library(phyloseq)
library(microbiome) #for filtering data
library(ALDEx2)

setwd('/home/marita.white/BIOL589/final_project')

###pass inputs and parameters via named flags###
library(optparse)

option_list <- list(
  make_option(c("-d", "--data"), type = "character", help = "Data file"),
  make_option(c("-p", "--preval"), type = "integer", default = 0.1, help = "Prevalance level for filtering")
)
opt <- parse_args(OptionParser(option_list = option_list))

data_file <- opt$data
preval <- opt$preval

####################################################################################################

#get averaged data
#its <- readRDS('its.averaged.over.sets.rds')
print("Reading in data file for ALDEx2")
its <- readRDS(data_file)

#round averaged counts (ALDEx2 will only accept whole numbers)
otus <- as.data.frame(otu_table(its))
otus.round <- round(otus)
taxa <- tax_table(its)
metadata <- sample_data(its)
its.round <- phyloseq(otu_table(otus.round, taxa_are_rows = T), 
                      tax_table(taxa),
                      sample_data(metadata))

#filter to remove rare taxa (common in this kind of test)
#make zotu category in taxa table
taxa <- as.data.frame(tax_table(its.round))
otus <- otu_table(its.round)
metadata <- sample_data(its.round)
taxa$zotus <- rownames(taxa)
taxa.mat <- as.matrix(taxa)
its <- phyloseq(otu_table(otus, taxa_are_rows = T), 
                tax_table(taxa.mat),
                sample_data(metadata))
#removing taxa with < 10% prevalence
its.sub <- aggregate_rare(its, level = 'zotus', detection = 0, prevalence = preval)
#View(tax_table(its.sub))
#this leaves 975 ASV
#remove "Other" category (added in when removing rare taxa)
otus <- as.data.frame(otu_table(its.sub))
otus1 <- otus[!(rownames(otus) == "Other"),]
taxa <- tax_table(its.sub)
metadata <- sample_data(its.sub)
its.sub <- phyloseq(otu_table(otus1, taxa_are_rows = T), tax_table(taxa), sample_data(metadata))
#View(tax_table(its.sub))

####################################################################################################
###Run the tests###

#location
SvP.aldex <- aldex(data.frame(otu_table(its.sub)), sample_data(its.sub)$loc, mc.samples=128, test="t", effect=TRUE, include.sample.summary=FALSE, denom="all", verbose=FALSE, paired.test=FALSE, gamma=NULL)
#start 9:57 am, done 9:57 am
#507 significant ASV
#save the results
write.table(SvP.aldex, file = 'Loc.its.root.aldex_slurm.txt', row.names = T, sep = '\t')

#tolerance
#remove lines 9 & 10
its.no89 <- subset_samples(its.sub, !is.na(tolerance))
#View(sample_data(its.no89)) #double-check filtering

#both locations together
tol.aldex <- aldex(data.frame(otu_table(its.no89)), sample_data(its.no89)$tolerance, mc.samples=128, test='t', effect=T, include.sample.summary=F, denom='all', verbose=F, paired.test=F, gamma=NULL)
#nothing significant

#Spillman alone
its.no89.s <- subset_samples(its.no89, loc == 'S')
tol.aldex.s <- aldex(data.frame(otu_table(its.no89.s)), sample_data(its.no89.s)$tolerance, mc.samples=128, test='t', effect=T, include.sample.summary=F, denom='all', verbose=F, paired.test=F, gamma=NULL)
#nothing significant (p > 0.9)

#Parker alone
its.no89.p <- subset_samples(its.no89, loc == 'P')
tol.aldex.p <- aldex(data.frame(otu_table(its.no89.p)), sample_data(its.no89.p)$tolerance, mc.samples=128, test='t', effect=T, include.sample.summary=F, denom='all', verbose=F, paired.test=F, gamma=NULL)
#2 significant ASV (493 & 500)
#save the results
write.table(tol.aldex.p, file = 'Tolerance-Parker.its.root.aldex_slurm.txt', row.names = T, sep = '\t')

#habit
#both locations
habit.aldex <- aldex(data.frame(otu_table(its.sub)), sample_data(its.sub)$habit, mc.samples=128, test='t', effect=T, include.sample.summary=F, denom='all', verbose=F, paired.test=F, gamma=NULL)
#ASV54 is significant
#save the results
write.table(habit.aldex, file = 'Habit-both.its.root.aldex_slurm.txt', row.names = T, sep = '\t')

#Spillman
its.s <- subset_samples(its.sub, loc == 'S')
habit.aldex.s <- aldex(data.frame(otu_table(its.s)), sample_data(its.s)$habit, mc.samples=128, test='t', effect=T, include.sample.summary=F, denom='all', verbose=F, paired.test=F, gamma=NULL)
#ASV 54 still significant
#save the results
write.table(habit.aldex.s, file = 'Habit-Spillman.its.root.aldex_slurm.txt', row.names = T, sep = '\t')

#Parker
its.p <- subset_samples(its.sub, loc == 'P')
habit.aldex.p <- aldex(data.frame(otu_table(its.p)), sample_data(its.p)$habit, mc.samples=128, test='t', effect=T, include.sample.summary=F, denom='all', verbose=F, paired.test=F, gamma=NULL)
#12 significant ASV, with 54 as the most significant (lowest p)
#save the results
write.table(habit.aldex.p, file = 'Habit-Parker.its.root.aldex_slurm.txt', row.names = T, sep = '\t')
