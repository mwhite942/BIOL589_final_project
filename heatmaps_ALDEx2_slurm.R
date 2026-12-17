###Make heatmaps of the significant results from the ALDEx2 tests###

library(pheatmap)
library(phyloseq)

setwd('/home/marita.white/BIOL589/final_project')

###pass inputs and parameters via named flags###
library(optparse)

option_list <- list(
  make_option(c("-l", "--locdata"), type = "character", help = "Location data file"),
  make_option(c("-t", "--toldata"), type = "character", help = "Tolerance data file"),
  make_option(c("-b", "--bothhabdata"), type = "character", help = "Habit data (both soils) file"),
  make_option(c("-s", "--shabdata"), type = "character", help = "Habit data (Spillman) file"),
  make_option(c("-p", "--phabdata"), type = "character", help = "Habit data (Parker) file")
)
opt <- parse_args(OptionParser(option_list = option_list))

loc_data <- opt$locdata
tol_data <- opt$toldata
hab_data <- opt$bothhabdata
s_hab_data <- opt$shabdata
p_hab_data <- opt$phabdata

####################################################################################################
###functions for long, repetitive tasks###

#make significance star vectors
star.vector <- function(sig.vector, plot.df) {
  star <- c()
  for(i in row.names(plot.df)) {
    if (i %in% row.names(sig.vector) & sig.vector[c(`i`),9] < 0.0001) {
      star <- c(star, '***')
      #print(sig.vector[c(`i`),9])
    }
    else if (i %in% row.names(sig.vector) & sig.vector[c(`i`),9] < 0.001) {
      star <- c(star, '**')
      #print(sig.vector[c(`i`),2])
    }
    else if (i %in% row.names(sig.vector)) {
      star <- c(star, '*')
    }
    else {star <- c(star, ' ')}
  }
  return(star)
}

####################################################################################################

###location###
#read in data
#loc <- read.table('Loc.its.root.aldex.txt')
loc <- read.table(loc_data)

#filter to only keep significant results
loc.sig <- loc[loc$we.eBH < 0.05 & loc$wi.eBH < 0.05,]

#subset the rows I need for plotting & change names to be what I want the plot to be labeled as
loc.plot <- loc.sig[,2:3]
colnames(loc.plot) <- c('Parker', 'Spillman')

#get taxonomic info
its <- readRDS('its.averaged.over.sets.rds')
taxa <- as.data.frame(tax_table(its))
taxa$zotus <- rownames(taxa)

#loc.tax <- as.data.frame(get.taxa(taxa, loc.plot))

#sig.taxa.loc <- taxa[which(loc.sig$we.eBH < 0.05),]

sig.taxa.loc <- taxa[rownames(loc.sig),]
#check
#rownames(sig.taxa.loc) == rownames(loc.sig)
print('Check the rownames are the same:')
identical(rownames(sig.taxa.loc), rownames(loc.sig))

#re-order taxonomic data and just keep the most informative columns
loc.taxa.order <- sig.taxa.loc[order(sig.taxa.loc$Phylum, sig.taxa.loc$Class, sig.taxa.loc$Order, sig.taxa.loc$Family, sig.taxa.loc$Genus),]

#just keep the lowest taxonomic unit with info
for (i in 1:(length(loc.taxa.order$Genus))) {
  if (!is.na(loc.taxa.order$Genus[i])) {
    loc.taxa.order$Name[i] <- loc.taxa.order$Genus[i]
  }
  else if (!is.na(loc.taxa.order$Family[i])) {
    loc.taxa.order$Name[i] <- loc.taxa.order$Family[i]
  }
  else if (!is.na(loc.taxa.order$Order[i])) {
    loc.taxa.order$Name[i] <- loc.taxa.order$Order[i]
  }
  else if (!is.na(loc.taxa.order$Class[i])) {
    loc.taxa.order$Name[i] <- loc.taxa.order$Class[i]
  }
  else if (!is.na(loc.taxa.order$Phylum[i])) {
    loc.taxa.order$Name[i] <- loc.taxa.order$Phylum[i]
  }
}

#replace zotu with ASV
loc.taxa.order$ASV <- loc.taxa.order$zotus
substr(loc.taxa.order$ASV, 1, 4) <- 'ASV '

#combine taxonomic info with the ASV number
loc.taxa.order$Name2 <- paste(loc.taxa.order$ASV, loc.taxa.order$Name)

#order loc.plot in the same order as loc.taxa.order
loc.plot.order <- loc.plot[order(factor(rownames(loc.plot), levels = rownames(loc.taxa.order))),]
#check
#rownames(loc.plot.order) == rownames(loc.taxa.order)
print('Check the rownames are the same:')
identical(rownames(loc.plot.order), rownames(loc.taxa.order))

#get significance stars
loc.stars <- star.vector(loc.sig, loc.plot.order)
loc.stars <- cbind(loc.stars, loc.stars)
loc.stars <- as.matrix(loc.stars)

#change the rownames of the plotting dataset to the taxonomic information
rownames(loc.plot.order) <- loc.taxa.order$Name2

#make heatmap
pheatmap(loc.plot.order, cluster_rows = F, cluster_cols = F, display_numbers = loc.stars, fontsize = 8, filename = 'its.loc.root.rounded.aldex.heatmap.reorder_slurm.png', height = 72)


####################################################################################################

###heatmap for tolerance at Parker###

#get data
#tol <- read.table('Tolerance-Parker.its.root.aldex.txt')
tol <- read.table(tol_data)

#filter to only have significant results
tol.sig <- tol[tol$we.eBH < 0.05 & tol$wi.eBH < 0.05,]

#subset the rows I need for plotting & change names to be what I want the plot to be labeled as
tol.plot <- tol.sig[,2:3]
colnames(tol.plot) <- c('Susceptible', 'Tolerant')

#get taxonomic info
its <- readRDS('its.averaged.over.sets.rds')
taxa <- as.data.frame(tax_table(its))
taxa$zotus <- rownames(taxa)

sig.taxa.tol <- taxa[rownames(tol.sig),]
#check
#rownames(sig.taxa.tol) == rownames(tol.sig)
print('Check the rownames are the same:')
identical(rownames(sig.taxa.tol), rownames(tol.sig))

#re-order taxonomic data and just keep the most informative columns
tol.taxa.order <- sig.taxa.tol[order(sig.taxa.tol$Phylum, sig.taxa.tol$Class, sig.taxa.tol$Order, sig.taxa.tol$Family, sig.taxa.tol$Genus),]

#just keep the lowest taxonomic unit with info
for (i in 1:(length(tol.taxa.order$Genus))) {
  if (!is.na(tol.taxa.order$Genus[i])) {
    tol.taxa.order$Name[i] <- tol.taxa.order$Genus[i]
  }
  else if (!is.na(tol.taxa.order$Family[i])) {
    tol.taxa.order$Name[i] <- tol.taxa.order$Family[i]
  }
  else if (!is.na(tol.taxa.order$Order[i])) {
    tol.taxa.order$Name[i] <- tol.taxa.order$Order[i]
  }
  else if (!is.na(tol.taxa.order$Class[i])) {
    tol.taxa.order$Name[i] <- tol.taxa.order$Class[i]
  }
  else if (!is.na(tol.taxa.order$Phylum[i])) {
    tol.taxa.order$Name[i] <- tol.taxa.order$Phylum[i]
  }
}

#replace zotu with ASV
tol.taxa.order$ASV <- tol.taxa.order$zotus
substr(tol.taxa.order$ASV, 1, 4) <- 'ASV '

#combine taxonomic info with the ASV number
tol.taxa.order$Name2 <- paste(tol.taxa.order$ASV, tol.taxa.order$Name)

#order tol.plot in the same order as tol.taxa.order
tol.plot.order <- tol.plot[order(factor(rownames(tol.plot), levels = rownames(tol.taxa.order))),]
#check
#rownames(tol.plot.order) == rownames(tol.taxa.order)
print('Check the rownames are the same:')
identical(rownames(tol.plot.order), rownames(tol.taxa.order))

#get significance stars
tol.stars <- star.vector(tol.sig, tol.plot.order)
tol.stars <- cbind(tol.stars, tol.stars) #I need a matrix that has one entry per cell of the heatmap
tol.stars <- as.matrix(tol.stars)

#change the rownames of the plotting dataset to the taxonomic information
rownames(tol.plot.order) <- tol.taxa.order$Name2

#make heatmap
pheatmap(tol.plot.order, cluster_rows = F, cluster_cols = F, display_numbers = tol.stars, fontsize = 24, filename = 'its.tolerance.parker.root.rounded.aldex.heatmap.reorder_slurm.png', width = 8, height = 4)


###heatmaps for habit###

#both soils
#get data
#habit <- read.table('Habit-both.its.root.aldex.txt')
habit <- read.table(hab_data)

#filter for significant results
habit.sig <- habit[habit$we.eBH < 0.05 & habit$wi.eBH < 0.05,]

#subset the rows I need for plotting & change names to be what I want the plot to be labeled as
habit.plot <- habit.sig[,2:3]
colnames(habit.plot) <- c('Spring', 'Winter')

#get taxonomic info
its <- readRDS('its.averaged.over.sets.rds')
taxa <- as.data.frame(tax_table(its))
taxa$zotus <- rownames(taxa)

sig.taxa.habit <- taxa[rownames(habit.sig),]
#check
#rownames(sig.taxa.habit) == rownames(habit.sig)
print('Check the rownames are the same:')
identical(rownames(sig.taxa.habit), rownames(habit.sig))

#no need to reorder since there is only one significant result

#just keep the lowest taxonomic unit with info
for (i in 1:(length(sig.taxa.habit$Genus))) {
  if (!is.na(sig.taxa.habit$Genus[i])) {
    sig.taxa.habit$Name[i] <- sig.taxa.habit$Genus[i]
  }
  else if (!is.na(sig.taxa.habit$Family[i])) {
    sig.taxa.habit$Name[i] <- sig.taxa.habit$Family[i]
  }
  else if (!is.na(sig.taxa.habit$Order[i])) {
    sig.taxa.habit$Name[i] <- sig.taxa.habit$Order[i]
  }
  else if (!is.na(sig.taxa.habit$Class[i])) {
    sig.taxa.habit$Name[i] <- sig.taxa.habit$Class[i]
  }
  else if (!is.na(sig.taxa.habit$Phylum[i])) {
    sig.taxa.habit$Name[i] <- sig.taxa.habit$Phylum[i]
  }
}

#replace zotu with ASV
sig.taxa.habit$ASV <- sig.taxa.habit$zotus
substr(sig.taxa.habit$ASV, 1, 4) <- 'ASV '

#combine taxonomic info with the ASV number
sig.taxa.habit$Name2 <- paste(sig.taxa.habit$ASV, sig.taxa.habit$Name)

#get significance stars
habit.stars <- star.vector(habit.sig, habit.plot)
habit.stars <- cbind(habit.stars, habit.stars) #I need a matrix that has one entry per cell of the heatmap
habit.stars <- as.matrix(habit.stars)

#change the rownames of the plotting dataset to the taxonomic information
rownames(habit.plot) <- sig.taxa.habit$Name2

#make heatmap
pheatmap(habit.plot, cluster_rows = F, cluster_cols = F, display_numbers = habit.stars, fontsize = 24, filename = 'its.habit.both.root.rounded.aldex.heatmap.reorder_slurm.png', width = 8, height = 4)


#habit at Spillman
#get data
#habit.s <- read.table('Habit-Spillman.its.root.aldex.txt')
habit.s <- read.table(s_hab_data)

#filter for significance
habit.s.sig <- habit.s[habit.s$we.eBH < 0.05 & habit.s$wi.eBH < 0.05,]

#subset the rows I need for plotting & change names to be what I want the plot to be labeled as
habit.s.plot <- habit.s.sig[,2:3]
colnames(habit.s.plot) <- c('Spring', 'Winter')

#get taxonomic info
its <- readRDS('its.averaged.over.sets.rds')
taxa <- as.data.frame(tax_table(its))
taxa$zotus <- rownames(taxa)

sig.taxa.habit.s <- taxa[rownames(habit.s.sig),]
#check
#rownames(sig.taxa.habit.s) == rownames(habit.s.sig)
print('Check the rownames are the same:')
identical(rownames(sig.taxa.habit.s), rownames(habit.s.sig))

#no need to reorder since there is only one significant result

#just keep the lowest taxonomic unit with info
for (i in 1:(length(sig.taxa.habit.s$Genus))) {
  if (!is.na(sig.taxa.habit.s$Genus[i])) {
    sig.taxa.habit.s$Name[i] <- sig.taxa.habit.s$Genus[i]
  }
  else if (!is.na(sig.taxa.habit.s$Family[i])) {
    sig.taxa.habit.s$Name[i] <- sig.taxa.habit.s$Family[i]
  }
  else if (!is.na(sig.taxa.habit.s$Order[i])) {
    sig.taxa.habit.s$Name[i] <- sig.taxa.habit.s$Order[i]
  }
  else if (!is.na(sig.taxa.habit.s$Class[i])) {
    sig.taxa.habit.s$Name[i] <- sig.taxa.habit.s$Class[i]
  }
  else if (!is.na(sig.taxa.habit.s$Phylum[i])) {
    sig.taxa.habit.s$Name[i] <- sig.taxa.habit.s$Phylum[i]
  }
}

#replace zotu with ASV
sig.taxa.habit.s$ASV <- sig.taxa.habit.s$zotus
substr(sig.taxa.habit.s$ASV, 1, 4) <- 'ASV '

#combine taxonomic info with the ASV number
sig.taxa.habit.s$Name2 <- paste(sig.taxa.habit.s$ASV, sig.taxa.habit.s$Name)

#get significance stars
habit.s.stars <- star.vector(habit.s.sig, habit.s.plot)
habit.s.stars <- cbind(habit.s.stars, habit.s.stars) #I need a matrix that has one entry per cell of the heatmap
habit.s.stars <- as.matrix(habit.s.stars)

#change the rownames of the plotting dataset to the taxonomic information
rownames(habit.s.plot) <- sig.taxa.habit.s$Name2

#make heatmap
pheatmap(habit.s.plot, cluster_rows = F, cluster_cols = F, display_numbers = habit.stars, fontsize = 24, filename = 'its.habit.spillman.root.rounded.aldex.heatmap.reorder_slurm.png', width = 8, height = 4)

###habit at Parker###
#get data
#habit.p <- read.table('Habit-Parker.its.root.aldex.txt')
habit.p <- read.table(p_hab_data)

#filter to keep only significant results
habit.p.sig <- habit.p[habit.p$we.eBH < 0.05 & habit.p$wi.eBH < 0.05,]

#subset the rows I need for plotting & change names to be what I want the plot to be labeled as
habit.p.plot <- habit.p.sig[,2:3]
colnames(habit.p.plot) <- c('Spring', 'Winter')

#get taxonomic info
its <- readRDS('its.averaged.over.sets.rds')
taxa <- as.data.frame(tax_table(its))
taxa$zotus <- rownames(taxa)

sig.taxa.habit.p <- taxa[rownames(habit.p.sig),]
#check
#rownames(sig.taxa.habit.p) == rownames(habit.p.sig)
print('Check the rownames are the same:')
identical(rownames(sig.taxa.habit.p), rownames(habit.p.sig))

#re-order taxonomic data and just keep the most informative columns
habit.p.taxa.order <- sig.taxa.habit.p[order(sig.taxa.habit.p$Phylum, sig.taxa.habit.p$Class, sig.taxa.habit.p$Order, sig.taxa.habit.p$Family, sig.taxa.habit.p$Genus),]

#just keep the lowest taxonomic unit with info
for (i in 1:(length(habit.p.taxa.order$Genus))) {
  if (!is.na(habit.p.taxa.order$Genus[i])) {
    habit.p.taxa.order$Name[i] <- habit.p.taxa.order$Genus[i]
  }
  else if (!is.na(habit.p.taxa.order$Family[i])) {
    habit.p.taxa.order$Name[i] <- habit.p.taxa.order$Family[i]
  }
  else if (!is.na(habit.p.taxa.order$Order[i])) {
    habit.p.taxa.order$Name[i] <- habit.p.taxa.order$Order[i]
  }
  else if (!is.na(habit.p.taxa.order$Class[i])) {
    habit.p.taxa.order$Name[i] <- habit.p.taxa.order$Class[i]
  }
  else if (!is.na(habit.p.taxa.order$Phylum[i])) {
    habit.p.taxa.order$Name[i] <- habit.p.taxa.order$Phylum[i]
  }
}

#replace zotu with ASV
habit.p.taxa.order$ASV <- habit.p.taxa.order$zotus
substr(habit.p.taxa.order$ASV, 1, 4) <- 'ASV '

#combine taxonomic info with the ASV number
habit.p.taxa.order$Name2 <- paste(habit.p.taxa.order$ASV, habit.p.taxa.order$Name)

#order habit.p.plot in the same order as habit.p.taxa.order
habit.p.plot.order <- habit.p.plot[order(factor(rownames(habit.p.plot), levels = rownames(habit.p.taxa.order))),]
#check
#rownames(habit.p.plot.order) == rownames(habit.p.taxa.order)
print('Check the rownames are the same:')
identical(rownames(habit.p.plot.order), rownames(habit.p.taxa.order))

#get significance stars
habit.p.stars <- star.vector(habit.p.sig, habit.p.plot.order)
habit.p.stars <- cbind(habit.p.stars, habit.p.stars) #I need a matrix that has one entry per cell of the heatmap
habit.p.stars <- as.matrix(habit.p.stars)

#change the rownames of the plotting dataset to the taxonomic information
rownames(habit.p.plot.order) <- habit.p.taxa.order$Name2

#make heatmap
pheatmap(habit.p.plot.order, cluster_rows = F, cluster_cols = F, display_numbers = habit.p.stars, fontsize = 24, filename = 'its.habit.parker.root.rounded.aldex.heatmap.reorder_slurm.png', width = 8, height = 6)
