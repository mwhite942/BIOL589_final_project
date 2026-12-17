###Average over the sets (pseudoreps) and save the dataset###

library(phyloseq)

setwd('/home/marita.white/BIOL589/final_project')

###pass inputs and parameters via named flags###
library(optparse)

option_list <- list(
  make_option(c("-d", "--data"), type = "character", help = "Data file")
)
opt <- parse_args(OptionParser(option_list = option_list))

data.file <- opt$data

####################################################################################################

#get data
its.roots <- readRDS(data.file)

#average the ASV counts within each rep (over the sets)
#first, make separate phyloseqs for each line at each location
its.p <- subset_samples(its.roots, loc == 'P')
its.s <- subset_samples(its.roots, loc == 'S')

#subset by line in each location
for(i in 1:16) {
  subsample <- subset_samples(its.p, line == `i`)
  do.call('<-', list(paste('its.p', i, sep = '.'), subsample))
}

for(i in 1:16) {
  subsample <- subset_samples(its.s, line == `i`)
  do.call('<-', list(paste('its.s', i, sep = '.'), subsample))
}
#now I have each line in each location in a separate phyloseq

#next, subset each of those phyloseqs so each rep is in its own phyloseq
#list of all the phyloseqs
parker.phyloseqs <- c(its.p.1, its.p.10, its.p.11, its.p.12, its.p.13, its.p.14, its.p.15, its.p.16, its.p.2, its.p.3, its.p.4, its.p.5, its.p.6, its.p.7, its.p.8, its.p.9)
#list of strings of the names of the phyloseqs
parker.phyloseqs2 <- c('its.p.1', 'its.p.10', 'its.p.11', 'its.p.12', 'its.p.13', 'its.p.14', 'its.p.15', 'its.p.16', 'its.p.2', 'its.p.3', 'its.p.4', 'its.p.5', 'its.p.6', 'its.p.7', 'its.p.8', 'its.p.9')
names <- c()
phylos <- c()
for(i in 1:16) {
  for(j in 1:4) {
    subsample <- subset_samples(parker.phyloseqs[[i]], rep == `j`) #subsample phyloseqs by replicate
    do.call('<-', list(paste(parker.phyloseqs2[i], j, sep = '.'), subsample)) #rename the subsampled phyloseq
    names <- c(names, list(paste(parker.phyloseqs2[i], j, sep = '.')))
    phylos <- c(phylos, subsample)
  }
}

#repeat for Spillman location
spillman.phyloseqs <- c(its.s.1, its.s.10, its.s.11, its.s.12, its.s.13, its.s.14, its.s.15, its.s.16, its.s.2, its.s.3, its.s.4, its.s.5, its.s.6, its.s.7, its.s.8, its.s.9)
spillman.phyloseqs2 <- c('its.s.1', 'its.s.10', 'its.s.11', 'its.s.12', 'its.s.13', 'its.s.14', 'its.s.15', 'its.s.16', 'its.s.2', 'its.s.3', 'its.s.4', 'its.s.5', 'its.s.6', 'its.s.7', 'its.s.8', 'its.s.9')
for(i in 1:16) {
  for(j in 1:4) {
    subsample <- subset_samples(spillman.phyloseqs[[i]], rep == `j`)
    do.call('<-', list(paste(spillman.phyloseqs2[i], j, sep = '.'), subsample))
    phylos <- c(phylos, subsample)
    names <- c(names, list(paste(spillman.phyloseqs2[i], j, sep = '.')))
  }
}

#pull out OTU tables from each of the phyloseqs so I can average the OTU counts
count <- 1
otu.tabs <- list()
for(i in phylos) {
  otus <- otu_table(i)
  do.call('<-', list(paste(names[count], 'otus', sep = '.'), otus))
  otu.tabs[[count]] <- otus
  count <- count + 1
}

#average across the rows in each otu table
otu.avg <- c()
for(i in otu.tabs) {
  df <- as.data.frame(i)
  avgs <- rowMeans(df)
  otu.avg <- cbind(otu.avg, avgs)
}

colnames(otu.avg) <- names

#make new metadata to fit the averaged data
metadata <- sample_data(its.roots)
metadata.avg <- metadata[,c(-1, -5)] #get rid of sample name and set
rownames(metadata.avg) <- c()
metadata.avg <- unique(metadata.avg)
metadata.avg <- metadata.avg[-c(129),] #remove the last row which is all NA for some reason
row.names(metadata.avg) <- colnames(otu.avg)

#make and save a phyloseq with the averaged data
taxa <- tax_table(its.roots)
ps.avg <- phyloseq(otu_table(otu.avg, taxa_are_rows = T), 
                   tax_table(taxa),
                   sample_data(metadata.avg))
saveRDS(ps.avg, 'its.averaged.over.sets_slurm.rds') #comment out after running to avoid accidentally re-running when I don't have the data loaded and re-writing a blank copy over my averaged copy

print("Average_pseudoreps script finished")