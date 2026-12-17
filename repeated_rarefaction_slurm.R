###Repeatedly rarefy the ITS root dataset, calculate Bray-Curtis distances, make associated graphs, and run a PERMANOVA to test for differences in Bray-Curtis distances###

###################################################################################################

###vegan has a function that will repeatedly rarefy, calculate a distance matrix for each instance, and return an averaged matrix.###

library(phyloseq)
library(vegan)
library(ggplot2)
library(microbiome)

setwd('/home/marita.white/BIOL589/final_project')

###pass inputs and parameters via named flags###
library(optparse)

option_list <- list(
  make_option(c("-d", "--data"), type = "character", help = "Data file"),
  make_option(c("-i", "--numiteration"), type = "integer", default = 1000, help = "Number of interations for avgdist()"),
  make_option(c("-l", "--loccol"), type = "character", default = c('firebrick3', 'darkorange1'), help = "Vector of plot colors for location plot (2 levels)"),
  make_option(c("-t", "--tolcol"), type = "character", default = c('turquoise1', 'purple', 'darkgray'), help = "Vector of plot colors for tolerance plot (3 levels)"),
  make_option(c("-w", "--habcol"), type = "character", default = c('mediumspringgreen', 'goldenrod2'), help = "Vector of plot colors for habit plot (2 levels)"),
  make_option(c("-v", "--linecol"), type = "character", default = c('darkslategray','brown','darkgreen','darkkhaki','darkblue','mediumturquoise','red','orange','yellow','#00ff00','mediumspringgreen','blue','orchid','thistle','#ff00ff','dodgerblue'), help = "Vector of colors for line plot (12 levels)"),
  make_option(c("-p", "--permut"), type = "integer", default = 9999, help = "Number of permutations for PERMANOVA")
)
opt <- parse_args(OptionParser(option_list = option_list))

data_file <- opt$data
iter <- opt$numiteration
loc_col <- opt$loccol
tol_col <- opt$tolcol
hab_col <- opt$habcol
line_col <- opt$linecol
perm <- opt$permut

####################################################################################################

#read in averaged data
#its.root <- readRDS('its.averaged.over.sets.rds')
its.root <- readRDS(data_file)
print("Beta diversity data loaded")
#View(otu_table(its.root))

#look at the library sizes to figure out a good rarefaction depth
# count <- 0
# for (i in 1:dim(sample_data(its.root))[1]) {
#   if (sample_sums(its.root)[i] < 33124) { #change number to test for different library sizes
#     count <- count + 1 #counts the number of samples that will be removed in the rarefaction with that library size
#     print(sample_sums(its.root)[i])
#   }
# }
# count

#2 samples < 30000 (both Parker)
#6 < 40000 (all Parker)
#13 < 50000 (2 Spillman)
#18 < 60000 (3 Spillman)
#30 < 70000 (7 Spillman)
#51 < 80000

#Ideally, I'd rarefy between 60,000 and 70,000, where the number of samples starts increasing much faster. However, this removes all of the P.11 samples and 3 of the 4 P.12 samples. To have at least 2 of each, I could rarefy to 33124. Try once with 60138 and once with 33124 and compare.

#rarefy and calculate averaged distance matrix
#do with a smaller iteration number first to test out
#pull out the otu table 
its.otu <- otu_table(its.root)
its.otu <- as.data.frame(its.otu)
#this function only works with whole numbers, so round the averages
its.otu.round <- round(its.otu)
#transpose the OTU table
its.otu.round.t <- t(its.otu.round) #otherwise, it does it on zOTUs rather than samples

#recheck library sizes since rounding probably altered them slightly
# for (i in 1:dim(its.otu.round)[2]) {
#   if (colSums(its.otu.round[i]) < 33099) {
#     count <- count + 1
#     print(colSums(its.otu.round[i]))
#   }
# }
#now to have at least 2 samples for each location/line combination, I need to rarefy to 33099

#rarefy and calculate the distance
its.bc.sm.33099 <- avgdist(its.otu.round.t, 33099, distfun = vegdist, meanfun = mean, iterations = 50, dmethod = 'bray')
#started 10:18 am, finishes in < 1 min
#warning that the following were removed because they were below sampling depth: its.p.11.1, its.p.12.3, its.p.12.4

#now, in order to plot, I need to run the distance matrix through an NMDS
set.seed(24) #for reproducibility
NMDS.sm.33099 <- monoMDS(its.bc.sm.33099)
plot(NMDS.sm.33099, type = 'p')
print('monoMDS output:')
print(NMDS.sm.33099)
#Stress: 0.06919351 Stress type 1, weak ties Scores scaled to unit root mean square, rotated to principal components Stopped after 70 iterations: Stress nearly unchanged (ratio > sratmax)

NMDS.sm.33099.points <- data.frame(NMDS.sm.33099$points)

#get the metadata
metadata <- as(sample_data(its.root), 'data.frame')
#remove rows in metadata that were removed from the OTU table during rarefaction
j <- 0
metadata1 <- metadata
to.rm <- rownames(metadata)[!(rownames(metadata) %in% rownames(NMDS.sm.33099.points))]
for (i in 1:length(metadata$loc)) {
  i <- as.numeric(i)
  if (rownames(metadata)[i] %in% to.rm) {
    #print(i)
    #print(rownames(metadata)[i])
    metadata1 <- metadata1[-(i - j),]
    j <- j + 1
  }
}
NMDS.sm.33099.meta1 <- cbind(metadata1, NMDS.sm.33099.points)

#a plot to test
#location
ggplot(data = NMDS.sm.33099.meta1, aes(x = MDS1, y = MDS2, col = loc)) +
  geom_point() +
  scale_color_manual(values = c('firebrick3', 'darkorange1'), name = 'Location', labels = c('Parker', 'Spillman')) +
  theme_bw()


###Now, re-do the avgdist() calculation with more iterations###
its.bc.33099 <- avgdist(its.otu.round.t, 33099, distfun = vegdist, meanfun = mean, iterations = iter, dmethod = 'bray')
#start 10:53 am, done 10:59 am
#samples removed: its.p.11.1, its.p.12.3, its.p.12.4

#NMDS
set.seed(24) #for reproducibility
NMDS.33099 <- monoMDS(its.bc.33099)
plot(NMDS.33099, type = 'p')
print('monoMDS output:')
print(NMDS.33099)
#Stress: 0.08243572 Stress type 1, weak ties Scores scaled to unit root mean square, rotated to principal components Stopped after 63 iterations: Scale factor of gradient nearly zero (< sfgrmin)

#metadata from the test set can be reused since it's still the same
NMDS.33099.points <- data.frame(NMDS.33099$points)
NMDS.33099.meta1 <- cbind(metadata1, NMDS.33099.points)

#plots
#location
loc.33099 <- ggplot(data = NMDS.33099.meta1, aes(x = MDS1, y = MDS2, col = loc)) +
  geom_point() +
  scale_color_manual(values = loc_col, name = 'Location', labels = c('Parker', 'Spillman')) +
  theme_bw()
ggsave('location.33099.NMDS_slurm.png', loc.33099)

#tolerance
tol.33099 <- ggplot(data = NMDS.33099.meta1, aes(x = MDS1, y = MDS2, col = tolerance, shape = loc)) +
  geom_point() +
  scale_color_manual(values = c('turquoise1', 'purple', 'darkgray'), name = '', labels = c('Susceptible', 'Tolerant', 'OK21108/21109')) +
  scale_shape_manual(values = c(16, 17), name = 'Location', labels = c('Parker', 'Spillman')) +
  #stat_ellipse() +
  theme_bw()
ggsave('tolerance.33099.NMDS_slurm.png', tol.33099)

#habit
habit.33099 <- ggplot(data = NMDS.33099.meta1, aes(x = MDS1, y = MDS2, col = habit)) +
  geom_point() +
  scale_color_manual(values = c('mediumspringgreen', 'goldenrod2')) +
  theme_bw()
ggsave('habit.33099.NMDS_slurm.png', habit.33099)

#rep
NMDS.33099.meta1$rep <- as.factor(NMDS.33099.meta1$rep)
rep.33099 <- ggplot(data = NMDS.33099.meta1, aes(x = MDS1, y = MDS2, col = rep)) +
  geom_point() +
  theme_bw()
ggsave('rep.33099.NMDS_slurm.png', rep.33099)

#line
NMDS.33099.meta1$line <- as.factor(NMDS.33099.meta1$line)
line.33099 <- ggplot(NMDS.33099.meta1, aes(x = MDS1, y = MDS2, col = line, shape = loc)) +
  geom_point() +
  scale_color_manual(values = c('darkslategray','brown','darkgreen','darkkhaki','darkblue','mediumturquoise','red','orange','yellow','#00ff00','mediumspringgreen','blue','orchid','thistle','#ff00ff','dodgerblue'), name = 'Line', labels = c('AlumPair-01-S','AlumPair-01-R','AlumPair-05-S','AlumPair-05-R','AlumPair-11-S','AlumPair-11-R','OK-01-S','OK-01-R','OK21108','OK21109','OK-03-S','OK-03-R','Alum','Castella','Eltan','JD')) + 
  #stat_ellipse() + #ellipse doesn't really add much
  theme_bw()
ggsave('line.33099.NMDS_slurm.png', line.33099)


###Now, repeat the process with the larger sample size (removes more samples)###

#recheck library sizes after rounding
# count <- 0
# for (i in 1:dim(its.otu.round)[2]) {
#   if (colSums(its.otu.round[i]) < 60133) {
#     count <- count + 1
#     print(colSums(its.otu.round[i]))
#   }
# }
# count


its.bc.60133 <- avgdist(its.otu.round.t, 60133, distfun = vegdist, meanfun = mean, iterations = iter, dmethod = 'bray')
#start 11:09, done 11:17 
#removed bc below sampling depth: its.p.10.1, its.p.11.1, its.p.11.2, its.p.11.3, its.p.11.4, its.p.12.1, its.p.12.3, its.p.12.4, its.p.13.3, its.p.13.4, its.p.14.4, its.p.15.4, its.p.16.4, its.p.2.3, its.p.9.4, its.s.11.3, its.s.13.3, its.s.6.3

#NMDS
set.seed(24) #for reproducibility
NMDS.60133 <- monoMDS(its.bc.60133)
plot(NMDS.60133, type = 'p')
print('monoMDS output:')
print(NMDS.60133)
#Stress: 0.0655728 Stress type 1, weak ties Scores scaled to unit root mean square, rotated to principal components Stopped after 77 iterations: Scale factor of gradient nearly zero (< sfgrmin)

NMDS.60133.points <- data.frame(NMDS.60133$points)

#metadata
#remove rows in metadata that were removed from the OTU table during rarefaction
j <- 0
metadata2 <- metadata
to.rm <- rownames(metadata)[!(rownames(metadata) %in% rownames(NMDS.60133.points))]
for (i in 1:length(metadata$loc)) {
  i <- as.numeric(i)
  if (rownames(metadata)[i] %in% to.rm) {
    #print(i)
    #print(rownames(metadata)[i])
    metadata2 <- metadata2[-(i - j),]
    j <- j + 1
  }
}
NMDS.60133.meta <- cbind(metadata2, NMDS.60133.points)

#plots
#location
loc.60133 <- ggplot(data = NMDS.60133.meta, aes(x = MDS1, y = MDS2, col = loc)) +
  geom_point() +
  scale_color_manual(values = loc_col, name = 'Location', labels = c('Parker', 'Spillman')) +
  theme_bw()
ggsave('location.60133.NMDS_slurm.png', loc.60133)

#tolerance
tol.60133 <- ggplot(data = NMDS.60133.meta, aes(x = MDS1, y = MDS2, col = tolerance, shape = loc)) +
  geom_point() +
  scale_color_manual(values = c('turquoise1', 'purple', 'darkgray'), name = '', labels = c('Susceptible', 'Tolerant', 'OK21108/21109')) +
  scale_shape_manual(values = c(16, 17), name = 'Location', labels = c('Parker', 'Spillman')) +
  #stat_ellipse() +
  theme_bw()
ggsave('tolerance.60133.NMDS_slurm.png', tol.60133)

#habit
habit.60133 <- ggplot(data = NMDS.60133.meta, aes(x = MDS1, y = MDS2, col = habit)) +
  geom_point() +
  scale_color_manual(values = c('mediumspringgreen', 'goldenrod2')) +
  theme_bw()
ggsave('habit.60133.NMDS_slurm.png', habit.60133)

#rep
NMDS.60133.meta$rep <- as.factor(NMDS.60133.meta$rep)
rep.60133<- ggplot(data = NMDS.60133.meta, aes(x = MDS1, y = MDS2, col = rep)) +
  geom_point() +
  theme_bw()
ggsave('rep.60133.NMDS_slurm.png', rep.60133)

#line
NMDS.60133.meta$line <- as.factor(NMDS.60133.meta$line)
line.60133<- ggplot(NMDS.60133.meta, aes(x = MDS1, y = MDS2, col = line, shape = loc)) +
  geom_point() +
  scale_color_manual(values = c('darkslategray','brown','darkgreen','darkkhaki','darkblue','mediumturquoise','red','orange','yellow','#00ff00','mediumspringgreen','blue','orchid','thistle','#ff00ff','dodgerblue'), name = 'Line', labels = c('AlumPair-01-S','AlumPair-01-R','AlumPair-05-S','AlumPair-05-R','AlumPair-11-S','AlumPair-11-R','OK-01-S','OK-01-R','OK21108','OK21109','OK-03-S','OK-03-R','Alum','Castella','Eltan','JD')) + 
  #stat_ellipse() + #ellipse doesn't really add much
  theme_bw()
ggsave('line.60133.NMDS_slurm.png', line.60133)


###################################################################################################
###Run PERMANOVA to test if the differences seen in the graphs are significant###

#33099 rarefaction

#replace NAs in metadata with Neither, otherwise adonis2() won't run
metadata1.no.na <- metadata1
for (i in 1:length(metadata1.no.na$tolerance)) {
  if (is.na(metadata1.no.na$tolerance[i])) {
    metadata1.no.na$tolerance[i] <- "Neither"
  }
}
print('Check for NAs:')
sum(is.na(metadata1.no.na))

#check and fix structure of metadata1.no.na
#str(metadata1.no.na)
metadata1.no.na$loc <- as.factor(metadata1.no.na$loc)
metadata1.no.na$tolerance <- as.factor(metadata1.no.na$tolerance)
metadata1.no.na$rep <- as.factor(metadata1.no.na$rep)

#blocking factor so that the permutations are only within the reps
blocking <- how(within =  Within(type = 'free'), plots = Plots(type = 'none'), blocks = metadata1.no.na$rep, nperm = perm, observed = T)

#run PERMANOVA
perm.33099 <- adonis2(its.bc.33099 ~ rep + loc*tolerance, data = metadata1.no.na, permutations = blocking, by = 'terms')
#runs pretty fast
write.table(perm.33099, file = 'PERMANOVA.33099_slurm.txt')

###PERMANOVA on the other distance matrix###

#replace NAs in metadata with something else
metadata2.no.na <- metadata2
for (i in 1:length(metadata2.no.na$tolerance)) {
  if (is.na(metadata2.no.na$tolerance[i])) {
    metadata2.no.na$tolerance[i] <- "Neither"
  }
}
print('Check for NAs:')
sum(is.na(metadata2.no.na))

#check and fix structure of metadata2.no.na
#str(metadata2.no.na)
metadata2.no.na$loc <- as.factor(metadata2.no.na$loc)
metadata2.no.na$tolerance <- as.factor(metadata2.no.na$tolerance)
metadata2.no.na$rep <- as.factor(metadata2.no.na$rep)

#blocking factor so that the permutations are only within the reps
blocking <- how(within =  Within(type = 'free'), plots = Plots(type = 'none'), blocks = metadata2.no.na$rep, nperm = perm, observed = T)

#run PERMANOVA
perm.60133 <- adonis2(its.bc.60133 ~ rep + loc*tolerance, data = metadata2.no.na, permutations = blocking, by = 'terms')
#tolerance and loc:tolerance have slightly higher p values and lower R2, but overall conclusions remain the same (everything is significant)
write.table(perm.60133, file = 'PERMANOVA.60133_slurm.txt')
