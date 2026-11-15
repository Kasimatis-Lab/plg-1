library(dplyr)
library(ape)
library(scales)
library(ggplot2)
library(RColorBrewer)
library(ggbeeswarm)

#### Analyze Pi ####
#Read in genetic diversity data (genome-wide)
all.chrom <- read.table("FileS3_GenomeWide_Pi.txt", header = TRUE, sep = "\t")
all.chrom.isotype <- read.table("FileS5_GenomeWide_Isotype_Pi.txt", header = TRUE, sep = "\t")
all.chrom.isotype.censorHW <- read.table("FileS7_GenomeWide_IsotypeNotHW_Pi.txt", header = TRUE, sep = "\t")

#Read in genetic diversity data (chromosome III)
chr3 <- read.table("FileS4_Chromosome3_Pi.txt", header = TRUE, sep = "\t")
chr3.isotype <- read.table("FileS6_Chromosome3_Isotype_Pi.txt", header = TRUE, sep = "\t")
chr3.isotype.censorHW <- read.table("FileS8_Chromosome3_IsotypeNotHW_Pi.txt", header = TRUE, sep = "\t")

#Summarize pi genome-wide and test if the mean and distribution differs by plg-1 genotype
summarize(group_by(all.chrom, status), mean(PI), sd(PI)/length(PI), min(PI), max(PI), mean(N_VARIANTS))
wilcox.test(subset(all.chrom$PI, all.chrom$status=="plugging"), subset(all.chrom$PI, all.chrom$status=="nonplugging"))
ks.test(subset(all.chrom$PI, all.chrom$status=="plugging"), subset(all.chrom$PI, all.chrom$status=="nonplugging"))

#Summarize pi on chromosome III and test if the mean and distribution differs by plg-1 genotype
summarize(group_by(chr3, status), mean(PI), sd(PI)/length(PI), min(PI), max(PI), mean(N_VARIANTS))
wilcox.test(subset(chr3$PI, chr3$status=="plugging"), subset(chr3$PI, chr3$status=="nonplugging"))
ks.test(subset(chr3$N_VARIANTS, chr3$status=="plugging"), subset(chr3$N_VARIANTS, chr3$status=="nonplugging"))

#Plot pi across chromosome III by genotype
plot(subset(chr3$BIN_START, chr3$status == "nonplugging"), subset(chr3$PI, chr3$status == "nonplugging"),
     col = alpha("#74C476", 0.5), pch = 19, las = 1, bty = "l", ylim = c(0, 0.014),
     xlab = "Chromosome III Position (bp)", ylab = "pi")
points(subset(chr3$BIN_START, chr3$status == "plugging"), subset(chr3$PI, chr3$status == "plugging"),
       col = alpha("#9970AB", 0.5), pch = 19)
#add line for plg-1 locus
abline(v = (8852261 + 8853006)/2)

#Plot the number of variants per 10kb window on chromosome III by genotype
p1 <- ggplot(data = chr3, (aes(x = status, y = N_VARIANTS))) +
  theme_classic() +
  theme(panel.grid = element_blank())

variants <- p1 + geom_quasirandom(data = x, aes(x = status, y = N_VARIANTS),
                                  varwidth = TRUE, width = 0.4, cex = 2, alpha = 0.3, color = "gray60") +
  stat_summary(fun.data = mean_se, geom = "pointrange", color = c("#74C476", "#9970AB"), cex = 0.7) +
  xlab("plg-1") + ylab("Number Variants per 1kb") + 
  theme_classic()
####


#### Analyze Computationally Inferred Genotype Data ####
#Read in genotypes
geno <- read.table("FileS2_Computational_Genotype.txt", header = TRUE, sep = "\t")

table(geno$Status)

#Test if the mean number of Cer1 elements differs by plg-1 genotype
wilcox.test(subset(geno$EstimatedCer1Copies, geno$Status=="plugging"), subset(geno$EstimatedCer1Copies, geno$Status=="nonplugging"))


#Color phylogeny by genotype
full_tree <- read.tree("WI.20250625.hard-filter.min4.tree")
##Order to match tree order
plot_ord <- full_tree$tip.label
geno.plotting <- geno[, 1:3]
geno.plotting$color <- as.character(ifelse(geno.plotting$Status=="nonplugging", "#006D2C",
                                          ifelse(geno.plotting$Status=="plugging", "#762A83",
                                                 ifelse(geno.plotting$Status=="likely_plugging", "#C2A5CF", "#A1D99B"))))
mdat_ord <- geno.plotting[match(plot_ord, geno.plotting$Strain), ]
##Plot it
plot(full_tree, no.margin = TRUE, edge.width = 1.5, cex = 0.5, tip.color = mdat_ord$color)

#Plot Cer1 copies by plg-1 genotype
p2 <- ggplot(data = subset(geno, Status == "plugging" | Status == "nonplugging"), (aes(x = Status, y = EstimatedCer1Copies))) +
  theme_classic() +
  theme(panel.grid = element_blank())

cer <- p2 + geom_quasirandom(data = subset(geno, Status == "plugging" | Status == "nonplugging"), aes(x = Status, y = EstimatedCer1Copies),
                                  varwidth = TRUE, width = 0.4, cex = 2, alpha = 0.3) +
  stat_summary(fun.data = mean_se, geom = "pointrange", color = c("#74C476", "#9970AB"), cex = 0.7) +
  xlab("plg-1") + ylab("Cer1 copies") + 
  theme_classic()

####


#### Isotype-Strain Matching ####
strain.data <- read.table("20250625_c_elegans_strain_data.csv", header = TRUE, sep = ",")
new.geno <- merge(geno, strain.data, by.x = "Strain", by.y = "strain")
#new.geno <- subset(new.geno, Status != "ambiguous")
new.geno <- subset(new.geno, Status == "plugging" | Status == "nonplugging")

iso.matching <- c();
for (i in 1:length(levels(as.factor(new.geno$isotype)))) {
  x <- subset(new.geno, isotype == levels(as.factor(new.geno$isotype))[i])
  x <- x |> mutate(Status = replace_when(Status, Status == "likely_plugging" ~ "plugging", Status == "likely_nonplugging" ~ "nonplugging"))
  y <- length(unique(x$Status)) == 1
  
  out <- data.frame(isotype = levels(as.factor(new.geno$isotype))[i],
                    matching = y,
                    status = x$Status[1],
                    hawaiian  = subset(new.geno, isotype == levels(as.factor(new.geno$isotype))[i])$pacific_island[1],
                    latitude  = subset(new.geno, isotype == levels(as.factor(new.geno$isotype))[i])$latitude[1],
                    longitude = subset(new.geno, isotype == levels(as.factor(new.geno$isotype))[i])$longitude[1])
  iso.matching <- rbind(iso.matching, out)
}

p1 <- ggplot(iso.matching, aes(x = longitude, y = latitude)) +
  xlim(-160, 180) +
  xlab("Longitude") + ylab("Latitude") + 
  theme_classic() +
  theme(panel.grid = element_blank())

mapped <- p1 + geom_point(data = iso.matching, aes(x = longitude, y = latitude, color = factor(status)), alpha = 0.25, cex = 2.5) +
          scale_color_manual(values = c("#74C476", "#9970AB"))

####
