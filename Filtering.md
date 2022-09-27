## Filtering the dataset
The dataset was filtered for different parameters.

We used VCFtools to filter the SNPs that were non-biallelic, indels, had more than 80% of missing data (NA), a minor allele frequency (MAF) < 0.05, a minor allele count (MAC) < 2, and a mean depth < 3.

```
module load tools
module load ngs
module load perl/5.24.0
module load vcftools/0.1.16

# 1. Select for the ON TARGET SNPs
#vcftools --vcf gatk4_laks.vcf --bed ../angsd/Results/baits_350bp_3cols.bed --recode --recode-INFO-all --out gatk4_laks_onTarget

# Estimate meanDepth
#vcftools --vcf gatk4_laks_onTarget.recode.vcf --depth --out gatk4_laks_onTarget

# Estimate the mean depth of coverage for each variant.
#vcftools --vcf gatk4_laks_onTarget.recode.vcf --site-mean-depth --out gatk4_laks_onTarget

# Estimate quality for each variant
#vcftools --vcf gatk4_laks_onTarget.recode.vcf --site-quality --out gatk4_laks_onTarget

# Estimate missing data per individual
#vcftools --vcf gatk4_laks_onTarget.recode.vcf --missing-indv --out gatk4_laks_onTarget

# Estimate missing data per site
#vcftools --vcf gatk4_laks_onTarget.recode.vcf --missing-site --out gatk4_laks_onTarget

# Estimate relatedness between individuals
#vcftools --vcf gatk4_laks_onTarget.recode.vcf --relatedness --out gatk4_laks_onTarget

# Estimate per-site nucleotide diversity statistics
#vcftools --vcf gatk4_laks_onTarget.recode.vcf --site-pi --out gatk4_laks_onTarget

# Calculates the number and density of SNPs in bins of size defined by this option (.snpden)
#vcftools --vcf gatk4_laks_onTarget.recode.vcf --SNPdensity 820 --out gatk4_laks_onTarget

# 1b. Select for the OFF TARGET SNPs
#vcftools --vcf gatk4_laks.vcf --exclude-bed ../angsd/Results/baits_350bp_3cols.bed --recode --recode-INFO-all --out gatk4_laks_offTarget

# 2. Filter for bi-allelic loci
#vcftools --vcf gatk4_laks_onTarget.recode.vcf --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --out 1.gatk4_laks_onTarget_biallelic2

# 3. Filter for indels
#vcftools --vcf 1.gatk4_laks_onTarget_biallelic2.recode.vcf --remove-indels --recode --recode-INFO-all --out 2.gatk4_laks_onTarget_noIndels2

# 4. Filter for sites less than DP<3
vcftools --vcf 2.gatk4_laks_onTarget_noIndels2.recode.vcf --exclude-positions badloci --recode --recode-INFO-all --out 3.gatk4_laks_onTarget_loci80
# badloci is a list of SNPs where column 1 is chromosome, and column 2 is SNP

# 5. Filter for MAF < 0.05
vcftools --vcf 3.gatk4_laks_onTarget_loci80.recode.vcf --maf 0.05 --recode --recode-INFO-all --out 4.gatk4_laks_onTarget_maf0.05

# 6. Filter for MAC < 2
vcftools --vcf 4.gatk4_laks_onTarget_maf0.05.recode.vcf --mac 2 --recode --recode-INFO-all --out 5.gatk4_laks_onTarget_mac2

# 7. Filter for DP < 3
vcftools --vcf 5.gatk4_laks_onTarget_mac2.recode.vcf --recode-INFO-all --minDP 3 --out 5b.gatk4_laks_onTarget_dp3 --recode

```

We inspected individuals through a first PCA and investigated them using NCBI-BLAST. We filtered out individuals that blasted to the trout genome.
```
vcftools --vcf 5b.gatk4_laks_onTarget_dp3.recode.vcf --remove trout --recode-INFO-all --out 5c.gatk4_laks_onTarget_noTrout --recode
```

Filter for no diverse loci:
```
# Obtain nucleotide diversity for each loci:
vcftools --vcf 5d.gatk4_laks_onTarget_noBreeding.recode.vcf --out 5d.gatk4_laks_onTarget_noBreeding --site-pi
# Filter out the non-diverse loci:
vcftools --vcf 5d.gatk4_laks_onTarget_noBreeding.recode.vcf --exclude-positions 5c.noDiverseLoci --recode-INFO-all --out 5e.gatk4_laks_onTarget_noBreedingAlldiverse --recode
```

## Inspection of the file:
We use R to have a first look at the file
```
# Packages needed:
library(SNPRelate)
library(gdsfmt)
library(ggplot2)
#install.packages("devtools")
#library(devtools) # needed to install SNPRelate
#install.packages("BiocManager") # needed to install SNPRelate
#BiocManager::install(c("SNPRelate", "qvalue"))
#install.packages("dartR")
library(dartR)
#install.packages("vcfR")
library(vcfR)
library("adegenet")
require(genetics)
require(pegas)

# working directory
setwd("C:/Users/bmen/Desktop/salmon")

# open file
adeg_vcf <- read.vcfR("5e2.gatk4_laks_onTarget_lociControl.recode.vcf")
adeg_genind <- vcfR2genind(adeg_vcf)
indNames(adeg_genind)
names <- row.names(adeg_genind$tab)

# pop name
names_pop <- read.table("indiv_5e2_wPop.txt")
adeg_genind$pop <- as.factor(names_pop$V2)

# first PCA
# comments: 3 main clusters, the foreign, the old danish and the new danish
# some individuals from the Danish pop are clustering with the foreign pop
adeg_pca <- scaleGen(adeg_genind, NA.method="mean",scale=FALSE)
pca.adeg_pca <- dudi.pca(adeg_pca, scale=FALSE, nf = 10,scannf = F)
s.class(pca.adeg_pca$li, fac=adeg_genind@pop, col=funky(25),cpoint=1)
s.class(pca.adeg_pca$li,fac=adeg_genind@pop,  xax=1, yax=2,
        col=transp(funky(25),.9),
        axesel=FALSE, cstar=0,
        cpoint=1)
add.scatter.eig(pca.adeg_pca$eig[1:50],3,1,2, ratio=.2)

# which individuals are clustering with the foreign pops?
# detect those individuals by using their coordinates in PC1
hist(pca.adeg_pca$li[,1], breaks=100)
indiv_exclude <- which(pca.adeg_pca$li[,1]<=-5) # & pca.adeg_pca$li[,1]<=-3)
indiv_exclude
# exclude the individuals
adeg_genind_noForeign <- adeg_genind[-c(indiv_exclude),] # filter the matrix: individuals are rows and loci are columns
adeg_genind_noForeign@pop <- adeg_genind@pop[-c(indiv_exclude)]

# include only Foreign
adeg_genind_onlyForeign <- adeg_genind[c(indiv_exclude),]
adeg_genind_onlyForeign@pop <- adeg_genind_onlyForeign@pop[c(indiv_exclude)]

#which individuals are those?
indNames(adeg_genind[c(indiv_exclude)])
# replot the PCA (go above)
# also replot the population:

length(adeg_genind@pop)
length(adeg_genind_noForeign@pop)
length(adeg_genind_onlyForeign@pop)

# DAPC to see if there is a different clustering with all pop
# dapc
grp <- find.clusters(adeg_genind, max.n.clust=12, n.pca=200)
10 
# perform DAPC
dapc1 <- dapc(adeg_genind, grp$grp, n.pca = 2, n.da=2)#group by cluster
# plot
scatter(dapc1, posi.da="none", bg="white")
# get eigenvalues to see how much of the variation between groups is explained by the first axi
dapc1$eig[1]/sum(dapc1$eig)
dapc1$eig[2]/sum(dapc1$eig)
col <- as.numeric(grp$grp)
popgrp <- cbind(col,as.character(adeg_genind@pop))
head(popgrp)
table(popgrp[,2])
popgrp

# DAPC to see if there is a different clustering with only Danish pop
# dapc
grp <- find.clusters(adeg_genind_noForeign, max.n.clust=12, n.pca=200)
6 
# perform DAPC
dapc1 <- dapc(adeg_genind_noForeign, grp$grp, n.pca = 2, n.da=2)#group by cluster
# plot
scatter(dapc1, posi.da="none", bg="white")
col <- as.numeric(grp$grp)
popgrp <- cbind(col,as.character(adeg_genind_noForeign@pop))
head(popgrp)
popgrp

# DAPC to see if there is a different clustering with only Danish pop
# dapc
grp <- find.clusters(adeg_genind_onlyForeign, max.n.clust=12, n.pca=200)
5 # although the BIC plot shows me there should be 4-5
# perform DAPC
dapc1 <- dapc(adeg_genind_onlyForeign, grp$grp, n.pca = 2, n.da=2)#group by cluster
# plot
scatter(dapc1, posi.da="none", bg="white")
col <- as.numeric(grp$grp)
popgrp <- cbind(col,as.character(adeg_genind_onlyForeign@pop))
head(popgrp)
popgrp

# Select only historical pop:
require(dartR)
require(rlang)
# convert genind to genlight
adeg_genlight <- gi2gl(adeg_genind, parallel = TRUE)
adeg_genlight@pop
adeg_genlight<- gl.recalc.metrics(adeg_genlight) # first calculate the metrics into the @other slot for gl.filter.callrate to work...
adeg_genlight_onlyHist <- gl.keep.pop(adeg_genlight, pop.list=c("SK1913","SK1930early","SK1930late","SK1940","SK1950","SK1990","SK1999","SN1913","ST1913","ST1936","ST1940","ST1950","VA1913","VA1947"), recalc = FALSE, mono.rm = TRUE, v = 2)

# PCA
genind_igen <- gl2gi(adeg_genlight_onlyHist, v = 1)
adeg_pca <- scaleGen(genind_igen, NA.method="mean",scale=FALSE)
pca.adeg_pca <- dudi.pca(adeg_pca, scale=FALSE, nf = 10,scannf = F)

library("factoextra")
pca1 <- fviz_pca_ind(pca.adeg_pca,axes=c(1,2),label="none",habillage=adeg_genlight_onlyHist@pop,
                     legend.title ="Populations",mean.point=F,pointsize=2,addEllipses = F, # Concentration ellipses
                     ellipse.type = "confidence", ellipse.level=0.99)
pca1 + scale_color_manual(values=c(256,259,103,636,650,641,571,552,131,68,73,78,96,96))+
  theme_minimal()+
  #xlim(-1,1.5)+
  scale_shape_manual(values=c(16,16,16,16,16,16,16,16,17,18,18,18,18,15))

# take out the control individuals from SK1913
hist(pca.adeg_pca$li[,2], breaks=100)
indiv_exclude <- which(pca.adeg_pca$li[,2]<=-10)
ind <- indNames(adeg_genlight_onlyHist[c(indiv_exclude)])
indiv_exclude_minus1 <- c(1:(length(indiv_exclude)-1))
# exclude the individuals
adeg_genind_onlyHist_removed <- adeg_genlight_onlyHist[-c(indiv_exclude_minus1),] # filter the matrix: individuals are rows and loci are columns
adeg_genind_onlyHist_removed@pop <- adeg_genlight_onlyHist@pop[-c(indiv_exclude_minus1)]
adeg_genind_onlyHist_removed@ind.names

adeg_genind_onlyHist <- gl.drop.ind(adeg_genlight_onlyHist, ind, recalc = FALSE, mono.rm = TRUE, v = 2)

# PCA
genind_igen <- gl2gi(adeg_genind_onlyHist, v = 1)
adeg_pca <- scaleGen(genind_igen, NA.method="mean",scale=FALSE)
pca.adeg_pca <- dudi.pca(adeg_pca, scale=FALSE, nf = 10,scannf = F)
pca1 <- fviz_pca_ind(pca.adeg_pca,axes=c(1,2),label="none",habillage=genind_igen@pop,
                     legend.title ="Populations",mean.point=F,pointsize=2,addEllipses = F, # Concentration ellipses
                     ellipse.type = "confidence", ellipse.level=0.99)
pca1 + scale_color_manual(values=c(256,259,103,636,650,641,571,552,131,68,73,78,96,98))+
  theme_minimal()+
  #xlim(-1,1.5)+
  scale_shape_manual(values=c(16,16,16,16,16,16,16,17,18,18,18,18,15,19))


# DAPC to see if there is a different clustering with only Danish pop
# dapc
grp <- find.clusters(adeg_genind_onlyHist, max.n.clust=12, n.pca=200)
3 # although the BIC plot shows me there should be 4-5
# perform DAPC
dapc1 <- dapc(adeg_genind_onlyHist, grp$grp, n.pca = 2, n.da=2)#group by cluster
# plot
scatter(dapc1, posi.da="none", bg="white")
col <- as.numeric(grp$grp)
popgrp <- cbind(col,as.character(adeg_genind_onlyForeign@pop))
head(popgrp)
popgrp
```

## Missing data
We explored the levels of missing data going back to VCFtools:
```
# Calculate the missingness levels per-individual basis:
vcftools --vcf 5e2.gatk4_laks_onTarget_lociControl.recode.vcf --missing-indv --out 5e2.gatk4_laks_onTarget_lociControl
```

Reading the output in R, we can do some exploration and filtering:
```
# so far we have not filtered for missing data
# let's have a look at the missing data per pop
# for that, through vcftools we looked at it
# from the vcf file "5e2."
miss <- read.table("5e2.gatk4_laks_onTarget_lociControl.imiss", header=T)
# removed an individual by hand "SK_91_151_HFGGJBBXY	2368	0	2368	1" from "miss"
# because then the names_pop does not work: when importing the vcf into R it automatically
# gets rid of an individual without data...
head(miss)
miss_pop <- cbind(miss, names_pop$V2)
length(names_pop[,2])
length(miss[,1])

require(ggplot2)
ggplot(as.data.frame(miss_pop), aes(x = miss_pop$`names_pop$V2`, y = miss_pop$F_MISS, fill = miss_pop$`names_pop$V2`)) +
  geom_boxplot() + xlab("Population") + ylab("% of missing data") +
  theme(text = element_text(size = 15))+coord_flip()
# How many individuals have more than 25% of missing data?
ind_less25 <- miss_pop[which(miss_pop$F_MISS>0.25),] # 47 individuals
length(ind_less25[,1])
```

We proceed to remove those with VCFtools:
```
# Remove individuals with more than 25% of missingness
vcftools --vcf 5e2.gatk4_laks_onTarget_lociControl.recode.vcf --remove indiv_more25miss --recode-INFO-all --out 5e3.gatk4_laks_onTarget_indLess25miss --recode
```

## Controls:
We also remove the control individuals with vcftools (5 individuals):
```
vcftools --vcf 5e3.gatk4_laks_onTarget_indLess25miss.recode.vcf --remove controlsALL --recode-INFO-all --out 5e4.gatk4_laks_onTarget_noContr --recode
```

## Heterozygosity excess:
We calculated Hardy-Weinberg equilibrium levels and filtered out loci with > 0.5 of Heterozygosity (He):
```
vcftools --vcf 5e4.gatk4_laks_onTarget_noContr.recode.vcf --hardy --out 5e4.gatk4_laks_onTarget_noContr
```

```
# Fis per locus
# For that, we have a look at the HW test data from VCFtools
# vcftools --vcf 5e4.gatk4_laks_onTarget_noContr.recode.vcf --hardy --out 5e4.gatk4_laks_onTarget_noContr
hw <- read.table("5e4.gatk4_laks_onTarget_noContr.hwe", header=T, sep=c("\t", "/"))
head(hw)

library(stringr)
hw_df <- as.data.frame(hw)
x <- str_split_fixed(hw_df$OBS.HOM1.HET.HOM2., "/", 3)
colnames(x) <- c("obsHOM1","obsHET","obsHOM2")
head(x)
hw2 <- cbind(hw, x)
head(hw2)
hw2$obsHOM1 <- as.numeric(as.character(hw2$obsHOM1))
hw2$obsHOM2 <- as.numeric(as.character(hw2$obsHOM2))
hw2$obsHET <- as.numeric(as.character(hw2$obsHET))

# number of individuals
hw2$N <- as.numeric(hw2$obsHOM1)+as.numeric(hw2$obsHET)+as.numeric(hw2$obsHOM2)
head(N)
head(hw2)

# frequency of homozygous and heterozygous
hw2$propObsHOM1 <- hw2$obsHOM1/hw2$N
hw2$propObsHOM2 <- hw2$obsHOM2/hw2$N
hw2$propObsHET<- hw2$obsHET/hw2$N
head(hw2)
# freq of p and q
# p
hw2$freq_p <- ((2*hw2$obsHOM1)+(hw2$obsHET))/(2*hw2$N)
head(hw2)
# q
hw2$freq_q <- ((2*hw2$obsHOM2)+(hw2$obsHET))/(2*hw2$N)
head(hw2)
# 2pq
hw2$freq2pq <- 2*(hw2$freq_p)*(hw2$freq_q)

# expected Homozygous and heterozygous
hw2$expHOM1 <- ((hw2$freq_p)**2)*hw2$N
hw2$expHOM2 <- ((hw2$freq_q)**2)*hw2$N
hw2$expHET <- (hw2$freq2pq)*hw2$N
head(hw2)


# Fis
hw2$Fis <- (hw2$freq2pq-hw2$propObsHET)/hw2$freq2pq
head(hw2)
hist(hw2$Fis, breaks=100)
length(hw2[hw2$Fis<(-0.5),1]) # how many loci with less than -0.5
loci_fis <- hw2[hw2$Fis<(-0.5),c(1:2)] # how many loci with less than -0.5
head(loci_fis)

# obs He vs exp
plot(hw2$propObsHET,hw2$freq2pq)

# two options to filter out SNPs based on weird patterns of Fis:
# 1. is to just look at Fis and take out loci with Fis<0.5 (not chosen option)
# save loci with Fis < 0.5
# write.table(loci_fis, "loci_fis")
# try different Fis values, and see which value of Fis is threshold 
# for not having weird Hobs loci
loci_noFis <- hw2[hw2$Fis>(-0.1),]
plot(loci_noFis$propObsHET,loci_noFis$freq2pq)
length(loci_noFis[,1])
hist(loci_noFis$Fis, breaks=100)
max(loci_noFis$propObsHET)
max(loci_noFis$Fis)

# 2. filter for weird observed Homozygosity (obsHo>0.5) (chosen option)
fis2 <- hw2[hw2$propObsHET<0.5,]
hist(fis2$Fis, breaks=100)
length(fis2[,1])
max(fis2$Fis)
min(fis2$Fis)
plot(fis2$propObsHET,fis2$freq2pq)
# save those loci 
loci_hobs0.5 <- hw2[hw2$propObsHET<0.5,c(1:2)]
length(loci_hobs0.5[,1]) # 2194 SNPs to keep
length(hw2[,1])
# save loci
write.table(loci_hobs0.5, "loci_hetObs")
```

We filter those SNPs out with VCFtools as above, and we can read the final file in R ("dataset 1" as described in the main manuscript).
```
# in VCFtools
vcftools --vcf 5e4.gatk4_laks_onTarget_noContr.recode.vcf --exclude-positions loci_hetObs --recode --recode-INFO-all --out 5e5.gatk4_laks_onTarget_lociKeepHo0.5

# in R, reading the new VCF
vcf5e5 <- read.vcfR("5e5.gatk4_laks_onTarget_lociKeepHo0.5.recode.vcf")
```

## Independent SNPs:
We prune "dataset 1" to obtain 1 SNP per bait and obtain "dataset 2". We use bcftools for this:
```
# After modifying the header adding the contig/chromosome info, prune the file:
bcftools +prune -l 0.25 -w 800 45e5.gatk4_laks_onTarget_lociKeepHo0.5.recode.vcf -Ov -o 5e6.gatk4_laks_onTarget_prune800

# in R, reading the VCF
vcf5e6 <- read.vcfR("5e6.gatk4_laks_onTarget_prune800")
```
