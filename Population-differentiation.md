## PCA
First PCA using "dataset 1":
```
# Read the file
vcf5e5 <- read.vcfR("5e5.gatk4_laks_onTarget_lociKeepHo0.5.recode.vcf")
vcf5e5_genind <- vcfR2genind(vcf5e5)
vcf5e5_genind@tab
# pop name
#as I did not change any individuals, the pop file="indiv_5e4_withPop.txt" is still valid
# see above
vcf5e5_genind$pop <- as.factor(names_pop_vcf5e4$V2)
table(vcf5e5_genind$pop)
tail(names_pop_vcf5e4$V2)

# Conversions to make the PCA
adeg_pca <- scaleGen(vcf5e5_genind, NA.method="mean",scale=FALSE)
pca.adeg_pca <- dudi.pca(adeg_pca, scale=FALSE, nf = 10,scannf = F)

# Plotting the PCA
library("factoextra")
pca1 <- fviz_pca_ind(pca.adeg_pca,axes=c(1,2),label="none",habillage=vcf5e5_genind@pop,
                     legend.title ="Populations",mean.point=F,pointsize=2,addEllipses = T, # Concentration ellipses
                     ellipse.type = "confidence", ellipse.level=0.9999)
pca1 + scale_color_manual(values=c(256,259,103,636,650,641,571,552,131,68,73,78,96,96,
                                   256,259,103,636,650,641,571,552,131,68,73,78,78,96,96,97))+
  theme_minimal()+
  #xlim(-1,1.5)+
  scale_shape_manual(values=c(16,16,16,16,16,
                              17,17,17,
                              18,18,18,18,18,18,18,18,18,
                              15,
                              23,23,23,23,23,23,23,
                              20,20,20,20,20,20))
```
## PcoA

```
# PCA based on Fst
# Author: Belen JM & Alice Manuzzi

# 1.estimate Fst
require(StAMPP)
vcf5e5_genind@pop <- as.factor(vcf5e5_genind@pop)
vcf5e5_gl <- gi2gl(vcf5e5_genind) # transforms genlight to genind to do a cooler PCA plot
PC1_fst <- stamppFst(vcf5e5_gl,nboots=10000, percent=95, nclusters=1)
PC1_fst$Fsts
PC1_fst$Pvalues
# save the matrix into Excel and format it
write.table(PC1_fst$Fsts, "5e5.fst")
save(PC1_fst, file = "5e5_Fst.RData")

library(ape)
ntnames <- c("Atr",	"Bur",	"Con",	"Cor",	"Lag",	"RB2000",	"RB2006",	"RB2016",	"SK2008",
             "SK1913",	"SK2015",	"SK1930early",	"SK1930late",	"SK1940",	"SK1950",	"SK1990",
             "SK1999",	"SN1913","ST2000",	"ST2005",	"ST2010",	"ST1913",	"ST1936",	"ST1940",
             "ST1950",	"VA2000",	"VA2006",	"VA1913",	"VA2016",	"VA1947")	

CP_pp2_fst_mat <- read.table("5e5.fst")
CP.pp2 <- pcoa(CP_pp2_fst_mat)
fstplot <- biplot(CP.pp2, rn=ntnames)

#without the foreign pop
ntnames_noForeign <- c("RB2000",	"RB2006",	"RB2016",	"SK2008",
             "SK1913",	"SK2015",	"SK1930early",	"SK1930late",	"SK1940",	"SK1950",	"SK1990",
             "SK1999",	"SN1913","ST2000",	"ST2005",	"ST2010",	"ST1913",	"ST1936",	"ST1940",
             "ST1950",	"VA2000",	"VA2006",	"VA1913",	"VA2016",	"VA1947")	

CP_pp2_fst_mat_noForeign <- read.table("5e5.fst_noForeign")
CP.pp2_noForeign <- pcoa(CP_pp2_fst_mat_noForeign)
fstplot_noForeign <- biplot(CP.pp2_noForeign, rn=ntnames_noForeign,
                            ylim=c(-0.02, 0.02),xlim=c(-0.04,0.05),cex=3)
```


