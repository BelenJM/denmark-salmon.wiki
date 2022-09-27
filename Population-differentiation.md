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