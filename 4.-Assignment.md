## Assignments of the populations around the breeding program
Different datasets to assign individuals from the 3 rivers into foreign populations or the native populations:
```
#### Assignment test for the populations in 2000-2001-2002 ####
vcf5e5_breedingProgram <- read.vcfR("5e5.ForAssignmentTest.recode.vcf")
vcf5e5_BP_genind <- vcfR2genind(vcf5e5_breedingProgram)
# dataset for 95% of loci explaining DAPC variation
vcf5e5_breedingProgram <- read.vcfR("5e5.ForAssignmentTest_RB_loci90perc.recode.vcf")
# dataset for 90% of loci explaining DAPC variation
vcf5e5_breedingProgram <- read.vcfR("5e5.ForAssignmentTest_RB_loci85perc.recode.vcf")
# dataset when randomly selecting 100 loci (RB):
vcf5e5_breedingProgram <- read.vcfR("assignment/5e5.ForAssignmentTest_RB_loci100random.recode.vcf")
# dataset when randomly selecting 200 loci (RB):
vcf5e5_breedingProgram <- read.vcfR("assignment/5e5.ForAssignmentTest_RB_loci200random.recode.vcf")
# dataset when randomly selecting 500 loci (RB):
vcf5e5_breedingProgram <- read.vcfR("assignment/5e5.ForAssignmentTest_RB_loci500random.recode.vcf")
# dataset when randomly selecting 100 loci (VA):
vcf5e5_breedingProgram <- read.vcfR("assignment/5e5.ForAssignmentTest_VA_loci100random.recode.vcf")
# dataset when randomly selecting 200 loci (VA):
vcf5e5_breedingProgram <- read.vcfR("assignment/5e5.ForAssignmentTest_VA_loci200random.recode.vcf")
# dataset when randomly selecting 500 loci (VA):
vcf5e5_breedingProgram <- read.vcfR("assignment/5e5.ForAssignmentTest_VA_loci500random.recode.vcf")
# pop name
#as I did not change any individuals, the pop file="indiv_5e4_withPop.txt" is still valid
# see above
names_pop_BP <- read.table("5e5.ForAssignmentTest_POP", head=F)
tail(names_pop_BP)
#write.table(vcf5e5_BP_genind@tab[1:930,], "5e5.ForAssignmentTest_IDnames")
vcf5e5_BP_genind$pop <- as.factor(names_pop_BP$V2)

# PCA
# We see the same sign (good!)
adeg_pca <- scaleGen(vcf5e5_BP_genind, NA.method="mean",scale=FALSE)
pca.adeg_pca <- dudi.pca(adeg_pca, scale=FALSE, nf = 10,scannf = F)
s.class(pca.adeg_pca$li, fac=vcf5e5_BP_genind@pop, col=funky(25),cpoint=1)
s.class(pca.adeg_pca$li,fac=vcf5e5_BP_genind@pop,  xax=1, yax=2,
        col=transp(funky(25),.9),
        axesel=FALSE, cstar=0,
        cpoint=1)
add.scatter.eig(pca.adeg_pca$eig[1:50],3,1,2, ratio=.2)


adeg_genlight <- gi2gl(vcf5e5_BP_genind, parallel = TRUE)
adeg_genlight@pop

# for RIBE:
# convert genind to genlight
adeg_genlight<- gl.recalc.metrics(adeg_genlight) # first calculate the metrics into the @other slot for gl.filter.callrate to work...
adeg_genlight_RB_training1 <- gl.keep.pop(adeg_genlight, 
                                           pop.list=c("SK1990","VA1913", "SN1913",
                                                      "Lag", "Bur", "Con", "Cor", "Atr"), 
                                           recalc = FALSE, mono.rm = F, v = 2)
genind_training1 <- gl2gi(adeg_genlight_RB_training1, v = 1)
adeg_genlight_RB_training2 <- gl.keep.pop(adeg_genlight, 
                                           pop.list=c("RB2000"), 
                                           recalc = FALSE, mono.rm=F, v = 2)
genind_training2 <- gl2gi(adeg_genlight_RB_training2, v = 1)
# DAPC
dapc8 <- dapc(genind_training1, n.pca = 100, n.da=100)#group by cluster
temp <- a.score(dapc8)
temp <- optim.a.score(dapc8) # it looks like around 12 PCs
dapc9 <- dapc(genind_training1, n.pca = 12, n.da=100)#group by cluster
compoplot(dapc9, lab="", posi=list(x=12,y=-.01), cleg=0.7)

# predict for the new data
x <- repool(genind_training1, genind_training2)
id <- which(x@pop=="RB2000")
dapc10 <- dapc(x[-id], n.pca = 14, n.da=100)#group by cluster
pred.sup <- predict.dapc(dapc10, newdata=x[id])
names(pred.sup)
round(pred.sup$posterior,3)

# DAPC plot
scatter(dapc10, col=c(1:9), bg="white", scree.da=0, pch="",
        cstar=0, clab=1, legend=TRUE, posi.leg="topright",cleg=1) 

hist(dapc10$var.contr[,1], breaks=100)
quantile99 <- quantile(dapc10$var.contr[,1], probs = 0.99)
quantile98 <- quantile(dapc10$var.contr[,1], probs = 0.98)
quantile95 <- quantile(dapc10$var.contr[,1], probs = 0.95)
quantile90 <- quantile(dapc10$var.contr[,1], probs = 0.90)
contrib_RB99 <- loadingplot(dapc10$var.contr, axis = 1, thres = quantile99, lab.jitter = 1)
contrib_RB98 <- loadingplot(dapc10$var.contr, axis = 1, thres = quantile98, lab.jitter = 1)
contrib_RB95 <- loadingplot(dapc10$var.contr, axis = 1, thres = quantile95, lab.jitter = 1)
contrib_RB90 <- loadingplot(dapc10$var.contr, axis = 1, thres = quantile90, lab.jitter = 1)
head(dapc10$var.contr[,1])
number = 0.03
dapc10$var.contr(which(dapc10$var.contr[,1]>0.02))

head(dapc10$var.contr)

# For VARDE
adeg_genlight_VA_training1 <- gl.keep.pop(adeg_genlight, 
                                          pop.list=c("SK1990","VA1913", "Lag", "Bur", "Con", "Cor"), 
                                          recalc = FALSE, mono.rm = F, v = 2)
genind_training1 <- gl2gi(adeg_genlight_VA_training1, v = 1)
adeg_genlight_VA_training2 <- gl.keep.pop(adeg_genlight, 
                                          pop.list=c("VA2000"), 
                                          recalc = FALSE, mono.rm=F, v = 2)
genind_training2 <- gl2gi(adeg_genlight_VA_training2, v = 1)
# DAPC
dapc1 <- dapc(genind_training1, n.pca = 100, n.da=100)#group by cluster
temp <- a.score(dapc1)
temp <- optim.a.score(dapc1) # it looks like around 12 PCs
dapc2 <- dapc(genind_training1, n.pca = 12, n.da=100)#group by cluster
compoplot(dapc2, lab="", posi=list(x=12,y=-.01), cleg=0.7)

# predict for the new data
x <- repool(genind_training1, genind_training2)
id <- which(x@pop=="VA2000")
dapc3 <- dapc(x[-id], n.pca = 13, n.da=100)#group by cluster
pred.sup <- predict.dapc(dapc3, newdata=x[id])
names(pred.sup)
round(pred.sup$posterior,3)

# For STOR Å
adeg_genlight_ST_training1 <- gl.keep.pop(adeg_genlight, 
                                          pop.list=c("SK1913","SK1990", "ST1913",
                                                     "Lag", "Bur", "Con", "Cor"), 
                                          recalc = FALSE, mono.rm = F, v = 2)
genind_training1 <- gl2gi(adeg_genlight_ST_training1, v = 1)
adeg_genlight_ST_training2 <- gl.keep.pop(adeg_genlight, 
                                          pop.list=c("ST2000"), 
                                          recalc = FALSE, mono.rm=F, v = 2)
genind_training2 <- gl2gi(adeg_genlight_ST_training2, v = 1)
# DAPC
dapc4 <- dapc(genind_training1, n.pca = 100, n.da=100)#group by cluster
temp <- a.score(dapc4)
temp <- optim.a.score(dapc4) # it looks like around 14 PCs
dapc5 <- dapc(genind_training1, n.pca = 14, n.da=100)#group by cluster
compoplot(dapc5, lab="", posi=list(x=12,y=-.01), cleg=0.7)

# predict for the new data
x <- repool(genind_training1, genind_training2)
id <- which(x@pop=="ST2000")
dapc6 <- dapc(x[-id], n.pca = 14, n.da=100)#group by cluster
pred.sup <- predict.dapc(dapc6, newdata=x[id])
names(pred.sup)
round(pred.sup$posterior,3)
```