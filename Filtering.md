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
```
# Calculate the missingness levels per-individual basis:
vcftools --vcf 5e2.gatk4_laks_onTarget_lociControl.recode.vcf --missing-indv --out 5e2.gatk4_laks_onTarget_lociControl
# Remove individuals with more than 25% of missingness
vcftools --vcf 5e2.gatk4_laks_onTarget_lociControl.recode.vcf --remove indiv_more25miss --recode-INFO-all --out 5e3.gatk4_laks_onTarget_indLess25miss --recode
```

We removed the control individuals
```
vcftools --vcf 5e3.gatk4_laks_onTarget_indLess25miss.recode.vcf --remove controlsALL --recode-INFO-all --out 5e4.gatk4_laks_onTarget_noContr --recode
```

We calculated hwe and filtered out loci with > 0.5 of He
```
vcftools --vcf 5e4.gatk4_laks_onTarget_noContr.recode.vcf --hardy --out 5e4.gatk4_laks_onTarget_noContr
```


