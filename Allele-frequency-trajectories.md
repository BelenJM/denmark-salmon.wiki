## Evolution of allele frequencies of loci identified in above 99% quantile
For each of the outlier tests, we explored the outliers and their allele frequency trajectories through time.

First, we separate each population (as done earlier):
```
vcftools --vcf ../5e5.gatk4_laks_onTarget_lociKeepHo0.5.recode.vcf --keep SK2008 --recode --recode-INFO-all --out 5e5.SK2008
```

We calculate allele frequencies per population, e.g.:
```
vcftools --vcf 5e5.SK2008.recode.vcf --freq --out 5e5.SK2008
# File consists on: cat 5e5.SK1930early.frq
# NC_027328.1     39708377        2       48      C:0.583333      T:0.416667
# NC_027328.1     40220819        2       46      A:0.869565      G:0.130435
# NC_027328.1     40641207        2       40      G:0.975 C:0.025
# NC_027328.1     40925550        2       40      A:0.975 G:0.025
# NC_027328.1     41382929        2       48      T:0.916667      C:0.0833333
```

After that, I developed a Python script ("select_loci-vcftools.py") that takes those tables from outliers and compare it to the vcftools allele frequencies of all loci. One needs to change inside the script the column number of the chromosome and snp_position as it changes from input to input (fst_ files have one index number as column 0, which is different from the rest). SO line[0] or line[1] for chromosome in the python script. Also, the output needs to be changed as it also prints those information in the plots. To call the script, go to a window:  go to the folder where the script is located and insert three files (input_file), river name and the output name:
```
python    select_loci_freq-vcftools.py    input_file    river_name     output_name
# As in: python select_loci-vcftools.py fst_1913-1955_2008-2015.txt SK 4.input_SK1913-1955_2008-2015_fst
#Outputs have the name:
#1.input_SK1990_2015_pcadapt
#2.input_SK1990_2015_fst
#3.input_SK1990_2015_bayescan
#4.input_SK1913-1955_2008-2015_fst
#5.input_SK1913-1955_2008-2015_pcadapt
#6.input_SK1913-1955_2008-2015_bayescan
```
Then, in R, I plotted a function to take the input from those and plot all the allele frequency changes. Thing to be aware of: pdf will be outputted to salmon folder (so I copied those files into the allele_freq_vcftools folder myself). One pdf per input file.
```
# Function to plot all the allele freqs:
plot_allele_freq <- function(freq, titlepdf){
  pdf(paste(titlepdf, ".pdf"))
  par(mar=c(2,2,2,2))
  par(mfrow=c(3,2))
  for (i in unique(freq[,1])){
    print(i)
    outlier <- freq[freq[,1]==i,]
    outlier <- outlier[c(1,2,3,4,5,7,9,10,11),]
    if (outlier[1,9] < 0.5){
      plot(outlier[,9],col="black", type="b",lty = 3, lwd = 1, pch = 19,xaxt = 'n',ylim=c(0,1),
           main=paste("Outlier: chrom.",outlier[1,3],"-",outlier[1,4],"bp"),
           xlab="Temporal sample", ylab= "Minor Allele Frequency (MAF)")
      axis(1, at=1:9,cex.axis=0.6, #labels=c("1913", "1930\n-1935", "1936\n-1939", "1940s", "1955","1990", "1999", "2008", "2015"))
           labels=c("1913", "1930\n-1935", "1936\n-1939", "1940s", "1955","1990\nnoAdmix","1999\nnoAdmix", "2008", "2015"))     
      text(x=2.5, y=0.95, pos=1, 
           labels=paste(
             strwrap(
               outlier[1,10],
               width = 20
             ),
             collapse = "\n"
           ), col="blue")
      plot(outlier[,5],col="#696969", type="b",lty = 2, lwd = 1, pch = 19,xaxt = 'n',ylim=c(0,60),
           main=paste("Antal prøver: chrom.",outlier[1,3],"-",outlier[1,4],"bp"),
           xlab="Temporal sample", ylab= "Number of individuals with data")
      axis(1, at=1:9,cex.axis=0.6, #labels=c("1913", "1930\n-1935", "1936\n-1939", "1940s", "1955","1990", "1999", "2008", "2015"))
           labels=c("1913", "1930\n-1935", "1936\n-1939", "1940s", "1955","1990\nnoAdmix","1999\nnoAdmix", "2008", "2015"))     
      
    }
    else{
      plot(outlier[,7],col="black", type="b",lty = 3, lwd = 1, pch = 19,xaxt = 'n',ylim=c(0,1),
           main=paste("Outlier: chrom.",outlier[1,3],"-",outlier[1,4],"bp"),
           xlab="Temporal sample", ylab= "Minor Allele Frequency (MAF)")
      axis(1, at=1:9, cex.axis=0.6,#labels=c("1913", "1930\n-1935", "1936\n-1939", "1940s", "1955","1990", "1999", "2008", "2015"))
           labels=c("1913", "1930\n-1935", "1936\n-1939", "1940s", "1955","1990\nnoAdmix", "1999\nnoAdmix", "2008", "2015"))     
      text(x=2.5, y=0.95, pos=1, 
           labels=paste(
             strwrap(
               outlier[1,10],
               width = 20
             ),
             collapse = "\n"
           ), col="blue")
      plot(outlier[,5],col="#696969", type="b",lty = 2, lwd = 1, pch = 19,xaxt = 'n',ylim=c(0,60),
           main=paste("Antal prøver: chrom.",outlier[1,3],"-",outlier[1,4],"bp"),
           xlab="Temporal sample", ylab= "Number of individuals with data")
      axis(1, at=1:9,cex.axis=0.6, #labels=c("1913", "1930\n-1935", "1936\n-1939", "1940s", "1955","1990", "1999", "2008", "2015"))
           labels=c("1913", "1930\n-1935", "1936\n-1939", "1940s", "1955","1990\nnoAdmix", "1999\nnoAdmix", "2008", "2015"))     
      
    }
  }
  dev.off()
}
```
We read each input file in R and call the above function:
```
# File input with allele freqs:
# Sk1990 vs 2015
freq1 <- read.table("allele_freq_vcftools/1.input_SK1990_2015_pcadapt", sep="\t")
head(freq1)
# Structure of the input file
#cols: 1 - index; 2-year; 3- chrom; 4- bp position; 5-no of individ with data;
# 6-nucleotide1; 7-freq of nucleotide1; 8-nucleotide2; 9-freq of nucleotide2
freq2 <- read.table("allele_freq_vcftools/2.input_SK1990_2015_fst", sep="\t")
freq3 <- read.table("allele_freq_vcftools/3.input_SK1990_2015_bayescan", sep="\t")
freq4 <- read.table("allele_freq_vcftools/4.input_SK1913-1955_2008-2015_fst", sep="\t")
freq5 <- read.table("allele_freq_vcftools/5.input_SK1913-1955_2008-2015_pcadapt", sep="\t")
freq6 <- read.table("allele_freq_vcftools/6.input_SK1913-1955_2008-2015_bayescan", sep="\t")

# Plot them:
plot_allele_freq(freq1, "1.1990_2015_pcadapt")
plot_allele_freq(freq1, "1.1990_2015_pcadapt_withNoInd")
plot_allele_freq(freq2, "2.1990_2015_fst")
plot_allele_freq(freq2, "2.1990_2015_fst_withNoInd")
plot_allele_freq(freq3, "3.1990_2015_bayescan")
plot_allele_freq(freq3, "3.1990_2015_bayescan_withNoInd")


plot_allele_freq(freq4, "4.1913-1955_2008-2015_fst")
plot_allele_freq(freq4, "4.1913-1955_2008-2015_fst_withNoInd")
plot_allele_freq(freq5, "5.1913-1955_2008-2015_pcadapt")
plot_allele_freq(freq5, "5.1913-1955_2008-2015_pcadapt_withNoInd")
plot_allele_freq(freq6, "6.1913-1955_2008-2015_bayescan")
plot_allele_freq(freq6, "6.1913-1955_2008-2015_bayescan_withNoInd")

# PLotting just the 8 loci from SK1990-2015 associated with hatchery environment
freq_8loci <- read.table("allele_freq_vcftools/SNPS_hatchery_SK1990_2015.txt", sep="\t")
plot_allele_freq(freq_8loci, "allele_freq_vcftools/SNPS_hatchery_SK1990_2015_withNoInd_inDanish")
dev.off()

freq_1913_1955 <- read.table("allele_freq_vcftools/SNPS_hatchery_SK1913-1955_2008-2015.txt", sep="\t")
plot_allele_freq(freq_1913_1955, "SNPS_hatchery_SK1913-1955_2008-2015_withNoInd")
dev.off()
```

```
## BLAST
```