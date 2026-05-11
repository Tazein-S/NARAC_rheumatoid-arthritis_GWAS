module load plink/1.90b6.27
module load eigensoft
module load R
 
export DATADIR=/projectnb/bs859/data/RheumatoidArthritis/final_project
export PREFIX=narac_hg19
 
##get baseline counts
wc -l $DATADIR/$PREFIX.bim $DATADIR/$PREFIX.fam
 
##compute missingness on raw data
plink --bfile $DATADIR/$PREFIX --missing --out raw_miss
 
##SNP call rate, MAF, and HWE filters applied first
##done before sample filter so poor SNPs don't inflate per-sample missingness
##HWE tested in controls only when phenotype is coded 1/2 in .fam
plink --bfile $DATADIR/$PREFIX --maf 0.01 --geno 0.05 --hwe 1e-6 --make-bed --out narac1
 
##sample call rate filter: remove individuals missing >5% of genotypes
plink --bfile narac1 --mind 0.05 --make-bed --out narac2
 
##sex check: compare reported sex to X chromosome heterozygosity
plink --bfile narac2 --check-sex --allow-no-sex --out sexcheck
 
##extract sex-discordant individuals (STATUS == PROBLEM)
awk 'NR>1 && $5=="PROBLEM" {print $1, $2}' sexcheck.sexcheck > sex_fails.txt
 
##remove sex-discordant individuals
plink --bfile narac2 --remove sex_fails.txt --make-bed --out narac3
 
##LD prune on chr 1-22 for use in IBD and het steps
plink --bfile narac3 --indep-pairwise 10000 kb 1 0.2 --chr 1-22 --out prune1
 
##IBD estimation with the prune-in SNP subset
plink --bfile narac3 --chr 1-22 --extract prune1.prune.in --genome --out ibd1
wc ibd1.genome
head ibd1.genome
 
##how many pairs share 25% IBD?
awk '$10>0.25 {print $0}' ibd1.genome > ibd.gt25.genome
wc ibd.gt25.genome
 
##how many samples appear to be genetic duplicates?
awk '$10>0.90 {print $0}' ibd1.genome > ibd.duplicates.genome
wc ibd.duplicates.genome
 
##extract unique individuals with PI_HAT > 0.25 as a two-column FID/IID list
awk 'NR>1 && $10>0.25 {print $1, $2}' ibd1.genome | sort -u > ibd.remove.txt
 
##remove related individuals
plink --bfile narac3 --remove ibd.remove.txt --make-bed --out narac4
 
##compute heterozygosity F-statistic on LD-pruned chr 1-22 SNPs
plink --bfile narac4 --chr 1-22 --extract prune1.prune.in --het --out Fstat
 
##summary stats and plot of F-statistic
Rscript Fstat.R > het_stats.log
 
##individuals with low F
awk 'NR>1 && $6 < -0.2 {print $0}' Fstat.het > low_F.txt
 
##individuals with high F
awk 'NR>1 && $6 > 0.1 {print $0}' Fstat.het > high_F.txt
 
##combine into one remove list
cat low_F.txt high_F.txt > het_fails.txt
wc -l het_fails.txt
 
##remove het outliers from LD-pruned set (narac5 = pruned SNPs, clean samples)
plink --bfile narac4 --remove het_fails.txt --make-bed --out narac5
 
##create final cleaned dataset with full SNP set and clean samples for GWAS
##narac3 has full SNPs (502,304) -- just remove het outliers from it
plink --bfile narac3 --remove het_fails.txt --make-bed --out narac_cleaned
 
##get counts after cleaning
wc -l narac5.bim narac5.fam
wc -l narac_cleaned.bim narac_cleaned.fam

## narac3 has full SNPs, narac5 is LD pruned
 
## ---- PCA: identify ancestry outliers and generate GWAS covariate PCs ----
 
##LD prune with stricter filters for PCA
plink --bfile narac5 --maf 0.02 --geno 0.01 --indep-pairwise 10000kb 1 0.15 --chr 1-22 --out prune_pca1
 
plink --bfile narac5 --extract prune_pca1.prune.in --chr 1-22 --make-bed --out narac_pca1_input
 
##run smartpca
smartpca -p narac_pca1.par > narac_pca1_PCA.out
 
##plot PCs 1v2, 1v3, 2v3 colored by case status
Rscript --vanilla plotPCs.R narac_pca1.evec 1 2 10
Rscript --vanilla plotPCs.R narac_pca1.evec 1 3 10
Rscript --vanilla plotPCs.R narac_pca1.evec 2 3 10
 
##which PCs are associated with case status?
awk '/eigenvector/ {print $1, $2}' narac_pca1_PCA.out
 
##identify outliers based on PC1 < -0.04 (based on plot)
awk '$2<-0.04 {print $0}' narac_pca1.evec > outliers.txt
awk '{print $1,$2,$3}' outliers.txt
 
##create covariate file with header (FID IID PC1..PC10)
echo "FID IID PC1 PC2 PC3 PC4 PC5 PC6 PC7 PC8 PC9 PC10" > narac_pcs.txt
awk 'NR>1 {print $1, $1, $2, $3, $4, $5, $6, $7, $8, $9, $10, $11}' narac_pca1.evec >> narac_pcs.txt
