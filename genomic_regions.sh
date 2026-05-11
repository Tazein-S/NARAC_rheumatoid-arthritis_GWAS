module load plink/1.90b6.27
module load metal
module load R

export CLEANED=narac_cleaned
export COV=narac_pcs.txt

## ---- PART A: sex-stratified GWAS ----

##GWAS in females only, adjusting for PC1, PC2, PC4
plink --bfile $CLEANED --filter-females --covar $COV --covar-name PC1,PC2,PC4 --logistic beta hide-covar --ci .95 --out gwas_females

##how many SNPs reach genome-wide significance (p < 5e-8) in females? (exclude NAs)
awk 'NR==1||($12!="NA" && $12<5e-8) {print $0}' gwas_females.assoc.logistic > gwas_females.sig.txt
wc -l gwas_females.sig.txt

##significant hits outside the HLA region (chr6: 25-35 Mb)
awk 'NR==1||($12!="NA" && $12<5e-8 && !($1==6 && $3>=25000000 && $3<=35000000)) {print $0}' gwas_females.assoc.logistic > gwas_females.nonHLA.sig.txt
wc -l gwas_females.nonHLA.sig.txt

##suggestive hits outside HLA in females (p < 1e-5)
awk 'NR==1||($12!="NA" && $12<1e-5 && !($1==6 && $3>=25000000 && $3<=35000000)) {print $0}' gwas_females.assoc.logistic > gwas_females.nonHLA.suggestive.txt
wc -l gwas_females.nonHLA.suggestive.txt
head gwas_females.nonHLA.suggestive.txt

##top 20 SNPs in females (exclude NAs)
head -1 gwas_females.assoc.logistic > gwas_females.top20.txt
awk 'NR>1 && $12!="NA"' gwas_females.assoc.logistic | sort -k12g | head -20 >> gwas_females.top20.txt

##QQ and Manhattan plots for females
Rscript --vanilla qq_umich_gc.R gwas_females.assoc.logistic gwas_females ADD
Rscript --vanilla gwaplot.R gwas_females.assoc.logistic "GWAS in Females" gwas_females_manhattan

##GWAS in males only, adjusting for PC1, PC2, PC4
plink --bfile $CLEANED --filter-males --covar $COV --covar-name PC1,PC2,PC4 --logistic beta hide-covar --ci .95 --out gwas_males

##how many SNPs reach genome-wide significance in males? (exclude NAs)
awk 'NR==1||($12!="NA" && $12<5e-8) {print $0}' gwas_males.assoc.logistic > gwas_males.sig.txt
wc -l gwas_males.sig.txt

##significant hits outside HLA in males
awk 'NR==1||($12!="NA" && $12<5e-8 && !($1==6 && $3>=25000000 && $3<=35000000)) {print $0}' gwas_males.assoc.logistic > gwas_males.nonHLA.sig.txt
wc -l gwas_males.nonHLA.sig.txt

##suggestive hits outside HLA in males (p < 1e-5)
awk 'NR==1||($12!="NA" && $12<1e-5 && !($1==6 && $3>=25000000 && $3<=35000000)) {print $0}' gwas_males.assoc.logistic > gwas_males.nonHLA.suggestive.txt
wc -l gwas_males.nonHLA.suggestive.txt
head gwas_males.nonHLA.suggestive.txt

##top 20 SNPs in males (exclude NAs)
head -1 gwas_males.assoc.logistic > gwas_males.top20.txt
awk 'NR>1 && $12!="NA"' gwas_males.assoc.logistic | sort -k12g | head -20 >> gwas_males.top20.txt

##QQ and Manhattan plots for males
Rscript --vanilla qq_umich_gc.R gwas_males.assoc.logistic gwas_males ADD
Rscript --vanilla gwaplot.R gwas_males.assoc.logistic "GWAS in Males" gwas_males_manhattan

##compare effect sizes at top female suggestive locus (chr9 ~123.6-123.7 Mb)
awk 'NR==1||($1==9 && $3>=123600000 && $3<=123710000) {print $0}' gwas_females.assoc.logistic
awk 'NR==1||($1==9 && $3>=123600000 && $3<=123710000) {print $0}' gwas_males.assoc.logistic

## ---- PART B: meta-analysis combining male and female results ----

##add A2 from .bim file to GWAS output so METAL has both alleles
##bim columns: CHR SNP CM BP A1 A2
awk 'NR>1 {print $2, $6}' narac_cleaned.bim > bim_a2.txt

##merge A2 and strip leading whitespace from header in one step
##header gets A2 appended; data rows get A2 from bim lookup
awk 'NR==FNR {a2[$1]=$2; next} FNR==1 {gsub(/^ +/,""); print $0, "A2"; next} $2 in a2 {print $0, a2[$2]}' bim_a2.txt gwas_females.assoc.logistic > gwas_females.metal.txt
awk 'NR==FNR {a2[$1]=$2; next} FNR==1 {gsub(/^ +/,""); print $0, "A2"; next} $2 in a2 {print $0, a2[$2]}' bim_a2.txt gwas_males.assoc.logistic > gwas_males.metal.txt

##check header
head -1 gwas_females.metal.txt

##run METAL
metal metal.txt > metal.log

##look at meta-analysis results
##METAL output columns: MarkerName Allele1 Allele2 Effect StdErr P-value Direction HetISq HetChiSq HetDf HetPVal
head -n 3 METAANALYSIS1.TBL

##how many SNPs reach genome-wide significance in meta-analysis? (P-value is col 6)
awk -F'\t' 'NR==1||$6<5e-8 {print $0}' METAANALYSIS1.TBL > meta.sig.txt
wc -l meta.sig.txt

##suggestive hits in meta-analysis (p < 1e-5)
awk -F'\t' 'NR==1||$6<1e-5 {print $0}' METAANALYSIS1.TBL > meta.suggestive.txt
wc -l meta.suggestive.txt
head meta.suggestive.txt

##exclude HLA region by cross-referencing SNP IDs with plink female results
##extract chr and bp for meta suggestive hits from females GWAS
awk 'NR>1 {print $1}' meta.suggestive.txt > meta.suggestive.snps.txt
awk 'NR==1||FNR==NR{snps[$1]=1; next} snps[$2] && !($1==6 && $3>=25000000 && $3<=35000000) {print $0}' meta.suggestive.snps.txt gwas_females.assoc.logistic > meta.suggestive.nonHLA.txt
wc -l meta.suggestive.nonHLA.txt
head meta.suggestive.nonHLA.txt

##QQ and Manhattan plots for meta-analysis -- using same scripts as part A
##meta output does not have CHR/BP so use females results to get positions for sig SNPs
Rscript --vanilla qq_umich_gc.R gwas_females.assoc.logistic gwas_females ADD

##heterogeneity: SNPs with significant heterogeneity between sexes (HetPVal < 0.05)
##HetPVal is column 11
awk -F'\t' 'NR==1||$11<0.05 {print $0}' METAANALYSIS1.TBL > meta.het.sig.txt
wc -l meta.het.sig.txt
head meta.het.sig.txt

##genome-wide significant SNPs in meta-analysis
awk -F'\t' 'NR==1||$6<5e-8 {print $0}' METAANALYSIS1.TBL > meta.sig.txt
wc -l meta.sig.txt

##top 20 meta-analysis hits
head -1 meta.sig.txt > meta.top20.txt
tail -n +2 meta.sig.txt | sort -k6g | head -20 >> meta.top20.txt

##female and male effect sizes for suggestive non-HLA SNPs saved to file
echo "=== FEMALES ===" > sex_comparison.txt
head -1 gwas_females.assoc.logistic >> sex_comparison.txt
awk 'NR==1||FNR==NR{snps[$1]=1; next} snps[$2] && !($1==6 && $3>=25000000 && $3<=35000000) {print $0}' meta.suggestive.snps.txt gwas_females.assoc.logistic >> sex_comparison.txt

echo "" >> sex_comparison.txt
echo "=== MALES ===" >> sex_comparison.txt
head -1 gwas_males.assoc.logistic >> sex_comparison.txt
awk 'NR==1||FNR==NR{snps[$1]=1; next} snps[$2] && !($1==6 && $3>=25000000 && $3<=35000000) {print $0}' meta.suggestive.snps.txt gwas_males.assoc.logistic >> sex_comparison.txt
