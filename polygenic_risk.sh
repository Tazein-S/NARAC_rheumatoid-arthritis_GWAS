module load R
module load prsice

export DATADIR=/projectnb/bs859/data/RheumatoidArthritis/final_project
export CLEANED=narac_cleaned
export COV=narac_pcs.txt

##check columns in Okada European summary stats
head -2 $DATADIR/RA_GWASmeta_European_v2.txt
wc -l $DATADIR/RA_GWASmeta_European_v2.txt

##rename Position(hg19) to BP to avoid shell issues with parentheses in column name
sed '1s/Position(hg19)/BP/' $DATADIR/RA_GWASmeta_European_v2.txt > RA_okada_EUR.txt

##run PRSice using Okada et al European RA summary stats as base
##and NARAC cleaned data as target
##--or flag tells PRSice the effect size column is an odds ratio not a beta
##--binary-target T specifies case-control outcome
##--cov-col PC1,PC2,PC4 adjusts for the PCs associated with case status in NARAC
Rscript $SCC_PRSICE_BIN/PRSice.R --dir . \
    --prsice $SCC_PRSICE_BIN/PRSice \
    --base RA_okada_EUR.txt \
    --target $CLEANED \
    --or \
    --snp SNPID \
    --chr Chr \
    --bp BP \
    --A1 A1 \
    --A2 A2 \
    --pvalue P-val \
    --binary-target T \
    --cov-file $COV \
    --cov-col PC1,PC2,PC4 \
    --clump-r2 0.10 \
    --out Okada_base_NARAC_target

#fixing the format of the summary file 
column -t Okada_base_NARAC_target.summary > PRS.summary.txt

##look at results summary
cat PRS.summary.txt
