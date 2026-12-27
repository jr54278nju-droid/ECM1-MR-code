library(TwoSampleMR) # version 0.5.6
library(readxl) # version 1.4.1
library(gridExtra) # version 2.3 
library(forestplot) # version 3.1.1
library(scales) # version 1.2.1
library(tidyverse) # version 1.3.1
library(data.table)
options(ieugwasr_api = 'gwas-api.mrcieu.ac.uk/')

## library(mr.raps) # version 0.2

# loading pqtl data ---------------------------------------------------

# data from pubmed.ncbi.nlm.nih.gov/34239129/
# AND from pubmed.ncbi.nlm.nih.gov/32895551/
pqtl_plasma <- read_excel("decode_exposure.xlsx")
####需后续验证
pqtl_plasma$R2 <- 2*pqtl_plasma$eaf.exposure*(1-pqtl_plasma$eaf.exposure)*pqtl_plasma$beta.exposure^2
pqtl_plasma$F <-35557*pqtl_plasma$R2/(1-pqtl_plasma$R2)
min(pqtl_plasma$F)
write.csv(pqtl_plasma,file = '含F值工具变量.csv')

exp.af<-fread("liverT1snp_added.tsv.gz",header = T,sep ="\t" )
head(exp.af)
colnames(exp.af) <- c('SNP','chr','pos','other_allele.outcome','effect_allele.outcome','ID_37','beta.outcome','se.outcome','pval.outcome')
liver_T1 <- exp.af
liver_T1$outcome <- c('liver_T1')
liver_T1$id.outcome <- c('liver_T1')
head(liver_T1)
harmonise_data <- merge(pqtl_plasma,liver_T1,by='SNP')
EXP <- harmonise_data[,c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','id.exposure','exposure','samplesize.exposure')
]
outcome <-harmonise_data[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','outcome','id.outcome')]
outcome$eaf.outcome <- NA
head(outcome)
harmonised_plasma_nafld <- harmonise_data(EXP,outcome,action = 2)
harmonised_plasma_nafld <- harmonised_plasma_nafld[harmonised_plasma_nafld$SNP_index==1,]
table(duplicated(liver_T1$SNP))
table(duplicated(pqtl_plasma$SNP))
table(duplicated(harmonise_data$SNP))
table(duplicated(harmonised_plasma_nafld$SNP))
table(harmonised_plasma_nafld$mr_keep=='TRUE')
table(harmonised_plasma_nafld$mr_keep=='FALSE')
MR <- mr(harmonised_plasma_nafld,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
OR <- generate_odds_ratios(MR)
# Table S3: Heterogeneity test --------------------------------------------
write.csv(OR,file = 'decode汇总_liverMR.csv')
OR1 <- OR[OR$exposure=='ECM1',]
mr_scatter_plot(mr_results = mr(harmonised_plasma_nafld,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),harmonised_plasma_nafld)
mr_heterogeneity(harmonised_plasma_nafld)
mr_pleiotropy_test(harmonised_plasma_nafld)