###正向分析
library(MendelianRandomization)
library(TwoSampleMR)
library(MVMR)
library(data.table)
library(dplyr)
Decode_ECM1_pqtl<- fread("3366_51_ECM1_ECM1.txt.gz")
head(Decode_ECM1_pqtl)
#####ECM1 hg38 1:150508109..150513789
ECM1_pqtl <- subset(Decode_ECM1_pqtl, Chrom==c('chr1')&Pos>150508109-1000000&Pos<150513789+1000000)
head(ECM1_pqtl)
ECM1_pqtl_mr <- ECM1_pqtl[
  !is.na(rsids),
  .(
    SNP = rsids,
    effect_allele.exposure = effectAllele,
    other_allele.exposure  = otherAllele,
    beta.exposure = Beta,
    se.exposure   = SE,
    pval.exposure = Pval
  )
]
ECM1_pqtl_mr <- ECM1_pqtl_mr[
  nchar(effect_allele.exposure) == 1 & nchar(other_allele.exposure) == 1
]
head(ECM1_pqtl_mr)
ECM1_pqtl_sig <- ECM1_pqtl_mr[pval.exposure < 5e-8]
ECM1_pqtl_sig$id.exposure <- "ECM1"
ECM1_pqtl_sig$exposure <- "ECM1"
ECM1_pqtl_clump = ieugwasr::ld_clump(dplyr::tibble(rsid = ECM1_pqtl_sig$SNP,
                                                   pval = ECM1_pqtl_sig$pval.exposure,
                                                   id = ECM1_pqtl_sig$exposure),
                                     clump_kb = 10000,
                                     clump_r2 = 0.1,
                                     clump_p = 1,
                                     bfile = "./1kg.v3/EUR",
                                     plink_bin="./plink_win64_20250819//plink.exe",
                                     pop = "EUR")


head(ECM1_pqtl_clump)
nrow(ECM1_pqtl_clump)
ECM1_clumped <- ECM1_pqtl_sig %>%
  dplyr::filter(SNP %in% ECM1_pqtl_clump$rsid)



####liver T1
Liver_T1 <-fread('liverT1snp_added.tsv.gz',header=T)
head(Liver_T1)
eg <- Liver_T1[CHR==c(8),]
Liver_T1_snp <- Liver_T1[,c(1,5,4,7,8,9)]
head(Liver_T1_snp)
colnames(Liver_T1_snp) <- c('SNP','effect_allele','other_allele','beta','se','pval')
head(Liver_T1_snp)
nrow(Liver_T1_snp)
# outcome 列名修改
Liver_outcome <- Liver_T1_snp
Liver_outcome$outcome <- "Liver_T1"
Liver_outcome$id.outcome <- "Liver_T1"
setnames(Liver_outcome,
         old = c("effect_allele", "other_allele", "beta", "se", "pval"),
         new = c("effect_allele.outcome","other_allele.outcome","beta.outcome","se.outcome","pval.outcome"))
head(Liver_outcome)
nrow(Liver_outcome)

dat_ECM1_Liver <- harmonise_data(
  exposure_dat = ECM1_clumped,
  outcome_dat = Liver_outcome
)
mr_ECM1_Liver <- mr(dat_ECM1_Liver)
mr_ECM1_Liver
mr_scatter_plot(mr_results = mr(dat_ECM1_Liver,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),dat_ECM1_Liver)
mr_heterogeneity(dat_ECM1_Liver,method_list=c("mr_egger_regression","mr_ivw"))
mr_pleiotropy_test(dat_ECM1_Liver)
result_single<-mr_singlesnp(dat_ECM1_Liver)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(dat_ECM1_Liver)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data)
p4<-mr_funnel_plot(result_single)
p4


library(openxlsx)
write.xlsx(
  mr_ECM1_Liver,
  file = "ECM1_Liver_T1_total_mr.xlsx",
  rowNames = FALSE
)



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_liverT1_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  dat_ECM1_Liver,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(dat_ECM1_Liver)

pleio_res <- mr_pleiotropy_test(dat_ECM1_Liver)

result_single <- mr_singlesnp(dat_ECM1_Liver)

result_loo <- mr_leaveoneout(dat_ECM1_Liver)

## =========================
## 3. 导出结果表格 CSV
## =========================
write.csv(
  mr_res,
  file = file.path(outdir, "MR_results.csv"),
  row.names = FALSE
)

write.csv(
  heter_res,
  file = file.path(outdir, "heterogeneity_results.csv"),
  row.names = FALSE
)

write.csv(
  pleio_res,
  file = file.path(outdir, "pleiotropy_results.csv"),
  row.names = FALSE
)


## =========================
## 4. 生成图对象
## =========================
p1 <- mr_scatter_plot(mr_res, dat_ECM1_Liver)
p2 <- mr_forest_plot(result_single)
p3 <- mr_leaveoneout_plot(result_loo)
p4 <- mr_funnel_plot(result_single)

## =========================
## 5. 导出 PDF 图
## =========================

## 5.1 Scatter plot
pdf(file.path(outdir, "MR_scatter_plot.pdf"), width = 7, height = 7)
for (i in seq_along(p1)) {
  print(p1[[i]])
}
dev.off()

## 5.2 Forest plot
pdf(file.path(outdir, "MR_forest_plot.pdf"), width = 8, height = 10)
for (i in seq_along(p2)) {
  print(p2[[i]])
}
dev.off()

## 5.3 Leave-one-out plot
pdf(file.path(outdir, "MR_leaveoneout_plot.pdf"), width = 8, height = 10)
for (i in seq_along(p3)) {
  print(p3[[i]])
}
dev.off()

## 5.4 Funnel plot
pdf(file.path(outdir, "MR_funnel_plot.pdf"), width = 8, height = 8)
for (i in seq_along(p4)) {
  print(p4[[i]])
}
dev.off()















heart_T1 <-fread('heart_T1snp_added.tsv.gz',header=T)
head(heart_T1)
eg <- heart_T1[CHR==c(8),]
heart_T1_snp <- heart_T1[,c(1,5,4,7,8,9)]
head(heart_T1_snp)
colnames(heart_T1_snp) <- c('SNP','effect_allele','other_allele','beta','se','pval')
head(heart_T1_snp)
nrow(heart_T1_snp)
# outcome 列名修改
heart_outcome <- heart_T1_snp
heart_outcome$outcome <- "heart_T1"
heart_outcome$id.outcome <- "heart_T1"
setnames(heart_outcome,
         old = c("effect_allele", "other_allele", "beta", "se", "pval"),
         new = c("effect_allele.outcome","other_allele.outcome","beta.outcome","se.outcome","pval.outcome"))
head(heart_outcome)
nrow(heart_outcome)
dat_ECM1_heart <- harmonise_data(
  exposure_dat = ECM1_clumped,
  outcome_dat = heart_outcome
)
mr_ECM1_heart <- mr(dat_ECM1_heart)
mr_ECM1_heart
mr_scatter_plot(mr_results = mr(dat_ECM1_heart,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),dat_ECM1_heart)
mr_heterogeneity(dat_ECM1_heart,method_list=c("mr_egger_regression","mr_ivw"))
mr_pleiotropy_test(dat_ECM1_heart)
result_single<-mr_singlesnp(dat_ECM1_heart)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(dat_ECM1_heart)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(dat_ECM1_heart)
p4<-mr_funnel_plot(result_single)
p4
library(openxlsx)
write.xlsx(
  mr_ECM1_heart,
  file = "ECM1_heart_T1_total_mr.xlsx",
  rowNames = FALSE
)





## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_heartT1_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  dat_ECM1_heart,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(dat_ECM1_heart)

pleio_res <- mr_pleiotropy_test(dat_ECM1_heart)

result_single <- mr_singlesnp(dat_ECM1_heart)

result_loo <- mr_leaveoneout(dat_ECM1_heart)

## =========================
## 3. 导出结果表格 CSV
## =========================
write.csv(
  mr_res,
  file = file.path(outdir, "MR_results.csv"),
  row.names = FALSE
)

write.csv(
  heter_res,
  file = file.path(outdir, "heterogeneity_results.csv"),
  row.names = FALSE
)

write.csv(
  pleio_res,
  file = file.path(outdir, "pleiotropy_results.csv"),
  row.names = FALSE
)


## =========================
## 4. 生成图对象
## =========================
p1 <- mr_scatter_plot(mr_res, dat_ECM1_heart)
p2 <- mr_forest_plot(result_single)
p3 <- mr_leaveoneout_plot(result_loo)
p4 <- mr_funnel_plot(result_single)

## =========================
## 5. 导出 PDF 图
## =========================

## 5.1 Scatter plot
pdf(file.path(outdir, "MR_scatter_plot.pdf"), width = 7, height = 7)
for (i in seq_along(p1)) {
  print(p1[[i]])
}
dev.off()

## 5.2 Forest plot
pdf(file.path(outdir, "MR_forest_plot.pdf"), width = 8, height = 10)
for (i in seq_along(p2)) {
  print(p2[[i]])
}
dev.off()

## 5.3 Leave-one-out plot
pdf(file.path(outdir, "MR_leaveoneout_plot.pdf"), width = 8, height = 10)
for (i in seq_along(p3)) {
  print(p3[[i]])
}
dev.off()

## 5.4 Funnel plot
pdf(file.path(outdir, "MR_funnel_plot.pdf"), width = 8, height = 8)
for (i in seq_along(p4)) {
  print(p4[[i]])
}
dev.off()
































































####肝脏反向
library(TwoSampleMR)
library(ggplot2)
library(plyr)
library(data.table)
library(R.utils)
library(TwoSampleMR) # version 0.5.6
library(readxl) # version 1.4.1
library(gridExtra) # version 2.3 
library(forestplot) # version 3.1.1
library(scales) # version 1.2.1
library(tidyverse) # version 1.3.1
library(data.table)
####liver T1
Liver_T1 <-fread('liverT1snp_added.tsv.gz',header=T)
head(Liver_T1)
Liver_T1_snp <- Liver_T1[,c(1,5,4,7,8,9)]
head(Liver_T1_snp)
colnames(Liver_T1_snp) <- c('SNP','effect_allele','other_allele','beta','se','pval')
head(Liver_T1_snp)
nrow(Liver_T1_snp)
#exposure 列名修改
Liver_exposure <- Liver_T1_snp
Liver_exposure$exposure <- "Liver_T1"
Liver_exposure$id.exposure <- "Liver_T1"
setnames(Liver_exposure,
         old = c("effect_allele", "other_allele", "beta", "se", "pval"),
         new = c("effect_allele.exposure","other_allele.exposure","beta.exposure","se.exposure","pval.exposure"))
head(Liver_exposure)
Liver_exposure<- Liver_exposure[SNP != "" & !is.na(SNP)]
Liver_exposure <- Liver_exposure[
  nchar(effect_allele.exposure) == 1 & nchar(effect_allele.exposure) == 1
]
head(Liver_exposure)
Liver_exposure_sig <- Liver_exposure[pval.exposure < 5e-8]
Liver_clump = ieugwasr::ld_clump(dplyr::tibble(rsid = Liver_exposure_sig$SNP,
                                                pval = Liver_exposure_sig$pval.exposure,
                                                id = Liver_exposure_sig$exposure),
                                  clump_kb = 10000,
                                  clump_r2 = 0.01,
                                  clump_p = 1,
                                  bfile = "./1kg.v3/EUR",
                                  plink_bin="./plink_win64_20250819//plink.exe",
                                  pop = "EUR")
head(Liver_clump)
Liver_clumpd <- Liver_exposure_sig %>%
  dplyr::filter(SNP %in% Liver_clump$rsid)
ECM1 <-fread('3366_51_ECM1_ECM1.txt.gz',header = T)
head(ECM1)
ECM1_pqtl <- ECM1[,c(4,5,6,12,7,10,8)]
head(ECM1_pqtl)
colnames(ECM1_pqtl) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
head(ECM1_pqtl)
ECM1_pqtl$id.outcome <- 'ECM1'
ECM1_pqtl$outcome <- 'ECM1'
head(ECM1_pqtl)
total <- merge(Liver_clumpd,ECM1_pqtl,by.x='SNP',by.y='SNP',all=F)
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]
#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR
mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
write.csv(MR,'LIVERT1-ECM1-MR.csv')






####Heart T1
Heart_T1 <-fread('heart_T1snp_added.tsv.gz',header=T)
head(Heart_T1)
Heart_T1_snp <- Heart_T1[,c(1,5,4,7,8,9)]
head(Heart_T1_snp)
colnames(Heart_T1_snp) <- c('SNP','effect_allele','other_allele','beta','se','pval')
head(Heart_T1_snp)
nrow(Heart_T1_snp)
#exposure 列名修改
Heart_exposure <- Heart_T1_snp
Heart_exposure$exposure <- "Heart_T1"
Heart_exposure$id.exposure <- "Heart_T1"
setnames(Heart_exposure,
         old = c("effect_allele", "other_allele", "beta", "se", "pval"),
         new = c("effect_allele.exposure","other_allele.exposure","beta.exposure","se.exposure","pval.exposure"))
head(Heart_exposure)
Heart_exposure<- Heart_exposure[SNP != "" & !is.na(SNP)]
Heart_exposure <- Heart_exposure[
  nchar(effect_allele.exposure) == 1 & nchar(effect_allele.exposure) == 1
]
head(Heart_exposure)
Heart_exposure_sig <- Heart_exposure[pval.exposure < 5e-8]
Heart_clump = ieugwasr::ld_clump(dplyr::tibble(rsid = Heart_exposure_sig$SNP,
                                               pval = Heart_exposure_sig$pval.exposure,
                                               id = Heart_exposure_sig$exposure),
                                 clump_kb = 10000,
                                 clump_r2 = 0.01,
                                 clump_p = 1,
                                 bfile = "./1kg.v3/EUR",
                                 plink_bin="./plink_win64_20250819//plink.exe",
                                 pop = "EUR")
head(Heart_clump)
Heart_clumpd <- Heart_exposure_sig %>%
  dplyr::filter(SNP %in% Heart_clump$rsid)
total <- merge(Heart_clumpd,ECM1_pqtl,by.x='SNP',by.y='SNP',all=F)
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]
#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR
mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
write.csv(MR,'HeartT1-ECM1-MR.csv')
