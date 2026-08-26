library(TwoSampleMR) # version 0.5.6
library(readxl) # version 1.4.1
library(gridExtra) # version 2.3 
library(forestplot) # version 3.1.1
library(scales) # version 1.2.1
library(tidyverse) # version 1.3.1
library(data.table)
###decode ECM1
#读取外部暴露gwas数据
ECM1 <-fread('3366_51_ECM1_ECM1.txt.gz',header = T)
head(ECM1)#查看，需要满足做MR的9列
#####ECM1 hg38 1:150508109..150513789
ECM1_pqtl <- subset(ECM1, Chrom==c('chr1')&Pos>150508109-1000000&Pos<150513789+1000000)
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




####GCST90199791
GCST90199791<- fread('GCST90199791_buildGRCh38.tsv.gz',header=T)
head(GCST90199791)
GCST90199791 <- GCST90199791[,c(9,3,4,5,6,7,8)]
head(GCST90199791)
colnames(GCST90199791) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90199791$id.outcome <- c('1-arachidonoyl-GPE (20:4n6) levels')
GCST90199791$outcome <- c('1-arachidonoyl-GPE (20:4n6) levels')
head(GCST90199791)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90199791,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_1-arachidonoyl-GPE_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")







####GCST90199839
GCST90199839 <- fread('GCST90199839_buildGRCh38.tsv.gz',header=T)
head(GCST90199839)
GCST90199839 <- GCST90199839[,c(9,3,4,5,6,7,8)]
head(GCST90199839)
colnames(GCST90199839) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90199839$id.outcome <- c('Taurocholenate sulfate levels')
GCST90199839$outcome <- c('Taurocholenate sulfate levels')
head(GCST90199839)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90199839,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_Taurocholenate sulfate_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")







####GCST90199788
GCST90199788 <- fread('GCST90199788_buildGRCh38.tsv.gz',header=T)
head(GCST90199788)
GCST90199788 <- GCST90199788[,c(9,3,4,5,6,7,8)]
head(GCST90199788)
colnames(GCST90199788) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90199788$id.outcome <- c('1-arachidonoyl-GPC levels')
GCST90199788$outcome <- c('1-arachidonoyl-GPC levels')
head(GCST90199788)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90199788,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_1-arachidonoyl-GPC_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")







####GCST90200250
GCST90200250 <- fread('GCST90200250_buildGRCh38.tsv.gz',header=T)
head(GCST90200250)
GCST90200250 <- GCST90200250[,c(9,3,4,5,6,7,8)]
head(GCST90200250)
colnames(GCST90200250) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90200250$id.outcome <- c('Deoxycholic acid 12-sulfate levels')
GCST90200250$outcome <- c('Deoxycholic acid 12-sulfate levels')
head(GCST90200250)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90200250,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_Deoxycholic acid 12-sulfate_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")



####
####GCST90200685
GCST90200685 <- fread('GCST90200685_buildGRCh38.tsv.gz',header=T)
head(GCST90200685)
GCST90200685 <- GCST90200685[,c(9,3,4,5,6,7,8)]
head(GCST90200685)
colnames(GCST90200685) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90200685$id.outcome <- c('1-stearoyl-2-arachidonoyl-gpc (18:0/20:4) levels')
GCST90200685$outcome <- c('1-stearoyl-2-arachidonoyl-gpc (18:0/20:4) levels')
head(GCST90200685)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90200685,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_1-stearoyl-2-arachidonoyl-gpc_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")











####GCST90200078
GCST90200078 <- fread('GCST90200078_buildGRCh38.tsv.gz',header=T)
head(GCST90200078)
GCST90200078 <- GCST90200078[,c(9,3,4,5,6,7,8)]
head(GCST90200078)
colnames(GCST90200078) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90200078$id.outcome <- c('1-myristoyl-2-arachidonoyl-GPC (14:0/20:4) levels')
GCST90200078$outcome <- c('1-myristoyl-2-arachidonoyl-GPC (14:0/20:4) levels')
head(GCST90200078)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90200078,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_1-myristoyl-2-arachidonoyl-GPC_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")





####GCST90200109
GCST90200109 <- fread('GCST90200109_buildGRCh38.tsv.gz',header=T)
head(GCST90200109)
GCST90200109 <- GCST90200109[,c(9,3,4,5,6,7,8)]
head(GCST90200109)
colnames(GCST90200109) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90200109$id.outcome <- c('Linoleoyl-arachidonoyl-glycerol levels')
GCST90200109$outcome <- c('Linoleoyl-arachidonoyl-glycerol levels')
head(GCST90200109)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90200109,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_Linoleoyl-arachidonoyl-glycerol_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")



####GCST90200330
GCST90200330 <- fread('GCST90200330_buildGRCh38.tsv.gz',header=T)
head(GCST90200330)
GCST90200330 <- GCST90200330[,c(9,3,4,5,6,7,8)]
head(GCST90200330)
colnames(GCST90200330) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90200330$id.outcome <- c('1-palmitoyl-2-linoleoyl-GPC levels')
GCST90200330$outcome <- c('1-palmitoyl-2-linoleoyl-GPC levels')
head(GCST90200330)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90200330,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_1-palmitoyl-2-linoleoyl-GPC_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")



####GCST90200052
GCST90200052 <- fread('GCST90200052_buildGRCh38.tsv.gz',header=T)
head(GCST90200052)
GCST90200052 <- GCST90200052[,c(9,3,4,5,6,7,8)]
head(GCST90200052)
colnames(GCST90200052) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90200052$id.outcome <- c('1-(1-enyl-palmitoyl)-2-arachidonoyl-GPC levels')
GCST90200052$outcome <- c('1-(1-enyl-palmitoyl)-2-arachidonoyl-GPC levels')
head(GCST90200052)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90200052,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_1-(1-enyl-palmitoyl)-2-arachidonoyl-GPC_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")





####GCST90200073
GCST90200073 <- fread('GCST90200073_buildGRCh38.tsv.gz',header=T)
head(GCST90200073)
GCST90200073 <- GCST90200073[,c(9,3,4,5,6,7,8)]
head(GCST90200073)
colnames(GCST90200073) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90200073$id.outcome <- c('1-linoleoyl-2-arachidonoyl-GPC (18:2/20:4n6) levels')
GCST90200073$outcome <- c('1-linoleoyl-2-arachidonoyl-GPC (18:2/20:4n6) levels')
head(GCST90200073)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90200073,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_1-linoleoyl-2-arachidonoyl-GPC_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")






####GCST90200692
GCST90200692 <- fread('GCST90200692_buildGRCh38.tsv.gz',header=T)
head(GCST90200692)
GCST90200692 <- GCST90200692[,c(9,3,4,5,6,7,8)]
head(GCST90200692)
colnames(GCST90200692) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90200692$id.outcome <- c('1-palmitoyl-2-arachidonoyl-gpc (16:0/20:4n6) levels')
GCST90200692$outcome <- c('1-palmitoyl-2-arachidonoyl-gpc (16:0/20:4n6) levels')
head(GCST90200692)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90200692,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_1-palmitoyl-2-arachidonoyl-gpc_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")











####GCST90200795
GCST90200795 <- fread('GCST90200795_buildGRCh38.tsv.gz',header=T)
head(GCST90200795)
GCST90200795 <- GCST90200795[,c(9,3,4,5,6,7,8)]
head(GCST90200795)
colnames(GCST90200795) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90200795$id.outcome <- c('Oleoyl-linoleoyl-glycerol (18:1 to 18:2) [2] to linoleoyl-arachidonoyl-glycerol (18:2 to 20:4) [2] ratio')
GCST90200795$outcome <- c('Oleoyl-linoleoyl-glycerol (18:1 to 18:2) [2] to linoleoyl-arachidonoyl-glycerol (18:2 to 20:4) [2] ratio')
head(GCST90200795)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90200795,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_Oleoyl-linoleoyl-glycerol to linoleoyl-arachidonoyl-glycerol ratio_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")





####GCST90200707
GCST90200707 <- fread('GCST90200707_buildGRCh38.tsv.gz',header=T)
head(GCST90200707)
GCST90200707 <- GCST90200707[,c(9,3,4,5,6,7,8)]
head(GCST90200707)
colnames(GCST90200707) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90200707$id.outcome <- c('glycine measurement')
GCST90200707$outcome <- c('glycine measurement')
head(GCST90200707)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90200707,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_glycine measurement_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")

####GCST90200826
GCST90200826 <- fread('GCST90200826_buildGRCh38.tsv.gz',header=T)
head(GCST90200826)
GCST90200826 <- GCST90200826[,c(9,3,4,5,6,7,8)]
head(GCST90200826)
colnames(GCST90200826) <- c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome')
GCST90200826$id.outcome <- c('Glycine to phosphate ratio')
GCST90200826$outcome <- c('Glycine to phosphate ratio')
head(GCST90200826)
#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_clumped,GCST90200826,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR

mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
mr_heterogeneity(data_h)
mr_pleiotropy_test(data_h)
result_single<-mr_singlesnp(data_h)
p2<-mr_forest_plot(result_single)
p2
result_loo<-mr_leaveoneout(data_h)
p3<-mr_leaveoneout_plot(result_loo)
p3
result_single<-mr_singlesnp(data_h)
p4<-mr_funnel_plot(result_single)
p4



## =========================
## 1. 创建输出文件夹
## =========================
outdir <- "ECM1_on_Glycine to phosphate ratio_MR"
if (!dir.exists(outdir)) dir.create(outdir)

## =========================
## 2. 运行各类MR分析
## =========================
mr_res <- mr(
  data_h,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

heter_res <- mr_heterogeneity(data_h)

pleio_res <- mr_pleiotropy_test(data_h)

result_single <- mr_singlesnp(data_h)

result_loo <- mr_leaveoneout(data_h)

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
p1 <- mr_scatter_plot(mr_res, data_h)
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

## =========================
## 6. 导出完成提示
## =========================
cat("All MR results and plots have been saved to folder:\n", outdir, "\n")

