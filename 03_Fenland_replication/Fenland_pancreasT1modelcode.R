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
Sys.setenv(OPENGWAS_JWT='eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiI1MDIwMjMzMDAwMzFAc21haWwubmp1LmVkdS5jbiIsImlhdCI6MTcyMDUxMTcxNywiZXhwIjoxNzIxNzIxMzE3fQ.PG31nrmw8lHnB1bgLsAwr671shbI2hZUHevaWK6_846Ba1YXiU8RfpFveF_dOnDfjHElOWQv-87ImehE5P0fIa_wh8Si0lxVmZQmBYfJcFymZ65G38JfdBETimiAS7sL3OcjPwN4uPrgVXp20J69G3_L5-1UqepM1QbF6xPLiirPMvgAcV53guLvjRT1WN8lmnAy5UFKB2ciqS1p_z9yPz4gZfRgDTDK5vo_RlAb6LiO_wePwqPUnUnsxaH4AZXytvutnAHvXE9PttIL8dc7SwSOs9vnigXFOaORm--uvQCLVBhZkpvKnFZyig30TGORvvwCX4Pz-KDVgn9valWgow')
options(ieugwasr_api = 'gwas-api.mrcieu.ac.uk/')
##读取外部暴露gwas数据
ABO <-read.table('../ABO_BGAT_9253_52.txt.gz',header = T)
head(ABO)#查看，需要满足做MR的9列
#ABO 9:136125788-136150617
ABO_pqtl <- subset(ABO, chr==c('9')&pos>136125788-1000000&pos<136150617+1000000)
ABO_pqtl <- ABO_pqtl[,c(1,3,4,6,9,10,11)]
head(ABO_pqtl)
#修改列名
colnames(ABO_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(ABO_pqtl)
#增加列名
ABO_pqtl$id.exposure <- 'ABO'
ABO_pqtl$exposure <- 'ABO'
head(ABO_pqtl)
#选择与暴露强相关的SNP
ABO_pqtl <- subset(ABO_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
ABO_pqtl2<- clump_data(ABO_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
AKR7A3 <-read.table('../AKR7A3ARK73_18173_11.txt.gz',header = T)
head(AKR7A3)#查看，需要满足做MR的9列
#AKR7A3 1:19609067-19615264
AKR7A3_pqtl <- subset(AKR7A3, chr==c('1')&pos>19609067-1000000&pos<19615264+1000000)
AKR7A3_pqtl <- AKR7A3_pqtl[,c(1,3,4,6,9,10,11)]
head(AKR7A3_pqtl)
#修改列名
colnames(AKR7A3_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(AKR7A3_pqtl)
#增加列名
AKR7A3_pqtl$id.exposure <- 'AKR7A3'
AKR7A3_pqtl$exposure <- 'AKR7A3'
head(AKR7A3_pqtl)
#选择与暴露强相关的SNP
AKR7A3_pqtl <- subset(AKR7A3_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
AKR7A3_pqtl2<- clump_data(AKR7A3_pqtl,clump_kb = 10000,
                       clump_r2 = 0.1,
                       clump_p1 = 5e-08,
                       clump_p2 = 5e-08,
                       pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
CLPS <-read.table('../CLPS_COL_5749_53.txt.gz',header = T)
head(CLPS)#查看，需要满足做MR的9列
#CLPS 6:35762759..35765100
CLPS_pqtl <- subset(CLPS, chr==c('6')&pos>35762759-1000000&pos<35762759+1000000)
CLPS_pqtl <- CLPS_pqtl[,c(1,3,4,6,9,10,11)]
head(CLPS_pqtl)
#修改列名
colnames(CLPS_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(CLPS_pqtl)
#增加列名
CLPS_pqtl$id.exposure <- 'CLPS'
CLPS_pqtl$exposure <- 'CLPS'
head(CLPS_pqtl)
#选择与暴露强相关的SNP
CLPS_pqtl <- subset(CLPS_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
CLPS_pqtl2<- clump_data(CLPS_pqtl,clump_kb = 10000,
                          clump_r2 = 0.1,
                          clump_p1 = 5e-08,
                          clump_p2 = 5e-08,
                          pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
CTRB2 <-read.table('../CTRB2_5648_28.txt.gz',header = T)
head(CTRB2)#查看，需要满足做MR的9列
#CTRB2 16:75238001..75241059
CTRB2_pqtl <- subset(CTRB2, chr==c('16')&pos>75238001-1000000&pos<75241059+1000000)
CTRB2_pqtl <- CTRB2_pqtl[,c(1,3,4,6,9,10,11)]
head(CTRB2_pqtl)
#修改列名
colnames(CTRB2_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(CTRB2_pqtl)
#增加列名
CTRB2_pqtl$id.exposure <- 'CTRB2'
CTRB2_pqtl$exposure <- 'CTRB2'
head(CTRB2_pqtl)
#选择与暴露强相关的SNP
CTRB2_pqtl <- subset(CTRB2_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
CTRB2_pqtl2<- clump_data(CTRB2_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
HTATIP2 <-read.table('../HTATIP2_HTAI2_10630_5.txt.gz',header = T)
head(HTATIP2)#查看，需要满足做MR的9列
#HTATIP2 11:20385260..20405328
HTATIP2_pqtl <- subset(HTATIP2, chr==c('11')&pos>20385260-1000000&pos<20405328+1000000)
HTATIP2_pqtl <- HTATIP2_pqtl[,c(1,3,4,6,9,10,11)]
head(HTATIP2_pqtl)
#修改列名
colnames(HTATIP2_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(HTATIP2_pqtl)
#增加列名
HTATIP2_pqtl$id.exposure <- 'HTATIP2'
HTATIP2_pqtl$exposure <- 'HTATIP2'
head(HTATIP2_pqtl)
#选择与暴露强相关的SNP
HTATIP2_pqtl <- subset(HTATIP2_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
HTATIP2_pqtl2<- clump_data(HTATIP2_pqtl,clump_kb = 10000,
                         clump_r2 = 0.1,
                         clump_p1 = 5e-08,
                         clump_p2 = 5e-08,
                         pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
INHBC <-read.table('../INHBC_15686_49.txt.gz',header = T)
head(INHBC)#查看，需要满足做MR的9列
#INHBC 12:57828567..57845845
INHBC_pqtl <- subset(INHBC, chr==c('12')&pos>57828567-1000000&pos<57845845+1000000)
INHBC_pqtl <- INHBC_pqtl[,c(1,3,4,6,9,10,11)]
head(INHBC_pqtl)
#修改列名
colnames(INHBC_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(INHBC_pqtl)
#增加列名
INHBC_pqtl$id.exposure <- 'INHBC'
INHBC_pqtl$exposure <- 'INHBC'
head(INHBC_pqtl)
#选择与暴露强相关的SNP
INHBC_pqtl <- subset(INHBC_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
INHBC_pqtl2<- clump_data(INHBC_pqtl,clump_kb = 10000,
                           clump_r2 = 0.1,
                           clump_p1 = 5e-08,
                           clump_p2 = 5e-08,
                           pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
KLB <-read.table('../KLB_KLOTB_19557_3.txt.gz',header = T)
head(KLB)#查看，需要满足做MR的9列
#KLB 4:39408550..39453153
KLB_pqtl <- subset(KLB, chr==c('4')&pos>39408550-1000000&pos<39453153+1000000)
KLB_pqtl <- KLB_pqtl[,c(1,3,4,6,9,10,11)]
head(KLB_pqtl)
#修改列名
colnames(KLB_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(KLB_pqtl)
#增加列名
KLB_pqtl$id.exposure <- 'KLB'
KLB_pqtl$exposure <- 'KLB'
head(KLB_pqtl)
#选择与暴露强相关的SNP
KLB_pqtl <- subset(KLB_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
KLB_pqtl2<- clump_data(KLB_pqtl,clump_kb = 10000,
                         clump_r2 = 0.1,
                         clump_p1 = 5e-08,
                         clump_p2 = 5e-08,
                         pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
NT5E <-read.table('../NT5E_5__Nucleotidase_15452_5.txt.gz',header = T)
head(NT5E)#查看，需要满足做MR的9列
#NT5E 6:86159801..86205502
NT5E_pqtl <- subset(NT5E, chr==c('6')&pos>86159801-1000000&pos<86205502+1000000)
NT5E_pqtl <- NT5E_pqtl[,c(1,3,4,6,9,10,11)]
head(NT5E_pqtl)
#修改列名
colnames(NT5E_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(NT5E_pqtl)
#增加列名
NT5E_pqtl$id.exposure <- 'NT5E'
NT5E_pqtl$exposure <- 'NT5E'
head(NT5E_pqtl)
#选择与暴露强相关的SNP
NT5E_pqtl <- subset(NT5E_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
NT5E_pqtl2<- clump_data(NT5E_pqtl,clump_kb = 10000,
                       clump_r2 = 0.1,
                       clump_p1 = 5e-08,
                       clump_p2 = 5e-08,
                       pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
PILRA <-read.table('../PILRA_isoform_FDF03_deltaTM_6402_8.txt.gz',header = T)
head(PILRA)#查看，需要满足做MR的9列
#PILRA 7:99971110..99997719
PILRA_pqtl <- subset(PILRA, chr==c('7')&pos>99971110-1000000&pos<99997719+1000000)
PILRA_pqtl <- PILRA_pqtl[,c(1,3,4,6,9,10,11)]
head(PILRA_pqtl)
#修改列名
colnames(PILRA_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(PILRA_pqtl)
#增加列名
PILRA_pqtl$id.exposure <- 'PILRA'
PILRA_pqtl$exposure <- 'PILRA'
head(PILRA_pqtl)
#选择与暴露强相关的SNP
PILRA_pqtl <- subset(PILRA_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
PILRA_pqtl2<- clump_data(PILRA_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
NUDT2 <-read.table('../NUDT2_AP4A_16583_8.txt.gz',header = T)
head(NUDT2)#查看，需要满足做MR的9列
#NUDT2 9:34329567..34343697
NUDT2_pqtl <- subset(NUDT2, chr==c('9')&pos>34329567-1000000&pos<34343697+1000000)
NUDT2_pqtl <- NUDT2_pqtl[,c(1,3,4,6,9,10,11)]
head(NUDT2_pqtl)
#修改列名
colnames(NUDT2_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(NUDT2_pqtl)
#增加列名
NUDT2_pqtl$id.exposure <- 'NUDT2'
NUDT2_pqtl$exposure <- 'NUDT2'
head(NUDT2_pqtl)
#选择与暴露强相关的SNP
NUDT2_pqtl <- subset(NUDT2_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
NUDT2_pqtl2<- clump_data(NUDT2_pqtl,clump_kb = 10000,
                         clump_r2 = 0.1,
                         clump_p1 = 5e-08,
                         clump_p2 = 5e-08,
                         pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
TCEA2 <-read.table('../TCEA2_13481_24.txt.gz',header = T)
head(TCEA2)#查看，需要满足做MR的9列
#TCEA2 20:62688325..62703700
TCEA2_pqtl <- subset(TCEA2, chr==c('20')&pos>62688325-1000000&pos<62703700+1000000)
TCEA2_pqtl <- TCEA2_pqtl[,c(1,3,4,6,9,10,11)]
head(TCEA2_pqtl)
#修改列名
colnames(TCEA2_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(TCEA2_pqtl)
#增加列名
TCEA2_pqtl$id.exposure <- 'TCEA2'
TCEA2_pqtl$exposure <- 'TCEA2'
head(TCEA2_pqtl)
#选择与暴露强相关的SNP
TCEA2_pqtl <- subset(TCEA2_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
TCEA2_pqtl2<- clump_data(TCEA2_pqtl,clump_kb = 10000,
                         clump_r2 = 0.1,
                         clump_p1 = 5e-08,
                         clump_p2 = 5e-08,
                         pop = 'EUR')#如果是亚洲则EUR修改为EAS
####
exp.af<-read.table("../../pancreasT1snp_added.tsv.gz",header = T,sep ="\t" )
head(exp.af)
colnames(exp.af) <- c('SNP','chr','pos','other_allele.outcome','effect_allele.outcome','ID_37','beta.outcome','se.outcome','pval.outcome')
pancreas_T1 <- exp.af
pancreas_T1$outcome <- c('pancreas_T1')
pancreas_T1$id.outcome <- c('pancreas_T1')
head(pancreas_T1)#查看，需要满足做MR的9列
pancreas_T1$eaf.outcome <- NA
colnames(pancreas_T1)[c(1,5,4,7,8,9,12)] <- c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome',"eaf.outcome")
#增加列名
pancreas_T1$id.outcome <- 'pancreas_T1'
pancreas_T1$outcome <- 'pancreas_T1'
head(pancreas_T1)

#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ABO_pqtl2,pancreas_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(AKR7A3_pqtl2,pancreas_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(CLPS_pqtl2,pancreas_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(CTRB2_pqtl2,pancreas_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(HTATIP2_pqtl2,pancreas_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(INHBC_pqtl2,pancreas_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(KLB_pqtl2,pancreas_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(NT5E_pqtl2,pancreas_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(PILRA_pqtl2,pancreas_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(NUDT2_pqtl2,pancreas_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(TCEA2_pqtl2,pancreas_T1,by.x='SNP',by.y='SNP',all=F)
#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)

#
EXP <- total[,c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure','id.exposure','exposure')
]
outcome <-total[,c('SNP','effect_allele.outcome','other_allele.outcome','eaf.outcome','beta.outcome','se.outcome','pval.outcome','id.outcome','outcome')]

#harmonise
data_h <- harmonise_data(exposure_dat = EXP,outcome_dat = outcome,action = 2)
table(duplicated(data_h$SNP))
MR <- mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
OR <- generate_odds_ratios(MR)
MR <- OR
MR
mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
write.csv(MR,'验证ABO-pancreas-MR.csv')
write.csv(MR,'验证AKR7A3-pancreas-MR.csv')
write.csv(MR,'验证CLPS-pancreas-MR.csv')
write.csv(MR,'验证CTRB2-pancreas-MR.csv')
write.csv(MR,'验证HTATIP2-pancreas-MR.csv')
write.csv(MR,'验证INHBC-pancreas-MR.csv')
write.csv(MR,'验证KLB-pancreas-MR.csv')
write.csv(MR,'验证NT5E-pancreas-MR.csv')
write.csv(MR,'验证PILRA-pancreas-MR.csv')
write.csv(MR,'验证NUDT2-pancreas-MR.csv')
write.csv(MR,'验证TCEA2-pancreas-MR.csv')
