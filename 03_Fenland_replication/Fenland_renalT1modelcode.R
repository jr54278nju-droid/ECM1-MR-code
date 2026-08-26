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
ANGPTL1 <-read.table('../ANGPTL1_ANGL1_11142_11.txt.gz',header = T)
head(ANGPTL1)#查看，需要满足做MR的9列
#ANGPTL1 1:178818670-178840212
ANGPTL1_pqtl <- subset(ANGPTL1, chr==c('1')&pos>178818670-1000000&pos<178840212+1000000)
ANGPTL1_pqtl <- ANGPTL1_pqtl[,c(1,3,4,6,9,10,11)]
head(ANGPTL1_pqtl)
#修改列名
colnames(ANGPTL1_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(ANGPTL1_pqtl)
#增加列名
ANGPTL1_pqtl$id.exposure <- 'ANGPTL1'
ANGPTL1_pqtl$exposure <- 'ANGPTL1'
head(ANGPTL1_pqtl)
#选择与暴露强相关的SNP
ANGPTL1_pqtl <- subset(ANGPTL1_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
ANGPTL1_pqtl2<- clump_data(ANGPTL1_pqtl,clump_kb = 10000,
                       clump_r2 = 0.1,
                       clump_p1 = 5e-08,
                       clump_p2 = 5e-08,
                       pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
ASIP <-read.table('../ASIP_5676_54.txt.gz',header = T)
head(ASIP)#查看，需要满足做MR的9列
#ASIP 20:32782368-32857150)
ASIP_pqtl <- subset(ASIP, chr==c('20')&pos>32782368-1000000&pos<32857150+1000000)
ASIP_pqtl <-ASIP_pqtl[,c(1,3,4,6,9,10,11)]
head(ASIP_pqtl)
#修改列名
colnames(ASIP_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(ASIP_pqtl)
#增加列名
ASIP_pqtl$id.exposure <- 'ASIP'
ASIP_pqtl$exposure <- 'ASIP'
head(ASIP_pqtl)
#选择与暴露强相关的SNP
ASIP_pqtl <- subset(ASIP_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
ASIP_pqtl2<- clump_data(ASIP_pqtl,clump_kb = 10000,
                           clump_r2 = 0.1,
                           clump_p1 = 5e-08,
                           clump_p2 = 5e-08,
                           pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
DECR2 <-read.table('../DECR2_18343_10.txt.gz',header = T)
head(DECR2)#查看，需要满足做MR的9列
#DECR2 16:451885-462482)
DECR2_pqtl <- subset(DECR2, chr==c('16')&pos>451885-1000000&pos<462482+1000000)
DECR2_pqtl <-DECR2_pqtl[,c(1,3,4,6,9,10,11)]
head(DECR2_pqtl)
#修改列名
colnames(DECR2_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(DECR2_pqtl)
#增加列名
DECR2_pqtl$id.exposure <- 'DECR2'
DECR2_pqtl$exposure <- 'DECR2'
head(DECR2_pqtl)
#选择与暴露强相关的SNP
DECR2_pqtl <- subset(DECR2_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
DECR2_pqtl2<- clump_data(DECR2_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
LCT <-read.table('../LCT_LPH_9017_58.txt.gz',header = T)
head(LCT)#查看，需要满足做MR的9列
#LCT 2:136545420-136594754)
LCT_pqtl <- subset(LCT, chr==c('2')&pos>136545420-1000000&pos<136594754+1000000)
LCT_pqtl <-LCT_pqtl[,c(1,3,4,6,9,10,11)]
head(LCT_pqtl)
#修改列名
colnames(LCT_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(LCT_pqtl)
#增加列名
LCT_pqtl$id.exposure <- 'LCT'
LCT_pqtl$exposure <- 'LCT'
head(LCT_pqtl)
#选择与暴露强相关的SNP
LCT_pqtl <- subset(LCT_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
LCT_pqtl2<- clump_data(LCT_pqtl,clump_kb = 10000,
                         clump_r2 = 0.1,
                         clump_p1 = 5e-08,
                         clump_p2 = 5e-08,
                         pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
PCSK1 <-read.table('../PCSK1_NEC1_13388_57.txt.gz',header = T)
head(PCSK1)#查看，需要满足做MR的9列
#PCSK1 5:95726037-95768952)
PCSK1_pqtl <- subset(PCSK1, chr==c('5')&pos>95726037-1000000&pos<95768952+1000000)
PCSK1_pqtl <-PCSK1_pqtl[,c(1,3,4,6,9,10,11)]
head(PCSK1_pqtl)
#修改列名
colnames(PCSK1_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(PCSK1_pqtl)
#增加列名
PCSK1_pqtl$id.exposure <- 'PCSK1'
PCSK1_pqtl$exposure <- 'PCSK1'
head(PCSK1_pqtl)
#选择与暴露强相关的SNP
PCSK1_pqtl <- subset(PCSK1_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
PCSK1_pqtl2<- clump_data(PCSK1_pqtl,clump_kb = 10000,
                       clump_r2 = 0.1,
                       clump_p1 = 5e-08,
                       clump_p2 = 5e-08,
                       pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
PLA2G2A<-read.table('../PLA2G2A_NPS_PLA2_2692_74.txt.gz',header = T)
head(PLA2G2A)#查看，需要满足做MR的9列
#PLA2G2A 1:20301924..20306927)
PLA2G2A_pqtl <- subset(PLA2G2A, chr==c('1')&pos>20301924-1000000&pos<20306927+1000000)
PLA2G2A_pqtl <-PLA2G2A_pqtl[,c(1,3,4,6,9,10,11)]
head(PLA2G2A_pqtl)
#修改列名
colnames(PLA2G2A_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(PLA2G2A_pqtl)
#增加列名
PLA2G2A_pqtl$id.exposure <- 'PLA2G2A'
PLA2G2A_pqtl$exposure <- 'PLA2G2A'
head(PLA2G2A_pqtl)
#选择与暴露强相关的SNP
PLA2G2A_pqtl <- subset(PLA2G2A_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
PLA2G2A_pqtl2<- clump_data(PLA2G2A_pqtl,clump_kb = 10000,
                         clump_r2 = 0.1,
                         clump_p1 = 5e-08,
                         clump_p2 = 5e-08,
                         pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
PSAP<-read.table('../PSAP_prosaposin_6207_10.txt.gz',header = T)
head(PSAP)#查看，需要满足做MR的9列
#PSAP 10:73576055-73611008)
PSAP_pqtl <- subset(PSAP, chr==c('10')&pos>73576055-1000000&pos<73611008+1000000)
PSAP_pqtl <-PSAP_pqtl[,c(1,3,4,6,9,10,11)]
head(PSAP_pqtl)
#修改列名
colnames(PSAP_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(PSAP_pqtl)
#增加列名
PSAP_pqtl$id.exposure <- 'PSAP'
PSAP_pqtl$exposure <- 'PSAP'
head(PSAP_pqtl)
#选择与暴露强相关的SNP
PSAP_pqtl <- subset(PSAP_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
PSAP_pqtl2<- clump_data(PSAP_pqtl,clump_kb = 10000,
                           clump_r2 = 0.1,
                           clump_p1 = 5e-08,
                           clump_p2 = 5e-08,
                           pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
RMDN1<-read.table('../RMDN1_RMD1_7096_30.txt.gz',header = T)
head(RMDN1)#查看，需要满足做MR的9列
#RMDN1 8:87484578-87526586)
RMDN1_pqtl <- subset(RMDN1, chr==c('8')&pos>87484578-1000000&pos<87526586+1000000)
RMDN1_pqtl <-RMDN1_pqtl[,c(1,3,4,6,9,10,11)]
head(RMDN1_pqtl)
#修改列名
colnames(RMDN1_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(RMDN1_pqtl)
#增加列名
RMDN1_pqtl$id.exposure <- 'RMDN1'
RMDN1_pqtl$exposure <- 'RMDN1'
head(RMDN1_pqtl)
#选择与暴露强相关的SNP
RMDN1_pqtl <- subset(RMDN1_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
RMDN1_pqtl2<- clump_data(RMDN1_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
#读取外部暴露gwas数据
UGT1A6<-read.table('../UGT1A6_UGT_1A6_7891_45.txt.gz',header = T)
head(UGT1A6)#查看，需要满足做MR的9列
#UGT1A6 2:234600348-234681946)
UGT1A6_pqtl <- subset(UGT1A6, chr==c('2')&pos>234600348-1000000&pos<234681946+1000000)
UGT1A6_pqtl <-UGT1A6_pqtl[,c(1,3,4,6,9,10,11)]
head(UGT1A6_pqtl)
#修改列名
colnames(UGT1A6_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(UGT1A6_pqtl)
#增加列名
UGT1A6_pqtl$id.exposure <- 'UGT1A6'
UGT1A6_pqtl$exposure <- 'UGT1A6'
head(UGT1A6_pqtl)
#选择与暴露强相关的SNP
UGT1A6_pqtl <- subset(UGT1A6_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
UGT1A6_pqtl2<- clump_data(UGT1A6_pqtl,clump_kb = 10000,
                         clump_r2 = 0.1,
                         clump_p1 = 5e-08,
                         clump_p2 = 5e-08,
                         pop = 'EUR')#如果是亚洲则EUR修改为EAS



####
exp.af<-read.table("../../RenalT1snp_added.tsv.gz",header = T,sep ="\t" )
head(exp.af)
colnames(exp.af) <- c('SNP','chr','pos','other_allele.outcome','effect_allele.outcome','ID_37','beta.outcome','se.outcome','pval.outcome')
renal_T1 <- exp.af
renal_T1$outcome <- c('renal_T1')
renal_T1$id.outcome <- c('renal_T1')
head(renal_T1)#查看，需要满足做MR的9列
renal_T1$eaf.outcome <- NA
colnames(renal_T1)[c(1,5,4,7,8,9,12)] <- c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome',"eaf.outcome")
#增加列名
renal_T1$id.outcome <- 'renal_T1'
renal_T1$outcome <- 'renal_T1'
head(renal_T1)

#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ABO_pqtl2,renal_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(ANGPTL1_pqtl2,renal_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(ASIP_pqtl2,renal_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(DECR2_pqtl2,renal_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(LCT_pqtl2,renal_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(PCSK1_pqtl2,renal_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(PLA2G2A_pqtl2,renal_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(PSAP_pqtl2,renal_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(RMDN1_pqtl2,renal_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(UGT1A6_pqtl2,renal_T1,by.x='SNP',by.y='SNP',all=F)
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
MR
OR <- generate_odds_ratios(MR)
MR <- OR
MR
mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
write.csv(MR,'验证ABO-renal-MR.csv')
write.csv(MR,'验证ANGPTL1-renal-MR.csv')
write.csv(MR,'验证ASIP-renal-MR.csv')
write.csv(MR,'验证DECR2-renal-MR.csv')
write.csv(MR,'验证LCT-renal-MR.csv')
write.csv(MR,'验证PCSK1-renal-MR.csv')
write.csv(MR,'验证PLA2G2A-renal-MR.csv')
write.csv(MR,'验证PSAP-renal-MR.csv')
write.csv(MR,'验证RMDN1-renal-MR.csv')
write.csv(MR,'验证UGT1A6-renal-MR.csv')
