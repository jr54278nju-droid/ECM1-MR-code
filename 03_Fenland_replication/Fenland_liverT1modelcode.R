
#################
####暴露数据与结局数据均来自非IEU####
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

#读取外部暴露gwas数据
ECM1 <-read.table('../Feland_ECM1_3366_51.txt.gz',header = T)
head(ECM1)#查看，需要满足做MR的9列
#ECM1 1:150480585-150486265
ECM1_pqtl <- subset(ECM1, chr==c('1')&pos>150480585-1000000&pos<150486265+1000000)
ECM1_pqtl <- ECM1_pqtl[,c(1,3,4,6,9,10,11)]
head(ECM1_pqtl)

#修改列名
colnames(ECM1_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(ECM1_pqtl)

#增加列名
ECM1_pqtl$id.exposure <- 'ECM1'
ECM1_pqtl$exposure <- 'ECM1'
head(ECM1_pqtl)

#选择与暴露强相关的SNP

ECM1_pqtl <- subset(ECM1_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs

ECM1_pqtl2<- clump_data(ECM1_pqtl,clump_kb = 100,
                        clump_r2 = 0.3,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
ECM1_pqtl2<- clump_data(ECM1_pqtl,clump_kb = 10000,
                      clump_r2 = 0.1,
                      clump_p1 = 5e-08,
                      clump_p2 = 5e-08,
                      pop = 'EUR')#如果是亚洲则EUR修改为EAS
ECM1_pqtl2<- clump_data(ECM1_pqtl,clump_kb = 1000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
####ABO hg37 9:136125788-136150617
ABO <-read.table('../ABO_BGAT_9253_52.txt.gz',header = T)
head(ABO)#查看，需要满足做MR的9列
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
####DHX58 hg37 17:40253429-40264732
DHX58 <-read.table('../DHX58_LGP2_14012_17.txt.gz',header = T)
head(DHX58)#查看，需要满足做MR的9列
DHX58_pqtl <- subset(DHX58, chr==c('17')&pos>40253429-1000000&pos<40264732+1000000)
DHX58_pqtl <- DHX58_pqtl[,c(1,3,4,6,9,10,11)]
head(DHX58_pqtl)

#修改列名
colnames(DHX58_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(DHX58_pqtl)

#增加列名
DHX58_pqtl$id.exposure <- 'DHX58'
DHX58_pqtl$exposure <- 'DHX58'
head(DHX58_pqtl)

#选择与暴露强相关的SNP

DHX58_pqtl <- subset(DHX58_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs

DHX58_pqtl2<- clump_data(DHX58_pqtl,clump_kb = 10000,
                       clump_r2 = 0.1,
                       clump_p1 = 5e-08,
                       clump_p2 = 5e-08,
                       pop = 'EUR')#如果是亚洲则EUR修改为EAS
####GNMT hg37 6:42928492-42931618
GNMT <-read.table('../GNMT_14006_36.txt.gz',header = T)
head(GNMT)#查看，需要满足做MR的9列
GNMT_pqtl <- subset(GNMT, chr==c('6')&pos>42928492-1000000&pos<42931618+1000000)
GNMT_pqtl <- GNMT_pqtl[,c(1,3,4,6,9,10,11)]
head(GNMT_pqtl)

#修改列名
colnames(GNMT_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(GNMT_pqtl)

#增加列名
GNMT_pqtl$id.exposure <- 'GNMT'
GNMT_pqtl$exposure <- 'GNMT'
head(GNMT_pqtl)

#选择与暴露强相关的SNP

GNMT_pqtl <- subset(GNMT_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs

GNMT_pqtl2<- clump_data(GNMT_pqtl,clump_kb = 10000,
                         clump_r2 = 0.1,
                         clump_p1 = 5e-08,
                         clump_p2 = 5e-08,
                         pop = 'EUR')#如果是亚洲则EUR修改为EAS
####IL1RN hg37 2:113875548-113891591)
IL1RN <-read.table('../IL1RN_IL_1Ra_5353_89.txt.gz',header = T)
head(IL1RN)#查看，需要满足做MR的9列
IL1RN_pqtl <- subset(IL1RN, chr==c('2')&pos>113875548-1000000&pos<113891591+1000000)
IL1RN_pqtl <- IL1RN_pqtl[,c(1,3,4,6,9,10,11)]
head(IL1RN_pqtl)

#修改列名
colnames(IL1RN_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(IL1RN_pqtl)

#增加列名
IL1RN_pqtl$id.exposure <- 'IL1RN'
IL1RN_pqtl$exposure <- 'IL1RN'
head(IL1RN_pqtl)

#选择与暴露强相关的SNP

IL1RN_pqtl <- subset(IL1RN_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs

IL1RN_pqtl2<- clump_data(IL1RN_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
####PDGFD hg37 11:103777917-104034875)
PDGFD <-read.table('../PDGFD_9341_1.txt.gz',header = T)
head(PDGFD)#查看，需要满足做MR的9列
PDGFD_pqtl <- subset(PDGFD, chr==c('11')&pos>103777917-1000000&pos<104034875+1000000)
PDGFD_pqtl <- PDGFD_pqtl[,c(1,3,4,6,9,10,11)]
head(PDGFD_pqtl)

#修改列名
colnames(PDGFD_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(PDGFD_pqtl)

#增加列名
PDGFD_pqtl$id.exposure <- 'PDGFD'
PDGFD_pqtl$exposure <- 'PDGFD'
head(PDGFD_pqtl)

#选择与暴露强相关的SNP

PDGFD_pqtl <- subset(PDGFD_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs

PDGFD_pqtl2<- clump_data(PDGFD_pqtl,clump_kb = 10000,
                         clump_r2 = 0.1,
                         clump_p1 = 5e-08,
                         clump_p2 = 5e-08,
                         pop = 'EUR')#如果是亚洲则EUR修改为EAS
####SCGN hg37 6:25652443..25702011)
SCGN <-read.table('../SCGN_Secretagogin_15305_7.txt.gz',header = T)
head(SCGN)#查看，需要满足做MR的9列
SCGN_pqtl <- subset(SCGN, chr==c('6')&pos>25652443-1000000&pos<25702011+1000000)
SCGN_pqtl <- SCGN_pqtl[,c(1,3,4,6,9,10,11)]
head(SCGN_pqtl)

#修改列名
colnames(SCGN_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(SCGN_pqtl)

#增加列名
SCGN_pqtl$id.exposure <- 'SCGN'
SCGN_pqtl$exposure <- 'SCGN'
head(SCGN_pqtl)
min(SCGN_pqtl$pval.exposure)
#选择与暴露强相关的SNP

SCGN_pqtl <- subset(SCGN_pqtl,pval.exposure<5e-08)
#无小于5e-8SNP

#结局是非IEU
#外部数据读取
exp.af<-read.table("../../exp.tsv.gz",header = T,sep ="\t" )
exp.af<-read.table("pancreasT1snp_added.tsv.gz",header = T,sep ="\t" )
exp.af<-read.table("heartT1snp_added.tsv.gz",header = T,sep ="\t" )
exp.af<-read.table("RenalT1snp_added.tsv.gz",header = T,sep ="\t" )
head(exp.af)
head(exp.af)
colnames(exp.af) <- c('SNP','chr','pos','other_allele.outcome','effect_allele.outcome','ID_37','beta.outcome','se.outcome','pval.outcome')
####
liver_T1 <- exp.af
liver_T1$outcome <- c('liver_T1')
liver_T1$id.outcome <- c('liver_T1')
head(liver_T1)#查看，需要满足做MR的9列
liver_T1$eaf.outcome <- NA
colnames(liver_T1)[c(1,5,4,7,8,9,12)] <- c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome',"eaf.outcome")
head(liver_T1)#查看，需要满足做MR的9列
#增加列名
liver_T1$id.outcome <- 'liver_T1'
liver_T1$outcome <- 'liver_T1'
head(liver_T1)
####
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
####
heart_T1 <- exp.af
heart_T1$outcome <- c('heart_T1')
heart_T1$id.outcome <- c('heart_T1')
head(heart_T1)#查看，需要满足做MR的9列
heart_T1$eaf.outcome <- NA
colnames(heart_T1)[c(1,5,4,7,8,9,12)] <- c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome',"eaf.outcome")
#增加列名
heart_T1$id.outcome <- 'heart_T1'
heart_T1$outcome <- 'heart_T1'
head(heart_T1)
####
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
total <- merge(ECM1_pqtl3,liver_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(ECM1_pqtl2,liver_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(ABO_pqtl2,liver_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(DHX58_pqtl2,liver_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(GNMT_pqtl2,liver_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(IL1RN_pqtl2,liver_T1,by.x='SNP',by.y='SNP',all=F)
total <- merge(PDGFD_pqtl2,liver_T1,by.x='SNP',by.y='SNP',all=F)

#去除与结局有gwas显著性的SNPs
total <- subset(total,pval.outcome>5e-08)
head(total)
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
mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)

write.csv(MR,'验证ECM1-LIVERT1-MR.csv')
write.csv(MR,'验证ABO-LIVERT1-MR.csv')
write.csv(MR,'验证GNMT-LIVERT1-MR.csv')
write.csv(MR,'验证DHX58-LIVERT1-MR.csv')
write.csv(MR,'验证IL1RN-LIVERT1-MR.csv')
write.csv(MR,'验证PDGFD-LIVERT1-MR.csv')
