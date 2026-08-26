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
EBI3 <-read.table('../EBI3_IL27B_10851_77.txt.gz',header = T)
head(EBI3)#查看，需要满足做MR的9列
#EBI3 19:4229520-4237525
EBI3_pqtl <- subset(EBI3, chr==c('19')&pos>4229520-1000000&pos<4237525+1000000)
EBI3_pqtl <- EBI3_pqtl[,c(1,3,4,6,9,10,11)]
head(EBI3_pqtl)
#修改列名
colnames(EBI3_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(EBI3_pqtl)
#增加列名
EBI3_pqtl$id.exposure <- 'EBI3'
EBI3_pqtl$exposure <- 'EBI3'
head(EBI3_pqtl)
#选择与暴露强相关的SNP
EBI3_pqtl <- subset(EBI3_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
EBI3_pqtl2<- clump_data(EBI3_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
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

ECM1_pqtl2<- clump_data(ECM1_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
IL1R2 <-read.table('../IL1R2_IL_1_sRII_14133_93.txt.gz',header = T)
head(IL1R2)#查看，需要满足做MR的9列
#IL1R2 2:102608422-102645006
IL1R2_pqtl <- subset(IL1R2, chr==c('2')&pos>102608422-1000000&pos<102645006+1000000)
IL1R2_pqtl <- IL1R2_pqtl[,c(1,3,4,6,9,10,11)]
head(IL1R2_pqtl)
#修改列名
colnames(IL1R2_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(IL1R2_pqtl)
#增加列名
IL1R2_pqtl$id.exposure <- 'IL1R2'
IL1R2_pqtl$exposure <- 'IL1R2'
head(IL1R2_pqtl)
#选择与暴露强相关的SNP
IL1R2_pqtl <- subset(IL1R2_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
IL1R2_pqtl2<- clump_data(IL1R2_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
LRP4 <-read.table('../LRP4_19558_10.txt.gz',header = T)
head(LRP4)#查看，需要满足做MR的9列
#LRP4 11:46878268-46940101
LRP4_pqtl <- subset(LRP4, chr==c('11')&pos>46878268-1000000&pos<46940101+1000000)
LRP4_pqtl <- LRP4_pqtl[,c(1,3,4,6,9,10,11)]
head(LRP4_pqtl)
#修改列名
colnames(LRP4_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(LRP4_pqtl)
#增加列名
LRP4_pqtl$id.exposure <- 'LRP4_pqtl'
LRP4_pqtl$exposure <- 'LRP4_pqtl'
head(LRP4_pqtl)
#选择与暴露强相关的SNP
LRP4_pqtl <- subset(LRP4_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
LRP4_pqtl2<- clump_data(LRP4_pqtl,clump_kb = 10000,
                         clump_r2 = 0.1,
                         clump_p1 = 5e-08,
                         clump_p2 = 5e-08,
                         pop = 'EUR')#如果是亚洲则EUR修改为EAS
MANSC4 <-read.table('../MANSC4_MANS4_9578_263.txt.gz',header = T)
head(MANSC4)#查看，需要满足做MR的9列
#MANSC4 12:27915360-27933169
MANSC4_pqtl <- subset(MANSC4, chr==c('12')&pos>27915360-1000000&pos<27933169+1000000)
MANSC4_pqtl <- MANSC4_pqtl[,c(1,3,4,6,9,10,11)]
head(MANSC4_pqtl)
#修改列名
colnames(MANSC4_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(MANSC4_pqtl)
#增加列名
MANSC4_pqtl$id.exposure <- 'MANSC4_pqtl'
MANSC4_pqtl$exposure <- 'MANSC4_pqtl'
head(MANSC4_pqtl)
#选择与暴露强相关的SNP
MANSC4_pqtl <- subset(MANSC4_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
MANSC4_pqtl2<- clump_data(MANSC4_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
THBS4 <-read.table('../THBS4_TSP4_3340_53.txt.gz',header = T)
head(THBS4)#查看，需要满足做MR的9列
#THBS4 5:79287155-79379110
THBS4_pqtl <- subset(THBS4, chr==c('5')&pos>79287155-1000000&pos<79379110+1000000)
THBS4_pqtl <- THBS4_pqtl[,c(1,3,4,6,9,10,11)]
head(THBS4_pqtl)
#修改列名
colnames(THBS4_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(THBS4_pqtl)
#增加列名
THBS4_pqtl$id.exposure <- 'THBS4_pqtl'
THBS4_pqtl$exposure <- 'THBS4_pqtl'
head(THBS4_pqtl)
#选择与暴露强相关的SNP
THBS4_pqtl <- subset(THBS4_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
THBS4_pqtl2<- clump_data(THBS4_pqtl,clump_kb = 10000,
                          clump_r2 = 0.1,
                          clump_p1 = 5e-08,
                          clump_p2 = 5e-08,
                          pop = 'EUR')#如果是亚洲则EUR修改为EAS
exp.af<-read.table("heartT1snp_added.tsv.gz",header = T,sep ="\t" )
head(exp.af)
colnames(exp.af) <- c('SNP','chr','pos','other_allele.outcome','effect_allele.outcome','ID_37','beta.outcome','se.outcome','pval.outcome')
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

#在结局GWAS summary中寻找与暴露对应的SNPs,all=F取交集
total <- merge(ECM1_pqtl2,heart_T1,by.x='SNP',by.y='SNP',all=F)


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
mr_scatter_plot(mr_results = mr(data_h,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),data_h)
write.csv(MR,'验证ECM1-HeartT1-MR.csv')
