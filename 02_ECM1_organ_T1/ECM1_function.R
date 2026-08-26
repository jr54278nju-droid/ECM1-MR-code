library(TwoSampleMR) # version 0.5.6
library(readxl) # version 1.4.1
library(gridExtra) # version 2.3 
library(forestplot) # version 3.1.1
library(scales) # version 1.2.1
library(tidyverse) # version 1.3.1
library(data.table)
Sys.setenv(OPENGWAS_JWT='eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiI1MDIwMjMzMDAwMzFAc21haWwubmp1LmVkdS5jbiIsImlhdCI6MTc1NzczODUzMCwiZXhwIjoxNzU4OTQ4MTMwfQ.XKCXcCvGMQw4BrSqebYLHVkxY-1JSUxS2SuP5UyYQzbQ3e3wqoYCYFFjRzWO24F2168LWuLXYI_0_0XVQ5eq1BncpxhmTdZKmBrzHfY131uiV1IaZ8b4KtIqZ4CONb2uO6k1_8Ay_zcKIirn9gpFDxf6y7lZPQmhAviNC6UOloihi-yK6E2vc2YmavTXgXm2wV4EiGvMDPyZpQZJNfNrhTdOQyegtOKdKj9FgYlV_ewhvYoio6dhvMugC-6HzqBbFLYh77SOOF6c6IzpVWAJDt3bEkgkLyDrPG6dJK3Jo-XSkqsxwcTEmwPeta1EcekCDyrZL2VXh78tiXCsMjX6WA')
options(ieugwasr_api = 'gwas-api.mrcieu.ac.uk/')
options(ieugwasr_api = 'gwas-api.mrcieu.ac.uk/')
###Feland ECM1
#读取外部暴露gwas数据
ECM1 <-fread('Feland_ECM1_3366_51.txt.gz',header = T)
head(ECM1)#查看，需要满足做MR的9列
#ECM1 h37 1:150480585-150486265 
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
ECM1_pqtl3<- clump_data(ECM1_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
ECM1_pqtl4<- clump_data(ECM1_pqtl,clump_kb = 1000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
ECM1_pqtl5<- clump_data(ECM1_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS
head(ECM1_pqtl5)

####decode ECM1
#读取外部暴露gwas数据
ECM1 <-fread('decode_3366_51_ECM1_ECM1.txt.gz',header = T)
head(ECM1)#查看，需要满足做MR的9列
eg <- ECM1[ECM1$Chrom=="chr15",]
head(eg)
#版本为h38
#ECM1 h38 1:150508109..150513789
ECM1_pqtl <- subset(ECM1, Chrom==c('chr1')&Pos>150508109-1000000&Pos<150513789+1000000)
head(ECM1_pqtl)
ECM1_pqtl <- ECM1_pqtl[,c(4,5,6,12,7,10,8)]
head(ECM1_pqtl)
#修改列名
max(ECM1_pqtl$ImpMAF)
colnames(ECM1_pqtl) <- c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','pval.exposure')
head(ECM1_pqtl)
#增加列名
ECM1_pqtl$id.exposure <- 'ECM1'
ECM1_pqtl$exposure <- 'ECM1'
head(ECM1_pqtl)
#选择与暴露强相关的SNP
ECM1_pqtl <- subset(ECM1_pqtl,pval.exposure<5e-08)
#过滤选择独立性的SNPs
ECM1_pqtl3<- clump_data(ECM1_pqtl,clump_kb = 10000,
                        clump_r2 = 0.1,
                        clump_p1 = 5e-08,
                        clump_p2 = 5e-08,
                        pop = 'EUR')#如果是亚洲则EUR修改为EAS

####肝脏T1GWAS
liver_T1<- fread('liver_t1_summary_statistics.tsv.gz',header=T)
head(liver_T1)
colnames(liver_T1) <- c('ID_37','CHR','BP','A1','A2','beta.outcome','se.outcome','pval.outcome')
head(liver_T1)
#添加SNP
BiocManager::install("MungeSumstats",force = TRUE)
BiocManager::install("BSgenome.Hsapiens.1000genomes.hs37d5",force = TRUE)
BiocManager::install("SNPlocs.Hsapiens.dbSNP144.GRCh37")
library(MungeSumstats)
library(BSgenome.Hsapiens.1000genomes.hs37d5)
format_sumstats(path=liver_T1,ref_genome = "GRCh37",dbSNP=144,save_path = "liverT1snp_added.tsv.gz")#path指的是转化的数据，ref_genome，dbSNP是选的基因组版本，save_path是转化保存的路径
exp.af<-fread("liverT1snp_added.tsv.gz",header = T,sep ="\t" )
head(exp.af)
colnames(exp.af) <- c('SNP','chr','pos','other_allele.outcome','effect_allele.outcome','ID_37','beta.outcome','se.outcome','pval.outcome')
liver_T1 <- exp.af
liver_T1$outcome <- c('liver_T1')
liver_T1$id.outcome <- c('liver_T1')
head(liver_T1)

####MR
harmonise_data <- merge(liver_T1,ECM1_pqtl3,by='SNP',all = F)
head(harmonise_data)
EXP <- harmonise_data[,c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','id.exposure','exposure')
]
head(EXP)
outcome <-harmonise_data[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','outcome','id.outcome')]
outcome$eaf.outcome <- NA
head(outcome)
harmonised_plasma <- harmonise_data(EXP,outcome,action=2)
? harmonise_data()
# Main analysis ----------------------------------------------------------------
MR <- mr(harmonised_plasma,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
MR
mr_scatter_plot(mr_results = mr(harmonised_plasma,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),harmonised_plasma)
mr_heterogeneity(harmonised_plasma)
mr_pleiotropy_test(harmonised_plasma)
####F值计算
max(ECM1_pqtl3$eaf.exposure)
ECM1_pqtl3$R2 <- 2*ECM1_pqtl3$eaf.exposure*(1-ECM1_pqtl3$eaf.exposure)*ECM1_pqtl3$beta.exposure^2
ECM1_pqtl3$F <-35557*ECM1_pqtl3$R2/(1-ECM1_pqtl3$R2)
min(ECM1_pqtl3$F)



# 运行MR-PRESSO
library(MRPRESSO)
presso_results <- mr_presso(BetaExposure = "beta.exposure", BetaOutcome = "beta.outcome", SdExposure = "se.exposure", SdOutcome = "se.outcome", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = harmonised_plasma)
# 查看详细结果
print(presso_results)
mr_scatter_plot(mr_results = mr(harmonised_plasma,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")),harmonised_plasma)


