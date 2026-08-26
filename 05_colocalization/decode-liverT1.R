#共定位
###
#devtools::install_github("mrcieu/gwasglue")
remotes::install_github("chr1swallace/coloc@main", build_vignettes = TRUE)
library(data.table)
library(dplyr)
library(gwasglue)
library(coloc)
library(gwasvcf)

#####ABO hg38 9:133250401..133275201
ABO_pqtl <- fread('../9253_52_ABO_BGAT.txt.gz')
head(ABO_pqtl)
ABO_pqtl2 <- subset(ABO_pqtl, Chrom==c('chr9')&Pos>133250401-1000000&Pos<133275201+1000000)
head(ABO_pqtl2)
ABO_pqtl2 <-  na.omit(ABO_pqtl2)
table(duplicated(ABO_pqtl2$rsids))
ABO_pqtl2 <- ABO_pqtl2[!duplicated(ABO_pqtl2$rsids),]
ABO_pqtl2 <- ABO_pqtl2[ABO_pqtl2$effectAllele%in%c('A','T','C','G'),]
ABO_pqtl2 <- ABO_pqtl2[ABO_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(ABO_pqtl2)
#####DHX58 hg38 17:42101411-42112714
DHX58_pqtl <- fread('../14012_17_DHX58_LGP2.txt.gz')
head(DHX58_pqtl)
DHX58_pqtl2 <- subset(DHX58_pqtl, Chrom==c('chr17')&Pos>42101411-1000000&Pos<42112714+1000000)
head(DHX58_pqtl2)
DHX58_pqtl2 <-  na.omit(DHX58_pqtl2)
table(duplicated(DHX58_pqtl2$rsids))
DHX58_pqtl2 <- DHX58_pqtl2[!duplicated(DHX58_pqtl2$rsids),]
DHX58_pqtl2 <- DHX58_pqtl2[DHX58_pqtl2$effectAllele%in%c('A','T','C','G'),]
DHX58_pqtl2 <- DHX58_pqtl2[DHX58_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(DHX58_pqtl2)
#####ECM1 hg38 1:150508109..150513789
ECM1_pqtl <- fread('../3366_51_ECM1_ECM1.txt.gz')
head(ECM1_pqtl)
ECM1_pqtl2 <- subset(ECM1_pqtl, Chrom==c('chr1')&Pos>150508109-1000000&Pos<150513789+1000000)
head(ECM1_pqtl2)
ECM1_pqtl2 <-  na.omit(ECM1_pqtl2)
table(duplicated(ECM1_pqtl2$rsids))
ECM1_pqtl2 <- ECM1_pqtl2[!duplicated(ECM1_pqtl2$rsids),]
ECM1_pqtl2 <- ECM1_pqtl2[ECM1_pqtl2$effectAllele%in%c('A','T','C','G'),]
ECM1_pqtl2 <- ECM1_pqtl2[ECM1_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(ECM1_pqtl2)
#####GNMT hg38 6:42960754..42963880
GNMT_pqtl <- fread('../14006_36_GNMT_GNMT.txt.gz')
head(GNMT_pqtl)
GNMT_pqtl2 <- subset(GNMT_pqtl, Chrom==c('chr6')&Pos>42960754-1000000&Pos<42963880+1000000)
head(GNMT_pqtl2)
GNMT_pqtl2 <-  na.omit(GNMT_pqtl2)
table(duplicated(GNMT_pqtl2$rsids))
GNMT_pqtl2 <- GNMT_pqtl2[!duplicated(GNMT_pqtl2$rsids),]
GNMT_pqtl2 <- GNMT_pqtl2[GNMT_pqtl2$effectAllele%in%c('A','T','C','G'),]
GNMT_pqtl2 <- GNMT_pqtl2[GNMT_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(GNMT_pqtl2)
#####IL1RN hg38 2:113099360..113134014
IL1RN_pqtl <- fread('../5353_89_IL1RN_IL_1Ra.txt.gz')
head(IL1RN_pqtl)
IL1RN_pqtl2 <- subset(IL1RN_pqtl, Chrom==c('chr2')&Pos>113099360-1000000&Pos<113134014+1000000)
head(IL1RN_pqtl2)
IL1RN_pqtl2 <-  na.omit(IL1RN_pqtl2)
table(duplicated(IL1RN_pqtl2$rsids))
IL1RN_pqtl2 <- IL1RN_pqtl2[!duplicated(IL1RN_pqtl2$rsids),]
IL1RN_pqtl2 <- IL1RN_pqtl2[IL1RN_pqtl2$effectAllele%in%c('A','T','C','G'),]
IL1RN_pqtl2 <- IL1RN_pqtl2[IL1RN_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(IL1RN_pqtl2)
#####PDGFD hg38 11:103907189..104164147
PDGFD_pqtl <- fread('../9341_1_PDGFD_PDGFD.txt.gz')
head(PDGFD_pqtl)
PDGFD_pqtl2 <- subset(PDGFD_pqtl, Chrom==c('chr11')&Pos>103907189-1000000&Pos<104164147+1000000)
head(PDGFD_pqtl2)
PDGFD_pqtl2 <-  na.omit(PDGFD_pqtl2)
table(duplicated(PDGFD_pqtl2$rsids))
PDGFD_pqtl2 <- PDGFD_pqtl2[!duplicated(PDGFD_pqtl2$rsids),]
PDGFD_pqtl2 <- PDGFD_pqtl2[PDGFD_pqtl2$effectAllele%in%c('A','T','C','G'),]
PDGFD_pqtl2 <- PDGFD_pqtl2[PDGFD_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(PDGFD_pqtl2)
#####SCGN hg38 6:25652215..25701783
SCGN_pqtl <- fread('../15305_7_SCGN_Secretagogin.txt.gz')
head(SCGN_pqtl)
SCGN_pqtl2 <- subset(SCGN_pqtl, Chrom==c('chr6')&Pos>25652215-1000000&Pos<25701783+1000000)
head(SCGN_pqtl2)
SCGN_pqtl2 <-  na.omit(SCGN_pqtl2)
table(duplicated(SCGN_pqtl2$rsids))
SCGN_pqtl2 <- SCGN_pqtl2[!duplicated(SCGN_pqtl2$rsids),]
SCGN_pqtl2 <- SCGN_pqtl2[SCGN_pqtl2$effectAllele%in%c('A','T','C','G'),]
SCGN_pqtl2 <- SCGN_pqtl2[SCGN_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(SCGN_pqtl2)

#肝脏T1时间
exp.af<-read.table("../../exp.tsv.gz",header = T,sep ="\t" )
head(exp.af)
colnames(exp.af) <- c('SNP','chr','pos','other_allele.outcome','effect_allele.outcome','ID_37','beta.outcome','se.outcome','pval.outcome')
liver_T1 <- exp.af
liver_T1$outcome <- c('liver_T1')
liver_T1$id.outcome <- c('liver_T1')
head(liver_T1)
coloc_liver_T1_dat <- liver_T1
#a2 <- subset(coloc_liver_T1_dat,coloc_liver_T1_dat$chr==19)
coloc_liver_T1_dat$varbeta <- coloc_liver_T1_dat$se.outcome^2
head(coloc_liver_T1_dat)
input <- merge(ECM1_pqtl2,coloc_liver_T1_dat,by.x='rsids',by.y = 'SNP',all=F)
input <- na.omit(input)
table(duplicated(input$rsids))
input <- input[!duplicated(input$rsids),]
head(input)
table(!(input$minus_log10_pval=='Inf'))

input <- input[!(input$minus_log10_pval=='Inf'),]
res <- coloc.abf(dataset1 = list(snp=input$rsids,position=input$pos,beta=input$beta.outcome,varbeta=input$varbeta,type='cc'),
                 dataset2 = list(snp=input$rsids,pvalues=input$Pval,type='quant',N=35559),MAF=input$ImpMAF)
res <- coloc.abf(dataset1 = list(snp=input$rsids,position=input$pos,beta=input$beta.outcome,varbeta=input$varbeta,type='quant',N=36516),
                 dataset2 = list(snp=input$rsids,pvalues=input$Pval,type='quant',N=35559),MAF=input$ImpMAF)
res$results%>%dplyr::filter(SNP.PP.H4>0.3)
write.csv(res$summary,'ABO_liverT1_共定位.csv')
#devtools::install_github("boxiangliu/locuscomparer")
library(locuscomparer)
ABO_fn=input[,c('rsids','Pval')]
colnames(ABO_fn) <- c('rsid','pval')
liverT1_fn=input[,c('rsids','pval.outcome')]
colnames(liverT1_fn) <- c('rsid','pval')
locuscompare(in_fn1 = ABO_fn,in_fn2 = liverT1_fn,title1 = 'ABO pQTL',title2 = 'liver_T1',population = 'EUR')
rm(PDGFD)

