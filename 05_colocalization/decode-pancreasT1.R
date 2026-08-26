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
#####AKR7A3 hg38 1:19274229..19288770
AKR7A3_pqtl <- fread('../18173_11_AKR7A3_ARK73.txt.gz')
head(AKR7A3_pqtl)
AKR7A3_pqtl2 <- subset(AKR7A3_pqtl, Chrom==c('chr1')&Pos>19274229-1000000&Pos<19288770+1000000)
head(AKR7A3_pqtl2)
AKR7A3_pqtl2 <-  na.omit(AKR7A3_pqtl2)
table(duplicated(AKR7A3_pqtl2$rsids))
AKR7A3_pqtl2 <- AKR7A3_pqtl2[!duplicated(AKR7A3_pqtl2$rsids),]
AKR7A3_pqtl2 <- AKR7A3_pqtl2[AKR7A3_pqtl2$effectAllele%in%c('A','T','C','G'),]
AKR7A3_pqtl2 <- AKR7A3_pqtl2[AKR7A3_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(AKR7A3_pqtl2)
#####CLPS hg38 6:35794982..35797323
CLPS_pqtl <- fread('../5749_53_CLPS_COL.txt.gz')
head(CLPS_pqtl)
CLPS_pqtl2 <- subset(CLPS_pqtl, Chrom==c('chr6')&Pos>35794982-1000000&Pos<35797323+1000000)
head(CLPS_pqtl2)
CLPS_pqtl2 <-  na.omit(CLPS_pqtl2)
table(duplicated(CLPS_pqtl2$rsids))
CLPS_pqtl2 <- CLPS_pqtl2[!duplicated(CLPS_pqtl2$rsids),]
CLPS_pqtl2 <- CLPS_pqtl2[CLPS_pqtl2$effectAllele%in%c('A','T','C','G'),]
CLPS_pqtl2 <- CLPS_pqtl2[CLPS_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(CLPS_pqtl2)
#####CTRB2 hg38 16:75204103..75207161
CTRB2_pqtl <- fread('../5648_28_CTRB2_CTRB2.txt.gz')
head(CTRB2_pqtl)
CTRB2_pqtl2 <- subset(CTRB2_pqtl, Chrom==c('chr16')&Pos>75204103-1000000&Pos<75207161+1000000)
head(CTRB2_pqtl2)
CTRB2_pqtl2 <-  na.omit(CTRB2_pqtl2)
table(duplicated(CTRB2_pqtl2$rsids))
CTRB2_pqtl2 <- CTRB2_pqtl2[!duplicated(CTRB2_pqtl2$rsids),]
CTRB2_pqtl2 <- CTRB2_pqtl2[CTRB2_pqtl2$effectAllele%in%c('A','T','C','G'),]
CTRB2_pqtl2 <- CTRB2_pqtl2[CTRB2_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(CTRB2_pqtl2)
#####HTATIP2 hg38 11:20363714..20383782
HTATIP2_pqtl <- fread('../10630_5_HTATIP2_HTAI2.txt.gz')
head(HTATIP2_pqtl)
HTATIP2_pqtl2 <- subset(HTATIP2_pqtl, Chrom==c('chr11')&Pos>20363714-1000000&Pos<20383782+1000000)
head(HTATIP2_pqtl2)
HTATIP2_pqtl2 <-  na.omit(HTATIP2_pqtl2)
table(duplicated(HTATIP2_pqtl2$rsids))
HTATIP2_pqtl2 <- HTATIP2_pqtl2[!duplicated(HTATIP2_pqtl2$rsids),]
HTATIP2_pqtl2 <- HTATIP2_pqtl2[HTATIP2_pqtl2$effectAllele%in%c('A','T','C','G'),]
HTATIP2_pqtl2 <- HTATIP2_pqtl2[HTATIP2_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(HTATIP2_pqtl2)
#####INHBC hg38 12:57434784..57452062
INHBC_pqtl <- fread('../15686_49_INHBC_INHBC.txt.gz')
head(INHBC_pqtl)
INHBC_pqtl2 <- subset(INHBC_pqtl, Chrom==c('chr12')&Pos>57434784-1000000&Pos<57452062+1000000)
head(INHBC_pqtl2)
INHBC_pqtl2 <-  na.omit(INHBC_pqtl2)
table(duplicated(INHBC_pqtl2$rsids))
INHBC_pqtl2 <- INHBC_pqtl2[!duplicated(INHBC_pqtl2$rsids),]
INHBC_pqtl2 <- INHBC_pqtl2[INHBC_pqtl2$effectAllele%in%c('A','T','C','G'),]
INHBC_pqtl2 <- INHBC_pqtl2[INHBC_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(INHBC_pqtl2)
#####KLB hg38 4:39406930..39451533
KLB_pqtl <- fread('../19557_3_KLB_KLOTB.txt.gz')
head(KLB_pqtl)
KLB_pqtl2 <- subset(KLB_pqtl, Chrom==c('chr4')&Pos>39406930-1000000&Pos<39451533+1000000)
head(KLB_pqtl2)
KLB_pqtl2 <-  na.omit(KLB_pqtl2)
table(duplicated(KLB_pqtl2$rsids))
KLB_pqtl2 <- KLB_pqtl2[!duplicated(KLB_pqtl2$rsids),]
KLB_pqtl2 <- KLB_pqtl2[KLB_pqtl2$effectAllele%in%c('A','T','C','G'),]
KLB_pqtl2 <- KLB_pqtl2[KLB_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(KLB_pqtl2)
#####NT5E hg38 6:85450083..85495784
NT5E_pqtl <- fread('../15452_5_NT5E_5__Nucleotidase.txt.gz')
head(NT5E_pqtl)
NT5E_pqtl2 <- subset(NT5E_pqtl, Chrom==c('chr6'))
NT5E_pqtl2 <- subset(NT5E_pqtl, Chrom==c('chr6')&Pos>85450083-1000000&Pos<85495784+1000000)
head(NT5E_pqtl2)
NT5E_pqtl2 <-  na.omit(NT5E_pqtl2)
table(duplicated(NT5E_pqtl2$rsids))
NT5E_pqtl2 <- NT5E_pqtl2[!duplicated(NT5E_pqtl2$rsids),]
NT5E_pqtl2 <- NT5E_pqtl2[NT5E_pqtl2$effectAllele%in%c('A','T','C','G'),]
NT5E_pqtl2 <- NT5E_pqtl2[NT5E_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(NT5E_pqtl2)
#####PILRA hg38 7:100371291..100400096
PILRA_pqtl <- fread('../6402_8_PILRA_PILRA_isoform_FDF03_deltaTM.txt.gz')
head(PILRA_pqtl)
PILRA_pqtl2 <- subset(PILRA_pqtl, Chrom==c('chr7')&Pos>100371291-1000000&Pos<100400096+1000000)
head(PILRA_pqtl2)
PILRA_pqtl2 <-  na.omit(PILRA_pqtl2)
table(duplicated(PILRA_pqtl2$rsids))
PILRA_pqtl2 <- PILRA_pqtl2[!duplicated(PILRA_pqtl2$rsids),]
PILRA_pqtl2 <- PILRA_pqtl2[PILRA_pqtl2$effectAllele%in%c('A','T','C','G'),]
PILRA_pqtl2 <- PILRA_pqtl2[PILRA_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(PILRA_pqtl2)
#####NUDT2 hg38 9:34329569..34343699
NUDT2_pqtl <- fread('../16583_8_NUDT2_AP4A.txt.gz')
head(NUDT2_pqtl)
NUDT2_pqtl2 <- subset(NUDT2_pqtl, Chrom==c('chr9'))
NUDT2_pqtl2 <- subset(NUDT2_pqtl, Chrom==c('chr9')&Pos>34329569-1000000&Pos<34343699+1000000)
head(NUDT2_pqtl2)
NUDT2_pqtl2 <-  na.omit(NUDT2_pqtl2)
table(duplicated(NUDT2_pqtl2$rsids))
NUDT2_pqtl2 <- NUDT2_pqtl2[!duplicated(NUDT2_pqtl2$rsids),]
NUDT2_pqtl2 <- NUDT2_pqtl2[NUDT2_pqtl2$effectAllele%in%c('A','T','C','G'),]
NUDT2_pqtl2 <- NUDT2_pqtl2[NUDT2_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(NUDT2_pqtl2)
#####TCEA2 hg38 20:64055596..64072347
TCEA2_pqtl <- fread('../13481_24_TCEA2_TCEA2.txt.gz')
head(TCEA2_pqtl)
TCEA2_pqtl2 <- subset(TCEA2_pqtl, Chrom==c('chr20'))
TCEA2_pqtl2 <- subset(TCEA2_pqtl, Chrom==c('chr20')&Pos>64055596-1000000&Pos<64072347+1000000)
head(TCEA2_pqtl2)
TCEA2_pqtl2 <-  na.omit(TCEA2_pqtl2)
table(duplicated(TCEA2_pqtl2$rsids))
TCEA2_pqtl2 <- TCEA2_pqtl2[!duplicated(TCEA2_pqtl2$rsids),]
TCEA2_pqtl2 <- TCEA2_pqtl2[TCEA2_pqtl2$effectAllele%in%c('A','T','C','G'),]
TCEA2_pqtl2 <- TCEA2_pqtl2[TCEA2_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(TCEA2_pqtl2)
#胰腺T1时间
exp.af<-read.table("../../pancreasT1snp_added.tsv.gz",header = T,sep ="\t" )
head(exp.af)
colnames(exp.af) <- c('SNP','chr','pos','other_allele.outcome','effect_allele.outcome','ID_37','beta.outcome','se.outcome','pval.outcome')
pancreas_T1 <- exp.af
pancreas_T1$outcome <- c('pancreas_T1')
pancreas_T1$id.outcome <- c('pancreas_T1')
head(pancreas_T1)
coloc_pancreas_T1_dat <- pancreas_T1
#a2 <- subset(coloc_liver_T1_dat,coloc_liver_T1_dat$chr==19)
coloc_pancreas_T1_dat$varbeta <- coloc_pancreas_T1_dat$se.outcome^2
head(coloc_pancreas_T1_dat)
input <- merge(CTRB2_pqtl2,coloc_pancreas_T1_dat,by.x='rsids',by.y = 'SNP',all=F)
input <- na.omit(input)
table(duplicated(input$rsids))
input <- input[!duplicated(input$rsids),]
head(input)
table(!(input$minus_log10_pval=='Inf'))

input <- input[!(input$minus_log10_pval=='Inf'),]
res <- coloc.abf(dataset1 = list(snp=input$rsids,position=input$pos,beta=input$beta.outcome,varbeta=input$varbeta,type='cc'),
                 dataset2 = list(snp=input$rsids,pvalues=input$Pval,type='quant',N=35559),MAF=input$ImpMAF)
res$results%>%dplyr::filter(SNP.PP.H4>0.8)
write.csv(res$summary,'NUDT2_pancreasT1_共定位.csv')
#devtools::install_github("boxiangliu/locuscomparer")
library(locuscomparer)
CTRB2_fn=input[,c('rsids','Pval')]
colnames(CTRB2_fn) <- c('rsid','pval')
pancreasT1_fn=input[,c('rsids','pval.outcome')]
colnames(pancreasT1_fn) <- c('rsid','pval')
locuscompare(in_fn1 = CTRB2_fn,in_fn2 = pancreasT1_fn,title1 = 'CTRB2 pQTL',title2 = 'pancreas_T1',population = 'EUR')
rm(PDGFD)

