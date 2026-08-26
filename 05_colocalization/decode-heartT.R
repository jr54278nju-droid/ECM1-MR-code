#共定位
###
#devtools::install_github("mrcieu/gwasglue")
remotes::install_github("chr1swallace/coloc@main", build_vignettes = TRUE)
library(data.table)
library(dplyr)
library(gwasglue)
library(coloc)
library(gwasvcf)
#####EBI3 hg38 19:4229523..4237528
EBI3_pqtl <- fread('../10851_77_EBI3_IL27B.txt.gz')
head(EBI3_pqtl)
EBI3_pqtl2 <- subset(EBI3_pqtl, Chrom==c('chr19')&Pos>4229523-1000000&Pos<4237528+1000000)
head(EBI3_pqtl2)
EBI3_pqtl2 <-  na.omit(EBI3_pqtl2)
table(duplicated(EBI3_pqtl2$rsids))
EBI3_pqtl2 <- EBI3_pqtl2[!duplicated(EBI3_pqtl2$rsids),]
EBI3_pqtl2 <- EBI3_pqtl2[EBI3_pqtl2$effectAllele%in%c('A','T','C','G'),]
EBI3_pqtl2 <- EBI3_pqtl2[EBI3_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(EBI3_pqtl2)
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
#####IL1R2 hg38 2:101991960..102028544
#画图有点问题
IL1R2_pqtl <- fread('../14133_93_IL1R2_IL_1_sRII.txt.gz')
head(IL1R2_pqtl)
IL1R2_pqtl2 <- subset(IL1R2_pqtl, Chrom==c('chr2')&Pos>101991960-1000000&Pos<102028544+1000000)
head(IL1R2_pqtl2)
IL1R2_pqtl2 <-  na.omit(IL1R2_pqtl2)
table(duplicated(IL1R2_pqtl2$rsids))
IL1R2_pqtl2 <- IL1R2_pqtl2[!duplicated(IL1R2_pqtl2$rsids),]
IL1R2_pqtl2 <- IL1R2_pqtl2[IL1R2_pqtl2$effectAllele%in%c('A','T','C','G'),]
IL1R2_pqtl2 <- IL1R2_pqtl2[IL1R2_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(IL1R2_pqtl2)
#####LRP4 hg38 11:46856717..46918550
LRP4_pqtl <- fread('../19558_10_LRP4_LRP4.txt.gz')
head(LRP4_pqtl)
LRP4_pqtl2 <- subset(LRP4_pqtl, Chrom==c('chr11')&Pos>46856717-1000000&Pos<46918550+1000000)
head(LRP4_pqtl2)
LRP4_pqtl2 <-  na.omit(LRP4_pqtl2)
table(duplicated(LRP4_pqtl2$rsids))
LRP4_pqtl2 <- LRP4_pqtl2[!duplicated(LRP4_pqtl2$rsids),]
LRP4_pqtl2 <- LRP4_pqtl2[LRP4_pqtl2$effectAllele%in%c('A','T','C','G'),]
LRP4_pqtl2 <- LRP4_pqtl2[LRP4_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(LRP4_pqtl2)
#####MANSC4 hg38 12:27762427..27780236
MANSC4_pqtl <- fread('../9578_263_MANSC4_MANS4.txt.gz')
head(MANSC4_pqtl)
MANSC4_pqtl2 <- subset(MANSC4_pqtl, Chrom==c('chr12')&Pos>27762427-1000000&Pos<27780236+1000000)
head(MANSC4_pqtl2)
MANSC4_pqtl2 <-  na.omit(MANSC4_pqtl2)
table(duplicated(MANSC4_pqtl2$rsids))
MANSC4_pqtl2 <- MANSC4_pqtl2[!duplicated(MANSC4_pqtl2$rsids),]
MANSC4_pqtl2 <- MANSC4_pqtl2[MANSC4_pqtl2$effectAllele%in%c('A','T','C','G'),]
MANSC4_pqtl2 <- MANSC4_pqtl2[MANSC4_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(MANSC4_pqtl2)
#####THBS4 hg38 5:79991332..80083287
THBS4_pqtl <- fread('../3340_53_THBS4_TSP4.txt.gz')
head(THBS4_pqtl)
THBS4_pqtl2 <- subset(THBS4_pqtl, Chrom==c('chr5')&Pos>79991332-1000000&Pos<80083287+1000000)
head(THBS4_pqtl2)
THBS4_pqtl2 <-  na.omit(THBS4_pqtl2)
table(duplicated(THBS4_pqtl2$rsids))
THBS4_pqtl2 <- THBS4_pqtl2[!duplicated(THBS4_pqtl2$rsids),]
THBS4_pqtl2 <- THBS4_pqtl2[THBS4_pqtl2$effectAllele%in%c('A','T','C','G'),]
THBS4_pqtl2 <- THBS4_pqtl2[THBS4_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(THBS4_pqtl2)
#心脏T1时间
exp.af<-read.table("../../heartT1snp_added.tsv.gz",header = T,sep ="\t" )
head(exp.af)
colnames(exp.af) <- c('SNP','chr','pos','other_allele.outcome','effect_allele.outcome','ID_37','beta.outcome','se.outcome','pval.outcome')
heart_T1 <- exp.af
heart_T1$outcome <- c('heart_T1')
heart_T1$id.outcome <- c('heart_T1')
head(heart_T1)
coloc_heart_T1_dat <- heart_T1
#a2 <- subset(coloc_liver_T1_dat,coloc_liver_T1_dat$chr==19)
coloc_heart_T1_dat$varbeta <- coloc_heart_T1_dat$se.outcome^2
head(coloc_heart_T1_dat)


####
input <- merge(IL1R2_pqtl2,coloc_heart_T1_dat,by.x='rsids',by.y = 'SNP',all=F)
input <- na.omit(input)
table(duplicated(input$rsids))
input <- input[!duplicated(input$rsids),]
head(input)
table(!(input$minus_log10_pval=='Inf'))

input <- input[!(input$minus_log10_pval=='Inf'),]
res <- coloc.abf(dataset1 = list(snp=input$rsids,position=input$pos,beta=input$beta.outcome,varbeta=input$varbeta,type='cc'),
                 dataset2 = list(snp=input$rsids,pvalues=input$Pval,type='quant',N=35559),MAF=input$ImpMAF)
res$results%>%dplyr::filter(SNP.PP.H4>0.8)
write.csv(res$summary,'IL1R2_heartT1_共定位.csv')
#devtools::install_github("boxiangliu/locuscomparer")
library(locuscomparer)
IL1R2_fn=input[,c('rsids','Pval')]
colnames(IL1R2_fn) <- c('rsid','pval')
heartT1_fn=input[,c('rsids','pval.outcome')]
colnames(heartT1_fn) <- c('rsid','pval')
locuscompare(in_fn1 = IL1R2_fn,in_fn2 = heartT1_fn,title1 = 'IL1R2 pQTL',title2 = 'heart_T1',population = 'EUR',genome = c("hg38"))
rm(PDGFD)
IL1R2_fn <- IL1R2_fn[IL1R2_fn$rsid != ".", ]
heartT1_fn <- heartT1_fn[heartT1_fn$rsid != ".", ]
table(IL1R2_pqtl2$Chrom=='chr2')
table(input$Chrom=='chr2')
input$Chrom <- '2'
table(input$chr=='2')
??locuscompare
