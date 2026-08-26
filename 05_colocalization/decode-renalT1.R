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
#####ANGPTL1 hg38 1:178849535..178871077
ANGPTL1_pqtl <- fread('../11142_11_ANGPTL1_ANGL1.txt.gz')
head(ANGPTL1_pqtl)
ANGPTL1_pqtl2 <- subset(ANGPTL1_pqtl, Chrom==c('chr1')&Pos>178849535-1000000&Pos<178871077+1000000)
head(ANGPTL1_pqtl2)
ANGPTL1_pqtl2 <-  na.omit(ANGPTL1_pqtl2)
table(duplicated(ANGPTL1_pqtl2$rsids))
ANGPTL1_pqtl2 <- ANGPTL1_pqtl2[!duplicated(ANGPTL1_pqtl2$rsids),]
ANGPTL1_pqtl2 <- ANGPTL1_pqtl2[ANGPTL1_pqtl2$effectAllele%in%c('A','T','C','G'),]
ANGPTL1_pqtl2 <- ANGPTL1_pqtl2[ANGPTL1_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(ANGPTL1_pqtl2)
#####ASIP hg38 20:34186493..34269344
ASIP_pqtl <- fread('../5676_54_ASIP_ASIP.txt.gz')
head(ASIP_pqtl)
ASIP_pqtl2 <- subset(ASIP_pqtl, Chrom==c('chr20')&Pos>34186493-1000000&Pos<34269344+1000000)
head(ASIP_pqtl2)
ASIP_pqtl2 <-  na.omit(ASIP_pqtl2)
table(duplicated(ASIP_pqtl2$rsids))
ASIP_pqtl2 <- ASIP_pqtl2[!duplicated(ASIP_pqtl2$rsids),]
ASIP_pqtl2 <- ASIP_pqtl2[ASIP_pqtl2$effectAllele%in%c('A','T','C','G'),]
ASIP_pqtl2 <- ASIP_pqtl2[ASIP_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(ASIP_pqtl2)
#####DECR2 hg38 16:401885..412482
DECR2_pqtl <- fread('../18343_10_DECR2_DECR2.txt.gz')
head(DECR2_pqtl)
DECR2_pqtl2 <- subset(DECR2_pqtl, Chrom==c('chr16')&Pos>401885-1000000&Pos<412482+1000000)
head(DECR2_pqtl2)
DECR2_pqtl2 <-  na.omit(DECR2_pqtl2)
table(duplicated(DECR2_pqtl2$rsids))
DECR2_pqtl2 <- DECR2_pqtl2[!duplicated(DECR2_pqtl2$rsids),]
DECR2_pqtl2 <- DECR2_pqtl2[DECR2_pqtl2$effectAllele%in%c('A','T','C','G'),]
DECR2_pqtl2 <- DECR2_pqtl2[DECR2_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(DECR2_pqtl2)
#####LCT hg38 2:135787850..135837184
LCT_pqtl <- fread('../9017_58_LCT_LPH.txt.gz')
head(LCT_pqtl)
LCT_pqtl2 <- subset(LCT_pqtl, Chrom==c('chr2')&Pos>135787850-1000000&Pos<135837184+1000000)
head(LCT_pqtl2)
LCT_pqtl2 <-  na.omit(LCT_pqtl2)
table(duplicated(LCT_pqtl2$rsids))
LCT_pqtl2 <- LCT_pqtl2[!duplicated(LCT_pqtl2$rsids),]
LCT_pqtl2 <- LCT_pqtl2[LCT_pqtl2$effectAllele%in%c('A','T','C','G'),]
LCT_pqtl2 <- LCT_pqtl2[LCT_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(LCT_pqtl2)
#####PCSK1 hg38 5:96390333..96433248
PCSK1_pqtl <- fread('../13388_57_PCSK1_NEC1.txt.gz')
head(PCSK1_pqtl)
PCSK1_pqtl2 <- subset(PCSK1_pqtl, Chrom==c('chr5')&Pos>96390333-1000000&Pos<96433248+1000000)
head(PCSK1_pqtl2)
PCSK1_pqtl2 <-  na.omit(PCSK1_pqtl2)
table(duplicated(PCSK1_pqtl2$rsids))
PCSK1_pqtl2 <- PCSK1_pqtl2[!duplicated(PCSK1_pqtl2$rsids),]
PCSK1_pqtl2 <- PCSK1_pqtl2[PCSK1_pqtl2$effectAllele%in%c('A','T','C','G'),]
PCSK1_pqtl2 <- PCSK1_pqtl2[PCSK1_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(PCSK1_pqtl2)
#####PLA2G2A hg38 1:19975431..19980434
PLA2G2A_pqtl <- fread('../2692_74_PLA2G2A_NPS_PLA2.txt.gz')
head(PLA2G2A_pqtl)
PLA2G2A_pqtl2 <- subset(PLA2G2A_pqtl, Chrom==c('chr1')&Pos>19975431-1000000&Pos<19980434+1000000)
head(PLA2G2A_pqtl2)
PLA2G2A_pqtl2 <-  na.omit(PLA2G2A_pqtl2)
table(duplicated(PLA2G2A_pqtl2$rsids))
PLA2G2A_pqtl2 <- PLA2G2A_pqtl2[!duplicated(PLA2G2A_pqtl2$rsids),]
PLA2G2A_pqtl2 <- PLA2G2A_pqtl2[PLA2G2A_pqtl2$effectAllele%in%c('A','T','C','G'),]
PLA2G2A_pqtl2 <- PLA2G2A_pqtl2[PLA2G2A_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(PLA2G2A_pqtl2)
#####PSAP hg38 10:71816298..71851251
PSAP_pqtl <- fread('../6207_10_PSAP_prosaposin.txt.gz')
head(PSAP_pqtl)
PSAP_pqtl2 <- subset(PSAP_pqtl, Chrom==c('chr10')&Pos>71816298-1000000&Pos<71851251+1000000)
head(PSAP_pqtl2)
PSAP_pqtl2 <-  na.omit(PSAP_pqtl2)
table(duplicated(PSAP_pqtl2$rsids))
PSAP_pqtl2 <- PSAP_pqtl2[!duplicated(PSAP_pqtl2$rsids),]
PSAP_pqtl2 <- PSAP_pqtl2[PSAP_pqtl2$effectAllele%in%c('A','T','C','G'),]
PSAP_pqtl2 <- PSAP_pqtl2[PSAP_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(PSAP_pqtl2)
#####RMDN1 hg38 8:86468266..86514357
RMDN1_pqtl <- fread('../6207_10_PSAP_prosaposin.txt.gz')
head(RMDN1_pqtl)
RMDN1_pqtl2 <- subset(RMDN1_pqtl, Chrom==c('chr8')&Pos>86468266-1000000&Pos<86514357+1000000)
head(RMDN1_pqtl2)
RMDN1_pqtl2 <-  na.omit(RMDN1_pqtl2)
table(duplicated(RMDN1_pqtl2$rsids))
RMDN1_pqtl2 <- RMDN1_pqtl2[!duplicated(RMDN1_pqtl2$rsids),]
RMDN1_pqtl2 <- RMDN1_pqtl2[RMDN1_pqtl2$effectAllele%in%c('A','T','C','G'),]
RMDN1_pqtl2 <- RMDN1_pqtl2[RMDN1_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(RMDN1_pqtl2)
#####UGT1A6 hg38 2:233691702..233773300
UGT1A6_pqtl <- fread('../7891_45_UGT1A6_UGT_1A6.txt.gz')
head(UGT1A6_pqtl)
UGT1A6_pqtl2 <- subset(UGT1A6_pqtl, Chrom==c('chr2')&Pos>233691702-1000000&Pos<233773300+1000000)
head(UGT1A6_pqtl2)
UGT1A6_pqtl2 <-  na.omit(UGT1A6_pqtl2)
table(duplicated(UGT1A6_pqtl2$rsids))
UGT1A6_pqtl2 <- UGT1A6_pqtl2[!duplicated(UGT1A6_pqtl2$rsids),]
UGT1A6_pqtl2 <- UGT1A6_pqtl2[UGT1A6_pqtl2$effectAllele%in%c('A','T','C','G'),]
UGT1A6_pqtl2 <- UGT1A6_pqtl2[UGT1A6_pqtl2$otherAllele%in%c('A','T','C','G'),]
head(UGT1A6_pqtl2)
#肾脏T1时间
exp.af<-read.table("../../RenalT1snp_added.tsv.gz",header = T,sep ="\t" )
head(exp.af)
colnames(exp.af) <- c('SNP','chr','pos','other_allele.outcome','effect_allele.outcome','ID_37','beta.outcome','se.outcome','pval.outcome')
renal_T1 <- exp.af
renal_T1$outcome <- c('renal_T1')
renal_T1$id.outcome <- c('renal_T1')
head(renal_T1)
coloc_renal_T1_dat <-renal_T1
#a2 <- subset(coloc_liver_T1_dat,coloc_liver_T1_dat$chr==19)
coloc_renal_T1_dat$varbeta <- coloc_renal_T1_dat$se.outcome^2
head(coloc_renal_T1_dat)
input <- merge(ANGPTL1_pqtl2,coloc_renal_T1_dat,by.x='rsids',by.y = 'SNP',all=F)
input <- na.omit(input)
table(duplicated(input$rsids))
input <- input[!duplicated(input$rsids),]
head(input)
table(!(input$minus_log10_pval=='Inf'))

input <- input[!(input$minus_log10_pval=='Inf'),]
res <- coloc.abf(dataset1 = list(snp=input$rsids,position=input$pos,beta=input$beta.outcome,varbeta=input$varbeta,type='cc'),
                 dataset2 = list(snp=input$rsids,pvalues=input$Pval,type='quant',N=35559),MAF=input$ImpMAF)
res$results%>%dplyr::filter(SNP.PP.H4>0.3)
write.csv(res$summary,'ANGPTL1_renalT1_共定位.csv')
#devtools::install_github("boxiangliu/locuscomparer")
library(locuscomparer)
ANGPTL1_fn=input[,c('rsids','Pval')]
colnames(ANGPTL1_fn) <- c('rsid','pval')
renalT1_fn=input[,c('rsids','pval.outcome')]
colnames(renalT1_fn) <- c('rsid','pval')
locuscompare(in_fn1 = ANGPTL1_fn,in_fn2 = renalT1_fn,title1 = 'ANGPTL1 pQTL',title2 = 'renal_T1',population = 'EUR')
rm(PDGFD)

