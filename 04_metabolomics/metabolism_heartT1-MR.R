library(tidyr)
library(stringr)
library(dplyr)
library(qqman)
library(mvtnorm)
library(cause)
library(readr)
library(tidyverse)
library(raster)
library(MR.LDP)
library(mr.raps)
library(gsmr2)
library(MendelianRandomization)
library(coloc)
library(Rmpfr) ##????˫???ȸ??????Ƚ϶??????ݣ??ر?С?ģ?

PHE <- NULL
O1 <- NULL
O2 <- NULL
O3 <- NULL
O4 <- NULL
O5 <- NULL
O6 <- NULL
O7 <- NULL 
O8 <- NULL
O9 <- NULL
O10 <- NULL
O11 <- NULL
O12 <- NULL
O13 <- NULL
SNP_SUN <- NULL

##  outcome
out <- read.table("/share/home/xxwu/SXQ/metbolism_MR/heartT1.txt", header=TRUE)
cat("Outcome (heartT1) loaded.\n")

# exposure ?ļ??б?
exposure_files <- read.csv("/share/home/xxwu/SXQ/metbolism_MR/target_metabolism_updated.csv", header=TRUE)[,1]
cat("Loaded", length(exposure_files), "exposure files.\n")

pval <- 5e-5
snp_list <- list()

for (i in 1:length(exposure_files)) {
  exp_file <- exposure_files[i]
  phe <- tools::file_path_sans_ext(basename(exp_file))  # ???ļ?????Ϊ exposure ????
  cat("Processing exposure:", phe, "\n")
  
  exp <- tryCatch(read.table(exp_file, header=TRUE), error=function(e){
    cat("Failed to read exposure file:", exp_file, "\n"); return(NULL)
  })
  if (is.null(exp)) next
  
  # ???? exposure
  exp_sub <- exp[exp$pvalue < pval, ]
  ss_share <- merge(exp_sub, out, by="SNP") ## ?? SNP ID ƥ??
  
  o1 <- nrow(ss_share) #merge IV??��
  print(o1)
  if (o1 > 0) {
    exp_inde <- data.frame("rsid"=ss_share$SNP, "pval"=ss_share$pvalue.x)
    q_clump <- try(ieugwasr::ld_clump(dat=exp_inde,
                                      clump_kb=500,
                                      clump_r2=0.1,
                                      clump_p=0.9,
                                      plink_bin="/share/home/xxwu/software/plink/plink",
                                      bfile="/share/home/xxwu/Xiaohui/reference_1000g/g1000_eur_hg38_13"))
    
    if (length(q_clump$rsid) > 0) {
      snp_coloc <- q_clump$rsid
    } else {
      cat("No clump, fallback to top SNP.\n")
      snp_z <- ss_share$SNP[which.min(ss_share$pvalue.x)]
      snp_coloc <- snp_z
    }
    
    o2 <- length(snp_coloc)
    snp_list[[i]] <- snp_coloc
    if (o2 > 0) {
      SNP_SUN <- c(SNP_SUN, snp_coloc)
      match_res <- ss_share[match(snp_coloc, ss_share$SNP), ]
      bh14ld <- match_res$beta.x
      s124ld <- match_res$se.x
      bh24ld <- match_res$beta.y
      s224ld <- match_res$se.y
      data <- data.frame(beta.exposure=bh14ld, se.exposure=s124ld,
                         beta.outcome=bh24ld, se.outcome=s224ld)
      F <- (data$beta.exposure/data$se.exposure)^2
      data <- data[F>=10,]
      
      
      ## raps
      raps <- try(mr.raps(data=data, over.dispersion=FALSE))
      if (!inherits(raps, "try-error")) {
        RESbeta <- raps$beta.hat
        RESse <- raps$beta.se
        res <- abs(RESbeta/RESse)
        P <- 2*(1-pnorm(mpfr(res,40)))
        p <- as.numeric(10^(-as.numeric(-log10(P))))
      } else {
        p <- -9
        RESbeta <- -9
      }
      o3 <- p; o4 <- RESbeta
      
      ## ivw random
      ivm.res <- try(mr_ivw(mr_input(bx=bh14ld, bxse=s124ld, by=bh24ld, byse=s224ld), model="random"))
      if (!inherits(ivm.res, "try-error")) {
        RESbeta <- ivm.res$Estimate
        RESse <- ivm.res$StdError
        res <- abs(RESbeta/RESse)
        P <- 2*(1-pnorm(mpfr(res,40)))
        p <- as.numeric(10^(-as.numeric(-log10(P))))
      } else {
        p <- -9; RESbeta <- -9
      }
      o5 <- p; o6 <- RESbeta
      
      ## ivw fixed
      ivm.res <- try(mr_ivw(mr_input(bx=bh14ld, bxse=s124ld, by=bh24ld, byse=s224ld), model="fixed"))
      if (!inherits(ivm.res, "try-error")) {
        RESbeta <- ivm.res$Estimate
        RESse <- ivm.res$StdError
        res <- abs(RESbeta/RESse)
        P <- 2*(1-pnorm(mpfr(res,40)))
        p <- as.numeric(10^(-as.numeric(-log10(P))))
        phet <- ivm.res@Heter.Stat[2]
      } else {
        p <- -9; RESbeta <- -9; phet <- -9
      }
      if(length(phet)==0) phet <- -9
      o7 <- p; o8 <- RESbeta; o12 <- phet
      
      ## egger
      mregger.res <- try(mr_egger(mr_input(bx=bh14ld, bxse=s124ld, by=bh24ld, byse=s224ld)))
      if (!inherits(mregger.res, "try-error")) {
        bhat5 <- mregger.res$Estimate
        se5 <- mregger.res$StdError.Est
        res <- abs(bhat5/se5)
        P <- 2*(1-pnorm(mpfr(res,40)))
        p5 <- as.numeric(10^(-as.numeric(-log10(P))))
        p_intersect <- mregger.res$Pvalue.Int
        intercept <- mregger.res$Intercept
      } else {
        p5 <- -9; bhat5 <- -9; p_intersect <- -9; intercept <- -9
      }
      o9 <- p5; o10 <- bhat5; o11 <- p_intersect; o13 <- intercept
      
    } else { # no IVs
      o3<-o4<-o5<-o6<-o7<-o8<-o9<-o10<-o11<-o12<-o13<- -9
    }
  } else { # no SNPs shared
    o2<-o3<-o4<-o5<-o6<-o7<-o8<-o9<-o10<-o11<-o12<-o13<- -9
  }
  
  ## ?????ռ?
  PHE <- c(PHE, phe)
  O1 <- c(O1, o1)
  O2 <- c(O2, o2)
  O3 <- c(O3, o3)
  O4 <- c(O4, o4)
  O5 <- c(O5, o5)
  O6 <- c(O6, o6)
  O7 <- c(O7, o7)
  O8 <- c(O8, o8)
  O9 <- c(O9, o9)
  O10 <- c(O10, o10)
  O11 <- c(O11, o11)
  O12 <- c(O12, o12)
  O13 <- c(O13, o13)
  
  res_out <- data.frame(
    exposure=PHE, exp_out_iv=O1, ld_iv=O2,
    Raps_p=O3, Raps_beta=O4, phet=O12,
    IVW_random_p=O5, IVW_random_beta=O6,
    IVW_fixed_p=O7, IVW_fixed_beta=O8,
    Egger_intersect_p=O11, Egger_intercept=O13,
    Egger_p=O9, Egger_beta=O10
  )
  
  write.csv(res_out, "metabolites_heartT1_MR.csv", quote=FALSE, row.names=FALSE)
}
