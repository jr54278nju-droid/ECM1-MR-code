library(TwoSampleMR) # version 0.5.6
library(readxl) # version 1.4.1
library(gridExtra) # version 2.3 
library(forestplot) # version 3.1.1
library(scales) # version 1.2.1
library(tidyverse) # version 1.3.1
library(data.table)
Sys.setenv(OPENGWAS_JWT='eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiI1MDIwMjMzMDAwMzFAc21haWwubmp1LmVkdS5jbiIsImlhdCI6MTc1NzczODUzMCwiZXhwIjoxNzU4OTQ4MTMwfQ.XKCXcCvGMQw4BrSqebYLHVkxY-1JSUxS2SuP5UyYQzbQ3e3wqoYCYFFjRzWO24F2168LWuLXYI_0_0XVQ5eq1BncpxhmTdZKmBrzHfY131uiV1IaZ8b4KtIqZ4CONb2uO6k1_8Ay_zcKIirn9gpFDxf6y7lZPQmhAviNC6UOloihi-yK6E2vc2YmavTXgXm2wV4EiGvMDPyZpQZJNfNrhTdOQyegtOKdKj9FgYlV_ewhvYoio6dhvMugC-6HzqBbFLYh77SOOF6c6IzpVWAJDt3bEkgkLyDrPG6dJK3Jo-XSkqsxwcTEmwPeta1EcekCDyrZL2VXh78tiXCsMjX6WA')
options(ieugwasr_api = 'gwas-api.mrcieu.ac.uk/')

## library(mr.raps) # version 0.2

# loading pqtl data ---------------------------------------------------

# data from pubmed.ncbi.nlm.nih.gov/34239129/
# AND from pubmed.ncbi.nlm.nih.gov/32895551/
pqtl_plasma <- read_excel("decode_exposure.xlsx")
exp.af<-fread("heart_T1snp_added.tsv.gz",header = T,sep ="\t" )
head(exp.af)
colnames(exp.af) <- c('SNP','chr','pos','other_allele.outcome','effect_allele.outcome','ID_37','beta.outcome','se.outcome','pval.outcome')
heart_T1 <- exp.af
heart_T1$outcome <- c('heart_T1')
heart_T1$id.outcome <- c('heart_T1')
head(heart_T1)
harmonise_data <- merge(heart_T1,pqtl_plasma,by='SNP',all = F)
EXP <- harmonise_data[,c('SNP','effect_allele.exposure','other_allele.exposure','eaf.exposure','beta.exposure','se.exposure','id.exposure','exposure','samplesize.exposure')
]
outcome <-harmonise_data[,c('SNP','effect_allele.outcome','other_allele.outcome','beta.outcome','se.outcome','pval.outcome','outcome','id.outcome')]
outcome$eaf.outcome <- NA
head(outcome)
harmonised_plasma_nafld <- harmonise_data(EXP,outcome)
harmonised_plasma_nafld <- harmonised_plasma_nafld[harmonised_plasma_nafld$SNP_index==1,]
table(duplicated(heart_T1$SNP))
table(duplicated(harmonise_data$SNP))
table(duplicated(harmonised_plasma_nafld$SNP))
table(harmonised_plasma_nafld$mr_keep=='TRUE')
MR <- mr(harmonised_plasma_nafld,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
OR <- generate_odds_ratios(MR)
write.csv(OR,file = 'decode汇总_heartMR.csv')
mr_modified <- function(dat = harmonised_plasma_nafld, prop_var_explained = T)
{
  mr_res <- mr(dat)
  
  pve <- dat %>% 
    dplyr::select(id.exposure, beta.exposure, se.exposure, samplesize.exposure) %>% 
    dplyr::group_by(id.exposure) %>% 
    dplyr::summarise(pve = sum((beta.exposure^2)/(beta.exposure^2 + samplesize.exposure*se.exposure^2)))
  
  if(prop_var_explained)
  {
    mr_res <- mr_res %>% 
      dplyr::left_join(pve, by = "id.exposure")
  }
  
  return(mr_res)
}


mr_plasma_nafld <- mr_modified(harmonised_plasma_nafld, prop_var_explained = T)



# Table S3: Heterogeneity test --------------------------------------------


h <- mr_heterogeneity(harmonised_plasma_nafld)


mr_pleiotropy_test(harmonised_plasma_nafld)
write.csv(h,file = '心脏异质性.csv')


# Table 1 -----------------------------------------------------------------





table1_plasma <- mr_plasma_nafld %>% 
  filter(pval < 0.05/1754,
         method %in% c("Wald ratio","Inverse variance weighted")) %>% 
  left_join(pqtl_plasma, by = "exposure")


table1 <- table1_plasma %>% 
  generate_odds_ratios()%>% 
  mutate(`OR (95% CI)` = sprintf("%.2f (%.2f, %.2f)",or,or_lci95, or_uci95),
         `P value` = scales::scientific(pval),
         `PVE` = paste0(sprintf("%.2f",100*pve),"%")) %>% 
  dplyr::select( Protein = exposure, 
         SNP, `Effect allele` = effect_allele.exposure, 
         `OR (95% CI)`, `P value`, 
         PVE)


# Table 2: Summary of Sensitivity analysis --------------------------------

# See tutorial on sensitivity analysis



# Figure 1: Flowchart ----------------------------------------------------------

# Made manually by PowerPoint


# Figure 2: Main MR Findings ---------------------------------------------------


volcano_plot <- function(.data, 
                         number_comparasion = 1,
                         title = "(A)",
                         col_beta = "b",
                         col_size = "pve",
                         col_label = "exposure",
                         legend.position = "none")
{
  p_thershold <- 0.05/number_comparasion
  
  p <- .data %>% 
    rename(beta := !!col_beta,
           size := !!col_size,
           label := !!col_label) %>% 
    mutate(x = beta,
           y = -log10(pval),
           label = ifelse(pval < p_thershold, label, NA)) %>% 
    ggplot(aes(x = x, y = y)) +
    geom_point(aes(size = size), alpha = 0.5, color = "#B80000") +
    geom_vline(xintercept = 0, linetype = 2)+
    geom_hline(yintercept = -log10(p_thershold), linetype = 2) +
    theme_classic() +
    theme(panel.grid = element_blank(),
          legend.title = element_text(size = 6.5),
          legend.text = element_text(size = 6.5),
          legend.position = legend.position)+
    labs(x = "ln(OR)", 
         y = parse(text = "-log[10]*(italic(P)-value)"),
         title = title) +
    scale_size(name = "PVE",
               breaks = c(0.2*1:3)) +
    ggrepel::geom_label_repel(aes(label = label),size = 3)
  plot(p)
}
gridExtra::grid.arrange(
  mr_plasma_nafld %>% 
    filter(method %in% c("Wald ratio","Inverse variance weighted")) %>% 
    volcano_plot(number_comparasion = 1754,
                 title = "A  Plasma"))
MR <- mr(harmonised_plasma_nafld,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
OR <- generate_odds_ratios(MR)
OR <- generate_odds_ratios(mr_plasma_nafld)
# Table S3: Heterogeneity test --------------------------------------------
write.csv(mr_plasma_nafld ,file = 'decode汇总_liverT1_mr.csv')
write.csv(mr_plasma_nafld ,file = 'decode汇总_heartT1_mr.csv')
write.csv(mr_plasma_nafld ,file = 'decode_PancreasT1_mr.csv')
write.csv(mr_plasma_nafld ,file = 'decode_RenalT1_mr.csv')
# Table 1 -----------------------------------------------------------------




