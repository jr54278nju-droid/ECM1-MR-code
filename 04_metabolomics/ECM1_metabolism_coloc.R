library(data.table)
library(dplyr)
library(coloc)
library(locuscomparer)

###########################################################
## 1. 参数设置：ECM1 cis 区域
############################################################
gene_name <- "ECM1"
chr_target <- "chr1"
gene_start <- 150508109
gene_end   <- 150513789

# ECM1 gene ±1 Mb
window_kb <- 1000
region_start <- gene_start - window_kb * 1000
region_end   <- gene_end   + window_kb * 1000

# ECM1 pQTL 文件
pqtl_file <- "3366_51_ECM1_ECM1.txt.gz"

# 代谢物 GWAS 文件列表（你可以自行增减）
metab_files <- c(
  "GCST90199791_buildGRCh38.tsv.gz",
  "GCST90199839_buildGRCh38.tsv.gz",
  "GCST90200794_buildGRCh38.tsv.gz",
  "GCST90200576_buildGRCh38.tsv.gz",
  "GCST90199788_buildGRCh38.tsv.gz",
  "GCST90200250_buildGRCh38.tsv.gz",
  "GCST90200685_buildGRCh38.tsv.gz",
  "GCST90200078_buildGRCh38.tsv.gz",
  "GCST90200109_buildGRCh38.tsv.gz",
  "GCST90200330_buildGRCh38.tsv.gz",
  "GCST90200052_buildGRCh38.tsv.gz",
  "GCST90200073_buildGRCh38.tsv.gz",
  "GCST90200692_buildGRCh38.tsv.gz",
  "GCST90200795_buildGRCh38.tsv.gz",
  'GCST90200707_buildGRCh38.tsv.gz',
  'GCST90200826_buildGRCh38.tsv.gz'
)
# 样本量
N_pqtl <- 35287
N_metab <- 8299

############################################################
## 2. 输出目录
############################################################
dir.create("ECM1_metab_coloc_results", showWarnings = FALSE, recursive = TRUE)
dir.create("ECM1_metab_coloc_results/locuscompare_pdfs", showWarnings = FALSE, recursive = TRUE)
dir.create("ECM1_metab_coloc_results/snp_tables", showWarnings = FALSE, recursive = TRUE)

############################################################
## 3. 辅助函数：提取代谢物ID
############################################################
get_metab_id <- function(x) {
  id <- basename(x)
  id <- sub("_buildGRCh38.tsv.gz$", "", id)
  return(id)
}

############################################################
## 4. 读取 ECM1 pQTL，并限定到 ECM1 cis 区域
############################################################
ECM1_pqtl <- fread(pqtl_file)

ECM1_pqtl_region <- ECM1_pqtl %>%
  filter(
    Chrom == chr_target,
    Pos >= region_start,
    Pos <= region_end
  ) %>%
  filter(
    !is.na(rsids),
    effectAllele %in% c("A","T","C","G"),
    otherAllele  %in% c("A","T","C","G"),
    !is.na(Beta),
    !is.na(SE),
    !is.na(Pval),
    !is.na(ImpMAF)
  ) %>%
  distinct(rsids, .keep_all = TRUE) %>%
  transmute(
    SNP = rsids,
    chr_pqtl = Chrom,
    pos_pqtl = Pos,
    ea_pqtl = effectAllele,
    oa_pqtl = otherAllele,
    beta_pqtl = Beta,
    se_pqtl = SE,
    varbeta_pqtl = SE^2,
    pval_pqtl = Pval,
    maf = ImpMAF,
    N_pqtl = N
  )

cat("ECM1 pQTL区域内SNP数:", nrow(ECM1_pqtl_region), "\n")

############################################################
## 5. 单个代谢物：ECM1 cis 区域共定位函数
############################################################
run_coloc_ecm1_metab <- function(metab_file,
                                 ecm1_region_df,
                                 chr_target = "chr1",
                                 region_start,
                                 region_end,
                                 N_pqtl = 35287,
                                 N_metab = 8299) {
  
  message("Running coloc: ECM1 vs ", metab_file)
  
  metab_id <- get_metab_id(metab_file)
  
  metab_raw <- tryCatch(
    fread(metab_file, header = TRUE),
    error = function(e) return(NULL)
  )
  
  if (is.null(metab_raw)) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        metabolite_file = metab_file,
        nsnp = NA,
        PP.H0 = NA,
        PP.H1 = NA,
        PP.H2 = NA,
        PP.H3 = NA,
        PP.H4 = NA,
        status = "file read failed"
      ),
      snp_res = NULL,
      input = NULL
    ))
  }
  
  ##########################################################
  ## 5.1 代谢物GWAS限定到 ECM1 cis 区域
  ##########################################################
  metab_region <- metab_raw %>%
    filter(
      !is.na(variant_id),
      !is.na(chromosome),
      !is.na(base_pair_location),
      effect_allele %in% c("A","T","C","G"),
      other_allele  %in% c("A","T","C","G"),
      !is.na(beta),
      !is.na(standard_error),
      !is.na(p_value),
      !is.na(effect_allele_frequency)
    ) %>%
    filter(
      chromosome %in% c(1, "1", "chr1"),
      base_pair_location >= region_start,
      base_pair_location <= region_end
    ) %>%
    distinct(variant_id, .keep_all = TRUE) %>%
    transmute(
      SNP = variant_id,
      chr_metab = chromosome,
      pos_metab = base_pair_location,
      ea_metab = effect_allele,
      oa_metab = other_allele,
      beta_metab = beta,
      se_metab = standard_error,
      varbeta_metab = standard_error^2,
      pval_metab = p_value,
      maf_metab = effect_allele_frequency
    )
  
  if (nrow(metab_region) == 0) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        metabolite_file = metab_file,
        nsnp = 0,
        PP.H0 = NA,
        PP.H1 = NA,
        PP.H2 = NA,
        PP.H3 = NA,
        PP.H4 = NA,
        status = "No SNPs in ECM1 cis region"
      ),
      snp_res = NULL,
      input = NULL
    ))
  }
  
  ##########################################################
  ## 5.2 合并共有 SNP
  ##########################################################
  input <- inner_join(ecm1_region_df, metab_region, by = "SNP")
  
  if (nrow(input) == 0) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        metabolite_file = metab_file,
        nsnp = 0,
        PP.H0 = NA,
        PP.H1 = NA,
        PP.H2 = NA,
        PP.H3 = NA,
        PP.H4 = NA,
        status = "No shared SNPs"
      ),
      snp_res = NULL,
      input = NULL
    ))
  }
  
  ##########################################################
  ## 5.3 等位基因方向统一
  ##########################################################
  input <- input %>%
    mutate(
      align_status = case_when(
        ea_pqtl == ea_metab & oa_pqtl == oa_metab ~ "match",
        ea_pqtl == oa_metab & oa_pqtl == ea_metab ~ "flip",
        TRUE ~ "mismatch"
      )
    ) %>%
    filter(align_status != "mismatch") %>%
    mutate(
      beta_metab = ifelse(align_status == "flip", -beta_metab, beta_metab)
    )
  
  nsnp_shared <- nrow(input)
  
  if (nsnp_shared < 50) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        metabolite_file = metab_file,
        nsnp = nsnp_shared,
        PP.H0 = NA,
        PP.H1 = NA,
        PP.H2 = NA,
        PP.H3 = NA,
        PP.H4 = NA,
        status = "Too few shared SNPs after allele harmonization"
      ),
      snp_res = NULL,
      input = input
    ))
  }
  
  ##########################################################
  ## 5.4 MAF 处理：优先使用 pQTL 的 maf
  ##########################################################
  input <- input %>%
    mutate(
      maf_for_coloc = maf
    ) %>%
    filter(!is.na(maf_for_coloc))
  
  if (nrow(input) < 50) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        metabolite_file = metab_file,
        nsnp = nrow(input),
        PP.H0 = NA,
        PP.H1 = NA,
        PP.H2 = NA,
        PP.H3 = NA,
        PP.H4 = NA,
        status = "Too few SNPs after removing missing MAF"
      ),
      snp_res = NULL,
      input = input
    ))
  }
  
  ##########################################################
  ## 5.5 运行 coloc
  ##########################################################
  res <- tryCatch({
    coloc.abf(
      dataset1 = list(
        snp = input$SNP,
        beta = input$beta_pqtl,
        varbeta = input$varbeta_pqtl,
        type = "quant",
        N = N_pqtl,
        sdY = 1
      ),
      dataset2 = list(
        snp = input$SNP,
        beta = input$beta_metab,
        varbeta = input$varbeta_metab,
        type = "quant",
        N = N_metab,
        sdY = 1
      ),
      MAF = input$maf_for_coloc
    )
  }, error = function(e) {
    message("coloc failed for ", metab_id, ": ", e$message)
    return(NULL)
  })
  
  if (is.null(res)) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        metabolite_file = metab_file,
        nsnp = nrow(input),
        PP.H0 = NA,
        PP.H1 = NA,
        PP.H2 = NA,
        PP.H3 = NA,
        PP.H4 = NA,
        status = "coloc failed"
      ),
      snp_res = NULL,
      input = input
    ))
  }
  
  s <- res$summary
  
  snp_res <- res$results %>%
    arrange(desc(SNP.PP.H4))
  
  return(list(
    summary = data.frame(
      metabolite_id = metab_id,
      metabolite_file = metab_file,
      nsnp = nrow(input),
      PP.H0 = unname(s["PP.H0.abf"]),
      PP.H1 = unname(s["PP.H1.abf"]),
      PP.H2 = unname(s["PP.H2.abf"]),
      PP.H3 = unname(s["PP.H3.abf"]),
      PP.H4 = unname(s["PP.H4.abf"]),
      status = "OK"
    ),
    snp_res = snp_res,
    input = input
  ))
}

############################################################
## 6. 输出单张 locuscompare 图
############################################################
save_locuscompare_single_pdf <- function(res,
                                         outdir = "ECM1_metab_coloc_results/locuscompare_pdfs",
                                         population = "EUR") {
  
  sum_df <- res$summary
  input <- res$input
  
  if (is.null(input) || nrow(input) < 50) {
    return(NULL)
  }
  
  if (!grepl("^OK", sum_df$status[1])) {
    return(NULL)
  }
  
  pqtl_plot <- input %>%
    select(rsid = SNP, pval = pval_pqtl)
  
  metab_plot <- input %>%
    select(rsid = SNP, pval = pval_metab)
  
  file_name <- paste0("ECM1_vs_", sum_df$metabolite_id[1], "_locuscompare.pdf")
  file_path <- file.path(outdir, file_name)
  
  pdf(file_path, width = 8, height = 6)
  try({
    locuscompare(
      in_fn1 = pqtl_plot,
      in_fn2 = metab_plot,
      title1 = "ECM1 pQTL",
      title2 = sum_df$metabolite_id[1],
      population = "EUR"
    )
  }, silent = TRUE)
  dev.off()
  
  return(file_path)
}

############################################################
## 7. 批量运行：ECM1 vs 多个代谢物
############################################################
all_results <- lapply(
  metab_files,
  function(mf) {
    run_coloc_ecm1_metab(
      metab_file = mf,
      ecm1_region_df = ECM1_pqtl_region,
      chr_target = chr_target,
      region_start = region_start,
      region_end = region_end,
      N_pqtl = N_pqtl,
      N_metab = N_metab
    )
  }
)

############################################################
## 8. 汇总 summary
############################################################
summary_table <- bind_rows(lapply(all_results, function(x) x$summary)) %>%
  arrange(desc(PP.H4))

write.csv(
  summary_table,
  file = "ECM1_metab_coloc_results/ECM1_metabolite_coloc_summary_ECM1cis.csv",
  row.names = FALSE
)

print(summary_table)

############################################################
## 9. 导出每个代谢物的 SNP-level 结果
############################################################
for (res in all_results) {
  if (!is.null(res$snp_res) && nrow(res$snp_res) > 0) {
    metab_id <- res$summary$metabolite_id[1]
    out_file <- file.path(
      "ECM1_metab_coloc_results/snp_tables",
      paste0("ECM1_vs_", metab_id, "_coloc_snp_results.csv")
    )
    write.csv(res$snp_res, out_file, row.names = FALSE)
  }
}

############################################################
## 10. 输出 locuscompare 图
############################################################
pdf_files <- lapply(
  all_results,
  function(x) save_locuscompare_single_pdf(
    res = x,
    outdir = "ECM1_metab_coloc_results/locuscompare_pdfs",
    population = "EUR"
  )
)

pdf_files <- unlist(pdf_files)
pdf_files <- pdf_files[!is.na(pdf_files)]

print(pdf_files)
