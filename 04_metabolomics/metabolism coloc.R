
library(data.table)
library(dplyr)
library(coloc)
library(locuscomparer)

###########################################################
## 1. 文件列表
###########################################################

metab_files_liver <- c(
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
  "GCST90200795_buildGRCh38.tsv.gz"
)

metab_files_pancreas <- c(
  "GCST90200707_buildGRCh38.tsv.gz",
  "GCST90200826_buildGRCh38.tsv.gz"
)

############################################################
## 2. 读取并整理 liver T1
############################################################
liver_raw <- fread("liverT1snp_added.tsv.gz", header = TRUE)

liver_T1 <- liver_raw %>%
  rename(
    rsids = SNP,
    chr = CHR,
    pos = BP,
    effect_allele.outcome = A2,
    other_allele.outcome = A1,
    beta.outcome = BETA,
    se.outcome = SE,
    pval.outcome = P
  ) %>%
  mutate(
    outcome = "liver_T1",
    id.outcome = "liver_T1",
    varbeta.outcome = se.outcome^2
  ) %>%
  filter(!is.na(rsids)) %>%
  arrange(rsids, pval.outcome) %>%
  distinct(rsids, .keep_all = TRUE)

############################################################
## 3. 读取并整理 pancreas T1
############################################################
pancreas_raw <- fread("pancreasT1snp_added.tsv.gz", header = TRUE)

pancreas_T1 <- pancreas_raw %>%
  rename(
    rsids = SNP,
    chr = CHR,
    pos = BP,
    effect_allele.outcome = A2,
    other_allele.outcome = A1,
    beta.outcome = BETA,
    se.outcome = SE,
    pval.outcome = P
  ) %>%
  mutate(
    outcome = "pancreas_T1",
    id.outcome = "pancreas_T1",
    varbeta.outcome = se.outcome^2
  ) %>%
  filter(!is.na(rsids)) %>%
  arrange(rsids, pval.outcome) %>%
  distinct(rsids, .keep_all = TRUE)

############################################################
## 4. 提取代谢物ID
############################################################
get_metab_id <- function(x) {
  id <- basename(x)
  id <- sub("_buildGRCh38.tsv.gz$", "", id)
  id <- sub("_buildGRCh38.tsv.gz$", "", id)
  id
}

############################################################
## 5. 单个代谢物 × 单个结局：共定位 + 返回作图数据
############################################################
run_coloc_metab_outcome <- function(metab_file,
                                    outcome_gwas,
                                    outcome_name,
                                    N_metab = 8299,
                                    N_outcome = 36516,
                                    window = 1000000) {
  
  message("Running: ", metab_file, " vs ", outcome_name)
  
  metab_id <- get_metab_id(metab_file)
  
  metab_gwas <- tryCatch(
    fread(metab_file, header = TRUE),
    error = function(e) return(NULL)
  )
  
  if (is.null(metab_gwas)) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        metabolite_file = metab_file,
        outcome = outcome_name,
        lead_snp = NA,
        lead_chr = NA,
        lead_pos = NA,
        nsnp = NA,
        PP.H0 = NA,
        PP.H1 = NA,
        PP.H2 = NA,
        PP.H3 = NA,
        PP.H4 = NA,
        status = "file read failed"
      ),
      input = NULL
    ))
  }
  
  lead_variant <- metab_gwas %>%
    filter(
      !is.na(variant_id),
      effect_allele %in% c("A", "T", "C", "G"),
      other_allele %in% c("A", "T", "C", "G")
    ) %>%
    arrange(p_value) %>%
    slice(1)
  
  if (nrow(lead_variant) == 0) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        metabolite_file = metab_file,
        outcome = outcome_name,
        lead_snp = NA,
        lead_chr = NA,
        lead_pos = NA,
        nsnp = NA,
        PP.H0 = NA,
        PP.H1 = NA,
        PP.H2 = NA,
        PP.H3 = NA,
        PP.H4 = NA,
        status = "No valid lead SNP"
      ),
      input = NULL
    ))
  }
  
  lead_chr <- lead_variant$chromosome[1]
  lead_pos <- lead_variant$base_pair_location[1]
  lead_snp <- lead_variant$variant_id[1]
  
  metab_region <- metab_gwas %>%
    mutate(rsids = variant_id) %>%
    filter(
      !is.na(rsids),
      chromosome == lead_chr,
      base_pair_location > lead_pos - window,
      base_pair_location < lead_pos + window,
      effect_allele %in% c("A", "T", "C", "G"),
      other_allele %in% c("A", "T", "C", "G")
    ) %>%
    mutate(
      beta.metab = beta,
      se.metab = standard_error,
      varbeta.metab = standard_error^2,
      pos.metab = base_pair_location,
      maf = effect_allele_frequency,
      pval.metab = p_value
    ) %>%
    na.omit() %>%
    arrange(rsids, pval.metab) %>%
    distinct(rsids, .keep_all = TRUE)
  
  if (nrow(metab_region) == 0) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        metabolite_file = metab_file,
        outcome = outcome_name,
        lead_snp = lead_snp,
        lead_chr = lead_chr,
        lead_pos = lead_pos,
        nsnp = 0,
        PP.H0 = NA,
        PP.H1 = NA,
        PP.H2 = NA,
        PP.H3 = NA,
        PP.H4 = NA,
        status = "No SNPs in metab region"
      ),
      input = NULL
    ))
  }
  
  input <- merge(
    metab_region,
    outcome_gwas,
    by = "rsids",
    all = FALSE
  ) %>%
    na.omit() %>%
    arrange(rsids, pval.metab, pval.outcome) %>%
    distinct(rsids, .keep_all = TRUE)
  
  nsnp_shared <- nrow(input)
  
  if (nsnp_shared < 50) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        metabolite_file = metab_file,
        outcome = outcome_name,
        lead_snp = lead_snp,
        lead_chr = lead_chr,
        lead_pos = lead_pos,
        nsnp = nsnp_shared,
        PP.H0 = NA,
        PP.H1 = NA,
        PP.H2 = NA,
        PP.H3 = NA,
        PP.H4 = NA,
        status = "Too few shared SNPs"
      ),
      input = input
    ))
  }
  
  pos_mismatch <- sum(input$pos.metab != input$pos, na.rm = TRUE)
  
  res <- tryCatch({
    coloc.abf(
      dataset1 = list(
        snp = input$rsids,
        position = input$pos.metab,
        beta = input$beta.metab,
        varbeta = input$varbeta.metab,
        type = "quant",
        N = N_metab,
        sdY = 1
      ),
      dataset2 = list(
        snp = input$rsids,
        position = input$pos.metab,
        beta = input$beta.outcome,
        varbeta = input$varbeta.outcome,
        type = "quant",
        N = N_outcome,
        sdY = 1
      ),
      MAF = input$maf
    )
  }, error = function(e) {
    return(NULL)
  })
  
  if (is.null(res)) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        metabolite_file = metab_file,
        outcome = outcome_name,
        lead_snp = lead_snp,
        lead_chr = lead_chr,
        lead_pos = lead_pos,
        nsnp = nsnp_shared,
        PP.H0 = NA,
        PP.H1 = NA,
        PP.H2 = NA,
        PP.H3 = NA,
        PP.H4 = NA,
        status = "coloc failed"
      ),
      input = input
    ))
  }
  
  s <- res$summary
  
  list(
    summary = data.frame(
      metabolite_id = metab_id,
      metabolite_file = metab_file,
      outcome = outcome_name,
      lead_snp = lead_snp,
      lead_chr = lead_chr,
      lead_pos = lead_pos,
      nsnp = nsnp_shared,
      PP.H0 = unname(s["PP.H0.abf"]),
      PP.H1 = unname(s["PP.H1.abf"]),
      PP.H2 = unname(s["PP.H2.abf"]),
      PP.H3 = unname(s["PP.H3.abf"]),
      PP.H4 = unname(s["PP.H4.abf"]),
      status = paste0("OK; pos_mismatch=", pos_mismatch)
    ),
    input = input
  )
}

############################################################
## 6. 单独导出每一张 locuscompare 图
############################################################
save_locuscompare_single_pdf <- function(res, outdir = "locuscompare_single_pdfs", population = "EUR") {
  
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  
  sum_df <- res$summary
  input <- res$input
  
  if (is.null(input) || nrow(input) < 50) {
    return(NULL)
  }
  
  ## 只导出成功结果；若你想把所有有图的数据都导出，删掉这句
  if (!grepl("^OK", sum_df$status[1])) {
    return(NULL)
  }
  
  metab_fn <- input[, c("rsids", "pval.metab")]
  colnames(metab_fn) <- c("rsid", "pval")
  
  outcome_fn <- input[, c("rsids", "pval.outcome")]
  colnames(outcome_fn) <- c("rsid", "pval")
  
  file_name <- paste0(
    "locuscompare_",
    sum_df$metabolite_id[1], "_",
    sum_df$outcome[1],
    ".pdf"
  )
  
  file_path <- file.path(outdir, file_name)
  
  pdf(file_path, width = 8, height = 8)
  
  try({
    p <- locuscompare(
      in_fn1 = metab_fn,
      in_fn2 = outcome_fn,
      title1 = paste0(sum_df$metabolite_id[1], " metabolite GWAS"),
      title2 = sum_df$outcome[1],
      population = population
    )
    print(p)
  }, silent = TRUE)
  
  dev.off()
  
  return(file_path)
}

############################################################
## 7. 分别跑 liver 和 pancreas
############################################################
liver_results <- lapply(
  metab_files_liver,
  function(mf) run_coloc_metab_outcome(
    metab_file = mf,
    outcome_gwas = liver_T1,
    outcome_name = "liver_T1",
    N_metab = 8299,
    N_outcome = 36516,
    window = 1000000
  )
)

pancreas_results <- lapply(
  metab_files_pancreas,
  function(mf) run_coloc_metab_outcome(
    metab_file = mf,
    outcome_gwas = pancreas_T1,
    outcome_name = "pancreas_T1",
    N_metab = 8299,
    N_outcome = 36516,
    window = 1000000
  )
)

############################################################
## 8. 汇总结果表
############################################################
liver_summary <- bind_rows(lapply(liver_results, function(x) x$summary)) %>%
  arrange(desc(PP.H4))
write.csv(liver_summary, "coloc_liverT1_summary.csv", row.names = FALSE)

pancreas_summary <- bind_rows(lapply(pancreas_results, function(x) x$summary)) %>%
  arrange(desc(PP.H4))
write.csv(pancreas_summary, "coloc_pancreasT1_summary.csv", row.names = FALSE)

############################################################
## 9. 每张图单独输出一个 PDF
############################################################
all_results <- c(liver_results, pancreas_results)

pdf_files <- lapply(
  all_results,
  function(x) save_locuscompare_single_pdf(
    res = x,
    outdir = "locuscompare_single_pdfs",
    population = "EUR"
  )
)

pdf_files <- unlist(pdf_files)
pdf_files <- pdf_files[!is.na(pdf_files)]

print(pdf_files)
