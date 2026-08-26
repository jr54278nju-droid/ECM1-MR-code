library(data.table)
library(dplyr)
library(coloc)
library(locuscomparer)
library(ggplot2)
library(ggrepel)

###########################################################
## 1. 只保留这 3 个代谢物
###########################################################
metab_files_liver <- c(
  "GCST90200685_buildGRCh38.tsv.gz",
  "GCST90200073_buildGRCh38.tsv.gz",
  "GCST90200692_buildGRCh38.tsv.gz"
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
## 3. 提取代谢物ID
############################################################
get_metab_id <- function(x) {
  id <- basename(x)
  id <- sub("_buildGRCh38.tsv.gz$", "", id)
  id
}

############################################################
## 4. 单个代谢物 × liver_T1：共定位 + 返回作图数据
############################################################
run_coloc_metab_outcome <- function(metab_file,
                                    outcome_gwas,
                                    outcome_name = "liver_T1",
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
  
  ## 找 lead SNP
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
## 5. 左侧散点图：只画 coloc 左图
############################################################
plot_coloc_left_only <- function(res, population = "EUR") {
  
  sum_df <- res$summary
  input <- res$input
  
  if (is.null(input) || nrow(input) < 2) {
    return(NULL)
  }
  
  lead_snp <- sum_df$lead_snp[1]
  
  plot_df <- input %>%
    transmute(
      rsid = rsids,
      x = -log10(pval.metab),
      y = -log10(pval.outcome)
    )
  
  ## 尝试获取与 lead SNP 的 LD 信息
  ld_df <- tryCatch({
    locuscomparer::retrieve_LD(
      snps = plot_df$rsid,
      population = population,
      snp = lead_snp
    )
  }, error = function(e) {
    NULL
  })
  
  ## 如果成功获取 LD，则合并 r2；否则全部设为 NA
  if (!is.null(ld_df)) {
    colnames(ld_df)[1:2] <- c("rsid", "r2")
    plot_df <- left_join(plot_df, ld_df[, c("rsid", "r2")], by = "rsid")
  } else {
    plot_df$r2 <- NA
  }
  
  ## 分组着色，仿 locuscompare 风格
  plot_df <- plot_df %>%
    mutate(
      r2_group = case_when(
        is.na(r2) ~ "NA",
        r2 < 0.2 ~ "<0.2",
        r2 < 0.4 ~ "0.2-0.4",
        r2 < 0.6 ~ "0.4-0.6",
        r2 < 0.8 ~ "0.6-0.8",
        TRUE ~ "0.8-1.0"
      )
    )
  
  lead_df <- plot_df %>% filter(rsid == lead_snp)
  
  p <- ggplot(plot_df, aes(x = x, y = y)) +
    geom_point(aes(fill = r2_group),
               shape = 21, color = "black", size = 2.6, stroke = 0.4) +
    scale_fill_manual(
      values = c(
        "<0.2" = "#253494",
        "0.2-0.4" = "#9ecae1",
        "0.4-0.6" = "#31a354",
        "0.6-0.8" = "#f0ad1e",
        "0.8-1.0" = "#ff2d2d",
        "NA" = "grey70"
      ),
      name = expression(r^2),
      breaks = c("<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0", "NA")
    ) +
    geom_point(
      data = lead_df,
      shape = 23, size = 4, fill = "#8e44ad", color = "black"
    ) +
    geom_text_repel(
      data = lead_df,
      aes(label = rsid),
      size = 5,
      fontface = "bold",
      box.padding = 0.35,
      point.padding = 0.3,
      segment.color = "black"
    ) +
    labs(
      x = paste0(sum_df$metabolite_id[1], " metabolite GWAS ", expression(-log[10](italic(p)))),
      y = paste0(sum_df$outcome[1], " ", expression(-log[10](italic(p))))
    ) +
    theme_classic(base_size = 16) +
    theme(
      axis.title = element_text(size = 18),
      axis.text = element_text(size = 14),
      legend.title = element_text(size = 15),
      legend.text = element_text(size = 13)
    )
  
  return(p)
}

############################################################
## 6. 运行 3 个代谢物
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

############################################################
## 7. 导出共定位结果表
############################################################
liver_summary <- bind_rows(lapply(liver_results, function(x) x$summary)) %>%
  arrange(desc(PP.H4))

write.csv(liver_summary, "coloc_liverT1_selected3_summary.csv", row.names = FALSE)

print(liver_summary)

############################################################
## 8. 每个代谢物单独导出一个“左图”PDF
############################################################
dir.create("coloc_left_only_pdfs", showWarnings = FALSE, recursive = TRUE)

for (res in liver_results) {
  
  sum_df <- res$summary
  
  if (is.null(res$input) || nrow(res$input) < 50) next
  if (!grepl("^OK", sum_df$status[1])) next
  
  p <- plot_coloc_left_only(res, population = "EUR")
  if (is.null(p)) next
  
  pdf_file <- file.path(
    "coloc_left_only_pdfs",
    paste0("leftonly_", sum_df$metabolite_id[1], "_", sum_df$outcome[1], ".pdf")
  )
  
  pdf(pdf_file, width = 6, height = 6)
  print(p)
  dev.off()
}






































































library(data.table)
library(dplyr)
library(coloc)
library(locuscomparer)
library(ggplot2)
library(ggrepel)

############################################################
## 1. 只保留这 3 个代谢物
############################################################
metab_files <- c(
  "GCST90200685_buildGRCh38.tsv.gz",
  "GCST90200073_buildGRCh38.tsv.gz",
  "GCST90200692_buildGRCh38.tsv.gz"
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
## 3. 提取代谢物ID
############################################################
get_metab_id <- function(x) {
  sub("_buildGRCh38.tsv.gz$", "", basename(x))
}

############################################################
## 4. 单个代谢物 × liver_T1：跑 coloc，并返回 input
############################################################
run_coloc_one <- function(metab_file,
                          outcome_gwas,
                          outcome_name = "liver_T1",
                          N_metab = 8299,
                          N_outcome = 36516,
                          window = 1000000) {
  
  metab_id <- get_metab_id(metab_file)
  metab_gwas <- fread(metab_file, header = TRUE)
  
  lead_variant <- metab_gwas %>%
    filter(
      !is.na(variant_id),
      effect_allele %in% c("A", "T", "C", "G"),
      other_allele %in% c("A", "T", "C", "G")
    ) %>%
    arrange(p_value) %>%
    slice(1)
  
  if (nrow(lead_variant) == 0) {
    return(list(summary = NULL, input = NULL))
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
  
  input <- merge(
    metab_region,
    outcome_gwas,
    by = "rsids",
    all = FALSE
  ) %>%
    na.omit() %>%
    arrange(rsids, pval.metab, pval.outcome) %>%
    distinct(rsids, .keep_all = TRUE)
  
  if (nrow(input) < 50) {
    return(list(
      summary = data.frame(
        metabolite_id = metab_id,
        lead_snp = lead_snp,
        outcome = outcome_name,
        PP.H4 = NA,
        status = "Too few shared SNPs"
      ),
      input = input
    ))
  }
  
  res <- coloc.abf(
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
  
  list(
    summary = data.frame(
      metabolite_id = metab_id,
      lead_snp = lead_snp,
      outcome = outcome_name,
      PP.H4 = unname(res$summary["PP.H4.abf"]),
      status = "OK"
    ),
    input = input
  )
}

############################################################
## 5. 画“locuscompare 风格”的左图
############################################################
plot_left_locuscompare_style <- function(res,
                                         ref_snp = NULL,
                                         population = "EUR",
                                         panel_label = NULL) {
  
  sum_df <- res$summary
  input <- res$input
  
  if (is.null(sum_df) || is.null(input) || nrow(input) < 2) {
    return(NULL)
  }
  
  ## 默认用 lead SNP 作为参考 SNP
  if (is.null(ref_snp)) {
    ref_snp <- sum_df$lead_snp[1]
  }
  
  plot_df <- input %>%
    transmute(
      rsid = rsids,
      x = -log10(pval.metab),
      y = -log10(pval.outcome)
    )
  
  ## 获取 LD
  ld_df <- tryCatch({
    locuscomparer::retrieve_LD(
      snps = plot_df$rsid,
      snp = ref_snp,
      population = population
    )
  }, error = function(e) NULL)
  
  if (!is.null(ld_df)) {
    colnames(ld_df)[1:2] <- c("rsid", "r2")
    plot_df <- left_join(plot_df, ld_df[, c("rsid", "r2")], by = "rsid")
  } else {
    plot_df$r2 <- NA_real_
  }
  
  plot_df <- plot_df %>%
    mutate(
      r2_group = case_when(
        is.na(r2) ~ "NA",
        r2 < 0.2 ~ "<0.2",
        r2 < 0.4 ~ "0.2-0.4",
        r2 < 0.6 ~ "0.4-0.6",
        r2 < 0.8 ~ "0.6-0.8",
        TRUE ~ "0.8-1.0"
      )
    )
  
  lead_df <- plot_df %>% filter(rsid == ref_snp)
  
  p <- ggplot(plot_df, aes(x = x, y = y)) +
    geom_point(
      aes(fill = r2_group),
      shape = 21, color = "black", size = 2.6, stroke = 0.35
    ) +
    scale_fill_manual(
      values = c(
        "<0.2" = "#253494",
        "0.2-0.4" = "#9ecae1",
        "0.4-0.6" = "#31a354",
        "0.6-0.8" = "#f0ad1e",
        "0.8-1.0" = "#ff2d2d",
        "NA" = "grey70"
      ),
      name = expression(r^2),
      breaks = c("<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0", "NA")
    ) +
    geom_point(
      data = lead_df,
      shape = 23, size = 4.2, fill = "#8e44ad", color = "black"
    ) +
    geom_text_repel(
      data = lead_df,
      aes(label = rsid),
      size = 5,
      fontface = "bold",
      box.padding = 0.35,
      point.padding = 0.3,
      segment.color = "black"
    ) +
    labs(
      x = bquote(.(sum_df$metabolite_id[1]) ~ "metabolite GWAS" ~ -log[10](italic(p))),
      y = bquote(.(sum_df$outcome[1]) ~ -log[10](italic(p)))
    ) +
    theme_classic(base_size = 16) +
    theme(
      axis.title = element_text(size = 18),
      axis.text = element_text(size = 14),
      legend.title = element_text(size = 15),
      legend.text = element_text(size = 13)
    )
  
  if (!is.null(panel_label)) {
    p <- p + annotate(
      "text", x = -Inf, y = Inf, label = panel_label,
      hjust = -0.4, vjust = 1.3, size = 8, fontface = "bold"
    )
  }
  
  p
}

############################################################
## 6. 跑 3 个代谢物
############################################################
results <- lapply(
  metab_files,
  function(mf) run_coloc_one(
    metab_file = mf,
    outcome_gwas = liver_T1,
    outcome_name = "liver_T1",
    N_metab = 8299,
    N_outcome = 36516,
    window = 1000000
  )
)

############################################################
## 7. 每张图单独导出一个 PDF
############################################################
dir.create("left_locuscompare_style_pdfs", showWarnings = FALSE, recursive = TRUE)

panel_labels <- c("A", "B", "C")

for (i in seq_along(results)) {
  res <- results[[i]]
  if (is.null(res$summary) || is.null(res$input)) next
  if (!grepl("^OK", res$summary$status[1])) next
  
  p <- plot_left_locuscompare_style(
    res = res,
    ref_snp = NULL,          ## 默认用各自 lead SNP；若你想统一用 rs174554，可改成 "rs174554"
    population = "EUR",
    panel_label = panel_labels[i]
  )
  
  if (is.null(p)) next
  
  out_file <- file.path(
    "left_locuscompare_style_pdfs",
    paste0("left_", res$summary$metabolite_id[1], "_liver_T1.pdf")
  )
  
  pdf(out_file, width = 6, height = 6)
  print(p)
  dev.off()
}
