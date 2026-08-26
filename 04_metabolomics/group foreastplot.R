library(readxl)
ECM1_met <- read_xlsx('ECM1代谢物IVW方法.xlsx')
head(ECM1_met)

library(dplyr)
library(stringr)
library(ggplot2)
library(forcats)
library(scales)
library(grid)

#=======================
# 1. 数据整理
#=======================
plot_dat <- ECM1_met %>%
  mutate(
    lower = b - 1.96 * se,
    upper = b + 1.96 * se
  ) %>%
  mutate(
    metabolite_class = case_when(
      outcome %in% c(
        "1-(1-enyl-palmitoyl)-2-arachidonoyl-GPC levels",
        "1-arachidonoyl-GPC levels",
        "1-arachidonoyl-GPE (20:4n6) levels",
        "1-linoleoyl-2-arachidonoyl-GPC (18:2/20:4n6) levels",
        "1-myristoyl-2-arachidonoyl-GPC (14:0/20:4) levels",
        "1-palmitoyl-2-arachidonoyl-gpc (16:0/20:4n6) levels",
        "1-stearoyl-2-arachidonoyl-gpc (18:0/20:4) levels"
      ) ~ "Arachidonoyl phospholipids",
      
      outcome %in% c(
        "1-palmitoyl-2-linoleoyl-GPC levels"
      ) ~ "Other phospholipids",
      
      outcome %in% c(
        "Linoleoyl-arachidonoyl-glycerol levels",
        "Oleoyl-linoleoyl-glycerol (18:1 to 18:2) [2] to linoleoyl-arachidonoyl-glycerol (18:2 to 20:4) [2] ratio"
      ) ~ "Arachidonoyl glycerol-related lipids",
      
      outcome %in% c(
        "Deoxycholic acid 12-sulfate levels",
        "Taurocholenate sulfate levels"
      ) ~ "Bile acid-related metabolites",
      
      outcome %in% c(
        "glycine measurement",
        "Glycine to phosphate ratio"
      ) ~ "Glycine-related traits",
      
      TRUE ~ "Other"
    )
  ) %>%
  mutate(
    metabolite_label = outcome,
    metabolite_label = str_replace_all(metabolite_label, " levels", ""),
    metabolite_label = str_replace_all(metabolite_label, " measurement", ""),
    metabolite_label = str_replace_all(metabolite_label, "gpc", "GPC"),
    metabolite_label = str_replace_all(metabolite_label, "Glycine to phosphate ratio", "Glycine / phosphate ratio"),
    metabolite_label = str_replace_all(
      metabolite_label,
      "1-linoleoyl-2-arachidonoyl-GPC \\(18:2/20:4n6\\)",
      "1-linoleoyl-2-arachidonoyl-GPC"
    ),
    metabolite_label = str_replace_all(
      metabolite_label,
      "1-palmitoyl-2-arachidonoyl-GPC \\(16:0/20:4n6\\)",
      "1-palmitoyl-2-arachidonoyl-GPC"
    ),
    metabolite_label = str_replace_all(
      metabolite_label,
      "1-stearoyl-2-arachidonoyl-GPC \\(18:0/20:4\\)",
      "1-stearoyl-2-arachidonoyl-GPC"
    ),
    metabolite_label = str_replace_all(
      metabolite_label,
      "1-myristoyl-2-arachidonoyl-GPC \\(14:0/20:4\\)",
      "1-myristoyl-2-arachidonoyl-GPC"
    ),
    metabolite_label = str_replace_all(
      metabolite_label,
      "1-arachidonoyl-GPE \\(20:4n6\\)",
      "1-arachidonoyl-GPE"
    ),
    metabolite_label = str_replace_all(
      metabolite_label,
      "Oleoyl-linoleoyl-glycerol \\(18:1 to 18:2\\) \\[2\\] to linoleoyl-arachidonoyl-glycerol \\(18:2 to 20:4\\) \\[2\\] ratio",
      "Oleoyl-linoleoyl-glycerol /\nlinoleoyl-arachidonoyl-glycerol ratio"
    )
  )

#========================
# 2. 设置分组顺序
#========================
plot_dat$metabolite_class <- factor(
  plot_dat$metabolite_class,
  levels = c(
    "Arachidonoyl phospholipids",
    "Other phospholipids",
    "Arachidonoyl glycerol-related lipids",
    "Bile acid-related metabolites",
    "Glycine-related traits",
    "Other"
  )
)

#========================
# 3. 显著性分层
#========================
bonf <- 0.05 / nrow(plot_dat)

plot_dat <- plot_dat %>%
  mutate(
    sig_group = case_when(
      pval < bonf ~ "Bonferroni-significant",
      pval < 0.05 ~ "Nominal-significance",
      TRUE ~ "Not-significant"
    )
  )

#========================
# 4. 组内排序
#========================
plot_dat <- plot_dat %>%
  arrange(metabolite_class, b) %>%
  mutate(
    metabolite_label = factor(metabolite_label, levels = rev(unique(metabolite_label))),
    sig_group = factor(
      sig_group,
      levels = c("Bonferroni-significant", "Nominal-significance", "Not-significant")
    )
  )

#========================
# 5. 横轴范围
#========================
xmax <- max(abs(c(plot_dat$lower, plot_dat$upper)))
xmax <- ceiling(xmax * 100) / 100
xlim_use <- c(-xmax - 0.01, xmax + 0.01)

#========================
# 6. 绘图
#========================
p <- ggplot(plot_dat, aes(x = b, y = metabolite_label)) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.4,
    colour = "grey35"
  ) +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper),
    height = 0.16,
    linewidth = 0.45,
    colour = "grey20"
  ) +
  geom_point(
    aes(fill = sig_group),
    size = 2.8,
    shape = 21,
    colour = "black",
    stroke = 0.35
  ) +
  facet_grid(
    metabolite_class ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_fill_manual(
    values = c(
      "Bonferroni-significant" = "#0072B2",
      "Nominal-significance" = "#E69F00",
      "Not-significant" = "#D9D9D9"
    ),
    labels = c(
      "Bonferroni-significant" = "Bonferroni significant",
      "Nominal-significance" = "Nominal significance",
      "Not-significant" = "Not significant"
    )
  ) +
  scale_x_continuous(
    limits = xlim_use,
    breaks = seq(-0.10, 0.10, by = 0.05)
  ) +
  labs(
    x = expression(beta~"(95% CI)"),
    y = NULL,
    fill = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_blank(),
    strip.background = element_rect(
      fill = "white",
      colour = "grey35",
      linewidth = 0.5
    ),
    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      size = 9.5,
      colour = "black"
    ),
    strip.placement = "outside",
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(
      linewidth = 0.3,
      colour = "grey88"
    ),
    axis.text.y = element_text(size = 8.8, colour = "black"),
    axis.text.x = element_text(size = 9, colour = "black"),
    axis.title.x = element_text(size = 10),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.text = element_text(size = 9),
    legend.key.size = unit(0.9, "lines"),
    panel.spacing.y = unit(0.35, "lines"),
    plot.margin = margin(8, 10, 8, 10)
  )

print(p)

#========================
# 7. 导出
#========================
ggsave("ECM1_metabolite_grouped_forestplot_thesis.pdf", p, width = 8.2, height = 7.2)
ggsave("ECM1_metabolite_grouped_forestplot_thesis.png", p, width = 8.2, height = 7.2, dpi = 600)
