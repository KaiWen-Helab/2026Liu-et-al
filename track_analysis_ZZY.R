if (requireNamespace("rstudioapi", quietly = TRUE)) {
  this_file <- rstudioapi::getActiveDocumentContext()$path
  if (nzchar(this_file)) {
    setwd(dirname(this_file))
  }
}

cat("Working directory:", getwd(), "\n")
library(Rtrack)

# 批量转换成raw.csv
library(readr)
library(dplyr)
library(purrr)
library(fs)

input_dir <- "."
output_dir <- "tracks_raw"

dir_create(output_dir)

find_col <- function(nms, patterns) {
  hits <- unique(unlist(lapply(patterns, function(p) {
    grep(p, nms, ignore.case = TRUE, value = TRUE)
  })))
  
  if (length(hits) == 0) {
    return(NA_character_)
  }
  
  hits[1]
}

convert_one_file <- function(file) {
  df <- read_csv(file, show_col_types = FALSE, name_repair = "minimal")
  
  # 清理列名里的空格和 BOM
  names(df) <- trimws(gsub("\ufeff", "", names(df)))
  
  time_col <- find_col(
    names(df),
    c("^Time \\(s\\)$", "^Time$")
  )
  
  x_col <- find_col(
    names(df),
    c("^Centre position X$", "^Center position X$", "^X$")
  )
  
  y_col <- find_col(
    names(df),
    c("^Centre position Y$", "^Center position Y$", "^Y$")
  )
  
  if (is.na(time_col) || is.na(x_col) || is.na(y_col)) {
    stop(
      "找不到需要的列。文件：", basename(file),
      "\n当前列名：", paste(names(df), collapse = ", ")
    )
  }
  
  out <- tibble(
    Time = as.numeric(df[[time_col]]),
    X = as.numeric(df[[x_col]]),
    Y = as.numeric(df[[y_col]])
  ) %>%
    filter(!is.na(Time), !is.na(X), !is.na(Y))
  
  if (any(diff(out$Time) < 0)) {
    warning("时间列不是递增的：", basename(file))
  }
  
  if (any(duplicated(out$Time))) {
    warning("时间列有重复值：", basename(file))
  }
  
  output_file <- path(
    output_dir,
    paste0(path_ext_remove(path_file(file)), "_raw.csv")
  )
  
  write_csv(out, output_file)
  
  tibble(
    input_file = basename(file),
    output_file = output_file,
    n_points = nrow(out),
    start_time = min(out$Time),
    end_time = max(out$Time),
    duplicated_time = sum(duplicated(out$Time))
  )
}

files <- dir_ls(input_dir, regexp = "\\.csv$")

log <- map_dfr(files, function(f) {
  tryCatch(
    convert_one_file(f),
    error = function(e) {
      tibble(
        input_file = basename(f),
        output_file = NA_character_,
        n_points = NA_integer_,
        start_time = NA_real_,
        end_time = NA_real_,
        duplicated_time = NA_integer_,
        error = conditionMessage(e)
      )
    }
  )
})

write_csv(log, path(output_dir, "conversion_log.csv"))

print(log)

identify_track_format("./tracks_raw/Ctrl-HET-20210716 - Test 136_raw.csv")
# ✔ This track seems to be in the format 'raw.csv'.
# [1] "raw.csv"
# 分析
experiment <- read_experiment(
  filename = "experiment.csv",
  format = "csv",
  project.dir = ".",
  data.dir = ".",
  interpolate = TRUE,
  threads = 1
)

plot_path(experiment$metrics[[144]])

# 正式分析图
dir.create("outputs", showWarnings = FALSE)
dir.create("outputs/plots", showWarnings = FALSE)
dir.create("outputs/qc_paths", showWarnings = FALSE)

# 先把每个 trial 的轨迹都画出来，确认没有坐标偏移、上下翻转、目标洞错误。
for (i in seq_along(experiment$metrics)) {
  file_name <- paste0("outputs/qc_paths/path_", i, ".pdf")
  
  pdf(file_name, width = 6, height = 6)
  try(plot_path(experiment$metrics[[i]]), silent = TRUE)
  dev.off()
}
# 保存成一个总 PDF
pdf("outputs/plots/01_all_paths_QC.pdf", width = 6, height = 6)

for (i in seq_along(experiment$metrics)) {
  try(plot_path(experiment$metrics[[i]]), silent = TRUE)
}
dev.off()

# 计算搜索策略
strategies <- call_strategy(experiment)
str(strategies, max.level = 2)
pdf("outputs/plots/02_search_strategy_by_group.pdf", width = 8, height = 5)

plot_strategies(
  strategies,
  experiment,
  factor = "Group",
  exclude.probe = FALSE,
  boundaries = NULL
)

dev.off()

# 统计图
results <- export_results(
  experiment,
  strategies = strategies
)
colnames(results)

grep("strategy|call|confidence", colnames(results), value = TRUE, ignore.case = TRUE)
# 找策略列
table(results$name)
library(ggplot2)
library(dplyr)
strategy_df <- results %>%
  mutate(
    Group = trimws(Group),
    Strategy_class = case_when(
      name %in% c("direct path", "corrected path", "directed search") ~ "spatial",
      name %in% c("erratic search", "random", "passive") ~ "non-spatial",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Strategy_class))

table(strategy_df$name, strategy_df$Strategy_class)
table(strategy_df$Group, strategy_df$Strategy_class)

if ("Probe" %in% colnames(strategy_df)) {
  strategy_df <- strategy_df %>%
    filter(is.na(Probe) | Probe == FALSE)
}
p_to_star <- function(p) {
  dplyr::case_when(
    p < 0.0001 ~ "****",
    p < 0.001  ~ "***",
    p < 0.01   ~ "**",
    p < 0.05   ~ "*",
    TRUE       ~ ""
  )
}

make_or_contrast <- function(df, group_a, group_b, contrast_label) {
  
  tmp <- df %>%
    filter(Group %in% c(group_a, group_b)) %>%
    mutate(
      Group = factor(Group, levels = c(group_a, group_b)),
      Strategy_class = factor(
        Strategy_class,
        levels = c("spatial", "non-spatial")
      )
    )
  
  count_tab <- table(tmp$Group, tmp$Strategy_class)
  
  # 如果某一类完全没有，补齐列
  if (!"spatial" %in% colnames(count_tab)) {
    count_tab <- cbind(count_tab, spatial = 0)
  }
  if (!"non-spatial" %in% colnames(count_tab)) {
    count_tab <- cbind(count_tab, `non-spatial` = 0)
  }
  
  count_tab <- count_tab[, c("spatial", "non-spatial")]
  
  # 防止 0 导致 OR 为 Inf
  count_tab_safe <- count_tab
  if (any(count_tab_safe == 0)) {
    count_tab_safe <- count_tab_safe + 0.5
  }
  
  a_spatial <- count_tab_safe[group_a, "spatial"]
  a_non     <- count_tab_safe[group_a, "non-spatial"]
  b_spatial <- count_tab_safe[group_b, "spatial"]
  b_non     <- count_tab_safe[group_b, "non-spatial"]
  
  OR_spatial <- (a_spatial / a_non) / (b_spatial / b_non)
  OR_nonspatial <- 1 / OR_spatial
  
  fisher_res <- fisher.test(count_tab)
  p_value <- fisher_res$p.value
  star_label <- p_to_star(p_value)
  
  prop_tab <- prop.table(count_tab, margin = 1)
  
  spatial_change <- (
    prop_tab[group_a, "spatial"] -
      prop_tab[group_b, "spatial"]
  ) * 100
  
  nonspatial_change <- (
    prop_tab[group_a, "non-spatial"] -
      prop_tab[group_b, "non-spatial"]
  ) * 100
  
  tibble(
    Contrast = rep(contrast_label, 2),
    Strategy_class = factor(
      c("spatial", "non-spatial"),
      levels = c("non-spatial", "spatial")
    ),
    percent_change = c(spatial_change, nonspatial_change),
    OR = c(OR_spatial, OR_nonspatial),
    p_value = rep(p_value, 2),
    star = c(star_label, "")
  )
}
contrast_df <- make_or_contrast(
  df = strategy_df,
  group_a = "HET",
  group_b = "Ctrl",
  contrast_label = "HET vs Ctrl"
)

contrast_df

# 生成右上角 p 值标注
# p_or <- ggplot(
#   contrast_df,
#   aes(
#     x = percent_change,
#     y = Strategy_class,
#     fill = Strategy_class
#   )
# ) +
#   geom_vline(xintercept = 0, linewidth = 0.7) +
#   geom_col(
#     width = 0.55,
#     color = "black"
#   ) +
#   geom_text(
#     aes(
#       label = paste0("OR = ", round(OR, 2)),
#       x = ifelse(percent_change >= 0, percent_change + 8, percent_change - 8),
#       hjust = ifelse(percent_change >= 0, 0, 1)
#     ),
#     size = 4
#   ) +
#   geom_text(
#     aes(
#       label = star,
#       x = percent_change / 2
#     ),
#     color = "white",
#     fontface = "bold",
#     size = 5
#   ) +
#   facet_wrap(~ Contrast, ncol = 1) +
#   scale_fill_manual(
#     values = c(
#       "non-spatial" = "#F2D21B",
#       "spatial" = "#4CAF50"
#     )
#   ) +
#   scale_x_continuous(
#     limits = c(-100, 100),
#     breaks = seq(-100, 100, 50)
#   ) +
#   theme_classic(base_size = 14) +
#   theme(
#     strip.background = element_rect(fill = "white", color = "black"),
#     strip.text = element_text(face = "bold"),
#     legend.position = "bottom"
#   ) +
#   labs(
#     x = "% change in strategies during learning phase",
#     y = NULL,
#     fill = NULL
#   )
p_label_df <- contrast_df %>%
  distinct(Contrast, p_value) %>%
  mutate(
    p_label = paste0("p = ", signif(p_value, 2)),
    x = 95,                  # 控制左右位置
    y = "spatial"            # 放在上面那一行附近
  )

p_or <- ggplot(
  contrast_df,
  aes(
    x = percent_change,
    y = Strategy_class,
    fill = Strategy_class
  )
) +
  geom_vline(xintercept = 0, linewidth = 0.7) +
  geom_col(
    width = 0.55,
    color = "black"
  ) +
  geom_text(
    aes(
      label = paste0("OR = ", round(OR, 2)),
      x = ifelse(percent_change >= 0, percent_change + 8, percent_change - 8),
      hjust = ifelse(percent_change >= 0, 0, 1)
    ),
    size = 4,
    color = "black"
  ) +
  geom_text(
    data = p_label_df,
    aes(
      x = x,
      y = y,
      label = p_label
    ),
    inherit.aes = FALSE,
    hjust = 1,
    vjust = -1.2,
    size = 4.5,
    color = "black"
  ) +
  facet_wrap(~ Contrast, ncol = 1) +
  scale_fill_manual(
    values = c(
      "non-spatial" = "#F2D21B",
      "spatial" = "#4CAF50"
    )
  ) +
  scale_x_continuous(
    limits = c(-100, 100),
    breaks = seq(-100, 100, 50)
  ) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    
    # 隐藏左边 y 轴，但不改变柱子位置
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank()
  ) +
  labs(
    x = "% change in strategies during learning phase",
    y = NULL,
    fill = NULL
  )

p_or
ggsave(
  filename = "outputs/plots/HET_vs_Ctrl_strategy_OR_during_learning.pdf",
  plot = p_or,
  width = 5,
  height = 4,
  device = cairo_pdf
)
ggsave(
  filename = "outputs/plots/HET_vs_Ctrl_strategy_OR_during_learning.svg",
  plot = p_or,
  width = 5,
  height = 4
)
