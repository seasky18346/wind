# =========================================================
# 03_Maxnet_Tuning_Stage2_FINAL_PLUS.R
# 功能：空间交叉验证调参 + 结果热图输出
# =========================================================

pkg_needed <- c("dplyr", "maxnet", "pROC", "ggplot2")
pkg_new <- pkg_needed[!(pkg_needed %in% installed.packages()[, "Package"])]
if (length(pkg_new) > 0) install.packages(pkg_new)

library(dplyr)
library(maxnet)
library(pROC)
library(ggplot2)

set.seed(123)

out_dir  <- "D:/Achongzhi/2/stage2_final"
dir_tab  <- file.path(out_dir, "02_tables")
dir_fig  <- file.path(out_dir, "03_figures")
dir_mod  <- file.path(out_dir, "04_models")

pres_tbl <- read.csv(file.path(dir_tab, "presence_with_env_and_folds.csv"))
bg_tbl   <- read.csv(file.path(dir_tab, "background_with_env_and_folds.csv"))

env_names <- setdiff(names(pres_tbl), c("pb", "fold_id"))

calc_auc_tss <- function(obs, pred, threshold_seq = seq(0, 1, by = 0.01)) {
  auc_val <- as.numeric(pROC::auc(obs, pred))
  
  tss_vals <- lapply(threshold_seq, function(th) {
    pred_pa <- ifelse(pred >= th, 1, 0)
    TP <- sum(pred_pa == 1 & obs == 1)
    TN <- sum(pred_pa == 0 & obs == 0)
    FP <- sum(pred_pa == 1 & obs == 0)
    FN <- sum(pred_pa == 0 & obs == 1)
    sens <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
    spec <- ifelse((TN + FP) == 0, NA, TN / (TN + FP))
    data.frame(threshold = th, TSS = sens + spec - 1)
  }) |> bind_rows()
  
  best <- tss_vals |>
    filter(TSS == max(TSS, na.rm = TRUE)) |>
    slice(1)
  
  list(
    auc = auc_val,
    tss = best$TSS[1],
    threshold = best$threshold[1]
  )
}

tune_grid <- expand.grid(
  fc = c("L", "LQ", "H", "LH", "LQH"),
  rm = c(0.5, 1, 1.5, 2, 3, 4),
  stringsAsFactors = FALSE
)

all_res <- list()

for (i in seq_len(nrow(tune_grid))) {
  fc_i <- tune_grid$fc[i]
  rm_i <- tune_grid$rm[i]
  
  fold_res <- list()
  
  for (fold in sort(unique(na.omit(pres_tbl$fold_id)))) {
    train_pres <- pres_tbl |>
      filter(fold_id != fold) |>
      dplyr::select(all_of(env_names)) |>
      na.omit()
    
    test_pres <- pres_tbl |>
      filter(fold_id == fold) |>
      dplyr::select(all_of(env_names)) |>
      na.omit()
    
    train_bg <- bg_tbl |>
      filter(fold_id != fold) |>
      dplyr::select(all_of(env_names)) |>
      na.omit()
    
    test_bg <- bg_tbl |>
      filter(fold_id == fold) |>
      dplyr::select(all_of(env_names)) |>
      na.omit()
    
    if (nrow(train_pres) == 0 || nrow(test_pres) == 0 ||
        nrow(train_bg) == 0 || nrow(test_bg) == 0) next
    
    train_data <- rbind(
      data.frame(pa = 1, train_pres),
      data.frame(pa = 0, train_bg)
    ) |> na.omit()
    
    test_data <- rbind(
      data.frame(pa = 1, test_pres),
      data.frame(pa = 0, test_bg)
    ) |> na.omit()
    
    if (nrow(train_data) == 0 || nrow(test_data) == 0) next
    
    mx_formula <- maxnet.formula(
      p = train_data$pa,
      data = train_data[, -1],
      classes = tolower(fc_i)
    )
    
    mx_model <- maxnet(
      p = train_data$pa,
      data = train_data[, -1],
      f = mx_formula,
      regmult = rm_i
    )
    
    pred <- predict(mx_model, newdata = test_data[, -1], type = "cloglog")
    met <- calc_auc_tss(test_data$pa, pred)
    
    fold_res[[length(fold_res) + 1]] <- data.frame(
      fc = fc_i,
      rm = rm_i,
      fold = fold,
      AUC = met$auc,
      TSS = met$tss,
      threshold = met$threshold
    )
  }
  
  fold_df <- bind_rows(fold_res)
  if (nrow(fold_df) == 0) next
  all_res[[length(all_res) + 1]] <- fold_df
}

cv_folds <- bind_rows(all_res)
write.csv(cv_folds, file.path(dir_tab, "spatialCV_fold_metrics.csv"), row.names = FALSE)

cv_summary <- cv_folds |>
  group_by(fc, rm) |>
  summarise(
    mean_AUC = mean(AUC, na.rm = TRUE),
    sd_AUC = sd(AUC, na.rm = TRUE),
    mean_TSS = mean(TSS, na.rm = TRUE),
    sd_TSS = sd(TSS, na.rm = TRUE),
    mean_threshold = mean(threshold, na.rm = TRUE),
    n_folds = n(),
    .groups = "drop"
  ) |>
  filter(n_folds >= 3) |>
  arrange(desc(mean_TSS), desc(mean_AUC), sd_TSS)

if (nrow(cv_summary) == 0) {
  stop("没有任何参数组合通过最少 folds 要求，请检查数据或分块结果。")
}

write.csv(cv_summary, file.path(dir_tab, "spatialCV_tuning_summary.csv"), row.names = FALSE)

best_par <- cv_summary |> slice(1)
write.csv(best_par, file.path(dir_tab, "best_parameters.csv"), row.names = FALSE)

# 热图：mean TSS
p_tss <- ggplot(cv_summary, aes(x = factor(rm), y = fc, fill = mean_TSS)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#f7fbff", high = "#08306b") +
  theme_minimal(base_size = 12) +
  labs(x = "Regularization multiplier", y = "Feature class", fill = "Mean TSS")
ggsave(file.path(dir_fig, "Fig_S4_tuning_heatmap_TSS.png"), p_tss,
       width = 7, height = 4.5, dpi = 300)

# 热图：mean AUC
p_auc <- ggplot(cv_summary, aes(x = factor(rm), y = fc, fill = mean_AUC)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#fff5f0", high = "#99000d") +
  theme_minimal(base_size = 12) +
  labs(x = "Regularization multiplier", y = "Feature class", fill = "Mean AUC")
ggsave(file.path(dir_fig, "Fig_S5_tuning_heatmap_AUC.png"), p_auc,
       width = 7, height = 4.5, dpi = 300)

cat("03 完成：空间CV调参与热图输出完成。
")
print(best_par)
