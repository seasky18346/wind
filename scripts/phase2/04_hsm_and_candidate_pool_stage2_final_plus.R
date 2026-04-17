# =========================================================
# 04_HSM_and_CandidatePool_Stage2_FINAL_PLUS.R
# 功能：最终模型 + HSM + Binary Suitable Area + Strict Candidate Pool + 图件输出
# =========================================================

pkg_needed <- c("terra", "sf", "dplyr", "maxnet", "ggplot2")
pkg_new <- pkg_needed[!(pkg_needed %in% installed.packages()[, "Package"])]
if (length(pkg_new) > 0) install.packages(pkg_new)

library(terra)
library(sf)
library(dplyr)
library(maxnet)
library(ggplot2)

out_dir  <- "D:/Achongzhi/2/stage2_final"
dir_data <- file.path(out_dir, "01_data")
dir_tab  <- file.path(out_dir, "02_tables")
dir_fig  <- file.path(out_dir, "03_figures")
dir_mod  <- file.path(out_dir, "04_models")
dir_vec  <- file.path(out_dir, "05_vectors")

env_sel  <- rast(file.path(dir_data, "env_stack_selected.tif"))
pres_tbl <- read.csv(file.path(dir_tab, "presence_with_env_and_folds.csv"))
bg_tbl   <- read.csv(file.path(dir_tab, "background_with_env_and_folds.csv"))
best_par <- read.csv(file.path(dir_tab, "best_parameters.csv"))

env_names <- names(env_sel)

final_data <- rbind(
  data.frame(pa = 1, pres_tbl |> dplyr::select(all_of(env_names))),
  data.frame(pa = 0, bg_tbl   |> dplyr::select(all_of(env_names)))
) |> na.omit()

best_fc <- best_par$fc[1]
best_rm <- best_par$rm[1]
binary_threshold <- best_par$mean_threshold[1]

final_formula <- maxnet.formula(
  p = final_data$pa,
  data = final_data[, -1],
  classes = tolower(best_fc)
)

final_model <- maxnet(
  p = final_data$pa,
  data = final_data[, -1],
  f = final_formula,
  regmult = best_rm
)

saveRDS(final_model, file.path(dir_mod, "final_maxnet_model.rds"))

# HSM
hsm <- predict(
  env_sel,
  final_model,
  type = "cloglog",
  na.rm = TRUE,
  filename = file.path(dir_data, "HSM.tif"),
  overwrite = TRUE
)
names(hsm) <- "HSM"

# Binary suitable area
binary_suitable <- hsm >= binary_threshold
names(binary_suitable) <- "BinarySuitable"

writeRaster(
  binary_suitable,
  file.path(dir_data, "Binary_Suitable_Area.tif"),
  overwrite = TRUE
)

binary_poly <- as.polygons(binary_suitable, dissolve = TRUE, values = TRUE)
binary_sf <- st_as_sf(binary_poly)

value_col_bin <- names(binary_sf)[1]
binary_sf <- binary_sf[binary_sf[[value_col_bin]] == 1, ]

if (nrow(binary_sf) > 0) {
  binary_sf <- st_make_valid(binary_sf)
  binary_sf$area_m2 <- st_area(binary_sf)
  binary_sf$area_km2 <- as.numeric(binary_sf$area_m2) / 1e6
  
  st_write(
    binary_sf,
    file.path(dir_vec, "Binary_Suitable_Area.gpkg"),
    delete_layer = TRUE,
    quiet = TRUE
  )
  
  write.csv(
    st_drop_geometry(binary_sf),
    file.path(dir_tab, "binary_suitable_area_polygons.csv"),
    row.names = FALSE
  )
}

# Strict candidate pool
strict_threshold <- max(0.6, binary_threshold)
min_patch_area_km2 <- 10

candidate_pool <- hsm >= strict_threshold
names(candidate_pool) <- "CandidatePoolStrict"

writeRaster(
  candidate_pool,
  file.path(dir_data, "Candidate_Pool_Strict.tif"),
  overwrite = TRUE
)

cand_poly <- as.polygons(candidate_pool, dissolve = TRUE, values = TRUE)
cand_sf <- st_as_sf(cand_poly)

value_col <- names(cand_sf)[1]
cand_sf <- cand_sf[cand_sf[[value_col]] == 1, ]

if (nrow(cand_sf) > 0) {
  cand_sf <- st_make_valid(cand_sf)
  cand_sf <- st_cast(cand_sf, "POLYGON", warn = FALSE)
  cand_sf$area_m2 <- st_area(cand_sf)
  cand_sf$area_km2 <- as.numeric(cand_sf$area_m2) / 1e6
  cand_sf <- cand_sf[cand_sf$area_km2 >= min_patch_area_km2, ]
  
  if (nrow(cand_sf) > 0) {
    cand_sf$Patch_ID <- seq_len(nrow(cand_sf))
    
    st_write(
      cand_sf,
      file.path(dir_vec, "Candidate_Pool_Strict.gpkg"),
      delete_layer = TRUE,
      quiet = TRUE
    )
    
    write.csv(
      st_drop_geometry(cand_sf),
      file.path(dir_tab, "candidate_pool_strict_polygons.csv"),
      row.names = FALSE
    )
    
    cand_summary <- cand_sf |>
      st_drop_geometry() |>
      summarise(
        n_patches = n(),
        total_area_km2 = sum(area_km2, na.rm = TRUE),
        mean_area_km2 = mean(area_km2, na.rm = TRUE),
        median_area_km2 = median(area_km2, na.rm = TRUE),
        max_area_km2 = max(area_km2, na.rm = TRUE)
      )
    
    write.csv(cand_summary, file.path(dir_tab, "candidate_pool_summary.csv"), row.names = FALSE)
  }
}

# 参数表
summary_df <- data.frame(
  best_fc = best_fc,
  best_rm = best_rm,
  binary_threshold = binary_threshold,
  strict_threshold = strict_threshold,
  min_patch_area_km2 = min_patch_area_km2
)

write.csv(
  summary_df,
  file.path(dir_tab, "stage2_parameters_and_thresholds.csv"),
  row.names = FALSE
)

# 图件输出
png(file.path(dir_fig, "Fig_3_HSM_map.png"), width = 1800, height = 1400, res = 220)
plot(hsm, main = "Habitat Suitability Model (HSM)")
dev.off()

png(file.path(dir_fig, "Fig_4_Binary_Suitable_Area.png"), width = 1800, height = 1400, res = 220)
plot(binary_suitable, main = "Binary Suitable Area")
dev.off()

png(file.path(dir_fig, "Fig_5_Candidate_Pool_Strict.png"), width = 1800, height = 1400, res = 220)
plot(candidate_pool, main = "Strict Candidate Pool")
dev.off()

# HSM 分布直方图
hsm_vals <- values(hsm, na.rm = TRUE)
png(file.path(dir_fig, "Fig_S6_HSM_histogram.png"), width = 1600, height = 1200, res = 220)
hist(hsm_vals, breaks = 50, col = "grey70", border = "white",
     main = "Distribution of HSM values", xlab = "HSM")
abline(v = binary_threshold, col = "red", lwd = 2, lty = 2)
abline(v = strict_threshold, col = "blue", lwd = 2, lty = 2)
legend("topright",
       legend = c("Binary threshold", "Strict threshold"),
       col = c("red", "blue"), lty = 2, lwd = 2, bty = "n")
dev.off()

cat("
====================================
")
cat("04 完成：阶段二最终模型、候选踏脚石池与图件输出完成。
")
cat("主要输出：
")
cat("- 01_data/HSM.tif
")
cat("- 01_data/Binary_Suitable_Area.tif
")
cat("- 01_data/Candidate_Pool_Strict.tif
")
cat("- 05_vectors/Binary_Suitable_Area.gpkg
")
cat("- 05_vectors/Candidate_Pool_Strict.gpkg
")
cat("- 02_tables/*.csv
")
cat("- 03_figures/*.png
")
cat("注意：本阶段不生成 Natural_Resistance.tif
")
cat("====================================
")
