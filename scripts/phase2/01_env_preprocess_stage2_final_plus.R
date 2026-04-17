# =========================================================
# 01_Env_Preprocess_Stage2_FINAL_PLUS.R
# 功能：阶段二环境变量预处理 + 相关性/VIF + 图件输出
# =========================================================

pkg_needed <- c("terra", "sf", "dplyr", "usdm", "ggplot2", "reshape2")
pkg_new <- pkg_needed[!(pkg_needed %in% installed.packages()[, "Package"])]
if (length(pkg_new) > 0) install.packages(pkg_new)

library(terra)
library(sf)
library(dplyr)
library(usdm)
library(ggplot2)
library(reshape2)

set.seed(123)

# -----------------------------
# 路径与目录
# -----------------------------
bio1_path       <- "D:/Achongzhi/2/CHELSA_bio01_1981-2010_V.2.1.tif"
bio4_path       <- "D:/Achongzhi/2/CHELSA_bio04_1981-2010_V.2.1.tif"
bio12_path      <- "D:/Achongzhi/2/CHELSA_bio12_1981-2010_V.2.1.tif"
bio15_path      <- "D:/Achongzhi/2/CHELSA_bio15_1981-2010_V.2.1.tif"
dem_path        <- "D:/Achongzhi/2/DEM_1km.tif"
ndvi_path       <- "D:/Achongzhi/2/Spring_Mean_NDVI_1km.tif"
ndwi_path       <- "D:/Achongzhi/2/Spring_Mean_NDWI_1km.tif"
worldcover_path <- "D:/Achongzhi/2/ESA_WorldCover_2021_1km_Final.tif"
jrc_water_path  <- "D:/Achongzhi/2/JRC_Water_Mask_1km.tif"
boundary_path   <- "D:/Achongzhi/boundary/yanjiuquyu.shp"

out_dir  <- "D:/Achongzhi/2/stage2_final"
dir_data <- file.path(out_dir, "01_data")
dir_tab  <- file.path(out_dir, "02_tables")
dir_fig  <- file.path(out_dir, "03_figures")
dir_mod  <- file.path(out_dir, "04_models")
dir_vec  <- file.path(out_dir, "05_vectors")

for (d in c(out_dir, dir_data, dir_tab, dir_fig, dir_mod, dir_vec)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

analysis_crs <- 'PROJCS["WNC_Flyway_LAEA",
    GEOGCS["GCS_WGS_1984",
        DATUM["D_WGS_1984",
            SPHEROID["WGS_1984",6378137,298.257223563]],
        PRIMEM["Greenwich",0],
        UNIT["Degree",0.0174532925199433]],
    PROJECTION["Lambert_Azimuthal_Equal_Area"],
    PARAMETER["latitude_of_origin",40.251439],
    PARAMETER["central_meridian",117.042485],
    PARAMETER["false_easting",0],
    PARAMETER["false_northing",0],
    UNIT["Meter",1]]'

# -----------------------------
# 边界
# -----------------------------
boundary <- st_read(boundary_path, quiet = TRUE) |>
  st_transform(crs = analysis_crs)
boundary_v <- vect(boundary)

# -----------------------------
# DEM 作为模板
# -----------------------------
dem <- rast(dem_path)

dem_proj <- project(dem, analysis_crs, method = "bilinear") |>
  crop(boundary_v) |>
  mask(boundary_v)
names(dem_proj) <- "dem"
template <- dem_proj

slope <- terrain(dem_proj, v = "slope", unit = "degrees", neighbors = 8)
names(slope) <- "slope"

project_to_template <- function(x, template, boundary_v, method = "bilinear") {
  y <- project(x, template, method = method)
  y <- crop(y, boundary_v)
  y <- mask(y, boundary_v)
  y
}

# -----------------------------
# 连续变量
# -----------------------------
bio1  <- rast(bio1_path)
bio4  <- rast(bio4_path)
bio12 <- rast(bio12_path)
bio15 <- rast(bio15_path)
ndvi  <- rast(ndvi_path)
ndwi  <- rast(ndwi_path)

bio1_p  <- project_to_template(bio1,  template, boundary_v, "bilinear"); names(bio1_p)  <- "bio1"
bio4_p  <- project_to_template(bio4,  template, boundary_v, "bilinear"); names(bio4_p)  <- "bio4"
bio12_p <- project_to_template(bio12, template, boundary_v, "bilinear"); names(bio12_p) <- "bio12"
bio15_p <- project_to_template(bio15, template, boundary_v, "bilinear"); names(bio15_p) <- "bio15"
ndvi_p  <- project_to_template(ndvi,  template, boundary_v, "bilinear"); names(ndvi_p)  <- "ndvi"
ndwi_p  <- project_to_template(ndwi,  template, boundary_v, "bilinear"); names(ndwi_p)  <- "ndwi"

# -----------------------------
# WorldCover（分类变量）
# -----------------------------
worldcover <- rast(worldcover_path)
worldcover_p <- project(worldcover, template, method = "near") |>
  crop(boundary_v) |>
  mask(boundary_v)
names(worldcover_p) <- "worldcover"

# -----------------------------
# JRC 水体 -> 距水体距离
# -----------------------------
jrc_water <- rast(jrc_water_path)

jrc_water_p <- project(jrc_water, template, method = "near") |>
  crop(boundary_v) |>
  mask(boundary_v)
names(jrc_water_p) <- "jrc_water"

jrc_water_bin <- classify(
  jrc_water_p,
  rcl = matrix(c(
    -Inf, 0.5, NA,
    0.5, Inf, 1
  ), ncol = 3, byrow = TRUE)
)

dist_water <- distance(jrc_water_bin)
dist_water <- dist_water / 1000
dist_water <- crop(dist_water, boundary_v) |>
  mask(boundary_v)
names(dist_water) <- "dist_water_km"

# -----------------------------
# 完整变量栈
# -----------------------------
env_stack_all <- c(
  bio1_p, bio4_p, bio12_p, bio15_p,
  dem_proj, slope, ndvi_p, ndwi_p,
  dist_water, worldcover_p
)

writeRaster(env_stack_all, file.path(dir_data, "env_stack_preprocessed.tif"), overwrite = TRUE)
writeRaster(dem_proj,       file.path(dir_data, "dem_projected.tif"), overwrite = TRUE)
writeRaster(slope,          file.path(dir_data, "slope_projected.tif"), overwrite = TRUE)
writeRaster(ndvi_p,         file.path(dir_data, "ndvi_projected.tif"), overwrite = TRUE)
writeRaster(ndwi_p,         file.path(dir_data, "ndwi_projected.tif"), overwrite = TRUE)
writeRaster(worldcover_p,   file.path(dir_data, "worldcover_projected.tif"), overwrite = TRUE)
writeRaster(jrc_water_p,    file.path(dir_data, "jrc_water_projected.tif"), overwrite = TRUE)
writeRaster(dist_water,     file.path(dir_data, "distance_to_water.tif"), overwrite = TRUE)

# -----------------------------
# 连续变量相关性诊断
# -----------------------------
env_cont <- c(
  bio1_p, bio4_p, bio12_p, bio15_p,
  dem_proj, slope, ndvi_p, ndwi_p, dist_water
)

cor_sample <- spatSample(
  env_cont,
  size = 10000,
  method = "random",
  na.rm = TRUE,
  as.df = TRUE
)

cor_sample <- cor_sample[, names(env_cont), drop = FALSE]

# 变量描述统计
summary_df <- data.frame(
  variable = names(cor_sample),
  mean = sapply(cor_sample, mean, na.rm = TRUE),
  sd = sapply(cor_sample, sd, na.rm = TRUE),
  min = sapply(cor_sample, min, na.rm = TRUE),
  max = sapply(cor_sample, max, na.rm = TRUE)
)
write.csv(summary_df, file.path(dir_tab, "continuous_variables_summary.csv"), row.names = FALSE)

cor_mat <- cor(cor_sample, method = "spearman", use = "complete.obs")
write.csv(cor_mat, file.path(dir_tab, "continuous_variables_spearman_correlation.csv"))

cor_threshold <- 0.7
cor_pairs <- which(abs(cor_mat) > cor_threshold & abs(cor_mat) < 1, arr.ind = TRUE)

if (nrow(cor_pairs) > 0) {
  cor_pairs_df <- data.frame(
    var1 = rownames(cor_mat)[cor_pairs[, 1]],
    var2 = colnames(cor_mat)[cor_pairs[, 2]],
    spearman_r = cor_mat[cor_pairs]
  ) |>
    filter(var1 < var2)
  write.csv(cor_pairs_df, file.path(dir_tab, "high_correlation_pairs.csv"), row.names = FALSE)
} else {
  write.csv(data.frame(), file.path(dir_tab, "high_correlation_pairs.csv"), row.names = FALSE)
}

# 相关性热图
cor_long <- melt(cor_mat)
p_cor <- ggplot(cor_long, aes(Var1, Var2, fill = value)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, limits = c(-1, 1)) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_blank()) +
  labs(fill = "Spearman r")
ggsave(file.path(dir_fig, "Fig_S2_correlation_heatmap.png"), p_cor, width = 8, height = 7, dpi = 300)

# -----------------------------
# VIF
# -----------------------------
vif_res <- vifstep(cor_sample, th = 5)
selected_cont_vars <- vif_res@results$Variables

write.csv(
  data.frame(selected_continuous_variables = selected_cont_vars),
  file.path(dir_tab, "selected_continuous_variables_vif.csv"),
  row.names = FALSE
)

env_sel <- c(env_cont[[selected_cont_vars]], worldcover_p)
writeRaster(env_sel, file.path(dir_data, "env_stack_selected.tif"), overwrite = TRUE)

write.csv(
  data.frame(selected_variables = names(env_sel)),
  file.path(dir_tab, "selected_variables.csv"),
  row.names = FALSE
)

# VIF 结果表
if (!is.null(vif_res@results)) {
  write.csv(vif_res@results, file.path(dir_tab, "vif_results_full.csv"), row.names = FALSE)
}

# -----------------------------
# 环境变量图（论文备图）
# -----------------------------
png(file.path(dir_fig, "Fig_S1_environment_layers_selected.png"), width = 2400, height = 1800, res = 220)
plot(env_sel)
dev.off()

png(file.path(dir_fig, "Fig_S1_environment_layers_all.png"), width = 2600, height = 2000, res = 220)
plot(env_stack_all)
dev.off()

cat("01 完成：环境预处理 + 相关性 + VIF + 图件输出完成。
")
cat("最终保留变量：", paste(names(env_sel), collapse = ", "), "
")
