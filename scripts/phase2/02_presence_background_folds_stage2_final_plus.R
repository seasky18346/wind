# =========================================================
# 02_Presence_Background_Folds_Stage2_FINAL_PLUS.R
# 功能：presence/background + 环境值提取 + 空间分块 + 图件输出
# =========================================================

pkg_needed <- c("terra", "sf", "dplyr", "blockCV", "ggplot2")
pkg_new <- pkg_needed[!(pkg_needed %in% installed.packages()[, "Package"])]
if (length(pkg_new) > 0) install.packages(pkg_new)

library(terra)
library(sf)
library(dplyr)
library(blockCV)
library(ggplot2)

set.seed(123)

out_dir  <- "D:/Achongzhi/2/stage2_final"
dir_data <- file.path(out_dir, "01_data")
dir_tab  <- file.path(out_dir, "02_tables")
dir_fig  <- file.path(out_dir, "03_figures")
dir_vec  <- file.path(out_dir, "05_vectors")

pres_csv_path <- "D:/Achongzhi/1/03_Stopover_Points.csv"
boundary_path <- "D:/Achongzhi/boundary/yanjiuquyu.shp"

pres_input_crs <- analysis_crs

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

env_sel <- rast(file.path(dir_data, "env_stack_selected.tif"))
template <- env_sel[[1]]

boundary <- st_read(boundary_path, quiet = TRUE) |>
  st_transform(crs = analysis_crs)
boundary_v <- vect(boundary)

pres_df <- read.csv(pres_csv_path, stringsAsFactors = FALSE)

if (!all(c("X", "Y") %in% names(pres_df))) {
  stop("03_Stopover_Points.csv 中必须包含 X 和 Y 列。")
}

pres_raw <- st_as_sf(
  pres_df,
  coords = c("X", "Y"),
  crs = pres_input_crs
) |>
  st_transform(crs = analysis_crs)

n_raw <- nrow(pres_raw)

inside_idx <- st_within(pres_raw, boundary, sparse = FALSE)[, 1]
pres <- pres_raw[inside_idx, ]
n_inside <- nrow(pres)

if (n_inside == 0) stop("presence 点与研究区无重叠。")

pres_ext <- terra::extract(env_sel, vect(pres)) |>
  as.data.frame() |>
  dplyr::select(-ID)

pres <- pres[complete.cases(pres_ext), ]
n_non_na <- nrow(pres)

if (n_non_na == 0) stop("presence 点全部落在 NA 像元。")

pres_xy <- st_coordinates(pres)
pres_cells <- terra::cellFromXY(template, pres_xy)
pres <- pres[!duplicated(pres_cells), ]
n_dedup <- nrow(pres)

if (n_dedup < 20) stop("去重后 presence 点过少。")

# 样点筛选日志
sample_log <- data.frame(
  step = c("raw_input", "inside_boundary", "non_na_env", "deduplicated_1km"),
  n_points = c(n_raw, n_inside, n_non_na, n_dedup)
)
write.csv(sample_log, file.path(dir_tab, "presence_filtering_log.csv"), row.names = FALSE)

pres$sample_id <- seq_len(nrow(pres))
pres_geom <- pres |> dplyr::select(sample_id)

st_write(
  pres_geom,
  file.path(dir_vec, "presence_deduplicated.gpkg"),
  delete_layer = TRUE,
  quiet = TRUE
)

# background
bg_points <- spatSample(
  mask(env_sel[[1]], boundary_v),
  size = 10000,
  method = "random",
  na.rm = TRUE,
  as.points = TRUE
)

bg_sf <- st_as_sf(bg_points)
st_crs(bg_sf) <- st_crs(boundary)
bg_sf$sample_id <- seq_len(nrow(bg_sf))
bg_geom <- bg_sf |> dplyr::select(sample_id)

pres_env <- terra::extract(env_sel, vect(pres_geom)) |>
  as.data.frame() |>
  dplyr::select(-ID)

bg_env <- terra::extract(env_sel, vect(bg_geom)) |>
  as.data.frame() |>
  dplyr::select(-ID)

pres_dat <- bind_cols(pres_geom, pres_env) |>
  filter(if_all(all_of(names(env_sel)), ~ !is.na(.))) |>
  mutate(pb = 1)

bg_dat <- bind_cols(bg_geom, bg_env) |>
  filter(if_all(all_of(names(env_sel)), ~ !is.na(.))) |>
  mutate(pb = 0)

if (nrow(pres_dat) < 20) stop("presence 点过少，无法稳定建模。")
if (nrow(bg_dat) < 100) stop("background 点过少，无法稳定建模。")

write.csv(
  data.frame(
    n_presence = nrow(pres_dat),
    n_background = nrow(bg_dat)
  ),
  file.path(dir_tab, "sample_size_summary.csv"),
  row.names = FALSE
)

# blockCV
pb_sf <- rbind(
  pres_dat[, c("sample_id", "pb")],
  bg_dat[, c("sample_id", "pb")]
)

r_for_sac <- env_sel[[setdiff(names(env_sel), "worldcover")]]

sac_obj <- cv_spatial_autocor(
  x = pb_sf,
  column = "pb",
  r = r_for_sac,
  num_sample = 3000,
  plot = FALSE,
  progress = FALSE
)

block_size <- tryCatch(median(sac_obj$range, na.rm = TRUE), error = function(e) NA_real_)
if (is.na(block_size) || !is.finite(block_size)) block_size <- 150000

write.csv(data.frame(block_size_m = block_size), file.path(dir_tab, "block_size_used.csv"), row.names = FALSE)

cv_obj <- cv_spatial(
  x = pb_sf,
  column = "pb",
  r = env_sel[[1]],
  k = 5,
  size = block_size,
  hexagon = TRUE,
  selection = "random",
  iteration = 100,
  progress = FALSE,
  plot = FALSE
)

png(file.path(dir_fig, "Fig_S3_spatial_blocks.png"), width = 1800, height = 1400, res = 220)
plot(cv_obj)
dev.off()

pb_sf$fold_id <- cv_obj$folds_ids

pres_fold_map <- pb_sf |>
  st_drop_geometry() |>
  filter(pb == 1) |>
  dplyr::select(sample_id, fold_id)

bg_fold_map <- pb_sf |>
  st_drop_geometry() |>
  filter(pb == 0) |>
  dplyr::select(sample_id, fold_id)

pres_dat <- left_join(pres_dat, pres_fold_map, by = "sample_id")
bg_dat   <- left_join(bg_dat, bg_fold_map, by = "sample_id")

if (any(is.na(pres_dat$fold_id))) stop("presence fold_id 存在 NA。")
if (any(is.na(bg_dat$fold_id))) stop("background fold_id 存在 NA。")

pres_tbl <- pres_dat |>
  st_drop_geometry() |>
  dplyr::select(pb, fold_id, all_of(names(env_sel)))

bg_tbl <- bg_dat |>
  st_drop_geometry() |>
  dplyr::select(pb, fold_id, all_of(names(env_sel)))

write.csv(pres_tbl, file.path(dir_tab, "presence_with_env_and_folds.csv"), row.names = FALSE)
write.csv(bg_tbl,   file.path(dir_tab, "background_with_env_and_folds.csv"), row.names = FALSE)

# 折别样本量
fold_summary <- bind_rows(
  pres_tbl |> mutate(type = "presence"),
  bg_tbl   |> mutate(type = "background")
) |>
  count(type, fold_id)

write.csv(fold_summary, file.path(dir_tab, "fold_sample_summary.csv"), row.names = FALSE)

# presence/background 分布图
pres_plot <- st_as_sf(pres_geom)
bg_plot   <- st_as_sf(bg_geom)

p_pb <- ggplot() +
  geom_sf(data = boundary, fill = NA, color = "black", linewidth = 0.4) +
  geom_sf(data = bg_plot, color = "grey70", size = 0.2, alpha = 0.35) +
  geom_sf(data = pres_plot, color = "#d7301f", size = 0.7, alpha = 0.9) +
  theme_minimal(base_size = 12) +
  labs(x = NULL, y = NULL)

ggsave(file.path(dir_fig, "Fig_2_presence_background_distribution.png"), p_pb,
       width = 8, height = 6, dpi = 300)

cat("02 完成：presence/background/folds 与图件输出完成。
")

