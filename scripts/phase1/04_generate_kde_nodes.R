# ==========================================================
# 文件名: 04_Generate_KDE_Nodes_Global.R
# 功  能: 采用 LAEA 投影，生成种群级全局网络节点，解决堆叠与报错
# ==========================================================
library(dplyr)
library(sf)
library(adehabitatHR)

# 0. 设置工作目录
setwd("D:/Achongzhi/1/")

# 1. 定义统一的 LAEA 投影字符串 (需与脚本 01 保持绝对一致)
crs_laea <- "+proj=laea +lat_0=40.251439 +lon_0=117.042485 +datum=WGS84 +units=m +no_defs"

# 2. 读取 48h 过滤后的停歇点数据 (确保已跑完修复版的脚本 03)
stopover_points <- read.csv("03_Stopover_Points.csv", stringsAsFactors = FALSE)

# 添加全局统一标签，将所有年份/个体的点视为一个整体进行核密度估计
stopover_points$Pop_ID <- "Global_Population"

# 3. 生成空间点对象
# 使用你定义的 LAEA 投影参数
stopover_sp <- SpatialPointsDataFrame(
  coords = stopover_points[, c("X", "Y")], 
  data = stopover_points,
  proj4string = CRS(crs_laea) 
)

cat("⏳ 正在计算种群级(Population-level) KDE 核心区...\n")

# 4. 执行 KDE 计算
# h = 10000 (10km) 约束平滑半径，避免斑块过度膨胀
# grid = 1000 提高栅格分辨率，使边缘更平滑
kde_result <- kernelUD(stopover_sp[, "Pop_ID"], h = 10000, grid = 1000)

# 5. 提取 90% 核心利用区 (根据你的建议放宽至 90% 以获得更完整的源地范围)
kde_poly_sp <- getverticeshr(kde_result, percent = 90)
kde_sf <- st_as_sf(kde_poly_sp)

cat("⏳ 正在执行空间拓扑融合 (Dissolve)...\n")

# 6. 拓扑融合：将所有重叠、相交的“圆蛋”融合成连续的生态枢纽
# 这是解决“斑块堆叠”最客观、最彻底的办法
merged_sf <- st_union(kde_sf)

# 7. 拆分、计算面积并去噪
final_nodes <- st_cast(merged_sf, "POLYGON") %>%
  st_sf(geometry = .) %>%
  mutate(
    Node_ID = row_number(),
    # 计算实际投影面积 (平方公里)
    Area_km2 = as.numeric(st_area(.)) / 1000000 
  ) %>%
  # 剔除面积 < 1 平方公里的极微小噪点
  filter(Area_km2 >= 1) %>% 
  # 重新编号
  mutate(Node_ID = row_number()) %>% 
  select(Node_ID, Area_km2, geometry)

# 8. 导出最终可用 Shapefile
# 建议文件名加上 LAEA 标识以作区分
st_write(final_nodes, "04_Spring_Migration_Nodes_LAEA_Global.shp", delete_dsn = TRUE)

cat("🎯 阶段一收官！种群级节点已生成。\n")
cat("📍 投影系统：LAEA (Center: 117.04E, 40.25N)\n")
cat("📂 生成文件：D:/Achongzhi/1/04_Spring_Migration_Nodes_LAEA_Global.shp\n")