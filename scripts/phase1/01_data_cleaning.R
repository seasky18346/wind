# ==========================================================
# 文件名: 01_Data_Cleaning.R
# 功  能: 读取原始数据，执行 LAEA 投影转换，生物学极速过滤
# ==========================================================
library(dplyr)
library(lubridate)
library(sf)

# 0. 设置工作目录
setwd("D:/Achongzhi/1/")

# 1. 定义统一的 LAEA 投影字符串
# 中心点设在北京/渤海湾附近 (40.25N, 117.04E)，以最大程度减少迁徙廊道的几何形变
crs_laea <- "+proj=laea +lat_0=40.251439 +lon_0=117.042485 +datum=WGS84 +units=m +no_defs"

# 2. 读取原始数据
raw_data <- read.csv("D:/Achongzhi/1/1000 Cranes. Russia. Transbaikalia..csv", stringsAsFactors = FALSE)

# 3. 基础过滤与重投影
# 流程：过滤物种 -> 格式化时间 -> 空间化 (WGS84) -> 转换投影 (LAEA)
crane_sf <- raw_data %>%
  filter(individual.taxon.canonical.name == "Grus vipio") %>%
  select(ID = individual.local.identifier, 
         Time = timestamp, 
         Lon = location.long, 
         Lat = location.lat) %>%
  mutate(Time = ymd_hms(Time)) %>%
  filter(!is.na(Lon) & !is.na(Lat) & !is.na(Time)) %>%
  arrange(ID, Time) %>%
  # 声明原始坐标系为 WGS84
  st_as_sf(coords = c("Lon", "Lat"), crs = 4326) %>%
  # 统一转换为 LAEA 投影坐标系
  st_transform(crs = crs_laea)

# 4. 提取投影后的米制坐标 (X, Y)
crane_data <- crane_sf %>%
  st_drop_geometry() %>%
  mutate(
    X = st_coordinates(crane_sf)[, 1],
    Y = st_coordinates(crane_sf)[, 2]
  )

# 5. 生物学极速过滤 (剔除 > 120 km/h 的异常漂移点)
crane_clean <- crane_data %>%
  group_by(ID) %>%
  arrange(Time) %>%
  mutate(
    dt_hours = as.numeric(difftime(Time, lag(Time), units = "hours")),
    dist_km = sqrt((X - lag(X))^2 + (Y - lag(Y))^2) / 1000,
    speed_kmh = dist_km / dt_hours
  ) %>%
  ungroup() %>%
  # 过滤异常速度点
  filter(speed_kmh < 120 | is.na(speed_kmh)) %>%
  select(ID, X, Y, Time)

# 6. 导出清洗后的中间数据
write.csv(crane_clean, "01_Cleaned_Trajectory.csv", row.names = FALSE)

cat("✅ 脚本 1 运行完毕！\n")
cat("📍 已采用 LAEA 投影中心点：117.042485 E, 40.251439 N\n")
cat("📂 生成文件：D:/Achongzhi/1/01_Cleaned_Trajectory.csv\n")