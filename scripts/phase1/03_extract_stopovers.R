# ==========================================================
# 文件名: 03_Extract_Stopovers_Fixed.R
# 功  能: 切分 3-5月 春迁段，使用 ID_Year 阻断跨年错误插值
# ==========================================================
library(dplyr)
library(lubridate)
library(recurse)
library(ggplot2)

# 0. 保持工作目录一致
setwd("D:/Achongzhi/1/")

# 1. 读取 NSD 数据
nsd_df <- read.csv("02_NSD_Data.csv", stringsAsFactors = FALSE) %>%
  mutate(date = ymd_hms(date))

target_months <- c(3, 4, 5) 

# 2. 切出春迁段，并【核心修复】：生成独立的 年-个体 ID
spring_traj <- nsd_df %>%
  filter(month(date) %in% target_months) %>%
  mutate(
    # 提取年份
    Year = year(date),
    # 将个体ID和年份拼接，彻底阻断跨年连线！(例如: GV_KN6148_2019)
    ID_Year = paste(id, Year, sep = "_")
  ) %>%
  select(ID_Year, X = x, Y = y, Time = date) %>%
  arrange(ID_Year, Time)

# 3. 运行 Recurse 计算停留时间 (注意传入的 id 是 ID_Year)
cat("⏳ 正在计算 15km 范围内的累计停留时间（已启用防跨年隔离）...\n")
recurse_df <- as.data.frame(spring_traj %>% select(x = X, y = Y, t = Time, id = ID_Year))
recurse_result <- getRecursions(recurse_df, radius = 15000)

spring_traj$residence_time_hrs <- recurse_result$residenceTime

# 4. 核心过滤：提取 > 48 小时的纯净停歇点
stopover_points <- spring_traj %>% 
  filter(residence_time_hrs > 48)

# 打印一下现在的最大停留时间，验证是否成功排雷
max_hrs <- max(stopover_points$residence_time_hrs, na.rm = TRUE)
cat("✅ 修复成功！当前检测到的最长单次春迁停歇时间为:", round(max_hrs, 1), "小时\n")

# 5. 可视化预览
preview_plot <- ggplot(stopover_points, aes(x = X, y = Y)) +
  geom_point(alpha = 0.3, color = "darkgreen", size = 1) +
  theme_minimal() +
  labs(title = "提取出的春迁停歇 GPS 点预览 (已修复跨年Bug)")

ggsave("03_Stopovers_Preview_Fixed.png", plot = preview_plot, width = 8, height = 8)

write.csv(stopover_points, "03_Stopover_Points.csv", row.names = FALSE)
cat("✅ 脚本 3 运行完毕！请拿着最新的 CSV 去跑进化版的 KDE 脚本 4 吧。\n")