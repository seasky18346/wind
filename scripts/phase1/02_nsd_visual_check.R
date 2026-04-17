# ==========================================================
# 文件名: 02_NSD_Visual_Check.R
# 功  能: 计算 NSD 并输出高清折线图，供人工确认春迁时间窗口
# ==========================================================
library(dplyr)
library(lubridate)
library(adehabitatLT)
library(ggplot2)

# 1. 读取上一步的干净数据
crane_clean <- read.csv("01_Cleaned_Trajectory.csv", stringsAsFactors = FALSE) %>%
  mutate(Time = ymd_hms(Time))

# 2. 计算 NSD
crane_traj <- as.ltraj(xy = crane_clean[, c("X", "Y")], date = crane_clean$Time, id = crane_clean$ID, typeII = TRUE)

nsd_df <- ld(crane_traj) %>%
  mutate(
    Distance_km = sqrt(R2n) / 1000, 
    Date_Only = as.Date(date) # 用于画图
  )

# 3. 绘制并导出高清 PDF 供人工审阅！(高度自适应个体数量)
num_ids <- length(unique(nsd_df$id))
plot_height <- max(6, num_ids * 2) # 每只鸟分配 2 英寸高度

nsd_plot <- ggplot(nsd_df, aes(x = Date_Only, y = Distance_km, color = id)) +
  geom_line(size = 0.8) +
  facet_wrap(~ id, scales = "free_x", ncol = 1) + 
  scale_x_date(date_breaks = "1 month", date_labels = "%Y-%m") + # 刻度细化到月份
  theme_bw() +
  labs(title = "白枕鹤净位移 (NSD) 曲线：请寻找春季的阶梯式上升段",
       x = "日期", y = "离起点距离 (km)") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

# 导出大图，方便你放大仔细看
ggsave("02_NSD_Visual_Check.pdf", plot = nsd_plot, width = 12, height = plot_height, limitsize = FALSE)

# 保存 NSD 数据
write.csv(nsd_df, "02_NSD_Data.csv", row.names = FALSE)
cat("✅ 脚本 2 运行完毕！请立刻去文件夹查看 02_NSD_Visual_Check.pdf，确认春迁月份！\n")