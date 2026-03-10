# 安装所需R包（如果未安装）
# install.packages("vegan")
# install.packages("ggplot2")
# install.packages("ggrepel")  # 用于智能标注文本
# install.packages("grDevices") # 用于计算凸多边形

# 加载包
library(vegan)
library(ggplot2)
library(ggrepel)  # 用于避免文本重叠
library(grDevices) # 用于计算凸多边形
library(scales)
# 读取数据
otu <- read.csv("data/data for nmds/vertebrate_RRARAI_sites_species.csv", row.names = 1, check.names = FALSE)

# 针对incidence数据，计算jaccard距离，method = 'jaccard'
# 针对abundance数据，计算bray_curtis距离，method = 'bray'
otu.distance <- vegdist(otu, method = 'bray')

# NMDS排序分析
set.seed(123)  # 设置随机种子保证结果可重复
df_nmds <- metaMDS(otu.distance, k = 2, trymax = 50)

# 应力函数值
df_nmds_stress <- df_nmds$stress
cat("Stress value:", round(df_nmds_stress, 3), "\n")

# 提取作图数据
df_points <- as.data.frame(df_nmds$points)
df_points$samples <- row.names(df_points)
names(df_points)[1:2] <- c('NMDS1', 'NMDS2')

# 读入分组文件
group <- read.csv("data/data for nmds/vertebrate_sites_methods_2.csv", stringsAsFactors = TRUE)
group <- group[, c("sample", "group")]
colnames(group) <- c("samples", "group")

# 将绘图数据和分组合并
df <- merge(df_points, group, by = "samples")

# 计算每个组的最小凸多边形
hulls <- do.call(rbind, lapply(unique(df$group), function(g) {
  group_data <- df[df$group == g, ]
  hull_points <- group_data[chull(group_data$NMDS1, group_data$NMDS2), ]
  hull_points
}))

# 创建自定义的颜色和形状映射
# 定义颜色映射：A和B组用紫色，C和D组用橙色
color_mapping <- c("eDNAS" = "#7267fd",  # 紫色
                   "eDNAW" = "#7267fd",  # 紫色
                   "Camera_trapS" = "#f8bb78",  # 橙色
                   "Camera_trapW" = "#f8bb78")  # 橙色

# 定义形状映射：A和C组用圆形(16)，B和D组用三角形(17)
shape_mapping <- c("eDNAS" = 16,  # 圆形
                   "eDNAW" = 17,  # 三角形
                   "Camera_trapS" = 16,  # 圆形
                   "Camera_trapW" = 17)  # 三角形

# 自定义参数设置
label_size <- 4   # 样本标签字号（可根据需要调整）
point_size <- 4   # 数据点大小
title_size <- 14    # 标题字号
axis_title_size <- 14 # 坐标轴标题字号
axis_text_size <- 14 # 坐标轴文字字号

# 使用ggplot2绘图
p1 <- ggplot(data = df, aes(x = NMDS1, y = NMDS2)) +
  theme_bw() +
  
  # 绘制最小凸多边形（保持半透明填充）
  geom_polygon(data = hulls, 
               aes(fill = group, group = group), 
               alpha = 0.15, 
               color = NA, 
               linetype = "dashed", 
               size = 0.5) +
  
  # 绘制数据点（使用自定义形状和颜色）
  geom_point(aes(color = group, shape = group), size = point_size) +
  
  # 添加样本名称标注（黑色文本，可自定义字号）
  geom_text_repel(aes(label = samples),
                  color = "black",      # 黑色标签
                  size = label_size,    # 自定义字号
                  box.padding = 0.3,
                  max.overlaps = Inf,
                  segment.color = "grey60",  # 连接线颜色
                  segment.size = 0.3) +       # 连接线粗细
  
  # 坐标轴虚线
  geom_vline(xintercept = 0, lty = "dashed", linewidth = 0.5, color = NA) +
  geom_hline(yintercept = 0, lty = "dashed", linewidth = 0.5, color = NA) +
  
  # 手动设置颜色和形状映射
  scale_color_manual(values = color_mapping, 
                     name = "Group",
                     labels = c("eDNA Summer", "eDNA Winter", 
                                "Camera trap Summer", "Camera trap Winter")) +
  scale_fill_manual(values = color_mapping,
                    name = "Group",
                    labels = c("eDNA Summer", "eDNA Winter", 
                               "Camera trap Summer", "Camera trap Winter")) +
  scale_shape_manual(values = shape_mapping,
                     name = "Group",
                     labels = c("eDNA Summer", "eDNA Winter", 
                                "Camera trap Summer", "Camera trap Winter")) +
  
  # 主题设置
  theme(
    panel.grid = element_blank(),
    axis.title.x = element_text(size = axis_title_size),
    axis.title.y = element_text(size = axis_title_size, angle = 90),
    axis.text = element_text(size = axis_text_size),
    legend.position = "right",
    plot.title = element_text(size = title_size, hjust = 0.5, face = "bold"),
    legend.text = element_text(size = axis_text_size),
    legend.title = element_text(size = axis_title_size),
    plot.caption = element_text(size = 9, color = "black")
  ) +
  
  # 添加图例指导（合并颜色和形状图例）
  guides(color = guide_legend(override.aes = list(shape = c(16, 17, 16, 17),
                                                  size = 4)),
         shape = "none",  # 隐藏单独的shape图例
         fill = "none") + # 隐藏单独的fill图例
  
  # 添加应力值标题和说明
  labs(title = paste('NMDS Plot (Stress =', round(df_nmds_stress, 3), ')'),
       caption = "")

# 显示图形
print(p1)

# 保存图形（可选）
# 



# 使用ggplot2绘图--无样本标注版（自己加）
p2 <- ggplot(data = df, aes(x = NMDS1, y = NMDS2)) +
  theme_bw() +
  
  # 绘制最小凸多边形（保持半透明填充）
  geom_polygon(data = hulls, 
               aes(fill = group, group = group), 
               alpha = 0.15, 
               color = NA, 
               linetype = "dashed", 
               size = 0.5) +
  
  # 绘制数据点（使用自定义形状和颜色）
  geom_point(aes(color = group, shape = group), size = point_size) +
  # 手动设置颜色和形状映射
  scale_color_manual(values = color_mapping, 
                     name = "Group",
                     labels = c("eDNA Summer", "eDNA Winter", 
                                "Camera trap Summer", "Camera trap Winter")) +
  scale_fill_manual(values = color_mapping,
                    name = "Group",
                    labels = c("eDNA Summer", "eDNA Winter", 
                               "Camera trap Summer", "Camera trap Winter")) +
  scale_shape_manual(values = shape_mapping,
                     name = "Group",
                     labels = c("eDNA Summer", "eDNA Winter", 
                                "Camera trap Summer", "Camera trap Winter")) +
  
  # 主题设置
  theme(
    panel.grid = element_blank(),
    axis.title.x = element_text(size = axis_title_size),
    axis.title.y = element_text(size = axis_title_size, angle = 90),
    axis.text = element_text(size = axis_text_size),
    legend.position = "none",
    plot.title = element_text(size = title_size, hjust = 0.5, face = "bold"),
    legend.text = element_text(size = axis_text_size),
    legend.title = element_text(size = axis_title_size),
    plot.caption = element_text(size = 9, color = "black")
  ) +
  
  # 添加图例指导（合并颜色和形状图例）
  guides(color = guide_legend(override.aes = list(shape = c(16, 17, 16, 17),
                                                  size = 4)),
         shape = "none",  # 隐藏单独的shape图例
         fill = "none") + # 隐藏单独的fill图例
  
  # 添加应力值标题和说明
  labs(title = paste('NMDS Plot (Stress =', round(df_nmds_stress, 3), ')'),
       caption = "")+
  scale_y_continuous(
    labels = number_format(accuracy = 0.01))

# 显示图形
print(p2)

# 保存图形（可选）
# landscape 5*5