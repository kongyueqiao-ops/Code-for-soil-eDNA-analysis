# 加载必要的包
library(tidyverse)
library(ggpubr)
library(corrplot)
library(lme4)
library(performance)
library(emmeans)
library(viridis)
library(psych)  # 用于corr.test函数


# 1. 数据准备---------------------------------------------------------------------
df <- read.csv("data/occupancy/occurance.csv")
head(df)
df <- as.data.frame(df)

# 转换分类变量为因子
df <- df %>%
  mutate(
    season = factor(season, levels = c("summer", "winter")),
    LifeForm = factor(classify)
  )

# 2. 基础相关性分析------------------------------------------------------------------
# 总体相关性矩阵
cor_vars <- df[,c("RRA", "Occupancy_Rate", "Detection_Probability", "bodysize")]

cor_matrix <- cor(cor_vars, method = "spearman", use = "complete.obs")
print("Spearman相关矩阵:")
print(cor_matrix)

# 可视化相关矩阵
corrplot(cor_matrix, method = "number", type = "upper",
         title = "RRA与相机指标的相关性")

# 3. 相关性显著性检验------------------------------------------------------------
cor_test_occupancy <- cor.test(df$RRA, df$Occupancy_Rate, 
                               method = "spearman", exact = FALSE)
cor_test_detection <- cor.test(df$RRA, df$Detection_Probability, 
                               method = "spearman", exact = FALSE)

cat("RRA与Occupancy_Rate相关性:\n")
print(cor_test_occupancy)
cat("\nRRA与Detection_Probability相关性:\n")
print(cor_test_detection)

# 4. 按季节分组的相关性分析------------------------------------------------------
# summer
summer_data <- df %>%
  filter(season == "summer") %>%
  dplyr::select(RRA, Occupancy_Rate, Detection_Probability) %>%
  drop_na()  # 移除缺失值
summer_cor_test <- psych::corr.test(summer_data, method = "spearman", adjust = "none")

cat("夏季相关性矩阵（含p值）:\n")
print(summer_cor_test$r)  # 相关系数矩阵
cat("\nP值矩阵:\n")
print(summer_cor_test$p)  # p值矩阵

# winter
winter_data <- df %>%
  filter(season == "winter") %>%
  dplyr::select(RRA, Occupancy_Rate, Detection_Probability) %>%
  drop_na()  # 移除缺失值
winter_cor_test <- psych::corr.test(winter_data, method = "spearman", adjust = "none")

cat("冬季相关性矩阵（含p值）:\n")
print(winter_cor_test$r)  # 相关系数矩阵
cat("\nP值矩阵:\n")
print(winter_cor_test$p)  # p值矩阵


# 5. 按生活型分组分析------------------------------------------------------------
lifeform_cor <- df %>%
  group_by(LifeForm) %>%
  summarise(
    cor_occupancy = cor(RRA, Occupancy_Rate, 
                        method = "spearman", use = "complete.obs"),
    cor_detection = cor(RRA, Detection_Probability, 
                        method = "spearman", use = "complete.obs"),
    n = n(),
    .groups = 'drop'
  ) %>%
  filter(n >= 3)  # 只保留至少有3个观测值的生活型

cat("按生活型分组的相关性:\n")
print(lifeform_cor)

# 使用安全的相关性计算函数
safe_cor_test <- function(x, y, method = "spearman") {
  # 检查是否有足够的非缺失值
  complete_cases <- complete.cases(x, y)
  n_complete <- sum(complete_cases)
  
  if (n_complete < 3) {
    return(list(estimate = NA, p.value = NA, n = n_complete))
  }
  
  # 执行相关性检验
  result <- tryCatch({
    cor.test(x, y, method = method, exact = FALSE, na.action = na.omit)
  }, error = function(e) {
    return(list(estimate = NA, p.value = NA, n = n_complete))
  })
  
  return(list(estimate = result$estimate, 
              p.value = result$p.value, 
              n = n_complete))
}

# 按生活型分组计算相关性和p值
lifeform_cor <- df %>%
  group_by(LifeForm) %>%
  summarise(
    # RRA与Occupancy_Rate的相关性
    cor_occupancy = safe_cor_test(RRA, Occupancy_Rate)$estimate,
    p_occupancy = safe_cor_test(RRA, Occupancy_Rate)$p.value,
    
    # RRA与Detection_Probability的相关性
    cor_detection = safe_cor_test(RRA, Detection_Probability)$estimate,
    p_detection = safe_cor_test(RRA, Detection_Probability)$p.value,
    
    # 样本量
    n_occupancy = safe_cor_test(RRA, Occupancy_Rate)$n,
    n_detection = safe_cor_test(RRA, Detection_Probability)$n,
    
    .groups = 'drop'
  ) %>%
  filter(n_occupancy >= 3 | n_detection >= 3)  # 保留至少有3个观测值的生活型

# 添加显著性标记
lifeform_cor <- lifeform_cor %>%
  mutate(
    sig_occupancy = case_when(
      p_occupancy < 0.001 ~ "***",
      p_occupancy < 0.01 ~ "**",
      p_occupancy < 0.05 ~ "*",
      p_occupancy < 0.1 ~ ".",
      TRUE ~ "ns"
    ),
    sig_detection = case_when(
      p_detection < 0.001 ~ "***",
      p_detection < 0.01 ~ "**",
      p_detection < 0.05 ~ "*",
      p_detection < 0.1 ~ ".",
      TRUE ~ "ns"
    )
  )

cat("按生活型分组的相关性（含p值和显著性）:\n")
print(lifeform_cor)



# 6. 体重的影响分析------------------------------------------------------------
# 将体重分为三等分
# df <- df %>%
#   mutate(weight_group = cut(BodyMassMiddle, 
#                             breaks = quantile(BodyMassMiddle, 
#                                               probs = c(0, 0.33, 0.67, 1),
#                                               na.rm = TRUE),
#                             labels = c("轻", "中", "重"),
#                             include.lowest = TRUE))


# 按体重分组的相关性
weight_cor <- df %>%
  group_by(bodysize) %>%
  summarise(
    cor_occupancy = cor(RRA, Occupancy_Rate, 
                        method = "spearman", use = "complete.obs"),
    cor_detection = cor(RRA, Detection_Probability, 
                        method = "spearman", use = "complete.obs"),
    n = n(),
    .groups = 'drop'
  )

cat("按体重分组的相关性:\n")
print(weight_cor)

# 简化版：只计算并显示关键结果
weight_cor_simple <- df %>%
  group_by(bodysize) %>%
  summarise(
    # RRA与Occupancy_Rate
    occ_test = list(cor.test(RRA, Occupancy_Rate, method = "spearman", exact = FALSE)),
    occ_rho = occ_test[[1]]$estimate,
    occ_p = occ_test[[1]]$p.value,
    
    # RRA与Detection_Probability
    det_test = list(cor.test(RRA, Detection_Probability, method = "spearman", exact = FALSE)),
    det_rho = det_test[[1]]$estimate,
    det_p = det_test[[1]]$p.value,
    
    n = n(),
    .groups = 'drop'
  ) %>%
  dplyr::select(-occ_test, -det_test)  # 移除测试对象列

# 添加显著性标记
weight_cor_simple <- weight_cor_simple %>%
  mutate(
    occ_sig = ifelse(occ_p < 0.05, "*", ""),
    det_sig = ifelse(det_p < 0.05, "*", "")
  )

cat("按体重分组的相关性（简化版）:\n")
weight_cor_simple %>%
  mutate(
    occupancy = sprintf("ρ = %.6f%s (p = %.16f)", occ_rho, occ_sig, occ_p),
    detection = sprintf("ρ = %.6f%s (p = %.16f)", det_rho, det_sig, det_p)
  ) %>%
  dplyr::select(bodysize, occupancy, detection, n) %>%
  print(n = Inf)  # 显示所有行


