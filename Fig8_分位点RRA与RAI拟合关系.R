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
df <- read.csv("data/occupancy/abundance.csv")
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
cor_vars <- df[,c("RRA", "RAI", "BodyMassMiddle")]

cor_matrix <- cor(cor_vars, method = "spearman", use = "complete.obs")
print("Spearman相关矩阵:")
print(cor_matrix)

# 可视化相关矩阵
corrplot(cor_matrix, method = "number", type = "upper",
         title = "RRA与相机指标的相关性")

# 3. 相关性显著性检验------------------------------------------------------------
cor_test_detection <- cor.test(df$RRA, df$RAI, 
                               method = "spearman", exact = FALSE)
cat("\nRRA与RAI相关性:\n")
print(cor_test_detection)

# 4. 按季节分组的相关性分析------------------------------------------------------
# summer
summer_data <- df %>%
  filter(season == "summer") %>%
  dplyr::select(RRA, RAI) %>%
  drop_na()  # 移除缺失值
summer_cor_test <- psych::corr.test(summer_data, method = "spearman", adjust = "none")

cat("夏季相关性矩阵（含p值）:\n")
print(summer_cor_test$r)  # 相关系数矩阵
cat("\nP值矩阵:\n")
print(summer_cor_test$p)  # p值矩阵

# winter
winter_data <- df %>%
  filter(season == "winter") %>%
  dplyr::select(RRA, RAI) %>%
  drop_na()  # 移除缺失值
winter_cor_test <- psych::corr.test(winter_data, method = "spearman", adjust = "none")

cat("冬季相关性矩阵（含p值）:\n")
print(winter_cor_test$r)  # 相关系数矩阵
cat("\nP值矩阵:\n")
print(winter_cor_test$p)  # p值矩阵


# 5. 按生活型分组分析------------------------------------------------------------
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
    
    # RRA与RAI的相关性
    cor_detection = safe_cor_test(RRA, RAI)$estimate,
    p_detection = safe_cor_test(RRA, RAI)$p.value,
    
    # 样本量
    n_detection = safe_cor_test(RRA, RAI)$n,
    
    .groups = 'drop'
  ) %>%
  filter(n_detection >= 3)  # 保留至少有3个观测值的生活型

# 添加显著性标记
lifeform_cor <- lifeform_cor %>%
  mutate(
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
# 按体重分组的相关性
weight_cor <- df %>%
  group_by(bodysize) %>%
  summarise(
    cor_detection = cor(RRA, RAI, 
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
    # RRA与RAI
    det_test = list(cor.test(RRA, RAI, method = "spearman", exact = FALSE)),
    det_rho = det_test[[1]]$estimate,
    det_p = det_test[[1]]$p.value,
    
    n = n(),
    .groups = 'drop'
  ) %>%
  dplyr::select(-det_test)  # 移除测试对象列

# 添加显著性标记
weight_cor_simple <- weight_cor_simple %>%
  mutate(
    det_sig = ifelse(det_p < 0.05, "*", "")
  )

cat("按体重分组的相关性（简化版）:\n")
weight_cor_simple %>%
  mutate(
    detection = sprintf("ρ = %.6f%s (p = %.16f)", det_rho, det_sig, det_p)
  ) %>%
  dplyr::select(bodysize, detection, n) %>%
  print(n = Inf)  # 显示所有行

# 5. 按位点分组的相关性分析------------------------------------------------------
# 12
data12 <- df %>%
  filter(site == "12") %>%
  dplyr::select(RRA, RAI) %>%
  drop_na()  # 移除缺失值
cor_test12 <- psych::corr.test(data12, method = "spearman", adjust = "none")

cat("位点12相关性矩阵（含p值）:\n")
print(cor_test12$r)  # 相关系数矩阵
cat("\nP值矩阵:\n")
print(cor_test12$p)  # p值矩阵

# 14
data14 <- df %>%
  filter(site == "14") %>%
  dplyr::select(RRA, RAI) %>%
  drop_na()  # 移除缺失值
cor_test14 <- psych::corr.test(data14, method = "spearman", adjust = "none")

cat("位点14相关性矩阵（含p值）:\n")
print(cor_test14$r)  # 相关系数矩阵
cat("\nP值矩阵:\n")
print(cor_test14$p)  # p值矩阵

# 17
data17 <- df %>%
  filter(site == "17") %>%
  dplyr::select(RRA, RAI) %>%
  drop_na()  # 移除缺失值
cor_test17 <- psych::corr.test(data17, method = "spearman", adjust = "none")

cat("位点17相关性矩阵（含p值）:\n")
print(cor_test17$r)  # 相关系数矩阵
cat("\nP值矩阵:\n")
print(cor_test17$p)  # p值矩阵

# 18
data18 <- df %>%
  filter(site == "18") %>%
  dplyr::select(RRA, RAI) %>%
  drop_na()  # 移除缺失值
cor_test18 <- psych::corr.test(data18, method = "spearman", adjust = "none")

cat("位点18相关性矩阵（含p值）:\n")
print(cor_test18$r)  # 相关系数矩阵
cat("\nP值矩阵:\n")
print(cor_test18$p)  # p值矩阵

# 24
data24 <- df %>%
  filter(site == "24") %>%
  dplyr::select(RRA, RAI) %>%
  drop_na()  # 移除缺失值
cor_test24 <- psych::corr.test(data24, method = "spearman", adjust = "none")

cat("位点24相关性矩阵（含p值）:\n")
print(cor_test24$r)  # 相关系数矩阵
cat("\nP值矩阵:\n")
print(cor_test18$p)  # p值矩阵
