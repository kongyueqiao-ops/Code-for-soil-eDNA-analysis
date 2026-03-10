# Building multiple single-season occupancy models
library(unmarked)
library(dplyr)

# 读取RData文件
load("data/occupancy/winter_detection_history.RData")

# 创建函数来拟合占用模型并提取结果
fit_occupancy_model <- function(detection_matrix) {
  # 提取探测历史矩阵（去掉Station列）
  y <- as.matrix(detection_matrix[, -1])
  
  # 创建站点协变量（这里使用简单的站点ID作为协变量）
  site_covs <- data.frame(Station = detection_matrix$Station)
  
  # 创建unmarkedFrame对象 - 修复obsCovs参数的问题
  # 如果没有观测协变量，可以直接省略obsCovs参数或设置为NULL
  umf <- unmarkedFrameOccu(y = y, siteCovs = site_covs)
  
  # 拟合占用模型（最简单的模型：占用率和探测概率均为常数）
  model <- tryCatch({
    occu(~1 ~1, data = umf)
  }, error = function(e) {
    cat("模型拟合错误:", e$message, "\n")
    return(NULL)
  })
  
  if (is.null(model)) {
    return(NULL)
  }
  
  # 提取占用率和探测概率的估计值
  psi_estimate <- backTransform(model, type = "state")@estimate
  p_estimate <- backTransform(model, type = "det")@estimate
  
  # 提取标准误和置信区间
  psi_se <- SE(model)[1]
  p_se <- SE(model)[2]
  
  # 计算置信区间
  psi_ci <- confint(backTransform(model, type = "state"))
  p_ci <- confint(backTransform(model, type = "det"))
  
  # 返回结果
  return(list(
    psi = psi_estimate,
    psi_se = psi_se,
    psi_ci = psi_ci,
    p = p_estimate,
    p_se = p_se,
    p_ci = p_ci,
    model = model
  ))
}

# 为每个物种拟合占用模型
occupancy_results <- list()

for (sp in names(detection_history)) {
  cat("正在分析物种:", sp, "\n")
  
  # 检查是否有足够的探测数据
  detection_data <- detection_history[[sp]]
  detection_counts <- rowSums(detection_data[, -1])  # 排除Station列
  
  # 如果所有站点的探测次数都为0，跳过该物种
  if (all(detection_counts == 0)) {
    cat("物种", sp, "在所有站点均未探测到，跳过分析\n")
    next
  }
  
  # 尝试拟合模型
  result <- fit_occupancy_model(detection_history[[sp]])
  
  if (!is.null(result)) {
    occupancy_results[[sp]] <- result
    cat("成功拟合模型 - 占用率:", round(result$psi, 3), 
        "探测概率:", round(result$p, 3), "\n")
  } else {
    cat("无法为物种", sp, "拟合模型\n")
  }
}

# 创建结果汇总表格
if (length(occupancy_results) > 0) {
  results_summary <- data.frame(
    Species = character(),
    Occupancy_Rate = numeric(),
    Occupancy_SE = numeric(),
    Occupancy_CI_lower = numeric(),
    Occupancy_CI_upper = numeric(),
    Detection_Probability = numeric(),
    Detection_SE = numeric(),
    Detection_CI_lower = numeric(),
    Detection_CI_upper = numeric(),
    stringsAsFactors = FALSE
  )
  
  # 填充结果汇总表格
  for (sp in names(occupancy_results)) {
    res <- occupancy_results[[sp]]
    results_summary <- rbind(results_summary, data.frame(
      Species = sp,
      Occupancy_Rate = res$psi,
      Occupancy_SE = res$psi_se,
      Occupancy_CI_lower = res$psi_ci[1],
      Occupancy_CI_upper = res$psi_ci[2],
      Detection_Probability = res$p,
      Detection_SE = res$p_se,
      Detection_CI_lower = res$p_ci[1],
      Detection_CI_upper = res$p_ci[2],
      stringsAsFactors = FALSE
    ))
  }
  
  # 查看结果汇总
  print(results_summary)
  
  # 保存结果
  write.csv(results_summary, "winter_occupancy_analysis_results.csv", row.names = FALSE)
}
