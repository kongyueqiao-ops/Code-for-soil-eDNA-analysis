# 加载必要的包
library(vegan)
library(dplyr)
library(tidyr)


# 读取物种数据
species_matrix <- read.csv("data/data for permanova/vertebrate_poo_sites_species.csv", row.names = 1, check.names = FALSE)
head(species_matrix)

# 读取分组数据
group_data <- read.csv("data/data for permanova/vertebrate_sites_methods.csv", stringsAsFactors = TRUE)
head(group_data)

# 查看数据结构
cat("物种矩阵维度:", dim(species_matrix), "\n")
cat("分组数据行数:", nrow(group_data), "\n")
head(group_data)


# 检查是否有缺失值
if(any(is.na(species_matrix))) {
  cat("警告：物种矩阵包含缺失值，已替换为0\n")
  species_matrix[is.na(species_matrix)] <- 0
}


################################################################################
# 1. 不分季节，对比两种方法 ----
################################################################################

# 执行perMANOVA分析
set.seed(123)  # 确保结果可重复

# 使用位点作为分层变量
perm_result_stratified <- adonis2(
  species_matrix ~ Method,
  data = group_data,
  method = "jaccard",
  permutations = 999,
  strata = group_data$site  # 关键：使用位点作为分层
)

cat("\n===== 分层perMANOVA结果（位点作为分层）=====\n")
print(perm_result_stratified)

# 补充分析：组间离散度检验
dis <- vegdist(species_matrix, "jaccard")
mod <- betadisper(dis, group_data$Method)
permutest(mod)
boxplot(mod)



# 1. 相似性百分比分析 (SIMPER) - 找出造成差异的关键物种
simper_result <- simper(species_matrix, group_data$Method)
summary(simper_result)

# 2. 指示物种分析 - 识别与特定方法相关的物种
library(indicspecies)
iva <- multipatt(species_matrix, group_data$Method, func = "r.g")
summary(iva)

# 3. 物种累积曲线 - 比较方法的检测效率
specaccum_eDNA <- specaccum(species_matrix[group_data$Method == "MethodE", ])
specaccum_trad <- specaccum(species_matrix[group_data$Method == "MethodC", ])
plot(specaccum_eDNA, col = "red", main = "Species Accumulation Curves")
lines(specaccum_trad, col = "blue")
legend("bottomright", c("eDNA", "Traditional"), col = c("red", "blue"), lty = 1)




################################################################################
# 2. camera，对比season----
################################################################################

# 读取物种数据
species_matrix <- read.csv("data/data for permanova/camera_vertebrate_comSEASON/vertebrate_poo_sites_species.csv", row.names = 1, check.names = FALSE)
head(species_matrix)

# 读取分组数据
group_data <- read.csv("data/data for permanova/camera_vertebrate_comSEASON/vertebrate_sites_methods.csv", stringsAsFactors = TRUE)
head(group_data)

# 查看数据结构
cat("物种矩阵维度:", dim(species_matrix), "\n")
cat("分组数据行数:", nrow(group_data), "\n")
head(group_data)


# 检查是否有缺失值
if(any(is.na(species_matrix))) {
  cat("警告：物种矩阵包含缺失值，已替换为0\n")
  species_matrix[is.na(species_matrix)] <- 0
}

# 执行perMANOVA分析
set.seed(123)  # 确保结果可重复

# 使用位点作为分层变量
perm_result_stratified <- adonis2(
  species_matrix ~ Method,
  data = group_data,
  method = "jaccard",
  permutations = 999,
  strata = group_data$site  # 关键：使用位点作为分层
)

cat("\n===== 分层perMANOVA结果（位点作为分层）=====\n")
print(perm_result_stratified)

################################################################################
# 3. eDNA，对比season----
################################################################################

# 读取物种数据
species_matrix <- read.csv("data/data for permanova/eDNA_vertebrate_comSEASON/vertebrate_poo_sites_species.csv", row.names = 1, check.names = FALSE)
head(species_matrix)

# 读取分组数据
group_data <- read.csv("data/data for permanova/eDNA_vertebrate_comSEASON/vertebrate_sites_methods.csv", stringsAsFactors = TRUE)
head(group_data)

# 查看数据结构
cat("物种矩阵维度:", dim(species_matrix), "\n")
cat("分组数据行数:", nrow(group_data), "\n")
head(group_data)


# 检查是否有缺失值
if(any(is.na(species_matrix))) {
  cat("警告：物种矩阵包含缺失值，已替换为0\n")
  species_matrix[is.na(species_matrix)] <- 0
}

# 执行perMANOVA分析
set.seed(123)  # 确保结果可重复

# 使用位点作为分层变量
perm_result_stratified <- adonis2(
  species_matrix ~ Method,
  data = group_data,
  method = "jaccard",
  permutations = 999,
  strata = group_data$site  # 关键：使用位点作为分层
)

cat("\n===== 分层perMANOVA结果（位点作为分层）=====\n")
print(perm_result_stratified)



################################################################################
# 4. summer，对比方法----
################################################################################

# 读取物种数据
species_matrix <- read.csv("data/data for permanova/summer_vertebrate_comMETHOD/vertebrate_poo_sites_species.csv", row.names = 1, check.names = FALSE)
head(species_matrix)

# 读取分组数据
group_data <- read.csv("data/data for permanova/summer_vertebrate_comMETHOD/vertebrate_sites_methods.csv", stringsAsFactors = TRUE)
head(group_data)

# 查看数据结构
cat("物种矩阵维度:", dim(species_matrix), "\n")
cat("分组数据行数:", nrow(group_data), "\n")
head(group_data)


# 检查是否有缺失值
if(any(is.na(species_matrix))) {
  cat("警告：物种矩阵包含缺失值，已替换为0\n")
  species_matrix[is.na(species_matrix)] <- 0
}

# 执行perMANOVA分析
set.seed(123)  # 确保结果可重复

# 使用位点作为分层变量
perm_result_stratified <- adonis2(
  species_matrix ~ Method,
  data = group_data,
  method = "jaccard",
  permutations = 999,
  strata = group_data$site  # 关键：使用位点作为分层
)

cat("\n===== 分层perMANOVA结果（位点作为分层）=====\n")
print(perm_result_stratified)


################################################################################
# 5. winter，对比方法----
################################################################################

# 读取物种数据
species_matrix <- read.csv("data/data for permanova/winter_vertebrate_comMETHOD/vertebrate_poo_sites_species.csv", row.names = 1, check.names = FALSE)
head(species_matrix)

# 读取分组数据
group_data <- read.csv("data/data for permanova/winter_vertebrate_comMETHOD/vertebrate_sites_methods.csv", stringsAsFactors = TRUE)
head(group_data)

# 查看数据结构
cat("物种矩阵维度:", dim(species_matrix), "\n")
cat("分组数据行数:", nrow(group_data), "\n")
head(group_data)


# 检查是否有缺失值
if(any(is.na(species_matrix))) {
  cat("警告：物种矩阵包含缺失值，已替换为0\n")
  species_matrix[is.na(species_matrix)] <- 0
}

# 执行perMANOVA分析
set.seed(123)  # 确保结果可重复

# 使用位点作为分层变量
perm_result_stratified <- adonis2(
  species_matrix ~ Method,
  data = group_data,
  method = "jaccard",
  permutations = 999,
  strata = group_data$site  # 关键：使用位点作为分层
)

cat("\n===== 分层perMANOVA结果（位点作为分层）=====\n")
print(perm_result_stratified)



################################################################################
# 6. 不分方法，对比季节----
################################################################################

# 读取物种数据
species_matrix <- read.csv("data/data for permanova/vertebrate_poo_sites_species.csv", row.names = 1, check.names = FALSE)
head(species_matrix)

# 读取分组数据
group_data <- read.csv("data/data for permanova/vertebrate_sites_methods.csv", stringsAsFactors = TRUE)
head(group_data)

# 查看数据结构
cat("物种矩阵维度:", dim(species_matrix), "\n")
cat("分组数据行数:", nrow(group_data), "\n")
head(group_data)


# 检查是否有缺失值
if(any(is.na(species_matrix))) {
  cat("警告：物种矩阵包含缺失值，已替换为0\n")
  species_matrix[is.na(species_matrix)] <- 0
}

# 执行perMANOVA分析
set.seed(123)  # 确保结果可重复

# 使用位点作为分层变量
perm_result_stratified <- adonis2(
  species_matrix ~ Season,
  data = group_data,
  method = "jaccard",
  permutations = 999,
  strata = group_data$site  # 关键：使用位点作为分层
)

cat("\n===== 分层perMANOVA结果（位点作为分层）=====\n")
print(perm_result_stratified)
