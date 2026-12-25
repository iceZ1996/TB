# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================
library(vegan)
otu <- read.delim('2.txt', row.names = 1, sep = '\t', stringsAsFactors = FALSE, check.names = FALSE)
otu <- data.frame(t(otu))
groups <- factor(c(rep(1, 5), rep(2, 5), rep(3, 5), rep(4, 5), rep(5, 5), rep(6, 5)), labels = c('BN0', 'BN168', 'BN312', 'SN0', 'SN168', 'SN312'))
groups
dis <- vegdist(otu, method = 'euclidean')
mod <- betadisper(d = dis, group = groups, type = 'centroid')
mod
anova(mod)
set.seed(666)
permutest(mod, pairwise = TRUE, permutations = 9999)
dispersion_table <- data.frame(
  Group = levels(groups),
  N = as.numeric(table(mod$group)),
  Mean_distance = as.numeric(tapply(mod$distances, mod$group, mean)),
  SD = as.numeric(tapply(mod$distances, mod$group, sd))
)
dispersion_table[, 3:4] <- round(dispersion_table[, 3:4], 3)
print(dispersion_table)
anova_result <- anova(mod)

anova_table <- data.frame(
  Method = "ANOVA",
  Df = anova_result$Df[1],
  F_value = anova_result$`F value`[1],
  P_value = anova_result$`Pr(>F)`[1]
)
print(anova_table)
set.seed(666)
perm_result <- permutest(
  mod,
  pairwise = TRUE,
  permutations = 9999
)

perm_table <- data.frame(
  Method = "PERMDISP permutation test",
  Df = perm_result$tab$Df[1],
  F_value = perm_result$tab$F[1],
  P_value = perm_result$tab$`Pr(>F)`[1]
)
print(perm_table)
pairwise_result <- perm_result$pairwise
if (is.matrix(pairwise_result)) {
  
  pairwise_table <- as.data.frame(
    as.table(pairwise_result),
    stringsAsFactors = FALSE
  )
  
  colnames(pairwise_table) <- c(
    "Group1", "Group2", "P_value"
  )
  
  pairwise_table <- pairwise_table[
    as.character(pairwise_table$Group1) <
      as.character(pairwise_table$Group2), 
  ]
  
  pairwise_table$P_value <- as.numeric(
    as.character(pairwise_table$P_value)
  )
  
  pairwise_table$Significance <- ifelse(
    pairwise_table$P_value < 0.001, "***",
    ifelse(pairwise_table$P_value < 0.01, "**",
           ifelse(pairwise_table$P_value < 0.05, "*", "ns"))
  )
  
  pairwise_table$P_value <- round(
    pairwise_table$P_value, 4
  )
  
  print(pairwise_table)
  
} else {
 
  print(pairwise_result)
}


write.csv(
  dispersion_table,
  "ALLPERMDISP_Group_Statistics.csv",
  row.names = FALSE
)

write.csv(
  anova_table,
  "ALLPERMDISP_ANOVA.csv",
  row.names = FALSE
)

write.csv(
  perm_table,
  "ALLPERMDISP_Permutation_Test.csv",
  row.names = FALSE
)

if (exists("pairwise_table")) {
  write.csv(
    pairwise_table,
    "ALLPERMDISP_Pairwise_Comparison.csv",
    row.names = FALSE
  )
}

