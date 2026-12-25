# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================
plotdata <- read.delim(
  file.choose(),
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)


head(plotdata)


colnames(plotdata)

required_cols <- c("ID", "Group", "PC1", "PC2")

if (!all(required_cols %in% colnames(plotdata))) {
  stop("数据中必须包含 ID、Group、PC1、PC2 四列！")
}


plotdata$PC1 <- as.numeric(as.character(plotdata$PC1))
plotdata$PC2 <- as.numeric(as.character(plotdata$PC2))


if (any(!is.finite(plotdata$PC1)) ||
    any(!is.finite(plotdata$PC2)) ||
    any(is.na(plotdata$Group))) {
  stop("PC1、PC2或Group存在缺失值或无穷值，请检查原始数据！")
}


plotdata$Group <- droplevels(as.factor(plotdata$Group))


print(table(plotdata$Group))




centroid <- plotdata %>%
  group_by(Group) %>%
  summarise(
    PC1_Centroid = mean(PC1),
    PC2_Centroid = mean(PC2),
    Sample_Size = n(),
    .groups = "drop"
  )


print(centroid)



centroid_matrix <- as.matrix(
  centroid[, c("PC1_Centroid", "PC2_Centroid")]
)


rownames(centroid_matrix) <- as.character(centroid$Group)


dist_matrix <- as.matrix(
  dist(centroid_matrix, method = "euclidean")
)


print(round(dist_matrix, 4))



group_pairs <- combn(
  as.character(centroid$Group),
  2
)


pairwise_dist <- data.frame(
  Group1 = group_pairs[1, ],
  Group2 = group_pairs[2, ],
  Centroid_Distance = mapply(
    function(g1, g2) {
      dist_matrix[g1, g2]
    },
    group_pairs[1, ],
    group_pairs[2, ]
  )
)


pairwise_dist$Centroid_Distance <- round(
  pairwise_dist$Centroid_Distance, 4
)


print(pairwise_dist)




output_file <- "BSPCA_Centroid_Distance.xlsx"

write.xlsx(
  list(
    Original_PCA_Scores = plotdata,
    Centroid_Coordinates = centroid,
    Centroid_Distance_Matrix = as.data.frame(dist_matrix),
    Pairwise_Centroid_Distance = pairwise_dist
  ),
  file = output_file,
  rowNames = FALSE,
  overwrite = TRUE
)

cat("\n====================================\n")
cat("PCA质心距离计算完成！\n")
cat("分组数量：", nrow(centroid), "\n")
cat("两两比较数量：", nrow(pairwise_dist), "\n")
cat("结果文件：", output_file, "\n")
cat("====================================\n")
