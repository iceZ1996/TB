# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================
library(pheatmap) 


data <- read.table("C:/Users/Lenovo/Desktop/fun3.txt", sep="\t", header=T, row = 1,check = F) 
head(data)


pheatmap(data)



mycolor <- colorRampPalette(c("#CFCFE5","#827FBA", "#4A1787"))(100)
mycolor
pheatmap(data, scale="row", cluster_rows = TRUE, cluster_cols =FALSE,
         cellwidth = 10, cellheight = 10, border_color = "white", 
         color = mycolor)

# 改变整体字体大小

pheatmap(data, scale="row", cluster_rows =  TRUE, cluster_cols = FALSE,cutree_rows= NA,
         cellwidth = 10, cellheight =10, border_color = "white", 
         color = mycolor, fontsize=12)