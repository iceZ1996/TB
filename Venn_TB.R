# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================

library(VennDiagram)
dt1<- read.csv('BNSN.csv',header = T)

BN <- unique(na.omit(dt1$BN))
SN <- unique(na.omit(dt1$SN))

venn.diagram(
  x = list(
    BN = BN,
    SN = SN
  ),
  filename = NULL,
  fill = c("#95C2E7", "#F8A6AC"),
  alpha = 0.65,
  lwd = 1.5,
  col = "white",
  cex = 1.5,
  cat.cex = 1.5,
  cat.col = c("black", "black"),
  cat.fontface = "bold",
  margin = 0.1
) -> venn

# 显示图片
grid::grid.newpage()
grid::grid.draw(venn)

library(eulerr)

dt1<- read.csv('BNSN.csv',header = T)
dd <- list(
  A = unique(dt1$BN),  
  B = unique(dt1$SN)
)
dd
plot(
  euler(dd, shape = "circle"),
  quantities= list(type = c("counts","percent")),
  labels= c("BN", "SN"), 
  fill= c('#95c2e7','#f8a6ac','#f7b496','#cfb8d9','#95c2e7','#f8a6ac','#f7b496')
)


