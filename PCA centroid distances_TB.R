# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================
library("FactoMineR")
library("factoextra")
mydata <- read.csv(file.choose(),header = T)
data1 <- mydata[, 1:10]
data <- scale(data1)

res.pca <- PCA(data, graph = FALSE)
res.pca

result <- data.frame(res.pca$ind$coord)
pc1 <- result [,1]
pc2 <- result [,2]
group <- mydata[,11]

Var1 <- as.data.frame(pc1)
Var2 <- as.data.frame(pc2)
group <- as.data.frame(group)
plotdata <- cbind(Var1,Var2,group)
plotdata

library(doBy)
se <- function(x) sd(x)/sqrt(length(x))
conf_95 <- function(x) t.test(x, conf.level = 0.95)$conf.int[2]
sumdata <- summaryBy(Var1+Var2~group, plotdata, FUN = c(mean, sd, se, conf_95))
sumdata

library(ggplot2)

windowsFonts(A=windowsFont("Times New Roman"),
             B=windowsFont("Arial"))

p1 <- ggplot(sumdata, aes(x = pc1.mean, y = pc2.mean, color = group)) +
  scale_color_manual(values = c("#E64B35FF", "#4DBBD5FF", "#00A087FF","#F39B7FFF","#91D1C2FF", "#8491B4FF"))+
  geom_point(aes(size=0.5)) +
  theme_bw() +
  labs(x = 'PC1', y = 'PC2')
p1

p2 <- p1 +
  geom_errorbarh(aes(xmin = pc1.mean + pc1.sd, xmax = pc1.mean - pc1.sd), height = 0.15) +
  geom_errorbar(aes(ymin = pc2.mean + pc2.sd, ymax = pc2.mean - pc2.sd), width = 0.15) +
  theme(text=element_text(family="A",size=20,color="black"))+
  theme(axis.ticks.length=unit(-0.25, "cm"), 
        axis.text.x = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm")), 
        axis.text.y = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm")) )
p2

p3 <- p1+
  geom_errorbarh(aes(xmin = pc1.mean + pc1.se, xmax = pc1.mean - pc1.se), height = 0.15) +
  geom_errorbar(aes(ymin = pc2.mean + pc2.se, ymax = pc2.mean - pc2.se), width = 0.15) +
  theme(text=element_text(family="A",size=20,color="black"))+
  theme(axis.ticks.length=unit(-0.25, "cm"), 
        axis.text.x = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm")), 
        axis.text.y = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm")) )
p3

p4 <- p1+
  geom_errorbarh(aes(xmin = pc1.mean + pc1.conf_95, xmax = pc1.mean - pc1.conf_95), height = 0.15) +
  geom_errorbar(aes(ymin = pc2.mean + pc2.conf_95, ymax = pc2.mean - pc2.conf_95), width = 0.15) +
  theme(text=element_text(family="A",size=20,color="black"))+
  theme(axis.ticks.length=unit(-0.25, "cm"), 
        axis.text.x = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm")), 
        axis.text.y = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm")) )
p4

library(patchwork)
(p2+p3)/p4
