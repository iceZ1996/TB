# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================

data<- read.csv("out_level.csv")

data
library(ggplot2)
library(dplyr)

level <-c("Biological Process","Cellular Component","Molecular Function","KEGG Pathway")

dt<-data%>% mutate(Class =factor(Class, levels= level))%>% group_by(Class)%>% arrange(desc(Count), .by_group =TRUE)
dt

dt$index <- row.names(dt)
dt$index <-factor(dt$index, levels=rev(unique(dt$index)))
head(dt)

max(-log10(dt$P_value))


p2 <- p1 + geom_text(aes(x =0.05, label = Term), hjust =0, size =3.5)
p2