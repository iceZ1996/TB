# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================

data <- read.csv("C:/Users/Lenovo/Desktop/新建 Microsoft Excel 工作表.csv", header = TRUE)


library(reshape2)
library(ggplot2)


data_melt <- melt(data)

names(data_melt) <- c('sample', 'kegg', 'Value')


p <- ggplot(data_melt, aes(x = kegg, y = sample)) +
  
  geom_point(data = subset(data_melt, Value != 0), 
             aes(size = Value, color = kegg)) +
  
  geom_text(data = subset(data_melt, Value == 0), 
            aes(label = "×", color = kegg), size = 3) +
  
  scale_size(range = c(1, 4)) +
  
  theme(panel.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA)) +
  
  xlab("sample") + 
  ylab("ko") + 
  ggtitle("kegg") +

  scale_color_manual(values = c("BN0" = "#003D7E", "BN168" = "#BB0000", 
                                "BN312" = "#218D01", "SN0" = "#3E9CB0", 
                                "SN168" = "#7B4897", "SN312" = "#FFB693",
                                'BN'='red','SN'='blue'))
p