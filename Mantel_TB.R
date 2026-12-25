
# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================
library(vegan)
library(geosphere)

df <- read.csv(file.choose(), header= T,row.names =1 )
abund <- read.csv(file.choose(), header= T,row.names =1)

dist.abund <- vegdist(abund, method = 'bray')

TC <- df$TC
dist.TC <- dist(TC, method = 'euclidean')

env <- df[ ,2:5]
scale.env <- scale(env, center = TRUE, scale = TRUE)
dist.env <- dist(scale.env, method = 'euclidean')



abund_TC <- mantel(dist.abund, dist.TC, method = 'spearman', permutations = 9999, na.rm = TRUE)
abund_TC



abund_env <- mantel(dist.abund, dist.env, method = 'spearman', permutations = 9999, na.rm = TRUE)
abund_env


library(reshape2)


aa <- as.vector(dist.abund)
tt <- as.vector(dist.TC)
mat <- data.frame(aa, tt)


mm <- ggplot(mat, aes(y = aa, x = tt)) + 
  geom_point(size = 4, alpha = 0.75, colour = "black",shape = 21) + 
  geom_smooth(method = "lm", colour = "black", alpha = 0.2) + 
  labs(x = "Difference in TC (%)", y = "Bray-Curtis Dissimilarity", fill = "Physical Separation (km)") + 
  theme( axis.text.x = element_text(face = "bold",colour = "black", size = 12), 
         axis.text.y = element_text(face = "bold", size = 11, colour = "black"), 
         axis.title= element_text(face = "bold", size = 14, colour = "black"), 
         panel.background = element_blank(), 
         panel.border = element_rect(fill = NA, colour = "black"),
         legend.position = "top",
         legend.text = element_text(size = 10, face = "bold"),
         legend.title = element_text(size = 11, face = "bold")) +
  scale_fill_continuous(high = "navy", low = "skyblue")

mm
