# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================
library(vegan)
library(ggplot2)

data(varechem)
head(varechem[,1:5])  

data(varespec)
head(varespec[,1:5])

spe_dist <- vegdist(varespec, method = "bray")

env_dist <- vegdist(scale(varechem), method = "euclidean")

set.seed(123)  
mds_species <- monoMDS(spe_dist)

mds_env <- monoMDS(env_dist)

cat("物种数据应力值:", mds_species$stress, "\n")
cat("环境数据应力值:", mds_env$stress, "\n")

pro_result <- procrustes(mds_species, mds_env, symmetric = TRUE)
summary(pro_result)

set.seed(123)
pro_test <- protest(mds_species, mds_env, permutations = 999)
pro_test

pro_points <- data.frame(
  species_x = pro_result$Yrot[,1],
  species_y = pro_result$Yrot[,2],
  env_x = pro_result$X[,1],
  env_y = pro_result$X[,2],
  sample = rownames(pro_result$Yrot)
)

ggplot() +
  geom_segment(data = pro_points,
               aes(x = species_x, y = species_y, 
                   xend = env_x, yend = env_y),
               arrow = arrow(length = unit(0.2, "cm")), 
               color = "gray70", alpha = 0.8) +
  geom_point(data = pro_points, 
             aes(x = species_x, y = species_y), 
             color = "#E41A1C", size = 3, shape = 17) +  
  geom_point(data = pro_points, 
             aes(x = env_x, y = env_y), 
             color = "#377EB8", size = 3, shape = 19) + 
  geom_text(data = pro_points, 
            aes(x = species_x, y = species_y, label = sample), 
            vjust = -1, size = 3) +
  labs(title = "物种组成与环境因子的普氏分析",
       subtitle = paste("M² =", round(pro_test$ss, 3), 
                        " p =", pro_test$signif),
       x = "Dimension 1", y = "Dimension 2") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        legend.position = "none") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey") +
  annotate("text", x = Inf, y = Inf, 
           label = paste("相关性 =", round(pro_test$scale, 3)),
           hjust = 1.1, vjust = 1.5)
