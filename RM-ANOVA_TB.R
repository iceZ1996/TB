# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================
library(tidyverse)
library(readxl)
library(rstatix) 
library(ggpubr)  


data  = read_xlsx("data_4.xlsx")


data_long <- data %>%
  pivot_longer(
    cols = value1:value6,  
    names_to = "subject",   
    values_to = "GIR"      
  ) %>%
  filter(!(group == "chABC" & subject == "value6")) %>%  
  mutate(
    subject = paste0(group, "_", str_remove(subject, "value")),  
    group = factor(group, levels=c("chABC", "Vehicle")),         
    time = factor(time, levels = c(-15, -5, 0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120)), 
    phase = ifelse(time %in% c(-15, -5, 0), "Basal", "Clamp")    
  )


res.aov <- anova_test(
  data = filter(data_long, phase == "Clamp"),  
  dv = GIR,        
  wid = subject,   
  within = time,   
  between = group  
)

anova_results <- get_anova_table(res.aov)  
print(anova_results)   


posthoc <- data_long %>%
  filter(phase == "Clamp") %>%    
  group_by(time) %>%            
  t_test(GIR ~ group) %>%        
  #adjust_pvalue(method = "bonferroni") %>%  
  add_significance()              

print(posthoc)  


