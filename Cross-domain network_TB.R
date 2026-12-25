# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================
library(phyloseq)
library(ggClusterNet)

metadata = read.delim("C:/Users/Lenovo/Desktop/LY/metadata.tsv")
head(metadata)
row.names(metadata) = metadata$SampleID
otutab = read.table("C:/Users/Lenovo/Desktop/LY/otutab.txt", header=T, row.names=1, sep="\t", comment.char="", stringsAsFactors = F)
taxonomy = read.delim("C:/Users/Lenovo/Desktop/LY/taxonomy.txt", header=T, row.names=1, sep="\t", comment.char="", stringsAsFactors = F)
head(taxonomy )

library(phyloseq)

ps = phyloseq(sample_data(metadata),otu_table(as.matrix(otutab), taxa_are_rows=TRUE), tax_table(as.matrix(taxonomy)))
ps
saveRDS(ps,"C:/Users/Lenovo/Desktop/LY/ps_16S.rds")



metadata = read.delim("C:/Users/Lenovo/Desktop/LY/metadata.tsv")
row.names(metadata) = metadata$SampleID
otutab = read.table("C:/Users/Lenovo/Desktop/LY/otuITS.txt",header=T, row.names=1, sep="\t", comment.char="", stringsAsFactors = F)
taxonomy = read.delim("C:/Users/Lenovo/Desktop/LY/taxITS.txt",header=T, row.names=1, sep="\t", comment.char="", stringsAsFactors = F)
head(taxonomy )


library(phyloseq)
ps = phyloseq(sample_data(metadata),otu_table(as.matrix(otutab), taxa_are_rows=TRUE), tax_table(as.matrix(taxonomy)))
ps

saveRDS(ps,"C:/Users/Lenovo/Desktop/LY/ps_ITS.rds")


ps16 = readRDS("C:/Users/Lenovo/Desktop/LY/ps_16S.rds")

map =  phyloseq::sample_data(ps16)

head(map)
map$Group = "one"


psIT = readRDS("C:/Users/Lenovo/Desktop/LY/ps_ITS.rds")

map =  phyloseq::sample_data(psIT)

head(map)
map$Group = "one"



library(EasyMicrobiome)
library(dplyr)
ps.merge <- merge16S_ITS (ps16,psIT,N16s =500,NITS = 500)
ps.merge

result <- corBiostripe(ps = ps.merge)



cor = result[[1]]
dim(cor)
library(vegan)

tax = as.data.frame((vegan_tax(ps.merge)))

netClu = data.frame(ID = row.names(tax),group = tax$filed)

head(netClu)



library(phyloseq)
library(igraph)
library(network)
library(sna)
library(tidyverse)
library(ggClusterNet)
result2 = PolygonClusterG(cor = cor,nodeGroup =netClu,zoom = 3,zoom2 = 1 )
node = result2[[1]]
head(node)


library(dplyr)


nodes <- node %>% 
  inner_join(netClu ,by =c("elements" = "ID") )
head(nodes)

write.csv(nodes,"C:/Users/Lenovo/Desktop/LYnodes.csv")

edge = edgeBuild(cor = cor,node = node)
head(edge)
write.csv(edge,"C:/Users/Lenovo/Desktop/LYedge.csv")


library(ggplot2)

pnet <- ggplot() + geom_segment(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor)), data = edge, size = 0.5) +
  
  geom_point(aes(X1, X2,fill = group),pch = 21, data = nodes) +
  
  scale_colour_brewer(palette = "Set1") + 
  
  theme_void()


pnet

ggsave("./1.png",pnet,width = 6,height = 10)