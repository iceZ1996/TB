# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================
rm(list = ls())
library(WGCNA)

otu_table <- read.csv("1.csv",header = T,sep= ",",row.names = 1)

rel_abundance = apply(otu_table, 2, function(x) x/sum(x))  

rel_abundance
mean_rel_abundance = rowMeans(rel_abundance)    

low_rel_abundance_otu = rownames(otu_table)[mean_rel_abundance < 0.0001]  
otu_table_filtered = otu_table[!(rownames(otu_table) %in% low_rel_abundance_otu), ]  

freq = apply(otu_table_filtered, 1, function(x) sum(x > 0)/length(x))

keep = freq >= 1/2   

otu = otu_table_filtered[keep, ] 

comm = t(otu)

cor = corAndPvalue(t(otu),y=NULL,use = "pairwise.complete.obs", 
                   alternative='two.sided',method='spearman')  

r = cor$cor 
p = cor$p                       
p = p.adjust(p, method = 'BH')  

r[p > 0.001 | abs(r) < 0.75] = 0

cormatrix = data.frame(r)

write.csv(cormatrix, "cormatrix—A.csv")



library(igraph)
g = graph_from_adjacency_matrix(r,mode="undirected",weighted=TRUE,diag = FALSE)
g
g = delete.vertices(g, names(degree(g)[degree(g) == 0]))  

E(g)$corr = E(g)$weight            
E(g)$weight = abs(E(g)$weight)     


tax = read.csv('all.csv', row.names=1, header=T)    

tax = tax[as.character(V(g)$name), ]                 
V(g)$Kingdom = tax$Kingdom                           
V(g)$Phylum = tax$Phylum                             
V(g)$Class = tax$Class                               
V(g)$Order = tax$Order                               
V(g)$Family = tax$Family                             
V(g)$Genus = tax$Genus                              
V(g)$Species = tax$Species                          

node_list = data.frame(
  label = names(V(g)),
  kingdom = V(g)$Kingdom,
  phylum = V(g)$Phylum,
  class = V(g)$Class,
  order = V(g)$Order,
  family = V(g)$Family,
  genus=V(g)$Genus,
  species = V(g)$Species)                             

head(node_list)
write.csv(node_list, 'network.node_list_A.csv')         

edge = data.frame(as_edgelist(g))                      
edge_list = data.frame(
  source = edge[[1]],
  target = edge[[2]],
  weight = E(g)$weight,
  correlation = E(g)$corr
)

head(edge_list)
write.csv(edge_list, 'network.edge_list_A.csv')         

                         
write_graph(g, "networkgraphml_otu_A.graphml","graphml")

nodes_num = length(V(g))                
nodes_num

edges_num = length(E(g))                
edges_num

positive.cor_num = sum(E(g)$corr>0)      
positive.cor_num

negative.cor_num = sum(E(g)$corr<0)      
negative.cor_num

average_degree = mean(degree(g))          
average_degree

average_path_length = average.path.length(g, directed = FALSE)    
average_path_length

network_diameter = diameter(g, directed = FALSE)                  
network_diameter

network_density = graph.density(g)                               
network_density

clustering_coefficient = transitivity(g)                         
clustering_coefficient

network_parameter = data.frame(nodes_num, 
                               edges_num, 
                               positive.cor_num, 
                               negative.cor_num, 
                               average_degree,
                               average_path_length,
                               network_diameter, 
                               network_density,
                               clustering_coefficient                               
)

network_parameter
write.csv(network_parameter, 'network_parameter_A.csv')                                  

otu1 = otu
otu1[otu1>0] = 1

write.csv(otu1, 'adjacent_matrix_A.csv')



library(igraph)


set.seed(123)


communities <- cluster_fast_greedy(g)

comm_membership <- membership(communities)


node_degree <- degree(g)


module_mean <- tapply(node_degree, comm_membership, mean)
module_sd <- tapply(node_degree, comm_membership, sd)


Zi <- ifelse(module_sd[comm_membership] != 0,
             (node_degree - module_mean[comm_membership]) / module_sd[comm_membership],
             0)


module_connections <- matrix(0, nrow=length(V(g)), ncol=max(comm_membership))


for (v in V(g)) {
  neighbors_of_v <- neighbors(g, v)
  modules_of_neighbors <- comm_membership[neighbors_of_v]
  module_connections[v, ] <- table(factor(modules_of_neighbors, levels=1:max(comm_membership)))
}


Pi <- 1 - rowSums((module_connections / node_degree)^2)


zi_pi_metrics <- data.frame(
  name = V(g)$name,
  Zi = Zi,
  Pi = Pi
)


zi_pi_metrics$type <- ifelse(zi_pi_metrics$Zi > 2.5 & zi_pi_metrics$Pi < 0.62, "Module hubs",
                             ifelse(zi_pi_metrics$Zi < 2.5 & zi_pi_metrics$Pi > 0.62, "Connectors",
                                    ifelse(zi_pi_metrics$Zi > 2.5 & zi_pi_metrics$Pi > 0.62, "Network hubs",
                                           "Peripherals")))


write.csv(zi_pi_metrics, "zi_pi_metrics_A.csv", row.names = FALSE)

library(ggplot2)

p <- ggplot(zi_pi_metrics, aes(x = Pi, y = Zi, color = type)) +
  geom_point(alpha = 0.7, size = 3) +
  theme_minimal() +
  labs(
    x = "Among-module conectivities (Pi)",
    y = "Within-module conectivities (Zi)",
    color = "Node Type"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.position = "right"
  ) +
  geom_vline(xintercept = 0.62, linetype = "dashed", alpha = 0.5) +
  geom_hline(yintercept = 2.5, linetype = "dashed", alpha = 0.5)

p


ggsave("zi-pi_A(otu).pdf", p, width = 20, height = 20, dpi = 900)



row.names(cormatrix)<-colnames(cormatrix)<-colnames(comm) # if processed using MENAP, OTU order should match in the original OTU table and the correlation matrix downloaded from MENAP.

cormatrix2<-cormatrix*(abs(cormatrix)>=0.75)  #only keep links above the cutoff point
cormatrix2[is.na(cormatrix2)]<-0
diag(cormatrix2)<-0    #no links for self-self    
sum(abs(cormatrix2)>0)/2  #this should be the number of links. 
sum(colSums(abs(cormatrix2))>0)  # node number: number of species with at least one linkage with others.

network.raw<-cormatrix2[colSums(abs(cormatrix2))>0,colSums(abs(cormatrix2))>0]
sp.ra2<-rel_abundance[colSums(abs(cormatrix2))>0]
sum(row.names(network.raw)==names(sp.ra2))  #check if matched



rand.remov.once<-function(netRaw, rm.percent, sp.ra, abundance.weighted=T){
  id.rm<-sample(1:nrow(netRaw), round(nrow(netRaw)*rm.percent))
  net.Raw=netRaw #don't want change netRaw
  net.Raw[id.rm,]=0;  net.Raw[,id.rm]=0;   ##remove all the links to these species
  if (abundance.weighted){
    net.stength= net.Raw*sp.ra
  } else {
    net.stength= net.Raw
  }
  
  sp.meanInteration<-colMeans(net.stength)
  
  id.rm2<- which(sp.meanInteration<=0)  ##remove species have negative interaction or no interaction with others
  remain.percent<-(nrow(netRaw)-length(id.rm2))/nrow(netRaw)

  
  remain.percent
}

rm.p.list=seq(0.05,0.2,by=0.05)
rmsimu<-function(netRaw, rm.p.list, sp.ra, abundance.weighted=T,nperm=100){
  t(sapply(rm.p.list,function(x){
    remains=sapply(1:nperm,function(i){
      rand.remov.once(netRaw=netRaw, rm.percent=x, sp.ra=sp.ra, abundance.weighted=abundance.weighted)
    })
    remain.mean=mean(remains)
    remain.sd=sd(remains)
    remain.se=sd(remains)/(nperm^0.5)
    result<-c(remain.mean,remain.sd,remain.se)
    names(result)<-c("remain.mean","remain.sd","remain.se")
    result
  }))
}


Weighted.simu<-rmsimu(netRaw=network.raw, rm.p.list=seq(0.05,1,by=0.05), sp.ra=sp.ra2, abundance.weighted=T,nperm=100)
Unweighted.simu<-rmsimu(netRaw=network.raw, rm.p.list=seq(0.05,1,by=0.05), sp.ra=sp.ra2, abundance.weighted=F,nperm=100)

dat1<-data.frame(Proportion.removed=rep(seq(0.05,1,by=0.05),2),rbind(Weighted.simu,Unweighted.simu),
                 weighted=rep(c("weighted","unweighted"),each=20))

currentdat<-dat1

write.csv(currentdat,"random_removal_A.csv")




library(ggplot2)


ggplot(currentdat[currentdat$weighted=="weighted",], aes(x=Proportion.removed, y=remain.mean)) + 
  geom_line()+
  geom_pointrange(aes(ymin=remain.mean-remain.sd, ymax=remain.mean+remain.sd),size=0.2)+
  xlab("Proportion of species removed")+
  ylab("Proportion of species remained")+
  theme_light()


ggplot(currentdat[currentdat$weighted=="unweighted",], aes(x=Proportion.removed, y=remain.mean)) + 
  geom_line()+
  geom_pointrange(aes(ymin=remain.mean-remain.sd, ymax=remain.mean+remain.sd),size=0.2)+
  xlab("Proportion of species removed")+
  ylab("Proportion of species remained")+
  theme_light()


row.names(cormatrix)<-colnames(cormatrix)<-colnames(comm) # if processed using MENAP, OTU order should match in the original OTU table and the correlation matrix downloaded from MENAP.

cormatrix2<-cormatrix*(abs(cormatrix)>=0.75)  #only keep links above the cutoff point
cormatrix2[is.na(cormatrix2)]<-0
diag(cormatrix2)<-0    #no links for self-self    
sum(abs(cormatrix2)>0)/2  #this should be the number of links. 
sum(colSums(abs(cormatrix2))>0)  # node number: number of species with at least one linkage with others.

network.raw<-cormatrix2[colSums(abs(cormatrix2))>0,colSums(abs(cormatrix2))>0]
sp.ra2<-rel_abundance[colSums(abs(cormatrix2))>0]
sum(row.names(network.raw)==names(sp.ra2))  #check if matched



node.attri<-read.csv("zi_pi_metrics_A.csv",header = T)
head(node.attri)
module.hub<-as.character(node.attri$name[node.attri$Zi > 2.5 | node.attri$Pi > 0.62])  #节点选择
head(module.hub)


rand.remov2.once<-function(netRaw, rm.num, keystonelist, sp.ra, abundance.weighted=T){
  rm.num2<-ifelse(rm.num > length(keystonelist), length(keystonelist), rm.num)
  id.rm<-sample(keystonelist, rm.num2)
  net.Raw=netRaw #don't want change netRaw
  
  net.new=net.Raw[!names(sp.ra) %in% id.rm, !names(sp.ra) %in% id.rm]   ##remove all the links to these species
  if (nrow(net.new)<2){
    0
  } else {
    sp.ra.new=sp.ra[!names(sp.ra) %in% id.rm]
    
    if (abundance.weighted){
      net.stength= net.new*sp.ra.new
    } else {
      net.stength= net.new
    }
    
    sp.meanInteration<-colMeans(net.stength)
    
    
    while ( length(sp.meanInteration)>1 & min(sp.meanInteration) <=0){
      id.remain<- which(sp.meanInteration>0) 
      net.new=net.new[id.remain,id.remain]
      sp.ra.new=sp.ra.new[id.remain]
      
      if (abundance.weighted){
        net.stength= net.new*sp.ra.new
      } else {
        net.stength= net.new
      }
      
      if (length(net.stength)>1){
        sp.meanInteration<-colMeans(net.stength)
      } else{
        sp.meanInteration<-0
      }
      
    }
    
    remain.percent<-length(sp.ra.new)/length(sp.ra)
    
    remain.percent}
}

rm.p.list = seq(0.05,0.2,by=0.05)
rmsimu<-function(netRaw, rm.p.list, keystonelist,sp.ra, abundance.weighted=T,nperm=100){
  t(sapply(rm.p.list,function(x){
    remains=sapply(1:nperm,function(i){
      rand.remov2.once(netRaw=netRaw, rm.num=x, keystonelist=keystonelist, sp.ra=sp.ra, abundance.weighted=abundance.weighted)
    })
    remain.mean=mean(remains)
    remain.sd=sd(remains)
    remain.se=sd(remains)/(nperm^0.5)
    result<-c(remain.mean,remain.sd,remain.se)
    names(result)<-c("remain.mean","remain.sd","remain.se")
    result
  }))
}

Weighted.simu<-rmsimu(netRaw=network.raw, rm.p.list=1:length(module.hub),keystonelist=module.hub, sp.ra=sp.ra2, abundance.weighted=T,nperm=100)
Unweighted.simu<-rmsimu(netRaw=network.raw, rm.p.list=1:length(module.hub), keystonelist=module.hub, sp.ra=sp.ra2, abundance.weighted=F,nperm=100)

dat2<-data.frame(Number.hub.removed=rep(1:length(module.hub),2),rbind(Weighted.simu,Unweighted.simu),
                 weighted=rep(c("weighted","unweighted"),each=length(module.hub)))

currentdat = dat2
write.csv(currentdat,"targeted_deletion_results_A.csv")


library(ggplot2)

currentdat$Number.hub.removed

ggplot(currentdat[currentdat$weighted=="weighted",], aes(x=Number.hub.removed, y=remain.mean)) + 
  geom_line()+
  geom_pointrange(aes(ymin=remain.mean-remain.sd, ymax=remain.mean+remain.sd),size=0.2)+
  xlab("Number of module hubs removed")+
  ylab("Proportion of species remained")+
  theme_light()

ggplot(currentdat[currentdat$weighted=="unweighted",], aes(x=Number.hub.removed, y=remain.mean)) + 
  geom_line()+
  geom_pointrange(aes(ymin=remain.mean-remain.sd, ymax=remain.mean+remain.sd),size=0.2)+
  xlab("Number of module hubs removed")+
  ylab("Proportion of species remained")+
  theme_light()



row.names(cormatrix)<-colnames(cormatrix)<-colnames(comm) 

cormatrix2<-cormatrix*(abs(cormatrix)>=0.75)  
cormatrix2[is.na(cormatrix2)]<-0
diag(cormatrix2)<-0     
cormatrix2[abs(cormatrix2)>0]<-1 
g = graph_from_adjacency_matrix(as.matrix(cormatrix2), mode="undirected", weighted = NULL, diag = FALSE, add.colnames = NULL) 

iso_node_id = which(degree(g)==0)
g2 = delete.vertices(g, iso_node_id) 


length(V(g2));length(E(g2))   


library(ggClusterNet)
node.vul<-info.centrality.vertex(g2)
max(node.vul)










library("multtest")
library(reshape2)
library(tidyverse)
library(igraph)
library(ggraph)



calNetwork <- function(data = data,filter = FALSE,
                       n = 3,method = "spearman",
                       cutoff_cor = 0.6, cutoff_p = 0.05){
  require(WGCNA)
  require("multtest")
  require(reshape2)
  require(tidyverse)
  cutoff_cor <- cutoff_cor
  cutoff_p <- cutoff_p
  if(filter){
    dat2 <- data[,colSums(data!= "0") > n]
  } else{
    dat2 <- data[,colSums(data!= "0") > round(nrow(data)/2,0)]
  }
  set.seed(123)
  dat_net <- corAndPvalue(dat2,method = method)
  dat_cor <- dat_net$cor#select correlation
  dat_p <- dat_net$p#select p values
  dat_cor[upper.tri(dat_cor,diag=TRUE)]=NA
  dat_p[upper.tri(dat_p,diag=TRUE)]=NA
  dat_cor_melt <- melt(dat_cor)
  dat_p_melt <- melt(dat_p)
  colnames(dat_cor_melt) <- c("from","to","correlation")
  colnames(dat_p_melt) <- c("from","to","p")
  dat_cor_melt %>%
    left_join(dat_p_melt, by = c("from","to")) %>%
    dplyr::filter(p!="NA") %>%
    arrange(p) -> dat_net
  
  procs <- c("ABH")#select benjamini
  p.adjust <- mt.rawp2adjp(dat_net$p,procs)
  dat_net2 <- data.frame(dat_net,p.adjust$adjp) %>%
    dplyr::filter(abs(correlation)> cutoff_cor,ABH < cutoff_p) %>%
    dplyr::select(from:correlation,ABH)
  colnames(dat_net2) <- c("from","to","correlation","adjust.p")
  return(dat_net2)
}


calNetParameters <- function(data = bac_graph){
  require(igraph)
  require(tidyverse)
  set.seed(123)
  Node <- length(V(data))
  Edge <- length(E(data))
  Positive_edge <- nrow(get.edge.attribute(data)[[1]] %>%
                          as_tibble() %>%
                          dplyr::filter(value > 0))
  Negative_edge <- nrow(get.edge.attribute(data)[[1]] %>%
                          as_tibble() %>%
                          dplyr::filter(value < 0))
  Average_density <- graph.density(data)
  Transitivity <- transitivity(data, type="global")
  Diameter <- diameter(data)
  Average_path.length<- average.path.length(data)
  Connectivity <- edge_connectivity(data)
  dat <- data.frame(Node,Edge,Positive_edge,
                    Negative_edge,
                    Average_density,
                    Transitivity,
                    Diameter,
                    Average_path.length,
                    Connectivity)
  return(dat)
}



calNetModule <- function(data = graph){
  require(tidyverse)
  require(igraph)
  set.seed(123)
  modules <- cluster_fast_greedy(data)
  modules2 <- list()
  modules3 <- data.frame()
  for(i in seq_along(modules)) {
    modules2[[i]] <- modules[[i]] %>%
      as_tibble() %>%
      mutate(name = value) %>%
      select(-value) %>%
      mutate(module = i)
    modules3 <- rbind(modules3,
                      modules2[[i]])
  }
  dat <- list(modules,modules3)
  return(dat)
}













otu_table <- read.csv("1.csv",header = T,sep= ",",row.names = 1)

rel_abundance = apply(otu_table, 2, function(x) x/sum(x))  

rel_abundance
mean_rel_abundance = rowMeans(rel_abundance)    

low_rel_abundance_otu = rownames(otu_table)[mean_rel_abundance < 0.0001]  # 筛除低丰度物种
otu_table_filtered = otu_table[!(rownames(otu_table) %in% low_rel_abundance_otu), ]  

freq = apply(otu_table_filtered, 1, function(x) sum(x > 0)/length(x))

keep = freq >= 1/2   

otu = otu_table_filtered[keep, ] 

comm = t(otu)

cor = corAndPvalue(t(otu),y=NULL,use = "pairwise.complete.obs", 
                   alternative='two.sided',method='spearman')  

r = cor$cor 
p = cor$p                       
p = p.adjust(p, method = 'BH')  

r[p > 0.001 | abs(r) < 0.75] = 0

cormatrix = data.frame(r)

write.csv(cormatrix, "cormatrix—A1.csv")



g = graph_from_adjacency_matrix(r,mode="undirected",weighted=TRUE,diag = FALSE) 
g
g = delete.vertices(g, names(degree(g)[degree(g) == 0]))     

E(g)$corr = E(g)$weight            
E(g)$weight = abs(E(g)$weight)     


tax = read.csv('all.csv', row.names=1, header=T)     

tax = tax[as.character(V(g)$name), ]                  
V(g)$Kingdom = tax$Kingdom                           
V(g)$Phylum = tax$Phylum                          
V(g)$Class = tax$Class                               
V(g)$Order = tax$Order                             
V(g)$Family = tax$Family                            
V(g)$Genus = tax$Genus                             
V(g)$Species = tax$Species                          

node_list = data.frame(
  label = names(V(g)),
  kingdom = V(g)$Kingdom,
  phylum = V(g)$Phylum,
  class = V(g)$Class,
  order = V(g)$Order,
  family = V(g)$Family,
  genus=V(g)$Genus,
  species = V(g)$Species)                             

head(node_list)
write.csv(node_list, 'network.node_list_A1.csv')       

edge = data.frame(as_edgelist(g))                     
edge_list = data.frame(
  source = edge[[1]],
  target = edge[[2]],
  weight = E(g)$weight,
  correlation = E(g)$corr
)

head(edge_list)
write.csv(edge_list, 'network.edge_list_A1.csv')         
library(tidygraph)


extract_subNet <- function(graph = bac_graph,
                           data = bac,
                           node = bac_nodes,
                           node_id_position = 1){
  colnames(node)[node_id_position] <- "name"
  data %>%
    as_tibble(rownames = "sample") %>%
    reshape2::melt(id.vars = "sample") %>%
    split(.$sample,sample) ->data_melt
  sub_network <- list()
  sub_network2 <- list()
  sub_node <- list()
  sub_edges <- list()
  sub_edge2 <- list()
  sub_netPara <- list()
  sub_netPara <- list()
  sub_netPara2 <- data.frame()
  
  for(i in seq_along(data_melt)) {
    node %>%
      left_join(data_melt[[i]] %>%
                  filter(value >0), by = c("name"= "variable")) %>%
      filter(value!="NA") ->sub_network[[i]]
    sub_network2[[i]] <- induced_subgraph(graph,sub_network[[i]][[1]])
    #parameters
    sub_netPara[[i]] <- calNetParameters(sub_network2[[i]])
    sub_netPara2 <- rbind(sub_netPara2,sub_netPara[[i]]) %>%
      data.frame()
    ##node
    sub_node[[i]] <- tibble(otu_ID = get.vertex.attribute(sub_network2[[i]])[[1]] ,
                            degree = get.vertex.attribute(sub_network2[[i]])[[2]])
    ##sub network edges
    get.edgelist(sub_network2[[i]]) %>%
      data.frame() %>%
      as_tibble() ->sub_edges[[i]]
    
    colnames(sub_edges[[i]]) <- c("from","to")
    
    sub_edge2[[i]] <- tibble(sub_edges[[i]],
                             correlation = get.edge.attribute(sub_network2[[i]])[[1]],
                             adjust.p = get.edge.attribute(sub_network2[[i]])[[2]])
  }
  names(sub_edge2) <- names(data_melt)
  names(sub_node) <- names(data_melt)
  rownames(sub_netPara2) <- rownames(data)
  sub_netPara2 %>%
    as_tibble(rownames = "sample") ->sub_netPara2
  sub_network_results <- list(sub_netPara2,sub_node,sub_edge2)
  names(sub_network_results) <- c("sub_networkParameters","node","edge")
  return(sub_network_results)
}









bac_subNet <-extract_subNet(graph = g, data = t(otu), node = node_list)
bac_subNet$sub_networkParameters


write.csv(bac_subNet$sub_networkParameters, file = "sub_network_parameters—A_otu.csv")