library(microeco)
library(mecodev)
library(vegan)
library(dplyr)
library(tidyverse)
library(cowplot)
library(amplicon)
library(ape)
library(magrittr)
library(lmerTest)
library(qcmi)
library(igraph)
library(ggraph)
library(ggnetwork)
library(sna)
library(geomnet)
library(meconetcomp)
library(ggClusterNet)
library(rgexf)
library(pheatmap)
library(aplot)
library(agricolae)
library(vegan)
library(SpiecEasi)
library(NetCoMi)
library(phyloseq)
library(spaa)
library(EcolUtils)
library(iCAMP)
library(multcompView)
library(linkET)

setwd("D:/Document/Biocrust/Biocrust-new")
font=theme(axis.title=element_text(size=13),axis.text = element_text(size=12,colour = 'black'),
           strip.text = element_text(size=12),legend.title = element_text(size = 12),
           legend.text = element_text(size = 12))#11.6inches

#####Prokaryote#####
asv_P <- read.csv("Prokaryote.csv",row.names = 1)
group_P <- read.csv("group.csv",row.names = 1)
tax_P <- read.csv("taxonomy-Prokaryote.csv",row.names = 1)

data_P <- microtable$new(otu_table=asv_P,sample_table = group_P,tax_table = tax_P)
###smoothing###
colSums(data_P$otu_table) 
max(colSums(data_P$otu_table))
min(colSums(data_P$otu_table))

otu_nom_P <- data.frame(t(rrarefy(t(asv_P), min(colSums(asv_P)))))
otu_nom_P
max(colSums(otu_nom_P))
min(colSums(otu_nom_P))

data_P_new <- microtable$new(otu_table = otu_nom_P,sample_table = group_P,tax_table = tax_P)

###filter###
data_P_new$filter_taxa(freq = 0.25)
write.csv(data.frame(data_P_new$otu_table),"ASV-P_filtering.csv")
write.csv(data.frame(data_P_new$tax_table),"taxonomy-P_filtering.csv")

#####Eukaryote#####
asv_E <- read.csv("Eukaryote.csv",row.names = 1)
group_E <- read.csv("group.csv",row.names = 1)
tax_E <- read.csv("taxonomy-Eukaryote.csv",row.names = 1)

data_E <- microtable$new(otu_table=asv_E,sample_table = group_E,tax_table = tax_E)
###smoothing###
colSums(data_E$otu_table) 
max(colSums(data_E$otu_table))
min(colSums(data_E$otu_table))

otu_nom_E <- data.frame(t(rrarefy(t(asv_E), min(colSums(asv_E)))))
otu_nom_E
max(colSums(otu_nom_E))
min(colSums(otu_nom_E))

data_E_new <- microtable$new(otu_table = otu_nom_E,sample_table = group_E,tax_table = tax_E)

###filter###
data_E_new$filter_taxa(freq = 0.25)
write.csv(data.frame(data_E_new$otu_table),"ASV-E_filtering.csv")
write.csv(data.frame(data_E_new$tax_table),"taxonomy-E_filtering.csv")

#####Prokaryote+Eukaryote#####
##Network calculation##
asv_P <- read.csv("ASV-P_filtering.csv",row.names = 1)
group_P <- read.csv("group.csv",row.names = 1)
tax_P <- read.csv("taxonomy-P_filtering.csv",row.names = 1)
ps_P <- trans_ps(otu_table=asv_P,taxa_table=tax_P,sample_data = sample_data(group_P))
ps_P <- filter_ps(ps_P,abundance.threshold = 500)
write.csv(t(vegan_otu(ps_P)),"ASV-P_qcmi.csv")
write.csv(vegan_tax(ps_P),"taxonomy-P_qcmi.csv")

asv_E <- read.csv("ASV-E_filtering.csv",row.names = 1)
group_E <- read.csv("group.csv",row.names = 1)
tax_E <- read.csv("taxonomy-E_filtering.csv",row.names = 1)
ps_E <- trans_ps(otu_table=asv_E,taxa_table=tax_E,sample_data = sample_data(group_E))
ps_E <- filter_ps(ps_E,abundance.threshold = 500)
write.csv(t(vegan_otu(ps_E)),"ASV-E_qcmi.csv")
write.csv(vegan_tax(ps_E),"taxonomy-E_qcmi.csv")

ps_P_E <- merge16S_ITS(ps16s = ps_P,psITS = ps_E,N16s = 0,NITS = 0,dat1.lab = "P",dat2.lab = "E")
write.csv(t(vegan_otu(ps_P_E)),"ASV-P_E_qcmi.csv")
write.csv(vegan_tax(ps_P_E),"taxonomy-P_E_qcmi.csv")

#########=======Network calculation=======#########
soil_amp_network <- list()##create a list for depositing multiple networks

#####Prokaryote#####
asv_P <- read.csv("ASV-P_qcmi.csv",row.names = 1)
group_P <- read.csv("group.csv",row.names = 1)
tax_P <- read.csv("taxonomy-P_qcmi.csv",row.names = 1)

data_P <- microtable$new(otu_table=asv_P,sample_table = group_P,tax_table = tax_P)

tmp <- clone(data_P)
tmp <- trans_network$new(dataset=tmp,cor_method = NULL)
tmp$cal_network(network_method = "SpiecEasi",delete_unlinked_nodes = F)
soil_amp_network$P <- tmp

#####Eukaryote#####
asv_E <- read.csv("ASV-E_qcmi.csv",row.names = 1)
group_E <- read.csv("group.csv",row.names = 1)
tax_E <- read.csv("taxonomy-E_qcmi.csv",row.names = 1)

data_E <- microtable$new(otu_table=asv_E,sample_table = group_E,tax_table = tax_E)

tmp <- clone(data_E)
tmp <- trans_network$new(dataset=tmp,cor_method = NULL)
tmp$cal_network(network_method = "SpiecEasi",delete_unlinked_nodes = F)
soil_amp_network$E <- tmp

#####Prokaryote+Eukaryote#####
asv_P_E <- read.csv("ASV-P_E_qcmi.csv",row.names = 1)
group_P_E <- read.csv("group.csv",row.names = 1)
tax_P_E <- read.csv("taxonomy-P_E_qcmi.csv",row.names = 1)

data_P_E <- microtable$new(otu_table=asv_P_E,sample_table = group_P_E,tax_table = tax_P_E)

tmp <- clone(data_P_E)
tmp <- trans_network$new(dataset=tmp,cor_method = NULL)
tmp$cal_network(network_method = "SpiecEasi",delete_unlinked_nodes = F)
soil_amp_network$P_E <- tmp

write.graph(soil_amp_network$P$res_network,"P_microeco.graphml",format = "graphml")
write.graph(soil_amp_network$E$res_network,"E_microeco.graphml",format = "graphml")
write.graph(soil_amp_network$P_E$res_network,"P_E_microeco.graphml",format = "graphml")

write.csv(igraph::as_data_frame(soil_amp_network$P$res_network, what = "vertices"),"P_microeco_node.csv")
write.csv(igraph::as_data_frame(soil_amp_network$E$res_network, what = "vertices"),"E_microeco_node.csv")
write.csv(igraph::as_data_frame(soil_amp_network$P_E$res_network, what = "vertices"),"P_E_microeco_node.csv")

soil_amp_network$P$get_edge_table()
soil_amp_network$E$get_edge_table()
soil_amp_network$P_E$get_edge_table()
write.csv(soil_amp_network$P$res_edge_table,"P_microeco_edge.csv")
write.csv(soil_amp_network$E$res_edge_table,"E_microeco_edge.csv")
write.csv(soil_amp_network$P_E$res_edge_table,"P_E_microeco_edge.csv")

soil_amp_network%<>%cal_module(undirected_method ="cluster_fast_greedy")###modularity
tmp <- cal_network_attr(soil_amp_network)###topological attributes
write.csv(tmp,"Topological attributes.csv")

#########=======Niche width=======#########
asv_P <- read.csv("ASV-P_qcmi.csv",row.names = 1)%>%t()
set.seed(123)
spec_gen_P <- spec.gen(asv_P, niche.width.method = 'levins', 
                       perm.method = 'quasiswap', n = 1000, probs = c(0.025, 0.975))
write.csv(spec_gen_P, 'spec_gen_P.csv')

asv_P <- read.csv("ASV-P_qcmi.csv",row.names = 1)
group_P <- read.csv("group.csv",row.names = 1)
tax_P <- read.csv("spec_gen_P.csv",row.names = 1)%>%select(sign)
data_P <- microtable$new(otu_table=asv_P,sample_table = group_P,tax_table = tax_P)
ab_P <- trans_abund$new(dataset=data_P,taxrank = "sign",ntaxa=3,groupmean = "treats")
write.csv(ab_P$data_abund,"Generalists-Prokaryote.csv")
ab2_P <- trans_abund$new(dataset=data_P,taxrank = "sign",ntaxa=3)
write.csv(ab2_P$data_abund,"Generalists_sample-Prokaryote.csv")

asv_E <- read.csv("ASV-E_qcmi.csv",row.names = 1)%>%t()
set.seed(123)
spec_gen_E <- spec.gen(asv_E, niche.width.method = 'levins', 
                       perm.method = 'quasiswap', n = 1000, probs = c(0.025, 0.975))
write.csv(spec_gen_E, 'spec_gen_E.csv')

asv_E <- read.csv("ASV-E_qcmi.csv",row.names = 1)
group_E <- read.csv("group.csv",row.names = 1)
tax_E <- read.csv("spec_gen_E.csv",row.names = 1)%>%select(sign)
data_E <- microtable$new(otu_table=asv_E,sample_table = group_E,tax_table = tax_E)
ab_E <- trans_abund$new(dataset=data_E,taxrank = "sign",ntaxa=3,groupmean = "treats")
write.csv(ab_E$data_abund,"Generalists-Eukaryote.csv")
ab2_E <- trans_abund$new(dataset=data_E,taxrank = "sign",ntaxa=3)
write.csv(ab2_E$data_abund,"Generalists_sample-Eukaryote.csv")

#########=======Network visualization=======#########
net_P <- read_graph("P_microeco.graphml",format = "graphml")
net_E <- read_graph("E_microeco.graphml",format = "graphml")
net_P_E <- read_graph("P_E_microeco.graphml",format = "graphml")

###hub score###
net_P <- set_vertex_attr(net_P,"hub.score",V(net_P),hub_score(net_P)$vector)
net_E <- set_vertex_attr(net_E,"hub.score",V(net_E),hub_score(net_E)$vector)
net_P_E <- set_vertex_attr(net_P_E,"hub.score",V(net_P_E),hub_score(net_P_E)$vector)

###generalists###
spec_gen_P <- read.csv("spec_gen_P.csv")%>%mutate(type="Prokaryote")
spec_gen_E <- read.csv("spec_gen_E.csv")%>%mutate(type="Eukaryote")
spec_gen_P_E <- rbind.data.frame(spec_gen_P,spec_gen_E)%>%mutate(generalists=interaction(type,sign))
net_P_E <- set_vertex_attr(net_P_E,"generalists",V(net_P_E),spec_gen_P_E$generalists)

###layout###
ggnet_P <- ggnetwork(net_P,"circle")%>%mutate(type="Prokaryote")
ggnet_E <- ggnetwork(net_E,"circle")%>%mutate(type="Eukaryote")
ggnet_P_E <- ggnetwork(net_P_E,"circle")%>%mutate(type="Prokaryote + Eukaryote")

top5_P <- ggnet_P %>%
  distinct(Phylum, RelativeAbundance) %>%
  arrange(desc(RelativeAbundance)) %>%
  pull(Phylum)%>%
  unique()
ggnet_P2 <- ggnet_P %>%
  mutate(Phylum2 = ifelse(Phylum %in% top5_P[1:5], Phylum, "Others"))

p1 <- ggplot(ggnet_P2, aes(x = x,  y = y, xend = xend,  yend = yend))+
  geom_edges(size=0.5, alpha = 0.5, curvature = 0.25, aes(colour=label),show.legend = F) +
  geom_nodes(aes(size=hub.score,fill=Phylum2), alpha=0.75,shape=21,color="#3D405B")+
  scale_size_continuous(guide = "none")+
  scale_fill_brewer(palette = "Paired")+
  theme_blank()+
  coord_equal()+
  theme(legend.position = "right",legend.box.margin = margin(l=-1.5,t=0,b=0,unit="lines"),
        strip.text = element_text(size=13,face = "bold"),strip.background = element_blank(),
        legend.title = element_blank(),legend.background = element_blank(),
        legend.text = element_text(size = 12),legend.spacing.x = unit(0.01,"lines"))

top5_E <- ggnet_E %>%
  distinct(Phylum, RelativeAbundance) %>%
  arrange(desc(RelativeAbundance)) %>%
  pull(Phylum)%>%
  unique()
ggnet_E2 <- ggnet_E %>%
  mutate(Phylum2 = ifelse(Phylum %in% top5_E[1:5], Phylum, "Others"))

p2 <- ggplot(ggnet_E2, aes(x = x,  y = y, xend = xend,  yend = yend))+
  geom_edges(size=0.5, alpha = 0.5, curvature = 0.25, aes(colour=label),show.legend = F) +
  geom_nodes(aes(size=hub.score,fill=Phylum2), shape=21,color="#3D405B")+
  scale_size_continuous(guide = "none")+
  scale_fill_brewer(palette = "Set3")+
  theme_blank()+
  coord_equal()+
  theme(legend.position = "right",legend.box.margin = margin(l=-1.5,t=0,b=0,unit="lines"),
        strip.text = element_text(size=13,face = "bold"),strip.background = element_blank(),
        legend.title = element_blank(),legend.background = element_blank(),
        legend.text = element_text(size = 12),legend.spacing.x = unit(0.01,"lines"))

letters_df_niche <- data.frame(type=c("Eukaryote","Prokaryote"),.group=c("b","a"))
spec_gen_P_E$type <- factor(spec_gen_P_E$type,levels = c("Prokaryote","Eukaryote"))
p3 <- ggplot(spec_gen_P_E, aes(x = type, y = observed, fill = type)) +
    geom_violin(trim = FALSE, alpha = 0.5) +
    geom_boxplot(width = 0.15, outlier.shape = NA) +
    scale_y_continuous(expand = expansion(mult = c(0.05,0.15)))+
    scale_fill_manual(values = c("#4198AC","#ED8D5A"))+
    theme_cowplot() +
    font+
    theme(
      legend.position="none"
    ) +
    labs(y = "Niche width",x = "Microbial domain") +
    geom_text(
      data = letters_df_niche,
      aes(x = type, y = Inf, label = .group),
      inherit.aes = FALSE,
      vjust = 1.5,size = 4.4
    )

ggnet_P_E$generalists <- factor(ggnet_P_E$generalists,
                                levels = c("Prokaryote.GENERALIST","Prokaryote.SPECIALIST",
                                                                 "Eukaryote.GENERALIST","Eukaryote.SPECIALIST",
                                                                 "Prokaryote.NON SIGNIFICANT","Eukaryote.NON SIGNIFICANT"),
                                labels = c("Prokaryotic generalist","Prokaryotic specialist",
                                           "Eukaryotic generalist","Eukaryotic specialist","Opportunist","Opportunist"))

p4 <- ggplot(ggnet_P_E, aes(x = x,  y = y, xend = xend,  yend = yend))+
  geom_edges(size=0.5, alpha = 0.5, curvature = 0.25, aes(colour=label),show.legend = F) +
  geom_nodes(aes(size=hub.score,fill=generalists),shape=21,color="#3D405B")+
  scale_size_continuous(guide = "none")+
  scale_fill_brewer(palette = "Set2")+
  theme_blank()+
  coord_equal()+
  theme(legend.position = "right",legend.box.margin = margin(l=-1.5,t=0,b=0,unit="lines"),
        strip.text = element_text(size=13,face = "bold"),strip.background = element_blank(),
        legend.title = element_blank(),legend.background = element_blank(),
        legend.text = element_text(size = 12),legend.spacing.x = unit(0.01,"lines"))

total_1 <- plot_grid( p1,p2,p4,
                      align = 'hv', 
                      nrow = 2,
                      ncol=2
)

generalists_P <- read.csv("Generalists-Prokaryote.csv",row.names = 1)
plot_data_P <- generalists_P %>%
  group_by(Sample, Taxonomy) %>%
  summarise(
    Abundance = sum(Abundance),
    .groups = "drop"
  )%>%mutate(type="Prokaryote")
generalists_E <- read.csv("Generalists-Eukaryote.csv",row.names = 1)
plot_data_E <- generalists_E %>%
  group_by(Sample, Taxonomy) %>%
  summarise(
    Abundance = sum(Abundance),
    .groups = "drop"
  )%>%mutate(type="Eukaryote")
plot_data_P_E <- rbind.data.frame(plot_data_P,plot_data_E)
plot_data_P_E$Sample <- factor(plot_data_P_E$Sample,levels = c("LA","DA","AM","M"))
plot_data_P_E$type <- factor(plot_data_P_E$type,levels = c("Prokaryote","Eukaryote"))
plot_data_P_E$Taxonomy <- factor(plot_data_P_E$Taxonomy,levels = c("GENERALIST","SPECIALIST","NON SIGNIFICANT"),
                               labels = c("Generalist","Specialist","Opportunist"))

p5 <- ggplot(plot_data_P_E, aes(Sample, Abundance, fill = Taxonomy)) +
  geom_bar(stat = "identity",width = 0.75) +
  scale_y_continuous(expand = c(0,0))+
  scale_fill_brewer(palette = "Set2")+
  facet_wrap(~type)+
  theme_cowplot()+
  labs(x = "Biocrust stage", y = "Relative abundance (%)",fill = NULL)+
  font

#####iCAMP#####
asv_P <- read.csv("ASV-P_qcmi.csv",row.names = 1)
group_P <- read.csv("group.csv",row.names = 1)
tax_P <- read.csv("taxonomy-P_qcmi.csv",row.names = 1)
ps_P <- trans_ps(otu_table=asv_P,taxa_table=tax_P,sample_data = sample_data(group_P))
tree_P <- rtree(ntaxa(ps_P),rooted = T,tip.label = taxa_names(ps_P))
comm_P <- t(asv_P)
pd_P <- cophenetic(tree_P)
set.seed(123)
qpen.out_P <- qpen(comm = comm_P, pd = pd_P, sig.bNTI = 2, sig.rc = 0.95, rand.time = 1000, nworker = 20)
write.csv(qpen.out_P$ratio,"qpen.out_ratio_P.csv")
write.csv(qpen.out_P$result,"qpen.out_result_P.csv")

res_data_P <- read.csv("qpen.out_result_P.csv",row.names = 1)
res_data_P$group1 <- sub("\\..*", "", res_data_P$sample1)
res_data_P$group2 <- sub("\\..*", "", res_data_P$sample2)
intra_group_bNTI_P <- res_data_P[res_data_P$group1 == res_data_P$group2, ]
plot_qpen_P <- intra_group_bNTI_P[, c("group1", "bMNTD", "bNTI", "BC", "RC")]
colnames(plot_qpen_P)[1] <- "Stage"
plot_qpen_P$Stage <- factor(plot_qpen_P$Stage, levels = c("LA", "DA", "AM", "M"))

asv_E <- read.csv("ASV-P_qcmi.csv",row.names = 1)
group_E <- read.csv("group.csv",row.names = 1)
tax_E <- read.csv("taxonomy-P_qcmi.csv",row.names = 1)
ps_E <- trans_ps(otu_table=asv_E,taxa_table=tax_E,sample_data = sample_data(group_E))
tree_E <- rtree(ntaxa(ps_E),rooted = T,tip.label = taxa_names(ps_E))
comm_E <- t(asv_E)
pd_E <- cophenetic(tree_E)
set.seed(123)
qpen.out_E <- qpen(comm = comm_E, pd = pd_E, sig.bNTI = 2, sig.rc = 0.95, rand.time = 1000, nworker = 20)
write.csv(qpen.out_E$ratio,"qpen.out_ratio_E.csv")
write.csv(qpen.out_E$result,"qpen.out_result_E.csv")

res_data_E <- read.csv("qpen.out_result_E.csv",row.names = 1)
res_data_E$group1 <- sub("\\..*", "", res_data_E$sample1)
res_data_E$group2 <- sub("\\..*", "", res_data_E$sample2)
intra_group_bNTI_E <- res_data_E[res_data_E$group1 == res_data_E$group2, ]
plot_qpen_E <- intra_group_bNTI_E[, c("group1", "bMNTD", "bNTI", "BC", "RC")]
colnames(plot_qpen_E)[1] <- "Stage"
plot_qpen_E$Stage <- factor(plot_qpen_E$Stage, levels = c("LA", "DA", "AM", "M"))

get_letters_nonpara <- function(data, yvar) {
  data_Prokaryote <- data%>%filter(type=="Prokaryote")
  test_res <- pairwise.wilcox.test(data_Prokaryote[[yvar]], data_Prokaryote$Stage, p.adjust.method = "BH")
  p_mat <- test_res$p.value
  levs <- levels(data_Prokaryote$Stage)
  full_p <- matrix(1, nrow = length(levs), ncol = length(levs), dimnames = list(levs, levs))
  for(i in rownames(p_mat)) {
    for(j in colnames(p_mat)) {
      if(!is.na(p_mat[i,j])) {
        full_p[i,j] <- full_p[j,i] <- p_mat[i,j]
      }
    }
  }
  letters_obj <- multcompLetters(full_p, threshold = 0.05,reversed = T)
  letters_df <- data.frame(
    Stage = names(letters_obj$Letters),
    .group = as.character(letters_obj$Letters),
    stringsAsFactors = FALSE
  )
  letters_df$Stage <- factor(letters_df$Stage, levels = levs)
  letters_df$type <- "Prokaryote"
  letters_df2 <- letters_df
  
  data_Eukaryote <- data%>%filter(type=="Eukaryote")
  test_res <- pairwise.wilcox.test(data_Eukaryote[[yvar]], data_Eukaryote$Stage, p.adjust.method = "BH")
  p_mat <- test_res$p.value
  levs <- levels(data_Eukaryote$Stage)
  full_p <- matrix(1, nrow = length(levs), ncol = length(levs), dimnames = list(levs, levs))
  for(i in rownames(p_mat)) {
    for(j in colnames(p_mat)) {
      if(!is.na(p_mat[i,j])) {
        full_p[i,j] <- full_p[j,i] <- p_mat[i,j]
      }
    }
  }
  letters_obj <- multcompLetters(full_p, threshold = 0.05,reversed = T)
  letters_df <- data.frame(
    Stage = names(letters_obj$Letters),
    .group = as.character(letters_obj$Letters),
    stringsAsFactors = FALSE
  )
  letters_df$Stage <- factor(letters_df$Stage, levels = levs)
  letters_df$type <- "Eukaryote"
  letters_df2 <- rbind.data.frame(letters_df2,letters_df)
  letters_df2$type <- factor(letters_df2$type,levels=c("Prokaryote","Eukaryote"))
  return(letters_df2)
}

plot_stage_bc <- function(data, yvar, ylab, method = "mixed"){
  if(method == "mixed"){
    letters_df <- get_letters(data, yvar)
  } else {
    letters_df <- get_letters_nonpara(data, yvar)
  }
  ggplot(data, aes(x = Stage, y = .data[[yvar]], fill = Stage)) +
    geom_violin(trim = FALSE, alpha = 0.5) +
    geom_boxplot(width = 0.15, outlier.shape = NA) +
    scale_y_continuous(expand = expansion(mult = c(0.05,0.15)))+
    scale_fill_manual(values = c("#BFDFD2","#4198ac","#ECB66C","#ED8D5A"))+
    theme_cowplot() +
    facet_wrap(~type,nrow = 2,scales = "free_y")+
    font+
    theme(
      legend.position="none"
    ) +
    labs(y = ylab,x = "Biocrust stage") +
    geom_text(
      data = letters_df,
      aes(x = Stage, y = Inf, label = .group),
      inherit.aes = FALSE,
      vjust = 1.5,size = 4.4
    )
}

plot_qpen <- rbind.data.frame(plot_qpen_P%>%mutate(type="Prokaryote"),plot_qpen_E%>%mutate(type="Eukaryote"))
plot_qpen$type <- factor(plot_qpen$type,levels = c("Prokaryote","Eukaryote"))

p6 <- plot_stage_bc(plot_qpen, "bMNTD", expression(italic(β)*"MNTD"), method = "nonpara")

#####qcmi#####
env <- read.csv("environment.csv",row.names = 1)
geo <- read.csv("geo.csv",row.names = 1)

asv_P_E <- read.csv("ASV-P_E_qcmi.csv",row.names = 1)
group_P_E <- read.csv("group.csv",row.names = 1)
tax_P_E <- read.csv("taxonomy-P_E_qcmi.csv",row.names = 1)
ps_P_E <- trans_ps(otu_table=asv_P_E,taxa_table=tax_P_E,sample_data = sample_data(group_P_E))
edgelist_P_E <- read.csv("P_E_microeco_edge.csv",row.names = 1)
edgelist_P_E$i <- substr(edgelist_P_E$node1,1,1)
edgelist_P_E$j <- substr(edgelist_P_E$node2,1,1)
edgelist_P_E$weight2 <- ifelse(edgelist_P_E$label=="+",edgelist_P_E$weight,-edgelist_P_E$weight)
ig_P_E <- graph_from_edgelist(as.matrix(edgelist_P_E[,1:2]),directed = F)
ig_P_E <- set_edge_attr(ig_P_E,"weight",index=E(ig_P_E),as.numeric(edgelist_P_E[,"weight2"]))
write.csv(cbind.data.frame(node_properties(ig_P_E),hub_score(ig_P_E)$vector),"P_E_node_centrality.csv")

##Sample subsets##
sub_graph_P_E <- list()
for (i in colnames(t(vegan_otu(ps_P_E)))) {
  otu <- t(vegan_otu(ps_P_E))
  sample_i <- otu[,i]
  select_node <- rownames(data.frame(sample_i))[which(data.frame(sample_i) != 0)]
  sub_graph_P_E[[i]] <- induced_subgraph(ig_P_E, select_node)
}
net_sub_P_E <- data.frame(net_properties(sub_graph_P_E[[1]]))
for(i in 2:length(sub_graph_P_E)){
  net_sub_P_E <- cbind.data.frame(net_sub_P_E,net_properties(sub_graph_P_E[[i]]))
}
colnames(net_sub_P_E) <- names(sub_graph_P_E)
density_sub_P_E <- data.frame(edge_density(sub_graph_P_E[[1]]))
for(i in 2:length(sub_graph_P_E)){
  density_sub_P_E <- cbind.data.frame(density_sub_P_E,edge_density(sub_graph_P_E[[i]]))
}
colnames(density_sub_P_E) <- names(sub_graph_P_E)
rownames(density_sub_P_E) <- "density"
net_sub_P_E <- rbind.data.frame(net_sub_P_E,density_sub_P_E)
write.csv(t(net_sub_P_E),"net_sub_P_E.csv")

centrality_sub_P_E <- data.frame(mean(hub_score(sub_graph_P_E[[1]])$vector))
for(i in 2:length(sub_graph_P_E)){
  centrality_sub_P_E <- cbind.data.frame(centrality_sub_P_E,mean(hub_score(sub_graph_P_E[[i]])$vector))
}
colnames(centrality_sub_P_E) <- names(sub_graph_P_E)
write.csv(t(data.frame(centrality_sub_P_E)),"centrality_sub_P_E.csv")

####QCMI calculation####
edgelist_P_E <- read.csv("P_E_microeco_edge.csv",row.names = 1)
ig_P_E <- graph_from_edgelist(as.matrix(edgelist_P_E[,1:2]),directed = F)
edgelist_P_E$weight2 <- ifelse(edgelist_P_E$label=="+",edgelist_P_E$weight,-edgelist_P_E$weight)
edgelist_P_E <- edgelist_P_E[,-c(3,4)]
ig_P_E <- set_edge_attr(ig_P_E,"weight",index=E(ig_P_E),as.numeric(edgelist_P_E[,"weight2"]))
otu_table_P_E <- as.data.frame(t(vegan_otu(ps_P_E)))

results_dl_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                   p=0.05,data=geo,cutoff = 0,method = "dl")
results_moisture_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                         p=0.05,data=env['Moisture'],cutoff = 0,method = "ef")
results_pH_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                   p=0.05,data=env['pH'],cutoff = 0,method = "ef")
results_SOC_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                    p=0.05,data=env['SOC'],cutoff = 0,method = "ef")
results_TN_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                   p=0.05,data=env['TN'],cutoff = 0,method = "ef")
results_TP_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                   p=0.05,data=env['TP'],cutoff = 0,method = "ef")
results_SOC.TN_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                       p=0.05,data=env['SOC.TN'],cutoff = 0,method = "ef")
results_SOC.TP_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                       p=0.05,data=env['SOC.TP'],cutoff = 0,method = "ef")
results_TN.TP_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                      p=0.05,data=env['TN.TP'],cutoff = 0,method = "ef")
results_DOC_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                    p=0.05,data=env['DOC'],cutoff = 0,method = "ef")
results_DON_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                    p=0.05,data=env['DON'],cutoff = 0,method = "ef")
results_Olsen.P_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                        p=0.05,data=env['Olsen.P'],cutoff = 0,method = "ef")
results_LCN_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                    p=0.05,data=env['LCN'],cutoff = 0,method = "ef")
results_LCP_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                    p=0.05,data=env['LCP'],cutoff = 0,method = "ef")
results_LNP_P_E <- assigned_process(link_table_row = edgelist_P_E,OTUabd = otu_table_P_E,
                                    p=0.05,data=env['LNP'],cutoff = 0,method = "ef")

total_link_P_E <- row.names(edgelist_P_E)
ef_link_P_E <- union(as.character(row.names(results_moisture_P_E)),
                     as.character(row.names(results_pH_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_SOC_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_TN_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_TP_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_SOC.TN_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_SOC.TP_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_TN.TP_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_DOC_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_DON_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_Olsen.P_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_LCN_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_LCP_P_E)))
ef_link_P_E <- union(ef_link_P_E,as.character(row.names(results_LNP_P_E)))
dl_link_P_E <- as.character(row.names(results_dl_P_E))
bi_link_P_E <- setdiff(total_link_P_E,ef_link_P_E)
bi_link_P_E <- setdiff(bi_link_P_E,dl_link_P_E)

efedge_P_E <- edgelist_P_E[ef_link_P_E,]
dledge_P_E <- edgelist_P_E[dl_link_P_E,]
biedge_P_E <- edgelist_P_E[bi_link_P_E,]
write.csv(efedge_P_E,"efedge_P_E.csv")
write.csv(dledge_P_E,"dledge_P_E.csv")
write.csv(biedge_P_E,"biedge_P_E.csv")

ig.ef_P_E <- graph_from_edgelist(as.matrix(efedge_P_E[,1:2]),directed = F)
ig.ef_P_E <- set_edge_attr(ig.ef_P_E,"weight",index=E(ig.ef_P_E),as.numeric(efedge_P_E[,"weight2"]))
ig.dl_P_E <- graph_from_edgelist(as.matrix(dledge_P_E[,1:2]),directed = F)
ig.dl_P_E <- set_edge_attr(ig.dl_P_E,"weight",index=E(ig.dl_P_E),as.numeric(dledge_P_E[,"weight2"]))
ig.bi_P_E <- graph_from_edgelist(as.matrix(biedge_P_E[,1:2]),directed = F)
ig.bi_P_E <- set_edge_attr(ig.bi_P_E,"weight",index=E(ig.bi_P_E),as.numeric(biedge_P_E[,"weight2"]))
write.csv(cbind(data.frame(net_properties(ig.ef_P_E))%>%`colnames<-`("ef"),
                data.frame(net_properties(ig.dl_P_E))%>%`colnames<-`("dl"),
                data.frame(net_properties(ig.bi_P_E))%>%`colnames<-`("bi")),"ig.ef.dl.bi_P_E.netproperties.csv")

results_bi_P_E <- qcmi(igraph = ig.bi_P_E,OTU = otu_table_P_E,pers.cutoff = 0)
bi_P_E <- cbind.data.frame(results_bi_P_E[[3]],results_bi_P_E[[4]])
colnames(bi_P_E) <- c("PNA_P_E","PPA_P_E")
write.csv(bi_P_E,"P_E_PA2.csv")

#####Filtering opportunists#####
asv_P_E_gen <- spec_gen_P_E%>%mutate(number=row_number())%>%filter(sign!="NON SIGNIFICANT")
asv_P_E <- read.csv("ASV-P_E_qcmi.csv",row.names = 1)
asv_P_E <- asv_P_E[asv_P_E_gen$number,]
group_P_E <- read.csv("group.csv",row.names = 1)
tax_P_E <- read.csv("taxonomy-P_E_qcmi.csv",row.names = 1)
tax_P_E <- tax_P_E[asv_P_E_gen$number,]
ps_P_E_gen <- trans_ps(otu_table=asv_P_E,taxa_table=tax_P_E,sample_data = sample_data(group_P_E))

data_P_E <- microtable$new(otu_table=asv_P_E,sample_table = group_P_E,tax_table = tax_P_E)

tmp <- clone(data_P_E)
tmp <- trans_network$new(dataset=tmp,cor_method = NULL)
tmp$cal_network(network_method = "SpiecEasi",delete_unlinked_nodes = F)

write.graph(tmp$res_network,"P_E_gen_microeco.graphml",format = "graphml")
write.csv(igraph::as_data_frame(tmp$res_network, what = "vertices"),"P_E_gen_microeco_node.csv")
tmp$get_edge_table()
write.csv(tmp$res_edge_table,"P_E_gen_microeco_edge.csv")

#####qcmi#####
edgelist_P_E_gen <- read.csv("P_E_gen_microeco_edge.csv",row.names = 1)
edgelist_P_E_gen$i <- substr(edgelist_P_E_gen$node1,1,1)
edgelist_P_E_gen$j <- substr(edgelist_P_E_gen$node2,1,1)
edgelist_P_E_gen$weight2 <- ifelse(edgelist_P_E_gen$label=="+",edgelist_P_E_gen$weight,-edgelist_P_E_gen$weight)
all_otus <- rownames(t(vegan_otu(ps_P_E_gen)))
ig_P_E_gen <- graph_from_edgelist(as.matrix(edgelist_P_E_gen[,1:2]),directed = F)
missing_nodes <- setdiff(all_otus, V(ig_P_E_gen)$name)
if(length(missing_nodes) > 0){
  ig_P_E_gen <- add_vertices(ig_P_E_gen, nv = length(missing_nodes), name = missing_nodes)
}
ig_P_E_gen <- set_edge_attr(ig_P_E_gen,"weight",index=E(ig_P_E_gen),as.numeric(edgelist_P_E_gen[,"weight2"]))
write.csv(cbind.data.frame(node_properties(ig_P_E_gen),hub_score(ig_P_E_gen)$vector),"P_E_gen_node_centrality.csv")

##Sample subsets##
sub_graph_P_E_gen <- list()
for (i in colnames(t(vegan_otu(ps_P_E_gen)))) {
  otu <- t(vegan_otu(ps_P_E_gen))
  sample_i <- otu[,i]
  select_node <- rownames(data.frame(sample_i))[which(data.frame(sample_i) != 0)]
  sub_graph_P_E_gen[[i]] <- induced_subgraph(ig_P_E_gen, select_node)
}
net_sub_P_E_gen <- data.frame(net_properties(sub_graph_P_E_gen[[1]]))
for(i in 2:length(sub_graph_P_E_gen)){
  net_sub_P_E_gen <- cbind.data.frame(net_sub_P_E_gen,net_properties(sub_graph_P_E_gen[[i]]))
}
colnames(net_sub_P_E_gen) <- names(sub_graph_P_E_gen)
density_sub_P_E_gen <- data.frame(edge_density(sub_graph_P_E_gen[[1]]))
for(i in 2:length(sub_graph_P_E_gen)){
  density_sub_P_E_gen <- cbind.data.frame(density_sub_P_E_gen,edge_density(sub_graph_P_E_gen[[i]]))
}
colnames(density_sub_P_E_gen) <- names(sub_graph_P_E_gen)
rownames(density_sub_P_E_gen) <- "density"
net_sub_P_E_gen <- rbind.data.frame(net_sub_P_E_gen,density_sub_P_E_gen)
write.csv(t(net_sub_P_E_gen),"net_sub_P_E_gen.csv")

centrality_sub_P_E_gen <- data.frame(mean(hub_score(sub_graph_P_E_gen[[1]])$vector))
for(i in 2:length(sub_graph_P_E_gen)){
  centrality_sub_P_E_gen <- cbind.data.frame(centrality_sub_P_E_gen,mean(hub_score(sub_graph_P_E_gen[[i]])$vector))
}
colnames(centrality_sub_P_E_gen) <- names(sub_graph_P_E_gen)
write.csv(t(data.frame(centrality_sub_P_E_gen)),"centrality_sub_P_E_gen.csv")

####QCMI calculation####
edgelist_P_E_gen <- read.csv("P_E_gen_microeco_edge.csv",row.names = 1)
ig_P_E_gen <- graph_from_edgelist(as.matrix(edgelist_P_E_gen[,1:2]),directed = F)
missing_nodes <- setdiff(all_otus, V(ig_P_E_gen)$name)
if(length(missing_nodes) > 0){
  ig_P_E_gen <- add_vertices(ig_P_E_gen, nv = length(missing_nodes), name = missing_nodes)
}
edgelist_P_E_gen$weight2 <- ifelse(edgelist_P_E_gen$label=="+",edgelist_P_E_gen$weight,-edgelist_P_E_gen$weight)
edgelist_P_E_gen <- edgelist_P_E_gen[,-c(3,4)]
ig_P_E_gen <- set_edge_attr(ig_P_E_gen,"weight",index=E(ig_P_E_gen),as.numeric(edgelist_P_E_gen[,"weight2"]))
otu_table_P_E_gen <- as.data.frame(t(vegan_otu(ps_P_E_gen)))

results_dl_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                   p=0.05,data=geo,cutoff = 0,method = "dl")
results_moisture_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                         p=0.05,data=env['Moisture'],cutoff = 0,method = "ef")
results_pH_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                   p=0.05,data=env['pH'],cutoff = 0,method = "ef")
results_SOC_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                    p=0.05,data=env['SOC'],cutoff = 0,method = "ef")
results_TN_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                   p=0.05,data=env['TN'],cutoff = 0,method = "ef")
results_TP_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                   p=0.05,data=env['TP'],cutoff = 0,method = "ef")
results_SOC.TN_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                       p=0.05,data=env['SOC.TN'],cutoff = 0,method = "ef")
results_SOC.TP_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                       p=0.05,data=env['SOC.TP'],cutoff = 0,method = "ef")
results_TN.TP_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                      p=0.05,data=env['TN.TP'],cutoff = 0,method = "ef")
results_DOC_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                    p=0.05,data=env['DOC'],cutoff = 0,method = "ef")
results_DON_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                    p=0.05,data=env['DON'],cutoff = 0,method = "ef")
results_Olsen.P_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                        p=0.05,data=env['Olsen.P'],cutoff = 0,method = "ef")
results_LCN_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                    p=0.05,data=env['LCN'],cutoff = 0,method = "ef")
results_LCP_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                    p=0.05,data=env['LCP'],cutoff = 0,method = "ef")
results_LNP_P_E_gen <- assigned_process(link_table_row = edgelist_P_E_gen,OTUabd = otu_table_P_E_gen,
                                    p=0.05,data=env['LNP'],cutoff = 0,method = "ef")

total_link_P_E_gen <- row.names(edgelist_P_E_gen)
ef_link_P_E_gen <- union(as.character(row.names(results_moisture_P_E_gen)),
                     as.character(row.names(results_pH_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_SOC_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_TN_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_TP_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_SOC.TN_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_SOC.TP_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_TN.TP_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_DOC_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_DON_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_Olsen.P_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_LCN_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_LCP_P_E_gen)))
ef_link_P_E_gen <- union(ef_link_P_E_gen,as.character(row.names(results_LNP_P_E_gen)))
dl_link_P_E_gen <- as.character(row.names(results_dl_P_E_gen))
bi_link_P_E_gen <- setdiff(total_link_P_E_gen,ef_link_P_E_gen)
bi_link_P_E_gen <- setdiff(bi_link_P_E_gen,dl_link_P_E_gen)

efedge_P_E_gen <- edgelist_P_E_gen[ef_link_P_E_gen,]
dledge_P_E_gen <- edgelist_P_E_gen[dl_link_P_E_gen,]
biedge_P_E_gen <- edgelist_P_E_gen[bi_link_P_E_gen,]
write.csv(efedge_P_E_gen,"efedge_P_E_gen.csv")
write.csv(dledge_P_E_gen,"dledge_P_E_gen.csv")
write.csv(biedge_P_E_gen,"biedge_P_E_gen.csv")

ig.ef_P_E_gen <- graph_from_edgelist(as.matrix(efedge_P_E_gen[,1:2]),directed = F)
ig.ef_P_E_gen <- set_edge_attr(ig.ef_P_E_gen,"weight",index=E(ig.ef_P_E_gen),as.numeric(efedge_P_E_gen[,"weight2"]))
ig.dl_P_E_gen <- graph_from_edgelist(as.matrix(dledge_P_E_gen[,1:2]),directed = F)
ig.dl_P_E_gen <- set_edge_attr(ig.dl_P_E_gen,"weight",index=E(ig.dl_P_E_gen),as.numeric(dledge_P_E_gen[,"weight2"]))
ig.bi_P_E_gen <- graph_from_edgelist(as.matrix(biedge_P_E_gen[,1:2]),directed = F)
ig.bi_P_E_gen <- set_edge_attr(ig.bi_P_E_gen,"weight",index=E(ig.bi_P_E_gen),as.numeric(biedge_P_E_gen[,"weight2"]))
write.csv(cbind(data.frame(net_properties(ig.ef_P_E_gen))%>%`colnames<-`("ef"),
                data.frame(net_properties(ig.dl_P_E_gen))%>%`colnames<-`("dl"),
                data.frame(net_properties(ig.bi_P_E_gen))%>%`colnames<-`("bi")),"ig.ef.dl.bi_P_E_gen.netproperties.csv")

results_bi_P_E_gen <- qcmi(igraph = ig.bi_P_E_gen,OTU = otu_table_P_E_gen,pers.cutoff = 0)
bi_P_E_gen <- cbind.data.frame(results_bi_P_E_gen[[3]],results_bi_P_E_gen[[4]])
colnames(bi_P_E_gen) <- c("PNA_P_E_gen","PPA_P_E_gen")
write.csv(bi_P_E_gen,"P_E_gen_PA2.csv")

###biotic association###
PA_P_E <- read.csv("P_E_PA2.csv",row.names = 1)%>%
  `colnames<-`(value=c("PNA","PPA"))%>%mutate(type="Prokaryote + Eukaryote")
PA_P_E_gen <- read.csv("P_E_gen_PA2.csv",row.names = 1)%>%
  `colnames<-`(value=c("PNA","PPA"))%>%mutate(type="Generalist + Specialist")

PAs_P_E <- rbind.data.frame(PA_P_E,PA_P_E_gen)%>%
  mutate(Stage=c(rep("LA",6),rep("DA",6),rep("AM",6),rep("M",6),
                    rep("LA",6),rep("DA",6),rep("AM",6),rep("M",6)))
PAs_P_E$Stage <- factor(PAs_P_E$Stage,levels = c("LA","DA","AM","M"))
PAs_P_E$type <- factor(PAs_P_E$type,levels = c("Prokaryote + Eukaryote","Generalist + Specialist"))
PAs_P_E$PNA2 <- abs(PAs_P_E$PNA)

get_letters_gen_nonpara <- function(data, yvar) {
  data_Prokaryote <- data%>%filter(type=="Prokaryote + Eukaryote")
  test_res <- pairwise.wilcox.test(data_Prokaryote[[yvar]], data_Prokaryote$Stage, p.adjust.method = "BH")
  p_mat <- test_res$p.value
  levs <- levels(data_Prokaryote$Stage)
  full_p <- matrix(1, nrow = length(levs), ncol = length(levs), dimnames = list(levs, levs))
  for(i in rownames(p_mat)) {
    for(j in colnames(p_mat)) {
      if(!is.na(p_mat[i,j])) {
        full_p[i,j] <- full_p[j,i] <- p_mat[i,j]
      }
    }
  }
  letters_obj <- multcompLetters(full_p, threshold = 0.05,reversed = T)
  letters_df <- data.frame(
    Stage = names(letters_obj$Letters),
    .group = as.character(letters_obj$Letters),
    stringsAsFactors = FALSE
  )
  letters_df$Stage <- factor(letters_df$Stage, levels = levs)
  letters_df$type <- "Prokaryote + Eukaryote"
  letters_df2 <- letters_df
  
  data_Eukaryote <- data%>%filter(type=="Generalist + Specialist")
  test_res <- pairwise.wilcox.test(data_Eukaryote[[yvar]], data_Eukaryote$Stage, p.adjust.method = "BH")
  p_mat <- test_res$p.value
  levs <- levels(data_Eukaryote$Stage)
  full_p <- matrix(1, nrow = length(levs), ncol = length(levs), dimnames = list(levs, levs))
  for(i in rownames(p_mat)) {
    for(j in colnames(p_mat)) {
      if(!is.na(p_mat[i,j])) {
        full_p[i,j] <- full_p[j,i] <- p_mat[i,j]
      }
    }
  }
  letters_obj <- multcompLetters(full_p, threshold = 0.05,reversed = T)
  letters_df <- data.frame(
    Stage = names(letters_obj$Letters),
    .group = as.character(letters_obj$Letters),
    stringsAsFactors = FALSE
  )
  letters_df$Stage <- factor(letters_df$Stage, levels = levs)
  letters_df$type <- "Generalist + Specialist"
  letters_df2 <- rbind.data.frame(letters_df2,letters_df)
  letters_df2$type <- factor(letters_df2$type,levels=c("Prokaryote + Eukaryote","Generalist + Specialist"))
  return(letters_df2)
}

plot_stage_gen_bc <- function(data, yvar, ylab, method = "mixed"){
  if(method == "mixed"){
    letters_df <- get_letters(data, yvar)
  } else {
    letters_df <- get_letters_gen_nonpara(data, yvar)
  }
  ggplot(data, aes(x = Stage, y = .data[[yvar]], fill = Stage)) +
    geom_violin(trim = FALSE, alpha = 0.5) +
    geom_boxplot(width = 0.15, outlier.shape = NA) +
    scale_y_continuous(expand = expansion(mult = c(0.05,0.15)))+
    scale_fill_manual(values = c("#BFDFD2","#4198ac","#ECB66C","#ED8D5A"))+
    theme_cowplot() +
    facet_wrap(~type,nrow = 2,scales = "free_y")+
    font+
    theme(
      legend.position="none"
    ) +
    labs(y = ylab,x = "Biocrust stage") +
    geom_text(
      data = letters_df,
      aes(x = Stage, y = Inf, label = .group),
      inherit.aes = FALSE,
      vjust = 1.5,size = 4.4
    )
}

p7 <- plot_stage_gen_bc(PAs_P_E, "PNA2", "|Putative negative biotic associations|", method = "nonpara")

#####Mantel's test#####
env2 <- cbind.data.frame(env,filter(PAs_P_E,type=="Prokaryote + Eukaryote")$PNA2,
                         filter(PAs_P_E,type=="Generalist + Specialist")$PNA2)%>%
  `colnames<-`(value=c("Moisture","pH","SOC","TN","TP","DOC","TDN","Olsen-P","SOC:TN","SOC:TP","TN:TP",
                       "DOC:TDN","DOC:Olsen-P","TDN:Olsen-P","PNA_P_E","PNA_spec_gen"))

asv_P_gen <- spec_gen_P%>%mutate(number=row_number())%>%filter(sign=="GENERALIST")
asv_P <- read.csv("ASV-P_qcmi.csv",row.names = 1)
asv_P_gen2 <- asv_P[asv_P_gen$number,] 
asv_P_spec <- spec_gen_P%>%mutate(number=row_number())%>%filter(sign=="SPECIALIST")
asv_P <- read.csv("ASV-P_qcmi.csv",row.names = 1)
asv_P_spec2 <- asv_P[asv_P_spec$number,] 
asv_E_gen <- spec_gen_E%>%mutate(number=row_number())%>%filter(sign=="GENERALIST")
asv_E <- read.csv("ASV-P_qcmi.csv",row.names = 1)
asv_E_gen2 <- asv_E[asv_E_gen$number,] 
asv_E_spec <- spec_gen_E%>%mutate(number=row_number())%>%filter(sign=="SPECIALIST")
asv_E <- read.csv("ASV-P_qcmi.csv",row.names = 1)
asv_E_spec2 <- asv_E[asv_E_spec$number,] 

mantel <- cbind.data.frame(t(asv_P_gen2),t(asv_P_spec2),t(asv_E_gen2),t(asv_E_spec2),env2)
mt <- mantel_test(mantel[,1:222],mantel[,223:238],
                  spec_select = list(`Prokaryotic\ngeneralist`=1:51,
                                     `Prokaryotic\nspecialist`=52:161,
                                     `Eukaryotic\ngeneralist`=162:168,
                                     `Eukaryotic\nspecialist`=169:222))%>%
  mutate(rd=cut(r,breaks = c(-Inf,0.2,0.4,Inf),labels = c("< 0.2","0.2 - 0.4",">= 0.4")),
         pd=cut(p,breaks = c(-Inf,0.01,0.05,Inf),labels = c("< 0.01","0.01 - 0.05",">= 0.05")))

p8 <- qcorrplot(correlate(mantel[,223:238],method = "spearman"), type = "upper", diag = FALSE) +
  geom_square() +
  geom_couple(aes(colour = pd, size = rd), data = mt, 
              curvature = nice_curvature(),
              offset_x = list(`Prokaryotic\ngeneralist`=-0.45,
                              `Prokaryotic\nspecialist`=-0.65,
                              `Eukaryotic\ngeneralist`=-0.45,
                              `Eukaryotic\nspecialist`=-0.25),
              offset_y = list(`Prokaryotic\ngeneralist`=1.25,
                              `Prokaryotic\nspecialist`=1,
                              `Eukaryotic\ngeneralist`=0.75,
                              `Eukaryotic\nspecialist`=0.65)) +
  scale_size_manual(values = c(0.5, 1, 2)) +
  scale_colour_manual(values = color_pal(3)) +
  scale_fill_gradient2(low = "#E53935",mid="white",high = "#1E88E5")+
  guides(size = guide_legend(title = "Mantel's r",
                             override.aes = list(colour = "grey35"), 
                             order = 0),
         colour = guide_legend(title = expression("Mantel's"~italic(P)), 
                               override.aes = list(size = 3), 
                               order = 1),
         fill = guide_colorbar(title = "Spearman's r", order = 3))+
  coord_cartesian(clip = "off")+
  theme(axis.title = element_blank(),legend.position = c(1.1,1.55),
        legend.direction = "vertical",legend.box = "horizontal",
        plot.background = element_blank(),
        legend.background = element_blank(),legend.text = element_text(size=11),legend.title = element_text(size=12),
        plot.margin = margin(l=1.5,unit="lines"))

ggdraw()+
  draw_plot(total_1, x=0, y=1/3+0.1, width = 3/4, height = 2/3-0.1)+
  draw_plot(p3, x=3/4, y=2/3, width = 1/4, height = 1/3)+
  draw_plot(p5, x=3/8, y=1/3+0.05, width = 3/8, height = 1/3)+
  draw_plot(p6, x=0, y=0-0.01, width = 1/4, height = 1/3+0.075)+
  draw_plot(p7, x=1/4, y=0-0.01, width = 1/4, height = 1/3+0.075)+
  draw_plot(p8, x=1/2, y=0, width = 1/2, height = 1/2)+
  draw_plot_label(label=c("a","b","c","d","e","f","g","h"),size = 15,
                  x=c(0,3/8,3/4,0,3/8,0,1/4,1/2+0.01),y=c(1,1,1,2/3+0.05,2/3+0.05,1/3+0.1,1/3+0.1,1/3+0.05))#11.6*8.6
  
