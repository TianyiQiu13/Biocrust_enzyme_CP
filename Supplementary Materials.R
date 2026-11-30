library(ggplot2)
library(tidyverse)
library(dplyr)
library(multcompView)
library(emmeans)
library(cowplot)
library(ggpmisc)
library(lemon)
library(igraph)
library(vegan)

setwd("D:/Document/Biocrust/Biocrust-new")
font=theme(axis.title=element_text(size=13),axis.text = element_text(size=12,colour = 'black'),
           strip.text = element_text(size=12),legend.title = element_text(size = 12),
           legend.text = element_text(size = 12))#11.6inches

###=====Changes based on linear mixed-effects model=====###
data <- read.csv("metadata.csv")
data$Stage <- factor(data$Stage,levels = c("LA","DA","AM","M"))
data$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()

get_letters <- function(data, yvar){
  formula <- as.formula(paste(yvar, "~ Stage + (1|Sample2)"))
  model <- lmerTest::lmer(formula, data = data)
  aov <- anova(model)
  tuk <- emmeans(model, pairwise ~ Stage)
  letters <- multcomp::cld(tuk$emmeans, Letters = letters,reversed = TRUE)
  letters_df <- as.data.frame(letters)[,c("Stage",".group")]
  letters_df$.group <- gsub(" ","",letters_df$.group)
  return(tuk)
}

get_letters(data,"EEA.C.P")

###=====Enzymatic SMA=====###
p1 <- ggplot(data, aes(y = log(BG.CBH), x = log(NAG.LAP))) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  geom_point(size = 3.8, shape=21,aes(fill = Stage)) +
  geom_smooth(method = "lm", se = T,color="black") +
  scale_fill_manual(values = c("#BFDFD2","#4198ac","#ECB66C","#ED8D5A"))+
  stat_poly_eq(aes(label = paste(..eq.label..,..rr.label..,..p.value.label..,sep="*\", \"*")),
               formula = y ~ poly(x, 1, raw = TRUE), parse = T,label.x = "left",label.y = "top")+
  labs(
    y = expression("ln(BG+CBH [nmol/g soil/h])"),
    x = expression("ln(NAG+LAP [nmol/g soil/h])"),
    title = "a"
  ) +
  theme_cowplot()+
  font+
  theme(legend.title = element_blank(),plot.title = element_text(size=15,face = "bold",hjust = -0.12))

p2 <- ggplot(data, aes(y = log(BG.CBH), x = log(AP))) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  geom_point(size = 3.8, shape=21,aes(fill = Stage)) +
  geom_smooth(method = "lm", se = T,color="black") +
  scale_fill_manual(values = c("#BFDFD2","#4198ac","#ECB66C","#ED8D5A"))+
  stat_poly_eq(aes(label = paste(..eq.label..,..rr.label..,..p.value.label..,sep="*\", \"*")),
               formula = y ~ poly(x, 1, raw = TRUE), parse = T,label.x = "left",label.y = "top")+
  labs(
    y = expression("ln(BG+CBH [nmol/g soil/h])"),
    x = expression("ln(AP [nmol/g soil/h])"),
    title = "b"
  ) +
  theme_cowplot()+
  font+
  theme(plot.title = element_text(size=15,face = "bold",hjust = -0.12))

lemon::grid_arrange_shared_legend(p1,p2,position = "top")##11.6*6.2

###=====N cycling genes=====###
get_letters <- function(data, yvar){
  formula <- as.formula(paste(yvar, "~ Stage + (1|Sample2)"))
  model <- lmerTest::lmer(formula, data = data)
  tuk <- emmeans(model, pairwise ~ Stage)
  letters <- multcomp::cld(tuk$emmeans, Letters = letters,reversed = TRUE)
  letters_df <- as.data.frame(letters)[,c("Stage",".group")]
  letters_df$.group <- gsub(" ","",letters_df$.group)
  return(letters_df)
}

plot_stage_genes <- function(data, yvar, ylab){
  letters_df <- get_letters(data, yvar)
  ymax <- max(data[[yvar]], na.rm = TRUE)
  ggplot(data, aes(x = Stage, y = .data[[yvar]], fill = Stage)) +
    stat_summary(fun = mean, geom = "bar",width=0.75)+
    stat_summary(fun.data = mean_se, geom = "errorbar",width=0.35)+
    scale_fill_manual(values = c("#BFDFD2","#4198ac","#ECB66C","#ED8D5A"))+
    theme_cowplot() +
    font+
    theme(
      legend.position="none",
      axis.text.x = element_blank(),axis.ticks.x = element_blank(),axis.title.x = element_text(size=12)
    ) +
    labs(x = ylab,y="Relative abundance (%)") +
    geom_text(
      data = letters_df,
      aes(x = Stage, y = Inf, label = .group),
      inherit.aes = FALSE,
      vjust = 1.5,size = 4.4
    )
}

genes <- data%>%select(c("Stage","amoA","narG","nifH","nirK",
                                "nosZ","ureC",
                                "rrn"))%>%
  mutate(amoA2=amoA/rrn*100,narG2=narG/rrn*100,nifH2=nifH/rrn*100,nirK2=nirK/rrn*100,
         nosZ2=nosZ/rrn*100,ureC2=ureC/rrn*100)
genes$Stage <- factor(genes$Stage,levels = c("LA","DA","AM","M"))
genes$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()
p3 <- plot_stage_genes(genes, "amoA2", expression(italic(amoA)))+
  scale_y_continuous(limits = c(0,0.2))+
  theme(legend.position = c(0.075,0.675),legend.title = element_blank())
p4 <- plot_stage_genes(genes, "narG2", expression(italic(narG)))+
  scale_y_continuous(limits = c(0,0.2))
p5 <- plot_stage_genes(genes, "nifH2", expression(italic(nifH)))+
  scale_y_continuous(limits = c(0,3))
p6 <- plot_stage_genes(genes, "nirK2", expression(italic(nirK)))+
  scale_y_continuous(limits = c(0,0.04))
p7 <- plot_stage_genes(genes, "nosZ2", expression(italic(nosZ)))+
  scale_y_continuous(limits = c(0,0.65))
p8 <- plot_stage_genes(genes, "ureC2", expression(italic(ureC)))+
  scale_y_continuous(limits = c(0,20))

plot_grid( p3,p4,p5,p6,p7,p8,
           labels="auto",label_size = 15,
                      align = 'hv', 
                      nrow = 2,
                      ncol=3
)##11.6*6.2

###=====Subset network of P_E_gen=====###
net_sub_data <- read.csv("net_sub_P_E_gen.csv")
net_sub_data$Stage <- factor(c(rep("LA",6),rep("DA",6),rep("AM",6),rep("M",6)),levels = c("LA","DA","AM","M"))
net_sub_data$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()
PA_gen_data <- read.csv("P_E_gen_PA2.csv")
PA_gen_data$Stage <- factor(c(rep("LA",6),rep("DA",6),rep("AM",6),rep("M",6)),levels = c("LA","DA","AM","M"))
PA_gen_data$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()

get_letters <- function(net_sub_data, yvar){
  formula <- as.formula(paste(yvar, "~ Stage + (1|Sample2)"))
  model <- lmerTest::lmer(formula, data = net_sub_data)
  tuk <- emmeans(model, pairwise ~ Stage)
  letters <- multcomp::cld(tuk$emmeans, Letters = letters,reversed = TRUE)
  letters_df <- as.data.frame(letters)[,c("Stage",".group")]
  letters_df$.group <- gsub(" ","",letters_df$.group)
  return(letters_df)
}

plot_stage <- function(net_sub_data, yvar, ylab){
  letters_df <- get_letters(net_sub_data, yvar)
  ymax <- max(net_sub_data[[yvar]], na.rm = TRUE)
  ggplot(net_sub_data, aes(x = Stage, y = .data[[yvar]], fill = Stage)) +
    geom_violin(trim = FALSE, alpha = 0.5) +
    geom_boxplot(width = 0.15, outlier.shape = NA) +
    scale_y_continuous(expand = expansion(mult = c(0.05,0.15)))+
    scale_fill_manual(values = c("#BFDFD2","#4198ac","#ECB66C","#ED8D5A"))+
    theme_cowplot() +
    font+
    theme(
      legend.position="none",
      axis.title.x = element_blank()
    ) +
    labs(y = ylab) +
    geom_text(
      data = letters_df,
      aes(x = Stage, y = Inf, label = .group),
      inherit.aes = FALSE,
      vjust = 1.5,size = 4.4
    )
}

p9 <- plot_stage(net_sub_data,"num.edges","Number of edges")
p10 <- plot_stage(net_sub_data,"centralization.degree","Centralization degree")
p11 <- plot_stage(net_sub_data,"density","Density")
p12 <- plot_stage(PA_gen_data,"PPA_P_E_gen","Putative positive biotic associations")

plot_grid( p9,p10,p11,p12,
           labels="auto",label_size = 15,
                    align = 'hv', 
                    nrow = 2,
                    ncol=2
)##8.6*7.8

###=====Zi and Pi=====###
g_P_E <- read_graph("P_E_microeco.graphml", format = "graphml")
g_gen <- read_graph("P_E_gen_microeco.graphml", format = "graphml")
spec_gen_P <- read.csv("spec_gen_P.csv")%>%select(sign)
spec_gen_E <- read.csv("spec_gen_E.csv")%>%select(sign)
spec_gen <- rbind.data.frame(spec_gen_P,spec_gen_E)
spec_gen_filter <- filter(spec_gen,sign!="NON SIGNIFICANT")
g_P_E <- set.vertex.attribute(g_P_E,"sign",V(g_P_E),spec_gen$sign)
g_gen <- set.vertex.attribute(g_gen,"sign",V(g_gen),spec_gen_filter$sign)

plot_zi_pi <- function(g,network_type){
  network_type=network_type
  if (!"module" %in% vertex_attr_names(g)) {
    set.seed(123)
    cfg <- cluster_louvain(g)
    mod_vector <- as.vector(membership(cfg)) 
  } else {
    mod_vector <- as.vector(V(g)$module)
  }
  
  node_ids <- V(g)$name
  if (is.null(node_ids)) {
    node_ids <- V(g)$label
  }
  if (is.null(node_ids)) {
    node_ids <- as.character(1:vcount(g))
  }
  
  sign_vector <- V(g)$sign
  if (is.null(sign_vector)) {
    sign_vector <- "Unknown"
  }
  
  nodes <- data.frame(
    id = as.character(node_ids), 
    module = as.numeric(mod_vector),
    sign = as.character(sign_vector),
    stringsAsFactors = FALSE
  )
  edges <- as_data_frame(g, what = "edges")
  
  edges_bi <- bind_rows(
    edges %>% select(from, to),
    edges %>% select(from = to, to = from)
  )
  
  edges_bi <- edges_bi %>%
    left_join(nodes, by = c("to" = "id")) %>%
    rename(target_module = module)
  
  node_module_degree <- edges_bi %>%
    group_by(from, target_module) %>%
    summarise(k_is = n(), .groups = 'drop') %>%
    left_join(nodes, by = c("from" = "id")) %>%
    rename(own_module = module)
  
  node_total_degree <- node_module_degree %>%
    group_by(from) %>%
    summarise(k_i = sum(k_is))
  
  node_Pi <- node_module_degree %>%
    left_join(node_total_degree, by = "from") %>%
    mutate(ratio_sq = (k_is / k_i)^2) %>%
    group_by(from) %>%
    summarise(Pi = 1 - sum(ratio_sq))
  
  k_ic_data <- node_module_degree %>%
    filter(target_module == own_module) %>%
    select(from, own_module, k_ic = k_is)
  
  k_ic_full <- nodes %>%
    left_join(k_ic_data, by = c("id" = "from", "module" = "own_module")) %>%
    mutate(k_ic = ifelse(is.na(k_ic), 0, k_ic))
  
  module_stats <- k_ic_full %>%
    group_by(module) %>%
    summarise(
      mean_k_ic = mean(k_ic),
      sd_k_ic = sd(k_ic),
      .groups = 'drop'
    ) %>%
    mutate(sd_k_ic = ifelse(sd_k_ic == 0 | is.na(sd_k_ic), 1, sd_k_ic)) 
  
  node_Zi <- k_ic_full %>%
    left_join(module_stats, by = "module") %>%
    mutate(Zi = (k_ic - mean_k_ic) / sd_k_ic) %>%
    select(id, Zi)
  
  keystone_df <- nodes %>%
    left_join(node_total_degree, by = c("id" = "from")) %>%
    left_join(node_Zi, by = "id") %>%
    left_join(node_Pi, by = c("id" = "from")) %>%
    mutate(
      type = network_type,
      Pi = ifelse(is.na(Pi), 0, Pi),
      role = case_when(
        Zi >= 2.5 & Pi >= 0.62 ~ "Network hubs", 
        Zi >= 2.5 & Pi < 0.62  ~ "Module hubs", 
        Zi < 2.5  & Pi >= 0.62 ~ "Connectors", 
        TRUE                   ~ "Peripherals"
      ),
      sign = factor(sign,levels=c("GENERALIST","SPECIALIST","NON SIGNIFICANT"),
                    labels = c("Generalist","Specialist","Opportunist"))
    )
  
  ggplot(keystone_df, aes(x = Pi, y = Zi, color = role,shape=sign)) +
    geom_point(size = 2.5, alpha = 0.8) +
    geom_vline(xintercept = 0.62, linetype = "dashed", color = "gray50") +
    geom_hline(yintercept = 2.5, linetype = "dashed", color = "gray50") +
    facet_wrap(~type)+
    scale_color_manual(values = c(
      "Network hubs" = "#D55E00", 
      "Module hubs"  = "#E69F00", 
      "Connectors"   = "#009E73", 
      "Peripherals"  = "gray80"
    )) +
    labs(
      x = expression("Among-module connectivity ("*italic(P)[italic(i)]*")"), 
      y = expression("Within-module connectivity ("*italic(Z)[italic(i)]*")")
    ) +
    theme_bw(base_size = 14) +
    font+
    theme(
      panel.grid = element_blank(),
      legend.position = "right",
      legend.title = element_blank()
    )}

p13 <- plot_zi_pi(g_P_E,"Inter-domain network (prokaryote + eukaryote)")
p14 <- plot_zi_pi(g_gen,"Inter-domain network after filtering opportunists")

plot_grid( p13,p14,
           labels="auto",label_size = 15,
           align = 'hv', 
           nrow = 2,
           ncol=1
)##7.8*11.0

###=====Mantel's test of βNTI=====###
qpen_P <- read.csv("qpen.out_result_P.csv",row.names = 1)
qpen_E <- read.csv("qpen.out_result_E.csv",row.names = 1)
Sample <- data$Sample

mantel_test <- function(data,env,qpen_P,dist_method,ylab,xlab){
  Olsen_P_data <- select(data,c(env))%>%`rownames<-`(Sample)
  Olsen_P_dist <- vegdist(Olsen_P_data,method = dist_method)
  Olsen_P_mat <- as.matrix(Olsen_P_dist)
  rownames(Olsen_P_mat) <- rownames(Olsen_P_data)
  colnames(Olsen_P_mat) <- rownames(Olsen_P_data)
  
  Olsen_P_pair <- as.data.frame(as.table(Olsen_P_mat)) %>%
    rename(sample2 = Var1, sample1 = Var2, dist_Olsen.P = Freq) %>%
    filter(sample1 != sample2) %>%
    mutate(sample1 = as.character(sample1),
           sample2 = as.character(sample2))
  
  qpen_P_merged <- qpen_P %>%
    left_join(Olsen_P_pair, by = c("sample1", "sample2"))
  
  ggplot(qpen_P_merged, aes(y = bNTI, x = dist_Olsen.P)) +
    geom_point(size = 3.8,shape=21) +
    geom_smooth(method = "lm", se = T,color="red") +
    stat_poly_eq(aes(label = paste(..eq.label..,..p.value.label..,sep="*\", \"*")),
                 formula = y ~ poly(x, 1, raw = TRUE), parse = T,label.x = "right",label.y = "top")+
    labs(
      y = ylab,
      x = xlab
    ) +
    theme_cowplot()+
    font
  
}

p15 <- mantel_test(data,"Moisture",qpen_P,"euclidean",expression(paste("Prokaryotic ",italic(β),"NTI")),"ΔMoisture")
p16 <- mantel_test(data,"TP",qpen_E,"euclidean",expression(paste("Eukaryotic ",italic(β),"NTI")),"ΔTP")
p17 <- mantel_test(data,"LCP",qpen_E,"euclidean",expression(paste("Eukaryotic ",italic(β),"NTI")),"ΔDOC:Olsen-P")
p18 <- mantel_test(data,"MBC.MBP",qpen_E,"bray",expression(paste("Eukaryotic ",italic(β),"NTI")),"ΔMBC:MBP")
p19 <- mantel_test(data,"BG.CBH",qpen_E,"bray",expression(paste("Eukaryotic ",italic(β),"NTI")),"Δ(BG+CBH)")
p20 <- mantel_test(data,"rrn",qpen_E,"bray",expression(paste("Eukaryotic ",italic(β),"NTI")),expression(paste("Δ",italic(rrn)," copy number")))
p21 <- mantel_test(data,"TERC.P",qpen_E,"bray",expression(paste("Eukaryotic ",italic(β),"NTI")),expression(paste("Δ",TER[C:P])))
p22 <- mantel_test(data,"CUEst",qpen_P,"bray",expression(paste("Prokaryotic ",italic(β),"NTI")),expression(paste("Δ",CUE[ST])))
p23 <- mantel_test(data,"CUEst",qpen_E,"bray",expression(paste("Eukaryotic ",italic(β),"NTI")),expression(paste("Δ",CUE[ST])))

plot_grid( p15,p16,p17,p18,p19,p20,p21,p22,p23,
           labels="auto",label_size = 15,
           align = 'hv', 
           nrow = 3,
           ncol=3
)##11.6*11.0
