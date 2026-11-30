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
library(picante)
library(betapart)
library(stringr)
library(PMCMRplus)
library(emmeans)
library(multcompView)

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

###alpha diversity###
data_P_new <- microtable$new(otu_table = otu_nom_P,sample_table = group_P,tax_table = tax_P)
a1_P <- trans_alpha$new(dataset = data_P_new,group = "treats")
data_P_new$cal_alphadiv()
write.csv(data_P_new$alpha_diversity,"Alpha diversity-Prokaryote.csv")

###faith pd###
ps_P <- trans_ps(otu_table=otu_nom_P,taxa_table=tax_P,sample_data = sample_data(group_P))
tree_P <- rtree(ntaxa(ps_P),rooted = T,tip.label = taxa_names(ps_P))
pd_P <- pd(t(otu_nom_P), tree_P, include.root=TRUE)
write.csv(pd_P,"Faith pd-P.csv")

###beta diversity###
data_P_new$cal_betadiv()
data_P_new$beta_diversity
b1_P <- trans_beta$new(dataset=data_P_new,group = "treats",measure = "bray")
b1_P$cal_group_distance(within_group = T)
write.csv(b1_P$res_group_distance,"Bray-Curtis_P.csv")

###betapart###
comm_pa_P <- decostand(t(otu_nom_P),method = "pa")
beta_P <- beta.pair(comm_pa_P, index.family = "sorensen")

get_within_beta <- function(beta_matrix, stage){
  groups <- unique(stage)
  result <- data.frame()
  for(g in groups){
    idx <- which(stage == g)
    if(length(idx) > 1){
      vals <- beta_matrix[idx, idx]
      vals <- vals[upper.tri(vals)]
      result <- rbind(result,
                      data.frame(
                        Stage = g,
                        Beta = vals
                      )
      )
    }
  }
  return(result)
}

beta_turnover_P <- get_within_beta(as.matrix(beta_P$beta.sim), group_P$treats)%>%mutate(type="Turnover")
beta_richness_P <- get_within_beta(as.matrix(beta_P$beta.sne), group_P$treats)%>%mutate(type="Richness")
write.csv(rbind(beta_turnover_P,beta_richness_P),"Betapart_P.csv")

###relative abundance###
ab_P <- trans_abund$new(dataset=data_P_new,taxrank = "Phylum",ntaxa=10,groupmean = "treats")
write.csv(ab_P$data_abund,"Relative abundance-Prokaryote.csv")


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

###alpha diversity###
data_E_new <- microtable$new(otu_table = otu_nom_E,sample_table = group_E,tax_table = tax_E)
a1_E <- trans_alpha$new(dataset = data_E_new,group = "treats")
data_E_new$cal_alphadiv()
write.csv(data_E_new$alpha_diversity,"Alpha diversity-Eukaryote.csv")

###faith pd###
ps_E <- trans_ps(otu_table=otu_nom_E,taxa_table=tax_E,sample_data = sample_data(group_E))
tree_E <- rtree(ntaxa(ps_E),rooted = T,tip.label = taxa_names(ps_E))
pd_E <- pd(t(otu_nom_E), tree_E, include.root=TRUE)
write.csv(pd_E,"Faith pd-E.csv")

###beta diversity###
data_E_new$cal_betadiv()
data_E_new$beta_diversity
b1_E <- trans_beta$new(dataset=data_E_new,group = "treats",measure = "bray")
b1_E$cal_group_distance(within_group = T)
write.csv(b1_E$res_group_distance,"Bray-Curtis_E.csv")

###betapart###
comm_Ea_E <- decostand(t(otu_nom_E),method = "pa")
beta_E <- beta.pair(comm_Ea_E, index.family = "sorensen")

get_within_beta <- function(beta_matrix, stage){
  groups <- unique(stage)
  result <- data.frame()
  for(g in groups){
    idx <- which(stage == g)
    if(length(idx) > 1){
      vals <- beta_matrix[idx, idx]
      vals <- vals[upper.tri(vals)]
      result <- rbind(result,
                      data.frame(
                        Stage = g,
                        Beta = vals
                      )
      )
    }
  }
  return(result)
}

beta_turnover_E <- get_within_beta(as.matrix(beta_E$beta.sim), group_E$treats)%>%mutate(type="Turnover")
beta_richness_E <- get_within_beta(as.matrix(beta_E$beta.sne), group_E$treats)%>%mutate(type="Richness")
write.csv(rbind(beta_turnover_E,beta_richness_E),"Betapart_E.csv")

###relative abundance###
ab_E <- trans_abund$new(dataset=data_E_new,taxrank = "Phylum",ntaxa=10,groupmean = "treats")
write.csv(ab_E$data_abund,"Relative abundance-Eukaryote.csv")
ab2_E <- trans_abund$new(dataset=data_E_new,taxrank = "Phylum",ntaxa=10)
write.csv(ab2_E$data_abund,"Relative abundance_sample-Eukaryote.csv")


#####Visualization#####
shannon_P <- read.csv("Alpha diversity-Prokaryote.csv",row.names = 1)%>%
  select(Shannon)%>%mutate(Stage=c("LA","LA","LA","LA","LA","LA",
                                   "DA","DA","DA","DA","DA","DA",
                                   "AM","AM","AM","AM","AM","AM",
                                   "M","M","M","M","M","M"))
shannon_P$Stage <- factor(shannon_P$Stage,levels = c("LA","DA","AM","M"))
shannon_P$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()

pd_P <- read.csv("Faith pd-P.csv",row.names = 1)%>%
  select(PD)%>%mutate(Stage=c("LA","LA","LA","LA","LA","LA",
                              "DA","DA","DA","DA","DA","DA",
                              "AM","AM","AM","AM","AM","AM",
                              "M","M","M","M","M","M"),PD2=PD/1000)
pd_P$Stage <- factor(pd_P$Stage,levels = c("LA","DA","AM","M"))
pd_P$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()

get_letters <- function(data, yvar){
  formula <- as.formula(paste(yvar, "~ Stage + (1|Sample2)"))
  model <- lmerTest::lmer(formula, data = data)
  tuk <- emmeans(model, pairwise ~ Stage)
  letters <- multcomp::cld(tuk$emmeans, Letters = letters,reversed = TRUE)
  letters_df <- as.data.frame(letters)[,c("Stage",".group")]
  letters_df$.group <- gsub(" ","",letters_df$.group)
  return(letters_df)
}

plot_stage <- function(data, yvar, ylab){
  letters_df <- get_letters(data, yvar)
  ymax <- max(data[[yvar]], na.rm = TRUE)
  ggplot(data, aes(x = Stage, y = .data[[yvar]], fill = Stage)) +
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

p1 <- plot_stage(shannon_P,"Shannon","Shannon diversity")
p3 <- plot_stage(pd_P,"PD2",expression("Faith's"~PD~(x10^3)))

bc_P <- read.csv("Bray-Curtis_P.csv",row.names = 1)%>%mutate(Stage=treats)
bc_P$Stage <- factor(bc_P$Stage,levels = c("LA","DA","AM","M"))
betapart_P <- read.csv("Betapart_P.csv",row.names = 1)
betapart_P$Stage <- factor(betapart_P$Stage,levels = c("LA","DA","AM","M"))

get_letters_nonpara <- function(data, yvar) {
  test_res <- pairwise.wilcox.test(data[[yvar]], data$Stage, p.adjust.method = "BH")
  p_mat <- test_res$p.value
  levs <- levels(data$Stage)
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
  return(letters_df)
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

p5 <- plot_stage_bc(bc_P, "Value", "Bray-Curtis dissimilarity        ", method = "nonpara")+
  theme(axis.title.x = element_text(size=13,color = "transparent"))
p7 <- plot_stage_bc(filter(betapart_P,type=="Turnover"), "Beta", expression(italic(β)*"-replacement"), method = "nonpara")
p8 <- plot_stage_bc(filter(betapart_P,type=="Richness"), "Beta", expression(italic(β)*"-richness"), method = "nonpara")+
  theme(axis.title.x = element_text(size=13,color = "transparent"))

abundance_P <- read.csv("Relative abundance-Prokaryote.csv",row.names = 1)%>%
  mutate(Phylum = str_split(Taxonomy, "\\|", simplify = TRUE)[,2])
top10_P <- abundance_P %>%
  distinct(Phylum, all_mean_abund) %>%
  arrange(desc(all_mean_abund)) %>%
  slice(1:10) %>%
  pull(Phylum)
abundance_P2 <- abundance_P %>%
  mutate(Phylum2 = ifelse(Phylum %in% top10_P, Phylum, "Others"))
abundance_P2$Phylum2 <- ifelse(abundance_P2$Phylum2=="","Unclassified",abundance_P2$Phylum2)
plot_data_P <- abundance_P2 %>%
  group_by(Sample, Phylum2) %>%
  summarise(
    Abundance = sum(Abundance),
    .groups = "drop"
  )
plot_data_P$Sample <- factor(plot_data_P$Sample,levels = c("LA","DA","AM","M"))

p11 <- ggplot(plot_data_P, aes(Sample, Abundance, fill = Phylum2)) +
  geom_bar(stat = "identity",width = 0.75,alpha=0.75) +
  scale_y_continuous(expand = c(0,0))+
  scale_fill_brewer(palette = "Paired")+
  theme_cowplot()+
  labs(x = "Biocrust stage", y = "Relative abundance (%)",fill = NULL)+
  font

rrn <- read.csv("metadata.csv")%>%select(Stage,rrn)%>%mutate(rrn2=log10(rrn+1))
rrn$Stage <- factor(rrn$Stage,levels = c("LA","DA","AM","M"))
rrn$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()
p13 <- plot_stage(rrn,"rrn2",expression(log[10](italic(rrn)~copy~number+1)~"       "))+
  theme(axis.title.x = element_text(size=13,color = "transparent"))

shannon_E <- read.csv("Alpha diversity-Eukaryote.csv",row.names = 1)%>%
  select(Shannon)%>%mutate(Stage=c("LA","LA","LA","LA","LA","LA",
                                   "DA","DA","DA","DA","DA","DA",
                                   "AM","AM","AM","AM","AM","AM",
                                   "M","M","M","M","M","M"))
shannon_E$Stage <- factor(shannon_E$Stage,levels = c("LA","DA","AM","M"))
shannon_E$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()

pd_E <- read.csv("Faith pd-E.csv",row.names = 1)%>%
  select(PD)%>%mutate(Stage=c("LA","LA","LA","LA","LA","LA",
                              "DA","DA","DA","DA","DA","DA",
                              "AM","AM","AM","AM","AM","AM",
                              "M","M","M","M","M","M"),PD2=PD/1000)
pd_E$Stage <- factor(pd_E$Stage,levels = c("LA","DA","AM","M"))
pd_E$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()

p2 <- plot_stage(shannon_E,"Shannon","Shannon diversity")
p4 <- plot_stage(pd_E,"PD2",expression("Faith's"~PD~(x10^3)))

bc_E <- read.csv("Bray-Curtis_E.csv",row.names = 1)%>%mutate(Stage=treats)
bc_E$Stage <- factor(bc_E$Stage,levels = c("LA","DA","AM","M"))
betapart_E <- read.csv("Betapart_E.csv",row.names = 1)
betapart_E$Stage <- factor(betapart_E$Stage,levels = c("LA","DA","AM","M"))

p6 <- plot_stage_bc(bc_E, "Value", "Bray-Curtis dissimilarity        ", method = "nonpara")+
  theme(axis.title.x = element_text(size=13,color = "transparent"))
p9 <- plot_stage_bc(filter(betapart_E,type=="Turnover"), "Beta", expression(italic(β)*"-replacement"), method = "nonpara")
p10 <- plot_stage_bc(filter(betapart_E,type=="Richness"), "Beta", expression(italic(β)*"-richness"), method = "nonpara")+
  theme(axis.title.x = element_text(size=13,color = "transparent"))

abundance_E <- read.csv("Relative abundance-Eukaryote.csv",row.names = 1)%>%
  mutate(Phylum = str_split(Taxonomy, "\\|", simplify = TRUE)[,2])
top10_E <- abundance_E %>%
  distinct(Phylum, all_mean_abund) %>%
  arrange(desc(all_mean_abund)) %>%
  slice(1:10) %>%
  pull(Phylum)
abundance_E2 <- abundance_E %>%
  mutate(Phylum2 = ifelse(Phylum %in% top10_E, Phylum, "Others"))
abundance_E2$Phylum2 <- ifelse(abundance_E2$Phylum2=="","Unclassified",abundance_E2$Phylum2)
plot_data_E <- abundance_E2 %>%
  group_by(Sample, Phylum2) %>%
  summarise(
    Abundance = sum(Abundance),
    .groups = "drop"
  )
plot_data_E$Sample <- factor(plot_data_E$Sample,levels = c("LA","DA","AM","M"))

p12 <- ggplot(plot_data_E, aes(Sample, Abundance, fill = Phylum2)) +
  geom_bar(stat = "identity",width = 0.75) +
  scale_y_continuous(expand = c(0,0))+
  scale_fill_brewer(palette = "Set3")+
  theme_cowplot()+
  labs(x = "Biocrust stage", y = "Relative abundance (%)",fill = NULL)+
  font

abundance_sample_E <- read.csv("Relative abundance_sample-Eukaryote.csv",row.names = 1)%>%
  mutate(Phylum = str_split(Taxonomy, "\\|", simplify = TRUE)[,2])
asco_basidio <- filter(abundance_sample_E,Phylum=="Ascomycota"|Phylum=="Basidiomycota")
asco <- asco_basidio[1:24,c(3,5,7)]
basidio <- asco_basidio[25:48,c(3,5,7)]
asco_basidio2 <- asco%>%mutate(asco_basidio_ratio=asco$Abundance/basidio$Abundance)
asco_basidio2$Stage <- factor(asco_basidio2$treats,levels = c("LA","DA","AM","M"))
asco_basidio2$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()
p14 <- plot_stage(asco_basidio2,"asco_basidio_ratio","Ascomycota/Basidiomycota        ")+
  theme(axis.title.x = element_text(size=13,color = "transparent"))


total_1 <- plot_grid( p1,p5,p2,p6,p7,p8,p9,p10,p3,p13,p4,p14,
                    align = 'hv', 
                    nrow = 3,
                    ncol=4
)
total_2 <- plot_grid( p11,p12,
                      align = 'hv', 
                      nrow = 1,
                      ncol=2
)

ggdraw()+
  annotation_custom(
    grob = grid::rectGrob(gp = grid::gpar(fill = "#4198AC", alpha = 0.2, col = NA)),
    xmin = 0, xmax = 0.5, ymin = 0, ymax = 1
  ) +
  annotation_custom(
    grob = grid::rectGrob(gp = grid::gpar(fill = "#ED8D5A", alpha = 0.2, col = NA)),
    xmin = 0.5, xmax = 1, ymin = 0, ymax = 1
  ) +
  draw_plot(total_1, x=0, y=0, width = 1, height = 2/3)+
  draw_plot(total_2, x=0, y=2/3, width = 1, height = 1/3)+
  draw_label(label = "Biocrust stage",x = 0.5,y = 4/9,vjust = -1,size = 13)+
  draw_label(label = "Biocrust stage",x = 0.5,y = 2/9,vjust = -1,size = 13)+
  draw_label(label = "Biocrust stage",x = 0.5,y = 0,vjust = -1,size = 13)+
  
  draw_plot_label(label=c("a","b",
                          "c","d","e","f",
                          "g","h","i","j",
                          "k","l","m","n"),size = 15,
                  x=c(0,0.5,
                      0,0.25,0.5,0.75,
                      0,0.25,0.5,0.75,
                      0,0.25,0.5,0.75),y=c(1,1,
                                           2/3+0.015,2/3+0.015,2/3+0.015,2/3+0.015,
                                           4/9+0.015,4/9+0.015,4/9+0.015,4/9+0.015,
                                           2/9+0.015,2/9+0.015,2/9+0.015,2/9+0.015))#11.6*11.0
