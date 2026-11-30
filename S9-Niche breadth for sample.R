library(spaa)
library(EcolUtils)
library(dplyr)
library(multcompView)
library(ggplot2)
library(cowplot)

setwd("D:/Document/Biocrust/Biocrust-new")
font=theme(axis.title=element_text(size=13),axis.text = element_text(size=12,colour = 'black'),
           strip.text = element_text(size=12),legend.title = element_text(size = 12),
           legend.text = element_text(size = 12))#11.6inches

asv_P <- read.csv("ASV-P_qcmi.csv",row.names = 1)%>%t()
set.seed(123)
spec_gen_P <- spec.gen(asv_P, niche.width.method = 'levins', 
                       perm.method = 'quasiswap', n = 1000, probs = c(0.025, 0.975))
asv_P_rel <- sweep(asv_P, 1, rowSums(asv_P), FUN = "/")
obs_width_P <- spec_gen_P$observed
asv_P_weighted <- sweep(asv_P_rel, 2, obs_width_P, FUN = "*")
sample_niche_width_P <- rowSums(asv_P_weighted)%>%as.data.frame()%>%
  mutate(Stage=c(rep("LA",6),rep("DA",6),rep("AM",6),rep("M",6)),
         type="Prokaryote")

asv_E <- read.csv("ASV-E_qcmi.csv",row.names = 1)%>%t()
set.seed(123)
spec_gen_E <- spec.gen(asv_E, niche.width.method = 'levins', 
                       perm.method = 'quasiswap', n = 1000, probs = c(0.025, 0.975))
asv_E_rel <- sweep(asv_E, 1, rowSums(asv_E), FUN = "/")
obs_width_E <- spec_gen_E$observed
asv_E_weighted <- sweep(asv_E_rel, 2, obs_width_E, FUN = "*")
sample_niche_width_E <- rowSums(asv_E_weighted)%>%as.data.frame()%>%
  mutate(Stage=c(rep("LA",6),rep("DA",6),rep("AM",6),rep("M",6)),
         type="Eukaryote")

sample_niche_width <- rbind.data.frame(sample_niche_width_P,sample_niche_width_E)
sample_niche_width$Stage <- factor(sample_niche_width$Stage, levels = c("LA", "DA", "AM", "M"))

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

sample_niche_width$type <- factor(sample_niche_width$type,levels = c("Prokaryote","Eukaryote"))

plot_stage_bc(sample_niche_width, ".", "Niche breadth", method = "nonpara")##6.2*7.8
