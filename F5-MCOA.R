library(ade4)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(stringr)
library(cowplot)

setwd("D:/Document/Biocrust/Biocrust-new")
font=theme(axis.title=element_text(size=13),axis.text = element_text(size=12,colour = 'black'),
           strip.text = element_text(size=12),legend.title = element_text(size = 12),
           legend.text = element_text(size = 12))#11.6inches

metadata <- read.csv("metadata.csv")
genes <- metadata%>%select(c("Stage","Moisture","Olsen.P","LCP","MBC.MBP",
                             "specific.EEA","BG.CBH","AP","length","angle","CUEst","rrn",
                             "sga","abfA","manB","xylA","chiA","cex","glx","lig","mnp",
                             "accA","aclB","acsE","korA","pccA","rbcL",
                             "gcd","ppx","phnK","phoD"))
shannon_P <- read.csv("Alpha diversity-Prokaryote.csv",row.names = 1)%>%
  select(Shannon)%>%mutate(Stage=c("LA","LA","LA","LA","LA","LA",
                                   "DA","DA","DA","DA","DA","DA",
                                   "AM","AM","AM","AM","AM","AM",
                                   "M","M","M","M","M","M"))
shannon_E <- read.csv("Alpha diversity-Eukaryote.csv",row.names = 1)%>%
  select(Shannon)%>%mutate(Stage=c("LA","LA","LA","LA","LA","LA",
                                   "DA","DA","DA","DA","DA","DA",
                                   "AM","AM","AM","AM","AM","AM",
                                   "M","M","M","M","M","M"))
abundance_sample_E <- read.csv("Relative abundance_sample-Eukaryote.csv",row.names = 1)%>%
  mutate(Phylum = str_split(Taxonomy, "\\|", simplify = TRUE)[,2])
asco_basidio <- filter(abundance_sample_E,Phylum=="Ascomycota"|Phylum=="Basidiomycota")
asco <- asco_basidio[1:24,c(3,5,7)]
basidio <- asco_basidio[25:48,c(3,5,7)]
asco_basidio2 <- asco%>%mutate(asco_basidio_ratio=asco$Abundance/basidio$Abundance)
generalists_sample_P <- read.csv("Generalists_sample-Prokaryote.csv",row.names = 1)%>%
  filter(Taxonomy=="GENERALIST")
specialists_sample_P <- read.csv("Generalists_sample-Prokaryote.csv",row.names = 1)%>%
  filter(Taxonomy=="SPECIALIST")
generalists_sample_E <- read.csv("Generalists_sample-Eukaryote.csv",row.names = 1)%>%
  filter(Taxonomy=="GENERALIST")
specialists_sample_E <- read.csv("Generalists_sample-Eukaryote.csv",row.names = 1)%>%
  filter(Taxonomy=="SPECIALIST")

genes_total <- cbind.data.frame(genes,shannon_P$Shannon,shannon_E$Shannon,asco_basidio2$asco_basidio_ratio,
                                generalists_sample_P$Abundance,specialists_sample_P$Abundance,
                                generalists_sample_E$Abundance,specialists_sample_E$Abundance)
table_list_scaled <- list(
  Res_Quantity   = as.data.frame(scale(select(genes_total, c("Moisture","Olsen.P")))),
  Res_Imbalance  = as.data.frame(scale(select(genes_total, c("LCP","MBC.MBP","angle")))),
  Diversity      = as.data.frame(scale(select(genes_total, c("shannon_P$Shannon","shannon_E$Shannon")))),
  Life_Strategy  = as.data.frame(scale(select(genes_total, c("specific.EEA","rrn","BG.CBH","AP","generalists_sample_P$Abundance","specialists_sample_E$Abundance")))),
  P_genes        = as.data.frame(scale(select(genes_total, c("gcd","ppx","phnK","phoD")))),
  C_fix_genes    = as.data.frame(scale(select(genes_total, c("accA","aclB","acsE","korA","pccA","rbcL")))),
  C_deg_genes    = as.data.frame(scale(select(genes_total, c("sga","abfA","manB","xylA","chiA","cex","glx","lig","mnp"))))
)

dudi_list <- lapply(table_list_scaled, function(df) {
  dudi.pca(df, scale = TRUE, scannf = FALSE, nf = 2)
})

ktab_7tables <- ktab.list.dudi(dudi_list)
mcoa_7res <- mcoa(ktab_7tables, scannf = FALSE, nf = 2)

table_contributions <- mcoa_7res$cov2
rownames(table_contributions) <- names(table_list_scaled)
print(table_contributions)

mcoa_coords <- as.data.frame(mcoa_7res$SynVar)
colnames(mcoa_coords) <- c("MCOA1", "MCOA2")
mcoa_coords$Stage <- metadata$Stage

plot_data <- mcoa_coords %>%
  mutate(Stage = factor(Stage, levels = c("LA", "DA", "AM", "M")))

var_co <- as.data.frame(mcoa_7res$Tco)
colnames(var_co) <- c("MCOA1", "MCOA2")

var_co$Module <- c(
  rep("Resource quantity", 2),
  rep("Resource imbalance", 3),
  rep("Diversity", 2),
  rep("Life-history strategy", 6),
  rep("P cycling genes", 4),
  rep("C fixation genes", 6),
  rep("C degradation genes", 9)
)

table_loadings <- var_co %>%
  group_by(Module) %>%
  summarise(
    MCOA1 = mean(MCOA1),
    MCOA2 = mean(MCOA2),
    .groups = "drop"
  )

var_exp <- mcoa_7res$pseudo / sum(mcoa_7res$pseudo) * 100
xlab_text <- paste0("MCOA1 (", sprintf("%.1f", var_exp[1]), "%)")
ylab_text <- paste0("MCOA2 (", sprintf("%.1f", var_exp[2]), "%)")

centroids <- plot_data %>%
  group_by(Stage) %>%
  summarise(
    MCOA1 = mean(MCOA1),
    MCOA2 = mean(MCOA2),
    .groups = "drop"
  )

ggplot(plot_data, aes(x = MCOA1, y = MCOA2, color = Stage, fill = Stage)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  stat_ellipse(geom = "polygon", alpha = 0.2, level = 0.95, color = NA) +
  stat_ellipse(geom = "path", level = 0.95, linewidth = 0.8, alpha = 0.8) +
  geom_path(data = centroids, aes(x = MCOA1, y = MCOA2, group = 1),
            color = "black", linewidth = 0.8, linetype = "dotted",
            arrow = arrow(length = unit(0.25, "cm"), type = "closed"), 
            inherit.aes = FALSE) +
  geom_point(data = centroids, aes(x = MCOA1, y = MCOA2, fill = Stage),
             size = 5, shape = 21, color = "black", stroke = 1.2, inherit.aes = FALSE) +
  geom_segment(data = table_loadings, 
               aes(x = 0, y = 0, xend = MCOA1*2.2, yend = MCOA2*2.2),
               arrow = arrow(length = unit(0.28, "cm"), type = "closed"), 
               color = "#B03A2E", linewidth = 1.1, alpha = 0.9,
               inherit.aes = FALSE) +
  geom_text_repel(data = table_loadings, 
                  aes(x = MCOA1*2.2, y = MCOA2*2.2, label = Module),
                  color = "#7B241C", fontface = "bold", size = 4.0,
                  box.padding = 0.4, point.padding = 0.3,
                  segment.color = "grey50", segment.size = 0.4,
                  inherit.aes = FALSE) +
  geom_point(size = 3, alpha = 0.85) +
  scale_color_manual(values = c("#BFDFD2","#4198ac","#ECB66C","#ED8D5A"))+
  scale_fill_manual(values = c("#BFDFD2","#4198ac","#ECB66C","#ED8D5A"))+
  labs(x = xlab_text, y = ylab_text) +
  theme_cowplot() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    legend.background = element_blank()
  )

