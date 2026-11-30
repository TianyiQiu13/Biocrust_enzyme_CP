library(emmeans)
library(Hmisc)
library(ggplot2)
library(dplyr)
library(cowplot)
library(ggpubr)
library(plspm)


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
    stat_summary(fun = mean, geom = "bar")+
    stat_summary(fun.data = mean_se, geom = "errorbar")+
    scale_y_continuous(limits = c(0,5),expand = expansion(mult = c(0.05,0.15)))+
    scale_fill_manual(values = c("#BFDFD2","#4198ac","#ECB66C","#ED8D5A"))+
    theme_cowplot() +
    font+
    theme(
      legend.position="none",axis.title.y = element_blank(),axis.text.y = element_blank(),
      axis.text.x = element_blank(),axis.ticks.x = element_blank(),axis.title.x = element_text(size=12)
    ) +
    labs(x = ylab) +
    geom_text(
      data = letters_df,
      aes(x = Stage, y = Inf, label = .group),
      inherit.aes = FALSE,
      vjust = 1.5,size = 4.4
    )
}

genes <- genes_total%>%select(c("Stage","gcd","ppx","phnK","phoD",
                                "accA","aclB","acsE","korA","pccA","rbcL",
                                "sga","abfA","manB","xylA","chiA","cex","glx","lig","mnp",
                                "rrn"))%>%
  mutate(gcd2=gcd/rrn*100,ppx2=ppx/rrn*100,phnK2=phnK/rrn*100,phoD2=phoD/rrn*100,
         accA2=accA/rrn*100,aclB2=aclB/rrn*100,acsE2=acsE/rrn*100,korA2=korA/rrn*100,pccA2=pccA/rrn*100,rbcL2=rbcL/rrn*100,
         sga2=sga/rrn*100,abfA2=abfA/rrn*100,manB2=manB/rrn*100,xylA2=xylA/rrn*100,chiA2=chiA/rrn*100,cex2=cex/rrn*100,
         glx2=glx/rrn*100,lig2=lig/rrn*100,mnp2=mnp/rrn*100)
genes$Stage <- factor(genes$Stage,levels = c("LA","DA","AM","M"))
genes$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()
p1 <- plot_stage_genes(genes, "phoD2", expression(italic(phoD)))
p2 <- plot_stage_genes(genes, "phnK2", expression(italic(phnK)))
p3 <- plot_stage_genes(genes, "gcd2", expression(italic(gcd)))
p4 <- plot_stage_genes(genes, "ppx2", expression(italic(ppx)))
p5 <- plot_stage_genes(genes, "accA2", expression(italic(accA)))
p6 <- plot_stage_genes(genes, "aclB2", expression(italic(aclB)))
p7 <- plot_stage_genes(genes, "acsE2", expression(italic(acsE)))
p8 <- plot_stage_genes(genes, "korA2", expression(italic(korA)))
p9 <- plot_stage_genes(genes, "pccA2", expression(italic(pccA)))
p10 <- plot_stage_genes(genes, "rbcL2", expression(italic(rbcL)))+
  theme(legend.position = c(0.3,0.6),legend.title = element_blank())

total_1 <- plot_grid( p1,p2,p3,p4,
                      align = 'hv', 
                      nrow = 1,
                      ncol=4
)
total_2 <- plot_grid( p5,p6,p7,p8,p9,p10,
                      align = 'hv', 
                      nrow = 1,
                      ncol=6
)


plot_stage_genes2 <- function(data, yvar, ylab){
  letters_df <- get_letters(data, yvar)
  ymax <- max(data[[yvar]], na.rm = TRUE)
  ggplot(data, aes(x = Stage, y = .data[[yvar]], fill = Stage)) +
    stat_summary(fun = mean, geom = "bar")+
    stat_summary(fun.data = mean_se, geom = "errorbar")+
    scale_y_continuous(limits = c(0,6),expand = expansion(mult = c(0.05,0.15)))+
    scale_fill_manual(values = c("#BFDFD2","#4198ac","#ECB66C","#ED8D5A"))+
    theme_cowplot() +
    font+
    theme(
      legend.position="none",axis.title.y = element_blank(),axis.text.y = element_blank(),
      axis.text.x = element_blank(),axis.ticks.x = element_blank(),axis.title.x = element_text(size=12)
    ) +
    labs(x = ylab) +
    geom_text(
      data = letters_df,
      aes(x = Stage, y = Inf, label = .group),
      inherit.aes = FALSE,
      vjust = 1.5,size = 4.4
    )
}

p11 <- plot_stage_genes2(genes, "sga2", expression(italic(sga)))
p12 <- plot_stage_genes2(genes, "abfA2", expression(italic(abfA)))
p13 <- plot_stage_genes2(genes, "manB2", expression(italic(manB)))
p14 <- plot_stage_genes2(genes, "xylA2", expression(italic(xylA)))
p15 <- plot_stage_genes2(genes, "cex2", expression(italic(cex)))
p16 <- plot_stage_genes2(genes, "chiA2", expression(italic(chiA)))
p17 <- plot_stage_genes2(genes, "glx2", expression(italic(glx)))
p18 <- plot_stage_genes2(genes, "lig2", expression(italic(lig)))
p19 <- plot_stage_genes2(genes, "mnp2", expression(italic(mnp)))

total_3 <- plot_grid( p11,p12,p13,p14,p15,p16,p17,p18,p19,
                      align = 'hv', 
                      nrow = 1,
                      ncol=9
)

data <- rcorr(as.matrix(cbind.data.frame(genes[,22:40],genes_total[,c(9,10,32,33,6:8,11,12,34:38)])),
              type = "spearman")
r_value <- data$r
p_value <- data$P
r_related <- r_value[c(1:19),c(20:33)]
p_related <- p_value[c(1:19),c(20:33)]
r_related[p_related>0.05]=NA

p20 <- ggballoonplot(r_related,fill="value",size.range = 4,color="white")+
  gradient_fill(colorRampPalette(brewer.pal(n=7,name="RdYlBu"))(100))+font+
  guides(size=F)+
  scale_x_discrete(labels=c("Length","Angle",
                           "Prokaryotic shannon","Eukaryotic shannon","Specific EEA","BG+CBH","AP",
                           expression(CUE[ST]),expression(italic(rrn)),"Ascomycota/Basidiomycota",
                           "Prokaryotic generalist","Prokaryotic specialist",
                           "Eukaryotic generalist","Eukaryotic specialist"))+
  scale_y_discrete(labels=rev(c(expression(italic(gcd)),expression(italic(ppx)),expression(italic(phnK)),
                            expression(italic(phoD)),expression(italic(accA)),expression(italic(aclB)),
                            expression(italic(acsE)),expression(italic(korA)),expression(italic(pccA)),
                            expression(italic(rbcL)),expression(italic(sga)),expression(italic(abfA)),
                            expression(italic(manB)),expression(italic(xylA)),expression(italic(chiA)),
                            expression(italic(cex)),expression(italic(glx)),expression(italic(lig)),
                            expression(italic(mnp)))))+
  theme(axis.text.x = element_text(angle = 30),axis.title.x = element_blank(),
        legend.title = element_blank(),legend.key.size = unit(1,"lines"),
        legend.position = c(1.05,-0.15))

###PLS-PM###
aa <- cbind.data.frame(genes_total[,1:5],genes_total[,c(9,10,32,33,6:8,11,12,34:38)],genes[,22:40])%>%
  mutate(Stage=c(1,1,1,1,1,1,2,2,2,2,2,2,3,3,3,3,3,3,4,4,4,4,4,4))
path <- read.csv("path_genes.csv",row.names = 1)%>%as.matrix()
blocks = list(1,2:3,c(4,5,7),8:9,c(10:12,14,16,19),20:23,24:29,30:38)
modes = rep("A",8)
pls <- plspm(aa, path, blocks, modes = modes)
summary(pls)
write.csv(pls$effects,"pls_genes.csv")

ggdraw()+
  draw_plot(total_1, x=0.05, y=3/4, width = 0.35, height = 1/4)+
  draw_plot(total_2, x=0.45, y=3/4, width = 0.55, height = 1/4)+
  draw_plot(total_3, x=0.05, y=1/2, width = 0.95, height = 1/4)+
  draw_plot(p20, x=0, y=0, width = 0.5, height = 0.5)+
  draw_label(label = "4",x = 0.0475,y = 3/4+0.177,hjust = 0,vjust = 0,size = 12)+
  draw_label(label = "2",x = 0.0475,y = 3/4+0.108,hjust = 0,vjust = 0,size = 12)+
  draw_label(label = "0",x = 0.0475,y = 3/4+0.039,hjust = 0,vjust = 0,size = 12)+
  draw_label(label = "4",x = 0.4475,y = 3/4+0.177,hjust = 0,vjust = 0,size = 12)+
  draw_label(label = "2",x = 0.4475,y = 3/4+0.108,hjust = 0,vjust = 0,size = 12)+
  draw_label(label = "0",x = 0.4475,y = 3/4+0.039,hjust = 0,vjust = 0,size = 12)+
  draw_label(label = "6",x = 0.0475,y = 1/2+0.2095,hjust = 0,vjust = 0,size = 12)+
  draw_label(label = "4",x = 0.0475,y = 1/2+0.1535,hjust = 0,vjust = 0,size = 12)+
  draw_label(label = "2",x = 0.0475,y = 1/2+0.0975,hjust = 0,vjust = 0,size = 12)+
  draw_label(label = "0",x = 0.0475,y = 1/2+0.0415,hjust = 0,vjust = 0,size = 12)+
  draw_label(label = "Relative abundance (%)",x = 0.02,y = 3/4+1/6,hjust = 0.65,vjust = 1,size = 13,angle = 90)+
  draw_label(label = "Relative abundance (%)",x = 0.42,y = 3/4+1/6,hjust = 0.65,vjust = 1,size = 13,angle = 90)+
  draw_label(label = "Relative abundance (%)",x = 0.02,y = 1/2+1/6,hjust = 0.65,vjust = 1,size = 13,angle = 90)+
  draw_plot_label(label=c("a","b","c","d","e"),size = 15,
                  x=c(0,0.4,0,0,0.5),y=c(1,1,3/4,1/2+0.01,1/2+0.01))#11.6*11.0
  
