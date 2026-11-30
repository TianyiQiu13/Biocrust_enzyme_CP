library(ggplot2)
library(tidyverse)
library(dplyr)
library(multcompView)
library(emmeans)

setwd("D:/Document/Biocrust/Biocrust-new")
font=theme(axis.title=element_text(size=13),axis.text = element_text(size=12,colour = 'black'),
           strip.text = element_text(size=12),legend.title = element_text(size = 12),
           legend.text = element_text(size = 12))#11.6inches

data <- read.csv("metadata.csv")
data$Stage <- factor(data$Stage,levels = c("LA","DA","AM","M"))
data$Sample2 <- c(1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6)%>%as.factor()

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

p1 <- plot_stage(data,"Moisture","Soil moisture (%)")
p2 <- plot_stage(data,"Olsen.P","Olsen-P (mg/kg)")
p3 <- plot_stage(data,"LCP","DOC:Olsen-P")
p4 <- plot_stage(data,"MBC.MBP","MBC:MBP")
p5 <- plot_stage(data,"specific.EEA","Specific EEA (nmol/mg MBC/h)        ")
p6 <- plot_stage(data,"BG.CBH","BG+CBH (nmol/g soil/h)")
p7 <- plot_stage(data,"AP","AP (nmol/g soil/h)")
p8 <- plot_stage(data,"TERC.P",expression(TER[C:P]))
p10 <- plot_stage(data,"length","Vector length")
p11 <- plot_stage(data,"angle","Vector angle (degree)")
p12 <- plot_stage(data,"CUEst",expression(CUE[ST]))

p9 <- ggplot(data, aes(x = BG.CBH/(BG.CBH+AP), y = BG.CBH/(BG.CBH+NAG.LAP), fill = Stage)) +
  geom_point(size = 1.8, shape=21) +
  geom_abline(slope = 1,intercept = 0,linetype = "dashed")+
  geom_segment(
    x = 0.4, y = 0.4, 
    xend = 0.6, yend = 0.5,
    arrow = arrow(length = unit(0.3, "cm"), type = "closed")
  )+
  annotate(
    "text", 
    x = 0.615, y = 0.5, 
    label = "Length", 
    vjust = 0, hjust = 0,size = 4.4
  ) +
  annotate(
    "text", 
    x = 0.515, y = 0.42, 
    label = "Angle", 
    vjust = 0, hjust = 0,size = 4.4
  ) +
  scale_x_continuous(expand = c(0,0),limits = c(0.4,0.9))+
  scale_y_continuous(expand = c(0,0),limits = c(0.4,0.9))+
  scale_fill_manual(values = c("#BFDFD2","#4198ac","#ECB66C","#ED8D5A"))+
  theme_cowplot() +
  font+
  labs(x = "(BG+CBH)/(BG+CBH+AP)",y = "(BG+CBH)/(BG+CBH+NAG+LAP)        ",fill = NULL)+
  theme(legend.position = c(0.7,0.25))+
  theme(plot.margin = unit(c(5.5,0,0,0), "pt")) 

total <- plot_grid( p1,p2,p3,p4,p5,p6,p7,p8,p9,p10,p11,p12,
           align = 'hv', 
           nrow = 3,
           ncol=4
)

ggdraw()+
  draw_plot(total, x=0, y=0, width = 1, height = 1)+
  draw_label(label = "Biocrust stage",x = 0.5,y = 2/3,vjust = -1,size = 13)+
  draw_label(label = "Biocrust stage",x = 0.5,y = 1/3,vjust = -1,size = 13)+
  draw_label(label = "Biocrust stage",x = 0.65,y = 0,vjust = -1,size = 13)+
  draw_plot_label(label=c("a","b","c","d",
                          "e","f","g","h",
                          "i","j","k","l"),size = 15,
                  x=c(0,0.25,0.5,0.75,
                      0,0.25,0.5,0.75,
                      0,0.25,0.5,0.75),y=c(1,1,1,1,
                                           2/3+0.025,2/3+0.015,2/3+0.015,2/3+0.015,
                                           1/3+0.025,1/3+0.015,1/3+0.015,1/3+0.015))#11.6*8.6
