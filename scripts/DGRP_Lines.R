##DGRP Lines chill coma and hypoxia
library(readr)
library(ggplot2)
library(ggridges)
library(dplyr)
theme_set(theme_minimal())

DGRP <- read_csv("rawdata/Stressors_DGRP_Hypoxia.csv",col_types = cols(Metric = col_number()))

##Filter for Wolbachia and inversion
DGRP2<-subset(DGRP, DGRP$Wolbachia_Status=="n" & DGRP$Inversion=="ST" & DGRP$Stressor!="Oxidative_Stress_MSB" & DGRP$Stressor!="Oxidative_Stress_MSB_geotaxis" & DGRP$Stressor!="Oxidative_Stress_MSB_Startle", na.rm=TRUE, select = c(Line, Metric, Study, Stressor, Inversion, Wolbachia_Status))
DGRP3<-subset(DGRP2, DGRP2$Stressor!="CT_Max" , na.rm=TRUE, select = c(Line, Metric, Study, Stressor, Inversion, Wolbachia_Status))

##Quantiles for criteria of selection
q = c(0.30, 0.80)

#calculate quantiles by grouping variable
DGRP %>%
  group_by(Stressor) %>%
  summarize(quant0.3 = quantile(Metric, probs = q[1]), 
            quant8 = quantile(Metric, probs = q[2]))

DGRPc<-subset(DGRP2, DGRP2$Stressor == "chill_coma", na.rm=TRUE, select = c(Line, Metric, Study, Stressor, Inversion, Wolbachia_Status))
DGRPp<-subset(DGRP2, DGRP2$Stressor == "Oxidative_Stress_Paraquat", na.rm=TRUE, select = c(Line, Metric, Study, Stressor, Inversion, Wolbachia_Status))
DGRPct<-subset(DGRP2, DGRP2$Stressor == "CT_Max", na.rm=TRUE, select = c(Line, Metric, Study, Stressor, Inversion, Wolbachia_Status))
library(RColorBrewer)
coul=colorRampPalette(brewer.pal(5,"Oranges"))(41)

coul=colorRampPalette(brewer.pal(5,"Blues"))(43)

Paraquat <- ggplot(DGRPp, aes(x=Metric, fill= Stressor)) + geom_density(color="orange",alpha=.6) +
  scale_fill_manual(values="#FFF5EB") +
  ggtitle("Paraquat") +
  xlab("Survival") + 
  xlim(0,30) + theme_bw()+
  geom_vline(xintercept = 8.2292791, colour="#FDC28D") +
  geom_vline(xintercept = 25.86499339, colour="#FDC28D") +
  geom_vline(xintercept = 12.57471561, colour="#FDC28D") +
  geom_vline(xintercept = 12.34479497, colour="#FDC28D") +
  geom_vline(xintercept = 18.05298942, colour="#FDC28D") +
  annotate("text", x=8.2292791, y=0.080, label="42", angle=0, fontface =2) +
  annotate("text", x=25.86499339, y=0.050, label="491", angle=0, fontface =2) +
  annotate("text", x=12.57471561, y=0.070, label="508", angle=0, fontface =2) +
  annotate("text", x=12.34479497, y=0.04, label="57", angle=0, fontface =2) +
  annotate("text", x=18.05298942, y=0.04, label="391", angle=0, fontface =2) 
Paraquat
ggsave("figures/FigureS1_1.png", Paraquat, dpi = 600, width = 6.5, height = 9, units = "in")

Chillcoma <- ggplot(DGRPc, aes(x=as.numeric(Metric), fill= Stressor)) + geom_density(color="blue",alpha=.6) +
  ggtitle("Chillcoma") + 
  xlab("Recovery Time") + 
  scale_fill_manual(values="#EFF3FF") +
  theme_bw()+
  geom_vline(xintercept = 29.07, colour="#1B68AB") +
  geom_vline(xintercept = 11.93, colour="#1B68AB") +
  geom_vline(xintercept = 29.21, colour="#1B68AB") +
  geom_vline(xintercept = 24.59, colour="#1B68AB") +
  geom_vline(xintercept = 12.74, colour="#1B68AB") +
  annotate("text", x=29.07, y=0.080, label="42", angle=0, fontface =2) +
  annotate("text", x=11.93, y=0.050, label="491", angle=0, fontface =2) +
  annotate("text", x=29.21, y=0.070, label="508", angle=0, fontface =2) +
  annotate("text", x=24.59, y=0.04, label="57", angle=0, fontface =2) +
  annotate("text", x=12.74, y=0.04, label="391", angle=0, fontface =2) 
Chillcoma
ggsave("figures/FigureS1_2.png", Chillcoma, dpi = 600, width = 6.5, height = 9, units = "in")
