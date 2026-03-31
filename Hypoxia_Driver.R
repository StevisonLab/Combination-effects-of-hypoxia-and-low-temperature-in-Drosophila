##### Load required libraries
library(pbkrtest)
library(dplyr)
library(reshape2)
library(stringi)
library(stringr)
library(ggplot2)
library(emmeans)
library(lme4)
library(car)
library(ggthemes)
library(doBy)
library(MASS)
library(cowplot)
library(lmerTest)
library(xfun)
library(readr)
library(ggpubr)
library(multcomp)
library(multcompView)
library(RColorBrewer)
library(glmmTMB)
library(Boruta)
library(vcd)
library(VGAM)
library(DHARMa)
library(brms)
library(tibble)
library(tidybayes)
library(tidyverse)
library(viridis)
library(gridExtra)
library(gghighlight)
library(doBy)
# List of treatments
#treatments <- as.factor(c("25-Normoxia", "18-Nomoxia", "25-Hypoxia","18-Hypoxia"))
#strains <- as.factor(c("42", "57","508","391","491"))
#treated <- as.character.factor(treatments[! treatments %in% control])

# cbPalette <- c("#999999", "#E69F00", "#56B4E9", "#009E73", "#F0E442",
#                "#0072B2", "#D55E00", "#CC79A7")


##### RUN ANALYSIS
##
### Load custom functions
## Assign stars based on level of significance
eval.significance <- function(input) {
  ifelse(input$p.value < 0.001, "***",
         ifelse(input$p.value < 0.01, "**",
                ifelse(input$p.value < 0.05, "*", "")))
}

#convert dates for plotting
date_calc=function(date_in) {
  parsed=strptime(date_in, "%m/%d/%y")
  fixed=format(parsed,"%Y-%m-%d")
  julian(as.Date(x=fixed),origin=as.Date("2023-01-01"))
}

# Merge phenotype data with backcross/treatment data
source("scripts/merge-data.R")

#Physiology
source("scripts/Physiology.R")

#F1 and F2 fertility analysis
source("scripts/Fertility.R")

#Ovary analysis - Oocyte count and TUNEL results
source("scripts/Ovaries.R")
