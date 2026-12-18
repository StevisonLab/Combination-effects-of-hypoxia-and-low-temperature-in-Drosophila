# Data Manipulation -------

##Load data

CTmax<- read_csv("rawdata/CTmax.csv", col_types = cols(Bottle = col_number(), Vial_Number = col_number(), Sex = col_factor(levels = c("M", "F")), Ctmax_Temp = col_number(), Date = col_character(), Comments = col_character()))
Bodymass <- read_csv("rawdata/Weight.csv", col_types = cols(Vial_Number = col_number(), Weight = col_number(), Sex = col_factor(levels = c("M","F")), Stock = col_character(), ...6 = col_skip(), ...7 = col_skip()))
Resp <- read_csv("rawdata/RQ.csv", col_types = cols(`36` = col_skip(), Syringue = col_number(), Vial_Number = col_number(), Sex = col_factor(levels = c("F", "M")), VCO2 = col_number(), VO2 = col_number(), Hours = col_number(), Minutes = col_number(), `Chm Vol` = col_number(), `Inj Vol` = col_number(), ...14 = col_skip(), ...15 = col_skip(), ...16 = col_skip(), ...17 = col_skip(), ...18 = col_skip()))

##Merge with key
CT <- merge(CTmax, F1, by.x = "Vial_Number", by.y = "vial_f1col_num")
resp <- merge(Resp, F1, by.x = "Vial_Number", by.y = "vial_f1col_num")

## Convert raw data to ml
resp$O2 = (resp$VO2)/100
resp$CO2 = (resp$VCO2)/100

## Calculate O2 and CO2 per hour per grams and RQ
resp$Time = resp$Hours + (resp$Minutes/60)
resp$Vol_Correction = resp$`Chm Vol`+ 0.048 + 0.03
resp$O2pHr = (resp$O2*((resp$Vol_Correction/resp$`Inj Vol`)/resp$Time))
resp$CO2pHr = (resp$CO2*((resp$Vol_Correction/resp$`Inj Vol`)/resp$Time))
resp$RQ = resp$CO2pHr/resp$O2pHr
Bodymass$weight = Bodymass$Weight * 1000

## Convert ml to ul
resp$CO2pHr2 = resp$CO2pHr *1000
resp$O2pHr2 = resp$O2pHr *1000

##remove non necessary data and define type of variables
CT2=CT[,c("Vial_Number", "Bottle", "Sex", "Date", "Ctmax_Temp",  "treatment","oxygen","temperature","Paraquat", "Chillcoma","F1_cross_vial_num", "stock", "Comments")]

resp2=resp[,c("Vial_Number", "Syringue", "Sex", "Date", "VCO2", "VO2", "CO2", "O2", "CO2pHr", "O2pHr", "RQ", "CO2pHr2", "O2pHr2", "treatment","oxygen","temperature","Paraquat", "Chillcoma", "F1_cross_vial_num", "stock", "Comments")]
          
#rename treatments
CT2$treatment=ifelse(CT2$treatment=="Hypoxia + Control Temp (8% O2 + 25 C)","Hypoxia",ifelse(CT2$treatment=="Hypoxia + Low Temp (8% O2 + 18 C)","Combined",ifelse(CT2$treatment=="Normoxia + Control Temp (21% O2 + 25 C)","Control","ColdTemp")))
resp2$treatment=ifelse(resp2$treatment=="Hypoxia + Control Temp (8% O2 + 25 C)","Hypoxia",ifelse(resp2$treatment=="Hypoxia + Low Temp (8% O2 + 18 C)","Combined",ifelse(resp2$treatment=="Normoxia + Control Temp (21% O2 + 25 C)","Control","ColdTemp")))

##Check data summary
fun <- function(x){c(m=mean(x), sd  = sd(x), n=length(x), min=min(x), max=max(x))}
CT_summary <- summary_by(Ctmax_Temp ~ treatment + Sex + stock, data=CT2, FUN=length)
Mass_summary <- summary_by(Weight ~ Treatment + Sex + Stock, data=Bodymass, FUN=length)
RQ_summary <- summary_by(RQ ~ treatment + stock, data=resp2, FUN=fun)
CO2_summary <- summary_by(CO2pHr2 ~ treatment + stock, data=resp2, FUN=fun)
O2_summary <- summary_by(O2pHr2 ~ treatment + stock, data=resp2, FUN=fun)
RQ_combined_summary <- RQ_summary %>%
  full_join(CO2_summary, by = c("treatment", "stock")) %>%
  full_join(O2_summary,  by = c("treatment", "stock"))

write_csv(as.data.frame(RQ_combined_summary),"output/RQ_combined_summary.csv")

##New column to group data as Sensitive or Tolerant
CT2$Tolerance=ifelse(CT2$stock=="391","Sensitive", ifelse(CT2$stock=="491","Sensitive", ifelse(CT2$stock=="42","Sensitive", "Tolerant")))
Bodymass$Tolerance = ifelse(Bodymass$Stock=="391","Sensitive", ifelse(Bodymass$Stock=="491","Sensitive", ifelse(Bodymass$Stock=="42","Sensitive", "Tolerant")))
resp2$Tolerance = ifelse(resp2$stock=="391","Sensitive", ifelse(resp2$stock=="491","Sensitive", ifelse(resp2$stock=="42","Sensitive", "Tolerant")))

##New column to add the chill coma and paraquat previous data
Bodymass$Chillcoma=ifelse(Bodymass$Stock=="42","29.07",ifelse(Bodymass$Stock=="57","24.59", ifelse(Bodymass$Stock=="391","12.74", ifelse(Bodymass$Stock=="491","11.93", "29.21"))))
Bodymass$Paraquat=ifelse(Bodymass$Stock=="42","8.22",ifelse(Bodymass$Stock=="57","12.34", ifelse(Bodymass$Stock=="391","18.05", ifelse(Bodymass$Stock=="491","25.86", "12.57"))))

#Stressors as a 2x2
Bodymass$oxygen=ifelse(Bodymass$Treatment=="Combined","Low",ifelse(Bodymass$Treatment=="Hypoxia","Low","Control"))
Bodymass$temperature=ifelse(Bodymass$Treatment=="Control","Control",ifelse(Bodymass$Treatment=="Hypoxia","Control","Low"))

##CT line_391	12.74 line_42	29.07070707 line_491	11.93203883 line_508	29.21333333 line_57	24.59574468
##Paraquat 
#line_42	8.2292791 
#line_57	12.34479497
#line_508	12.57471561 
#line_491	25.86499339 

##Remove flies recorded as dead during measurement (Comments contain "dead")
resp2 <- subset(resp2, !grepl("dead", resp2$Comments, ignore.case = TRUE), select = c(1:21))
hist(resp2$RQ)
##Extract females and remove 391 since we don't have controls for them
CT_f <- subset(CT2, CT2$Sex=="F", select = c(1:13))
CT_f <- subset(CT_f, CT_f$stock!="391", select = c(1:13))
Mass_f <- subset(Bodymass, Bodymass$Sex=="F", select = c(1:11))
Mass_f2 <- subset(Mass_f, Mass_f$Stock!="391", select = c(1:11))
resp_f <- subset(resp2, resp2$Sex=="F", select = c(1:21))
resp_f <- subset(resp_f, resp_f$stock!="391", select = c(1:21))
RQ_summary <- summary_by(RQ ~ treatment + stock, data=resp_f, FUN=fun)
CO2_summary <- summary_by(VCO2 ~ treatment + stock, data=resp_f, FUN=fun)
O2_summary <- summary_by(VO2 ~ treatment + stock, data=resp_f, FUN=fun)
RQ_combined_summary <- RQ_summary %>%
  full_join(CO2_summary, by = c("treatment", "stock")) %>%
  full_join(O2_summary,  by = c("treatment", "stock"))
##Remove flies recorded as dead (Comments contain "dead")
CT_f <- subset(CT_f, !grepl("dead", CT_f$Comments, ignore.case = TRUE), select = c(1:13))

# CTmax Analysis --------
#Stats just for females (without 391)
lmerCT_F <- lmer(Ctmax_Temp  ~ (1|F1_cross_vial_num) + oxygen*temperature*stock, data = CT_f)
LmerCT_F <- summary(lmerCT_F)$coefficients
write.csv(as.data.frame(LmerCT_F),"output/LmerCTmax.csv")

F_CTmax_stats=Anova(lmerCT_F, test="Chisq")
F_CTmax_stats
write.csv(as.data.frame(F_CTmax_stats),"output/CTmax_Anova.csv")

lsm<- emmeans(lmerCT_F, ~ oxygen+temperature+stock)
write_csv(as.data.frame(lsm), "output/CTmaxF_posthoc.csv")
cld_ctmax <-cld(lsm, Letters = letters, alpha = 0.05)
cld_ctmax
cldctpva <- as.data.frame(summary(lsm, infer=TRUE))
cld_ctmax$group = ifelse(cld_ctmax$.group==" a ","1", ifelse(cld_ctmax$.group==" ab","0", ifelse(cld_ctmax$.group=="  b","2", cld_ctmax$.group)))
cld_ctmax$group = as.numeric(cld_ctmax$group)
cld_ctmax <- cld_ctmax %>%
  mutate(highlights = ifelse((temperature == "18°C" & stock %in% c(42, 1)) | 
                               (temperature == "25°C" & stock == 491) | 
                               (temperature == "18°C" & stock == 508), 
                             1, 0))
# Body mass analysis -----------
#Stats Females body mass by tolerance
lmW <- lm(Weight  ~ oxygen*temperature*Stock, data = Mass_f)
summary(lmW)
W_stats=Anova(lmW, test="Chisq")
W_stats
write.csv(as.data.frame(W_stats),"output/Body_Mass_Anova.csv")

lm<- emmeans(lmW, ~ oxygen+temperature+Stock)
lm2 <- as.data.frame(summary(lm, infer=TRUE))
write_csv(lm2, "output/Bodymass_posthoc.csv")
cld_bodymass <-cld(lm, Letters = letters, alpha = 0.05)
cld_bodymass <- cld_bodymass %>%
  mutate(highlights = ifelse((temperature == "Low" & Stock %in% c(491, 1)) | 
                               (temperature == "Low" & Stock == 57) | 
                               (temperature == "Control" & Stock == 491) |
                               (temperature == "Control" & Stock == 508) |
                               (temperature == "Low" & Stock == 42) | 
                               (temperature == "Control" & Stock == 42), 
                             1, 0))
# Stats RQ -------------
resp_f$RQ <- as.numeric(resp_f$RQ)

lmerRQ <- lmer(RQ  ~ (1|F1_cross_vial_num) + oxygen*temperature*stock, data = resp_f)
summary(lmerRQ)
RQ_Anova=Anova(lmerRQ, test="Chisq")
RQ_Anova
write.csv(as.data.frame(RQ_Anova),"output/RQ_Anova.csv")


lsm2A<- emmeans(lmerRQ, ~ stock+oxygen+temperature)
lsm2AB<- as.data.frame(summary(lsm2A))
write_csv(lsm2AB, "output/RQ_posthoc.csv")
cld_RQ <-cld(lsm2A, Letters = letters, alpha = 0.05)
cld_RQ <- cld_RQ %>%
  mutate(highlights = ifelse((temperature == "Low" & stock %in% c(57, 1)) | 
                               (temperature == "Control" & stock == 491),
                             1, 0))


lmerCO2 <- lmer(VCO2  ~ (1|F1_cross_vial_num) + oxygen*temperature*stock, data = resp_f)
summary(lmerCO2)
CO2_Anova=Anova(lmerCO2, test="Chisq")
CO2_Anova
write.csv(as.data.frame(CO2_Anova),"output/RQ_CO2_Anova.csv")

lsm3A<- emmeans(lmerCO2, ~ stock*temperature*oxygen)
cldA2 <-cld(lsm3A, Letters = letters, alpha = 0.05)

lmerO2 <- lmer(VO2  ~ (1|F1_cross_vial_num) + oxygen*temperature*stock, data = resp_f)
summary(lmerO2)
O2_Anova=Anova(lmerO2, test="Chisq")
O2_Anova
write.csv(as.data.frame(O2_Anova),"output/RQ_O2_Anova.csv")

lsm4A<- emmeans(lmerO2, ~ stock*temperature*oxygen)
cldA3 <-cld(lsm4A, Letters = letters, alpha = 0.05)

treat_order=c("Control","ColdTemp","Hypoxia","Combined")

##Functions to add n and CLD
stat_box_data <- function(y, upper_limit = 40.5) {
  return( 
    data.frame(
      y =  upper_limit,
      label = paste('n =', length(y))
    )
  )
}

stat_box_data1 <- function(y, upper_limit = 0.0075) {
  return( 
    data.frame(
      y =  upper_limit,
      label = paste('n =', length(y))
    )
  )
}
stat_box_data2 <- function(y, upper_limit = 1.1) {
  return( 
    data.frame(
      y =  upper_limit,
      label = paste('n =', length(y))
    )
  )
}
fun <- function(x){
  c(m=mean(x), v=var(x), n=length(x), min=min(x), max=max(x))
}

# Summaries for plotting ---------
CTS=summaryBy(Ctmax_Temp~treatment+stock,data=CT_f,FUN = mean,na.rm=T, stringsAsFactors = FALSE)
CT.summarized=merge(CTS,cld_RQ, stringsAsFactors = FALSE, na.rm=TRUE, check.names = F)
CT.summarized$group=ifelse(CT.summarized$.group=="  b","b", ifelse(CT.summarized$.group==" ab","ab", ifelse(CT.summarized$.group==" a ","a", CT.summarized$.group)))
CT.summarized$yloc = max(CT_f$Ctmax_Temp) + .05
CT.summarized$n=c(16,6,10,12,17,16,10,11,7,7,5,9,6,7,7,7)
CT.summarized$Tolerance=ifelse(CT.summarized$stock=="391","Sensitive", ifelse(CT.summarized$stock=="491","Sensitive", ifelse(CT.summarized$stock=="42","Sensitive", "Tolerant")))


CTFTS=summaryBy(Ctmax_Temp~oxygen+temperature+stock,data=CT_f,FUN = mean,na.rm=T, stringsAsFactors = FALSE)
CTFT.summarized=merge(CTFTS,cld_ctmax, stringsAsFactors = FALSE, na.rm=TRUE, check.names = F)
CTFT.summarized$group=ifelse(CTFT.summarized$.group==" a ","a", ifelse(CTFT.summarized$.group==" ab","ab", ifelse(CTFT.summarized$.group=="  b","b", CTFT.summarized$.group)))
CTFT.summarized$yloc = max(CT2$Ctmax_Temp) + .05
#CTFT.summarized$n=c(38,3,22,5,48,10,22,4,14,22,15,19,17,17,14,11)

WS=summaryBy(Weight~oxygen+temperature+Stock,data=Mass_f,FUN = mean,na.rm=T, stringsAsFactors = FALSE)
WS.summarized=merge(WS,cld_bodymass, stringsAsFactors = FALSE, na.rm=TRUE, check.names = F)
WS.summarized$group=ifelse(WS.summarized$.group==" ab  ","ab", ifelse(WS.summarized$.group==" a   ","a", ifelse(WS.summarized$.group=="   cd","cd", ifelse(WS.summarized$.group=="  bc ","bc", ifelse(WS.summarized$.group=="    d","d", WS.summarized$.group)))))
WS.summarized$yloc = 0.0077

RQS=summaryBy(RQ~stock+oxygen+temperature,data=resp_f,FUN = mean,na.rm=T, stringsAsFactors = FALSE)
RQS.summarized=merge(RQS,cld_RQ, stringsAsFactors = FALSE, na.rm=TRUE, check.names = F)

CO2S=summaryBy(CO2pHr2~stock+oxygen+temperature,data=resp_f,FUN = mean,na.rm=T, stringsAsFactors = FALSE)
CO2S.summarized=merge(CO2S,cldA2, stringsAsFactors = FALSE, na.rm=TRUE, check.names = F)

O2S=summaryBy(O2pHr2~stock+oxygen+temperature,data=resp_f,FUN = mean,na.rm=T, stringsAsFactors = FALSE)
O2S.summarized=merge(O2S,cldA3, stringsAsFactors = FALSE, na.rm=TRUE, check.names = F)

#WS.summarized$n=c(16,6,10,12,17,16,10,11,7,7,5,9,6,7,7,7)
#WS.summarized$Tolerance=ifelse(CT.summarized$stock=="391","Sensitive", ifelse(CT.summarized$stock=="491","Sensitive", ifelse(CT.summarized$stock=="42","Sensitive", "Tolerant")))

#Making stressor Variables continuous
cld_ctmax$temp_mod=ifelse(cld_ctmax$temperature=="Low",18,25)
cld_ctmax$temperature=ifelse(cld_ctmax$temperature=="Low","18°C","25°C")
cld_ctmax$oxy_mod=ifelse(cld_ctmax$oxygen=="Low",8,21)

cld_bodymass$temp_mod=ifelse(cld_bodymass$temperature=="Low",18,25)
cld_bodymass$temperature=ifelse(cld_bodymass$temperature=="Low","18°C","25°C")
cld_bodymass$oxy_mod=ifelse(cld_bodymass$oxygen=="Low",8,21)

stock_order2=c("57","491")
stock_order=c("508","42","57","391","491")

color_order=c("#FDC794", "#FD9C52", "#7F2704", "#FD9243")
color_order2=c("#E5EDFA","#E0EBF8","#CDE0EF","#1B68AB","#0B559F")
coul=colorRampPalette(brewer.pal(9,"Oranges"))(26)
#stock_summary$color=coul[round(stock_summary$Paraquat,0)]
coul2=colorRampPalette(brewer.pal(9,"Blues"))(30)
#stock_summary$color2=coul2[stock_summary$Chillcoma]

cld_ctmax$stock=as.factor(cld_ctmax$stock)
cld_ctmax <- cld_ctmax %>%
  mutate(highlights = ifelse((temperature == "18°C" & stock %in% c(42, 1)) | 
                               (temperature == "25°C" & stock == 491) | 
                               (temperature == "18°C" & stock == 508), 
                             1, 0))

#color_order=stock_summary[order(stock_summary$Paraquat),]$color
#color_order2=stock_summary[order(stock_summary$Chillcoma),]$color
highlighted_data<- filter(cld_ctmax, highlights > 0)

# Plots -------------
ChCT_gxe_map <- ggplot(cld_ctmax, aes(x=oxy_mod, y=emmean,col=factor(stock,levels = stock_order))) +
  facet_wrap(~temp_mod, labeller = labeller(temp_mod =c("18" = "18°C","25" = "25°C"))) +
  xlab("Oxygen") + theme(plot.title = element_blank()) +
  ylab(bquote(Critical~thermal~maximum~(CT[max]~"°C"))) + 
  scale_x_continuous(limits=c(8,21),breaks=c(8,21),labels=c("8%","21%")) +  
  theme_base()+ scale_color_manual( values = c("#1b9e77","#d95f02","#7570b3","#e7298a"))+
  geom_errorbar(aes(x = oxy_mod, ymin = lower.CL, ymax = upper.CL, 
                    group = stock, color = factor(stock, levels = stock_order)), 
                width = 0.1, size = 2) +
  
  geom_line(linewidth = 2, lineend = "round")+ theme(legend.title=element_blank()) +
  gghighlight(highlights > 0, calculate_per_facet = TRUE,use_direct_label = FALSE,
              keep_scales = TRUE)

ChCT_gxe_map

#ggsave("figures/Figure3A.png",ChCT_gxe_map,dpi = 600,width = 6.5,height = 4.5,units = "in")


#1b9e77
#d95f02
#7570b3
#e7298a
#66a61e
#cld_bodymass$temp_mod=ifelse(cld_bodymass$temperature=="Low",18,25)
#cld_bodymass$temperature=ifelse(cld_bodymass$temperature=="Low","18°C","25°C")
#cld_bodymass$oxy_mod=ifelse(cld_bodymass$oxygen=="Low",8,21)
stock_order2=c("508","42","57","491")
stock_order=c("508","42","57","391","491")
highlighted_data2<- filter(cld_bodymass, highlights > 0)
ChBD_gxe_map <- ggplot(cld_bodymass, aes(x=oxy_mod, y=emmean,col=factor(Stock,levels = stock_order))) +
  facet_wrap(~temp_mod, labeller = labeller(temp_mod =c("18" = "18°C","25" = "25°C"))) +
  xlab("Oxygen") + theme(plot.title = element_blank()) +
  ylab(bquote(Body~mass~(mg))) + 
  theme_base()+ 
  scale_color_manual( values = c("#1b9e77","#d95f02","#7570b3","#e7298a"))+
  scale_x_continuous(limits=c(8,21),breaks=c(8,21),labels=c("8%","21%")) +  
  geom_errorbar(aes(x = oxy_mod, ymin = lower.CL, ymax = upper.CL, 
                    group = Stock, color = factor(Stock, levels = stock_order)), 
                width = 0.1, size = 2) +
  
  geom_line(linewidth = 2, lineend = "round")+ theme(legend.title=element_blank()) +
  gghighlight(highlights > 0, calculate_per_facet = TRUE)
ChBD_gxe_map

#ggsave("figures/Figure3B.png",ChBD_gxe_map,dpi = 600,width = 6.5,height = 4.5,units = "in")



cld_RQ$temp_mod=ifelse(cld_RQ$temperature=="Low",18,25)
cld_RQ$temperature=ifelse(cld_RQ$temperature=="Low","18°C","25°C")
cld_RQ$oxy_mod=ifelse(cld_RQ$oxygen=="Low",8,21)
stock_order2=c("57","491")
stock_order=c("508","42","57","391","491")
highlighted_data3<- filter(cld_RQ, highlights > 0)
c("#1b9e77","#d95f02","#7570b3","#66a61e","#e7298a")

ChRQ_gxe_map <- ggplot(cld_RQ, aes(x=oxy_mod, y=emmean,col=factor(stock,levels = stock_order))) +
  facet_wrap(~temp_mod, labeller = labeller(temp_mod =c("18" = "18°C","25" = "25°C"))) +
  xlab("Oxygen") + theme(plot.title = element_blank()) +
  ylab(bquote(Respiratory~Quotient~(RQ))) + 
  theme_base()+ 
  scale_color_manual( values = c("#7570b3","#e7298a"))+
  scale_x_continuous(limits=c(8,21),breaks=c(8,21),labels=c("8%","21%")) +  
  #geom_errorbar(data = highlighted_data3, 
  #              aes(x = oxy_mod, ymin = lower.CL, ymax = upper.CL, 
  #                  group = stock, color = factor(stock, levels = stock_order2)), 
  #              width = 0.1, size = 2) +
  
  geom_line(linewidth = 2, lineend = "round")+ theme(legend.title=element_blank()) +
  gghighlight(highlights > 1, calculate_per_facet = TRUE)
ChRQ_gxe_map


# Final Multi-panel Plot --------------------------------------------------

library(cowplot)
library(patchwork)

# Remove x-axis label and text from top plot
ChCT_gxe_map_clean <- ChCT_gxe_map + 
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

# Extract legend from the working plot
legend <- get_legend(ChBD_gxe_map)

# Create the stacked plots without any legend
CT_nolegend <- ChCT_gxe_map_clean + theme(legend.position = "none")
ChBD_gxe_map_nolegend <- ChBD_gxe_map + theme(legend.position = "none")

stacked <- plot_grid(
  CT_nolegend,
  ChBD_gxe_map_nolegend ,
  ncol = 1,
  nrow = 2,
  align = "v",
  axis = "lr"
)

# Combine stacked plots with legend, rel_widths controls legend width
combined <- plot_grid(
  stacked,
  legend,
  ncol = 2,
  rel_widths = c(1, 0.15),  # adjust 0.15 to make legend wider/narrower
  rel_heights = c(0.85, 1.1)  # make bottom panel slightly taller to compensate for x-axis
)
combined
ggsave("figures/Figure3_Combined.png", combined, dpi = 600, width = 6.5, height = 9, units = "in")

