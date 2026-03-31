##Oogenesis
library(readr)
library(dplyr)
library(doBy)
library(tidyr)
library(glmmTMB)
library(pscl)
library(lme4)
library(car)
library(emmeans)
library(multcomp)
library(ggplot2)
library(pscl)
library(glmmTMB)
library(MASS)
library(ggthemes)
library(gghighlight)
library(forcats)
library(performance)
#Load results from model characterization

##Load models of counts
Model <-read_csv("rawdata/Ovarioles.csv")


##Fill with 0 missing values
Model[is.na(Model)] <- 0

#Unique rep number
Model <- Model %>%
  mutate(Ovary_cor = paste(Ovary, Vial_Number, Timepoint, sep = "_"))

#Add missing stages
stages <- c("S1-7", "S8-10", "S11", "S12-14", "Germarium")

Model1 <- Model %>%
  dplyr::select(Ovary_cor, everything()) %>%
  distinct(Ovary_cor, .keep_all = TRUE) %>%
  tidyr::expand(Ovary_cor, Stage = stages)

Model2 <- Model1 %>%
  left_join(Model, by = c("Ovary_cor", "Stage"))

Model2 <- Model2 %>%
  mutate(
    Number_Oocyte = replace_na(Number_Oocyte, 0),
    TUNEL_Cell = replace_na(TUNEL_Cell, 0)
  ) %>%
  group_by(Ovary_cor) %>%
  fill(-Stage, .direction = "downup") %>%
  ungroup()

Ovas=Model2
Ovas$Number_Oocyte=as.numeric(Ovas$Number_Oocyte)

##Sum per stage category per picture

fun <- function(x){c(m=mean(x), v=var(x), n=sum(x), min=min(x), max=max(x))}

Ovas$oocyte_cor <- Ovas$Number_Oocyte/Ovas$Ovariole

SOocytes <- aggregate(oocyte_cor~Treatment+Timepoint+Stock, FUN=sum,data=Ovas)
#hist(Ovas$oocyte_cor)

num_ovaries_pic <- aggregate(Ovary_cor ~ Treatment + Stock, data = Ovas, FUN = function(x) length(unique(x)))

Ovas$Temperature=ifelse(Ovas$Treatment=="Normoxia + Control Temp (21% O2 + 25 C)","High",ifelse(Ovas$Treatment=="Hypoxia + Control Temp (8% O2 + 25 C)","High","Low"))
Ovas$Oxygen=ifelse(Ovas$Treatment=="Hypoxia + Control Temp (8% O2 + 25 C)","Low",ifelse(Ovas$Treatment=="Hypoxia + Low Temp (8% O2 + 18 C)","Low","High"))
Ovas$treatment=ifelse(Ovas$Treatment=="Hypoxia + Control Temp (8% O2 + 25 C)","Hypoxia",ifelse(Ovas$Treatment=="Hypoxia + Low Temp (8% O2 + 18 C)","Combined",ifelse(Ovas$Treatment=="Normoxia + Control Temp (21% O2 + 25 C)","Control","ColdTemp")))

##Lots of 0 in the data, a negative binomial seems to be a good fit 
Ovas$Oxygen=as.factor(Ovas$Oxygen)
Ovas$Temperature=as.factor(Ovas$Temperature)
Ovas$Stock=as.factor(Ovas$Stock)
Ovas$Timepoint=as.factor(Ovas$Timepoint)
Ovas$Stage=as.factor(Ovas$Stage)

Ovariole_summary <- summary_by(Ovariole ~ Stock + Timepoint + Treatment, data=Ovas, FUN=fun)
Ovary_summary <- summary_by(Ovary ~ Stock + Timepoint + Treatment, data=Ovas, FUN=fun)
Oocyte_summary <- summary_by(oocyte_cor ~ Stock + Timepoint + Treatment, data=Ovas, FUN=fun)

write_csv(Oocyte_summary, "output/Ooc_summary.csv")

combined_summary <- Ovariole_summary %>%
  full_join(Ovary_summary, by = c("Stock", "Timepoint", "Treatment")) %>%
  full_join(Oocyte_summary, by = c("Stock", "Timepoint", "Treatment"))

Total_summary = summary_by(oocyte_cor + Number_Oocyte + Ovariole + Ovary~Ovary_cor+Stock + Age + Treatment,data=Ovas, FUN=c(sum,length,min,max,mean))
Total_summary$oocyte_per_ovariole=Total_summary$Number_Oocyte.sum/Total_summary$Ovariole.max


combined_summary2=summary_by(oocyte_per_ovariole+Number_Oocyte.sum+Ovary.sum + Ovariole.sum + Ovariole.mean ~Stock + Age + Treatment,data=Total_summary,FUN = c(sum,mean,length))

#Missing data for 57 in more than 2 time points and not enough data for timepoint D2
# we will remove 57 and day 2
Ovas <- Ovas %>%
  filter(Stock != "57")%>%
  filter(Timepoint != "2")


# Model 1: Number of oocytes ----------------------------------------------

#Dispersion test of the data 

dispersion_test <- function(x) 
{
  res <- 1-2 * abs((1 - pchisq((sum((x - mean(x))^2)/mean(x)), length(x) - 1))-0.5)
  
  cat("Dispersion test of count data:\n",
      length(x), " data points.\n",
      "Mean: ",mean(x),"\n",
      "Variance: ",var(x),"\n",
      "Probability of being drawn from Poisson distribution: ", 
      round(res, 3),"\n", sep = "")
  
  invisible(res)
}
dispersion_test(Ovas$oocyte_cor)

##Data overdispersed, with a lot of 0's and skewed to the left

#Ideally we would use oocyte per ovariole, but it complicates the model. Let's see if it contains more information or variation than the simpler Oocyte count variable?
plot(Ovas$Number_Oocyte~Ovas$oocyte_cor)
cor.test(Ovas$oocyte_cor,Ovas$Number_Oocyte,method="pearson")

#rho=0.98 suggesting these two metrics are highly correlated. Since it is easier to model raw counts rather than counts divided by number of ovarioles, let's take that route!

#Let's do a zero-inflated NB model like we did for the Genetica paper starting with NO INTERACTIONS:
fit_zinb_m1 <- glmmTMB(Number_Oocyte ~  Stage + Timepoint + Temperature + Stock + Oxygen +
                         (1|Ovary_cor) ,
                       ziformula = ~ Stage  ,  # Stage predicts structural zeros
                       family = nbinom2,
                       data = Ovas,control = glmmTMBControl(optimizer = nlminb))
fit_zinb_m1$fit$convergence #should be 0
simulateResiduals(fit_zinb_m1, plot = TRUE)

#Lets add other type of complexity to the model with the Timepoint interactions
fit_zinb_m4 <- glmmTMB(Number_Oocyte ~  Stage + Timepoint + Temperature + Temperature * Stock + Oxygen + Oxygen * Stock + Stock + Temperature * Oxygen * Stock + Stock *Timepoint + Temperature *Timepoint + Oxygen*Timepoint + Timepoint*Temperature*Oxygen + Timepoint*Temperature*Oxygen*Stock + 
                        (1|Ovary_cor) ,
                      ziformula = ~ Stage  ,  # Stage predicts structural zeros
                      family = nbinom2,
                      data = Ovas,control = glmmTMBControl(optimizer = nlminb))

fit_zinb_m4$fit$convergence #should be 0
simulateResiduals(fit_zinb_m4, plot = TRUE)
#summary(fit_zinb_m4)
#Model with interactions largely removed a lot of the residual errors! Any more interactions and it either fails to converge or hallucinates DFs.

#Compare using AIC
AIC(fit_zinb_m1, fit_zinb_m4)
#df      AIC
#fit_zinb_m1 18 5643.999
#fit_zinb_m4 43 5617.242 - --> Seems like the better fit

fit_final <- fit_zinb_m4

plot(fitted(fit_final), resid(fit_final, type="pearson"))

emm <- emmeans(fit_final, ~ Stage | Stock)
emm_df <- as.data.frame(emm)
emm_df$emmean_count <- exp(emm_df$emmean)

ggplot(emm_df, aes(x=Stage, y=emmean_count, fill=Stock)) +
  geom_col(position="dodge") +
  geom_errorbar(aes(ymin=exp(asymp.LCL), ymax=exp(asymp.UCL)),
                position=position_dodge(width=0.9), width=0.2) +
  labs(y="Expected oocyte count", x="Stage") +
  theme_classic()

anova_Ooc <- Anova(fit_final)
anova_Ooc
write.csv(anova_Ooc,"output/OocyteCount_anova.csv")
#Response: Number_Oocyte
#Chisq Df Pr(>Chisq)    
#Stage                              1571.8743  4  < 2.2e-16 ***
#  Timepoint                            10.1683  1  0.0014287 ** 
#  Temperature                          28.2909  1  1.044e-07 ***
#  Stock                                18.2092  3  0.0003983 ***
#  Oxygen                                1.5991  1  0.2060262    
#Temperature:Stock                     9.0365  3  0.0288101 *  
#  Stock:Oxygen                         15.0366  3  0.0017857 ** 
#  Temperature:Oxygen                    1.0643  1  0.3022304    
#Timepoint:Stock                       1.2703  3  0.7361941    
#Timepoint:Temperature                 2.5643  1  0.1093037    
#Timepoint:Oxygen                      3.1923  1  0.0739839 .  
#Temperature:Stock:Oxygen             12.4055  3  0.0061157 ** 
#  Timepoint:Temperature:Oxygen          1.5637  1  0.2111267    
#Timepoint:Temperature:Stock          15.1762  3  0.0016721 ** 
#  Timepoint:Stock:Oxygen               19.9138  3  0.0001769 ***
#  Timepoint:Temperature:Stock:Oxygen   22.2684  3  5.736e-05 ***
#  ---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


# Plotting oocyte count results: ------------------------------------------

lsm2 <- emmeans(fit_final, ~ Timepoint * Stage * Oxygen * Temperature * Stock)
summary_em_means2 <- summary(lsm2, infer=TRUE)
write_csv(as.data.frame(summary_em_means2), "output/Oocyte_posthoc.csv")

Sum2 <- summary(summary_em_means2) %>%
  filter(p.value < 0.05)
#cld2 <- cld(lsm2)
#cld2


lsm3 <- emmeans(fit_final, ~ Stock * Oxygen * Temperature * Timepoint)
summary_em_means3 <- summary(lsm3, infer=TRUE)
sum3 <- summary(summary_em_means3) %>%
  filter(p.value < 0.05)
cld3 <- cld(lsm3, Letters = letters)
cld3

#use cld3 as cld2 which just drops stage, which takes FOREVER!!!
cld2=cld3

lsm4 <- emmeans(fit_final, ~ Stock * Oxygen * Temperature)
summary_em_means4 <- summary(lsm4, infer=TRUE)
sum4 <- summary(summary_em_means4) %>%
  filter(p.value < 0.05)
cld4 <- cld(lsm4, Letters = letters)
cld4

Ooc_summary <- summary_by(oocyte_cor ~ Stock * Oxygen * Temperature * Timepoint * Stage, data=Ovas, FUN=mean)
Ooc_summary2 <- summary_by(oocyte_cor ~ Stock * Oxygen * Temperature * Timepoint, data=Ovas, FUN=mean)
Ooc1 <- summary_by(oocyte_cor ~ Stock * Oxygen * Temperature, data=Ovas, FUN=mean)

Ooc_summary2$Temp_cor=ifelse(Ooc_summary2$Temperature=="Low",18,25)
Ooc_summary2$temperature=ifelse(Ooc_summary2$Temperature=="Low","18°C","25°C")
Ooc_summary2$Oxy_cor=ifelse(Ooc_summary2$Oxygen=="Low",8,21)
Ooc_summary2$oxygen=ifelse(Ooc_summary2$Oxygen=="Low","8 %","21 %")
Ooc_summary2$Oxy_cor=as.numeric(Ooc_summary2$Oxy_cor)
Ooc_summary2$Temp_cor=as.numeric(Ooc_summary2$Temp_cor)

summary_em_means2$temp_mod=ifelse(summary_em_means2$Temperature=="Low",18,25)
summary_em_means2$temperature=ifelse(summary_em_means2$Temperature=="Low","18°C","25°C")
summary_em_means2$oxy_mod=ifelse(summary_em_means2$Oxygen=="Low",8,21)
summary_em_means2$oxygen=ifelse(summary_em_means2$Oxygen=="Low","8 %","21 %")

cld3$temp_mod=ifelse(cld3$Temperature=="Low",18,25)
cld3$temperature=ifelse(cld3$Temperature=="Low","18°C","25°C")
cld3$oxy_mod=ifelse(cld3$Oxygen=="Low",8,21)
cld3$oxygen=ifelse(cld3$Oxygen=="Low","8 %","21 %")

cld4$temp_mod=ifelse(cld4$Temperature=="Low",18,25)
cld4$temperature=ifelse(cld4$Temperature=="Low","18°C","25°C")
cld4$oxy_mod=ifelse(cld4$Oxygen=="Low",8,21)
cld4$oxygen=ifelse(cld4$Oxygen=="Low","8 %","21 %")
#cld2 <- cld2 %>%
#  mutate(highlights = ifelse((Temperature == "High" & Stock %in% c(491, 1)) | 
#                               (Temperature == "Low" & Stock == 42), 
#                             1, 0))

stock_order3=c("42","491")
#highlighted_data5<- filter(cld2, highlights > 0)
stock_order=c("508","42","57","391","491")
stock_colors=c("#1b9e77","#d95f02","#7570b3","#66a61e","#e7298a")
stock_colors2=c("#1b9e77","#d95f02","#66a61e","#e7298a")

##GxE oocytes by stage and Timepoint
#Ooc_gxe_map  <- ggplot(summary_em_means2, aes(x=oxy_mod, y=emmean,col=factor(Stock,levels = stock_order))) +
#  facet_wrap(~Timepoint+Stage+temp_mod, labeller = labeller(temp_mod =c("18" = "18°C","25" = "25°C"))) +
#  xlab("Oxygen") + theme(plot.title = element_blank()) +
#  ylab(bquote("Oocytes per ovariole")) + 
#  scale_x_continuous(limits=c(8,21),breaks=c(8,21),labels=c("8%","21%")) +  
#  theme_base()+ scale_color_manual( values = c("#1b9e77","#d95f02","#7570b3","#66a61e","#e7298a"))+
#  geom_errorbar(data = summary_em_means2, 
#                aes(x = oxy_mod, ymin = asymp.LCL, ymax = asymp.UCL, 
#                    group = Stock, color = factor(Stock,levels = stock_order)), 
#                     width = 0.1, size = 2) +
#  geom_line(linewidth = 2, lineend = "round")+ theme(legend.title=element_blank()) 
  
#Ooc_gxe_map

##GxE oocytes by Timepoint
Ooc_gxe_map  <- ggplot(cld3, aes(x=oxy_mod, y=emmean,col=factor(Stock,levels = stock_order))) +
  facet_wrap(~Timepoint+temp_mod, labeller = labeller(temp_mod =c("18" = "18°C","25" = "25°C"))) +
  xlab("Oxygen") + theme(plot.title = element_blank()) +
  ylab(bquote("Oocytes per ovariole")) + 
  scale_x_continuous(limits=c(8,21),breaks=c(8,21),labels=c("8%","21%")) +  
  theme_base()+ scale_color_manual( values = c("#1b9e77","#d95f02","#7570b3","#66a61e","#e7298a"))+
  geom_errorbar(data = cld3, 
                aes(x = oxy_mod, ymin = asymp.LCL, ymax = asymp.UCL, 
                    group = Stock, color = factor(Stock,levels = stock_order)), 
                width = 0.1, size = 2) +
  geom_line(linewidth = 2, lineend = "round")+ theme(legend.title=element_blank()) 
#gghighlight(highlights > 0, calculate_per_facet = TRUE) 
#facet_grid(~Timepoint)
Ooc_gxe_map

##GxE oocytes by stage and Timepoint
Ooc_gxe_map  <- ggplot(cld4, aes(x=oxy_mod, y=emmean,col=factor(Stock,levels = stock_order))) +
  facet_wrap(~temp_mod, labeller = labeller(temp_mod =c("18" = "18°C","25" = "25°C"))) +
  xlab("Oxygen") + theme(plot.title = element_blank()) +
  ylab(bquote("Oocytes per ovariole")) + 
  scale_x_continuous(limits=c(8,21),breaks=c(8,21),labels=c("8%","21%")) +  
  theme_base()+ scale_color_manual( values = c("#1b9e77","#d95f02","#7570b3","#66a61e","#e7298a"))+
  geom_errorbar(data = cld4, 
                aes(x = oxy_mod, ymin = asymp.LCL, ymax = asymp.UCL, 
                    group = Stock, color = factor(Stock,levels = stock_order)), 
                width = 0.1, size = 2) +
  geom_line(linewidth = 2, lineend = "round")+ theme(legend.title=element_blank()) 
#gghighlight(highlights > 0, calculate_per_facet = TRUE) 
#facet_grid(~Timepoint)
Ooc_gxe_map
emm_S1_7 <- emmeans(
  fit_final,
  ~ Oxygen | Timepoint * Temperature * Stock,
  at = list(Stage = "S1-7")
)
contr_S1_7 <- contrast(
  emm_S1_7,
  method = list("8% - 21%" = c(1, -1)),  # Low - High if your levels are Low, High
  adjust = "BH"                          # or "none", "holm", "bonferroni"
)
contr_S1_7_df <- as.data.frame(contr_S1_7) %>%
  rename(delta_O2 = estimate, p_adj = p.value) %>%
  mutate(sig = p_adj < 0.05)

contr_S1_7_df
S1_7_data2 <- summary_em_means2 %>%
  filter(Stage == "S1-7") %>%
  mutate(
    temp_mod = ifelse(Temperature == "Low", 18, 25),
    temperature = ifelse(Temperature == "Low", "18°C", "25°C"),
    oxy_mod = ifelse(Oxygen == "Low", 8, 21),
    oxygen = ifelse(Oxygen == "Low", "8%", "21%"),
    Stock = factor(Stock, levels = stock_order)
  )

S1_7_data2 <- S1_7_data2 %>%
  left_join(
    contr_S1_7_df %>% dplyr::select(Timepoint, Temperature, Stock, delta_O2, p_adj, sig),
    by = c("Timepoint","Temperature","Stock")
  )
S1_7_data2 <- S1_7_data2 %>%
  mutate(
    Stock = factor(Stock, levels = stock_order),
    sig = ifelse(is.na(sig), FALSE, sig),
    color_plot = ifelse(sig, as.character(Stock), "NS")
  )
stock_order <- c("508","42","57","391","491")
stock_colors <- c("#1b9e77","#d95f02","#7570b3","#66a61e","#e7298a")
names(stock_colors) <- stock_order

plot_colors <- c(stock_colors, NS = "grey")

sig_only <- S1_7_data2 %>% filter(sig) %>%
  mutate(
    ymin_se = emmean - SE,
    ymax_se = emmean + SE
  )

#Stars only plotted over the 8% for some reason
#Let's remove these altogether since we already only color the sig lines!
#sig_stars <- sig_only %>%
#  filter(oxy_mod == 8) %>%
#  distinct(Timepoint, oxy_mod, temp_mod, Stock, emmean) %>%
#  mutate(label = "*")

sig_data  <- filter(S1_7_data2, sig)
ns_data   <- filter(S1_7_data2, !sig)

Figure5=ggplot() +
  
  ## Background: non-significant lines
  geom_line(
    data = ns_data,
    aes(x = oxy_mod, y = emmean,
        group = Stock),
    color = "grey75",
    linewidth = 0.6
  ) +
  geom_errorbar(
    data = sig_data,
    aes(x = oxy_mod, y = emmean,
        ymin = asymp.LCL, ymax = asymp.UCL,
        group = Stock,
        color = Stock),
    linewidth = 0.9,
    width = 0.1
  ) +
  geom_line(
    data = sig_data,
    aes(x = oxy_mod, y = emmean,
        group = Stock,
        color = Stock),
    linewidth = 1.4
  ) +
#  geom_text(
#    data = sig_stars,
#    aes(x = 8, y = emmean-1,
#        label = label,
#        color = Stock),
#    vjust = -0.8,
#    size = 5
#  ) +
  facet_wrap(~Timepoint + temp_mod,
             labeller = labeller(temp_mod = c("18"="18°C","25"="25°C"))) +
  
  scale_x_continuous(
    limits = c(8,21),
    breaks = c(8,21),
    labels = c("8%","21%")
  ) +
  
  scale_color_manual(values = stock_colors) +
  
  labs(
    x = "Oxygen",
    y = "Oocytes per ovariole"
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    strip.placement = "outside",
    axis.text = element_text(face = "bold"),
    axis.title = element_text(face = "bold")
  )+
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "plain", size = 12),
    strip.placement = "outside",
    axis.text = element_text(face = "bold", color = "black"),
    axis.title = element_text(face = "bold", color = "black")
  )
Figure5
ggsave("figures/Figure5.png",Figure5,dpi = 600,width = 6.5,height = 4.5,units = "in")

# Model 2: Statistical analysis of TUNEL/APOPTOSIS results----------------------

###TUNEL------------ APOPTOSIS

Ovas$TUNEL_Ovariole=ifelse(Ovas$TUNEL_Cell>0, "Positive", "Negative") 
Ovas$TUNEL_Ovariole=as.factor(Ovas$TUNEL_Ovariole)
#get number of oocytes that are TUNEL negative
Ovas$TUNEL_negative=Ovas$Number_Oocyte-Ovas$TUNEL_Cell
Ovas$Tunel_ova = (Ovas$TUNEL_Cell/Ovas$Number_Oocyte)*100

Ovas$Stage_grouped <- ifelse(Ovas$Stage %in% c("Germarium", "S1-7"), "Early","Late")
TUNEL_summary_stats <- Ovas %>%
  dplyr::group_by(Treatment, Stock, Stage_grouped) %>%
  dplyr::summarise(
    mean_tunel = mean(Tunel_ova, na.rm = TRUE),
    num_oocyte = sum(Number_Oocyte, na.rm = TRUE),
    TUN_Pos = sum(TUNEL_Cell, na.rm = TRUE),
    TUN_Neg = sum(TUNEL_negative, na.rm = TRUE),
    .groups = 'drop'
  )
#save summary
write.csv(TUNEL_summary_stats,file="output/TUNEL_summary.csv",row.names = F,quote = F)

ggplot(Ovas, aes(x = Treatment, y = Tunel_ova, fill = Treatment)) +
  geom_boxplot() +
  facet_grid(Stage_grouped~Stock) +
  labs(y = "TUNEL Positive (%)", x = "Treatment")

dispersion_test(Ovas$TUNEL_negative)
dispersion_test(Ovas$TUNEL_Cell)

cor.test(Ovas$TUNEL_Cell,Ovas$TUNEL_negative,method="pearson")

#Highly correlated so modeling those together make sense

#TBnlmer <- glmer(cbind(Ovas$TUNEL_Cell,Ovas$TUNEL_negative) ~ (1|Ovary_cor)+Timepoint * Temperature * Oxygen * Stock * Stage_grouped, data = Ovas, family = binomial(link="logit"), control = glmerControl(optimizer = "bobyqa"))

##Error... maybe too complicated, let's try what we did with the oocyte counts, to see if we can simplify the interactions
#TBnlmer1 <- glmer(cbind(Ovas$TUNEL_Cell,Ovas$TUNEL_negative) ~Stage_grouped + Timepoint + Temperature + Temperature * Stock + Oxygen + Oxygen * Stock + Stock + Temperature * Oxygen * Stock + Stock *Timepoint + Temperature *Timepoint + Oxygen*Timepoint + Timepoint*Temperature*Oxygen + Timepoint*Temperature*Oxygen*Stock +
#  (1|Ovary_cor), data = Ovas, family = binomial(link="logit"), control = glmerControl(optimizer = "bobyqa"))

##Convergence error... let's try a simpler model
TBnlmer2 <- glmer(cbind(Ovas$TUNEL_Cell,Ovas$TUNEL_negative) ~Stage_grouped + Timepoint + Temperature + Temperature * Stock + Oxygen + Oxygen * Stock + Stock + Temperature * Oxygen * Stock + Stock *Stage_grouped + Temperature *Stage_grouped + Oxygen*Stage_grouped + Stage_grouped*Temperature*Oxygen + Stage_grouped*Temperature*Oxygen*Stock +
                    (1|Ovary_cor), data = Ovas, family = binomial(link="logit"), control = glmerControl(optimizer = "bobyqa",
                                                                                                        optCtrl = list(maxfun = 2e5)))

check_overdispersion(TBnlmer2)
#No overdispersion detected!!

summary(TBnlmer2)
anova_TUNELBn <- Anova(TBnlmer2)
anova_TUNELBn
write.csv(anova_TUNELBn,"output/TUNEL_anova.csv")

# Plotting TUNEL Results: -------------------------------------------------


##Letters for posthoc - 
lsmTBn <- emmeans(TBnlmer2, ~ Temperature * Oxygen * Stock * Stage_grouped, mode="kenward-roger")
summTBn <- summary(lsmTBn, infer=TRUE)
write_csv(as.data.frame(lsmTBn), "output/TUNEL_posthoc.csv")
cldT <- cld(lsmTBn, Letters = letters)
cldT
cldT$temp_mod=ifelse(cldT$Temperature=="Low",18,25)
cldT$temperature=ifelse(cldT$Temperature=="Low","18°C","25°C")
cldT$oxy_mod=ifelse(cldT$Oxygen=="Low",8,21)
cldT$oxygen=ifelse(cldT$Oxygen=="Low","8 %","21 %")

#highlighted_data7<- filter(cldT, highlights > 0)
stock_order  <- c("508","42","57","391","491")
stock_colors <- c("#1b9e77","#d95f02","#7570b3","#66a61e","#e7298a")
names(stock_colors) <- stock_order
lsmTBn_resp <- emmeans(
  TBnlmer2,
  ~ Temperature * Oxygen * Stock * Stage_grouped,
  type = "response"
)
summTBn_resp <- summary(lsmTBn_resp, infer = TRUE) %>%
  as.data.frame() %>%
  mutate(
    Stock = factor(Stock, levels = stock_order),
    temp_mod   = ifelse(Temperature == "Low", 18, 25),
    temperature = ifelse(Temperature == "Low", "18°C", "25°C"),
    oxy_mod    = ifelse(Oxygen == "Low", 8, 21),
    oxygen     = ifelse(Oxygen == "Low", "8%", "21%")
  )
summTBn_resp <- summTBn_resp %>%
  rename(
    emmean    = prob)
emm_TUNEL_O2 <- emmeans(
  TBnlmer2,
  ~ Oxygen | Temperature * Stock * Stage_grouped
)
contr_TUNEL_O2 <- contrast(
  emm_TUNEL_O2,
  method = list("8% - 21%" = c(1, -1)),  # Low - High (check your Oxygen level order!)
  adjust = "BH"
)

contr_TUNEL_O2_df <- as.data.frame(contr_TUNEL_O2) %>%
  rename(delta_O2 = estimate, p_adj = p.value) %>%
  mutate(
    Stock = factor(Stock, levels = stock_order),
    sig   = p_adj < 0.05
  )
TUNEL_plot_df <- summTBn_resp %>%
  left_join(
    contr_TUNEL_O2_df %>% dplyr::select(Temperature, Stock, Stage_grouped, delta_O2, p_adj, sig),
    by = c("Temperature","Stock","Stage_grouped")
  ) %>%
  mutate(
    sig = ifelse(is.na(sig), FALSE, sig)
  )
sig_data <- TUNEL_plot_df %>% filter(sig)
ns_data  <- TUNEL_plot_df %>% filter(!sig)

#sig_stars <- sig_data %>%
#  filter(oxy_mod == 8) %>%
#  distinct(Stage_grouped, Temperature, temp_mod, Stock, emmean) %>%
#  mutate(label = "*")

Figure6A=ggplot() +
  
  ## Background: non-significant series (in the back)
  geom_line(
    data = ns_data,
    aes(x = oxy_mod, y = emmean, group = Stock),
    color = "grey75",
    alpha = 0.35,
    linewidth = 0.7
  ) +
  
  ## Significant error bars (CI) ONLY
  geom_errorbar(
    data = sig_data,
    aes(x = oxy_mod, y = emmean, ymin = asymp.LCL, ymax = asymp.UCL,
        group = Stock, color = Stock),
    linewidth = 0.9,
    width = 0.1
  ) +
  
  ## Significant lines
  geom_line(
    data = sig_data,
    aes(x = oxy_mod, y = emmean, group = Stock, color = Stock),
    linewidth = 1.5,
    lineend = "round"
  ) +
  
  ## Stars for significant oxygen contrasts
#  geom_text(
#    data = sig_stars,
#    aes(x = 8, y = emmean-0.14, label = label, color = Stock),
#    vjust = -0.9,
#    size = 5,
#    show.legend = FALSE
#  ) +
  
  facet_grid(
    Stage_grouped ~ temp_mod,
    labeller = labeller(
      temp_mod = c("18" = "18°C", "25" = "25°C"),
      Stage_grouped = c("Early" = "Early", "Late" = "Late")
    )
  ) +
  
  scale_x_continuous(
    limits = c(8, 21),
    breaks = c(8, 21),
    labels = c("8%", "21%")
  ) +
  
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  
  scale_color_manual(values = stock_colors) +
  
  labs(
    x = "Oxygen",
    y = "TUNEL-positive oocytes (%)"
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = 12, face = "plain", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    axis.title = element_text(face = "bold", color = "black")
  )

Figure6A
ggsave("figures/Figure6A.png",Figure6A,dpi = 600,width = 6.5,height = 4.5,units = "in")
