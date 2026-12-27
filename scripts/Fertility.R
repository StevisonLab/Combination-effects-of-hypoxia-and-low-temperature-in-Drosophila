##Fertility Analysis for F1 and Backcrosses

##F1
#Remove not neccesary columns
F1_fert <- F1_fec[, c("F1_cross_vial_num", "completion_time_fec", "count_by", "treatment", "stock", "sex", "number_flies", "number_females", "commentsFec", "comments_F1")]

#Check and Remove contaminated vials
F1_fert$ContCheck = (ifelse(F1_fert$comments_F1 == "CONTAMINATED", "yes", "no"))
F1_fert$VContCheck = (ifelse(F1_fert$commentsFec == "CONTAMINATED", "yes", ifelse(F1_fert$commentsFec == "CONT", "yes", "no")))

F1_fert <-subset(F1_fert, F1_fert$ContCheck=="no", select = c(1:12))
F1_fert <-subset(F1_fert, F1_fert$VContCheck=="no", select = c(1:10))
F1_fert$completion_time_fec= as.Date(F1_fert$completion_time_fec, "%m/%d/%y")

#function for summaries
fun <- function(x){
  c(m=mean(x), v=var(x), n=length(x), min=min(x), max=max(x))}

#Remove additional entries of vials that have more than 7 entries
# Calculate the first entry date and cutoff date for each vial_id

F1_fert_filtered <- F1_fert %>%
  group_by(F1_cross_vial_num) %>%
  mutate(
    first_entry_date = min(completion_time_fec),
    cutoff_date = first_entry_date + 6   # seven calendar days: day of first count (day 0) through day 6
  ) %>%
  filter(completion_time_fec <= cutoff_date) %>%
  ungroup() %>%
  dplyr::select(-first_entry_date, -cutoff_date)

#Sum by vial and sex (all sums use the seven-day filtered counts)
F1_fert_by_vial_sex <- aggregate(number_flies~F1_cross_vial_num+sex+treatment+stock+number_females, FUN=sum,data=F1_fert_filtered)
F1_fert_by_vial <- aggregate(number_flies~F1_cross_vial_num+treatment+stock+number_females, FUN=sum,data=F1_fert_filtered)
F1_fert_per_mom_per_vial <-aggregate(number_females~F1_cross_vial_num+treatment+stock, FUN=mean,data=F1_fert_filtered)
F1_fert_per_mom <-aggregate(number_females~treatment+stock, FUN=sum,data=F1_fert_per_mom_per_vial)
##Summaries
Sexsummary <- aggregate(number_flies~sex+F1_cross_vial_num+treatment+stock, FUN=sum,data=F1_fert_by_vial_sex)
write_csv(Sexsummary, "output/F1_Sexsummary.csv")

# Calculate the sex ratio (proportion of females)
sex_ratio_df <- Sexsummary %>%
  group_by(F1_cross_vial_num, treatment, stock) %>%
  summarise(
    num_females = sum(number_flies[sex == "Female"]),
    total_flies = sum(number_flies)
  ) %>%
  mutate(sex_ratio = num_females / total_flies) %>%
  ungroup()

# Check sex ratio 
ggplot(sex_ratio_df, aes(x = stock, y = sex_ratio, color = F1_cross_vial_num)) +
  geom_point() +
  facet_wrap(~ treatment) +
  labs(x = "Vial Number", y = "Sex Ratio (Proportion Female)", color = "Stock") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#Calculate F1_fert per vial
F1_fert_by_vial$fertility <- F1_fert_by_vial$number_flies/F1_fert_by_vial$number_females
F1_fert_by_vial$fertility <- as.integer(F1_fert_by_vial$fertility)

#rename treatments
F1_fert_by_vial$treatment=ifelse(F1_fert_by_vial$treatment=="Hypoxia + Control Temp (8% O2 + 25 C)","Hypoxia",ifelse(F1_fert_by_vial$treatment=="Hypoxia + Low Temp (8% O2 + 18 C)","Combined",ifelse(F1_fert_by_vial$treatment=="Normoxia + Control Temp (21% O2 + 25 C)","Control","ColdTemp")))

F1_fert_by_vial$oxygen=ifelse(F1_fert_by_vial$treatment=="Combined","Low",ifelse(F1_fert_by_vial$treatment=="Hypoxia","Low","Control"))
F1_fert_by_vial$temperature=ifelse(F1_fert_by_vial$treatment=="Control","Control",ifelse(F1_fert_by_vial$treatment=="Hypoxia","Control","Low"))

F1_fertility_summary <- summary_by(fertility ~ stock + oxygen + temperature + oxy_mod+temp_mod, data=F1_fert_by_vial, FUN=fun)
write.csv(F1_fertility_summary, "output/F1_fertility_summary.csv")

stock_order=c("508","42","57","391","491")
hist(F1_fert_by_vial$fertility)

any(is.na(F1_fert_by_vial))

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
dispersion_test(F1_fert_by_vial$fertility)
##with the probability being 0, data does not follow a poisson distribution

# F1 Fertility Statistical Analysis: ----------
# Poisson GLM of offspring counts per cross vial, with log(number of mothers) as an offset,
# so estimates are adult offspring per female. Type II likelihood-ratio tests.
lmerF1fert <- glm(number_flies ~ temperature*oxygen*stock + offset(log(number_females)),data=F1_fert_by_vial,family=poisson(link = "log"))
lsmF1fert<- emmeans(lmerF1fert, ~ stock*oxygen*temperature, offset = 0)
F1_means <- as.data.frame(summary(lsmF1fert, infer=c(TRUE,FALSE), type="response"))
write.csv(F1_means,"output/F1_fertility_means.csv", row.names = FALSE)
# Oxygen contrast (hypoxia vs normoxia) within each temperature x genetic background
F1_oxygen_contrasts <- as.data.frame(summary(contrast(emmeans(lmerF1fert, ~ oxygen|temperature*stock, offset = 0),
                                                      method = "revpairwise", adjust = "none"),
                                             infer=c(TRUE,TRUE), type="response"))
F1_oxygen_contrasts$pct_change <- 100*(F1_oxygen_contrasts$ratio - 1)
write.csv(F1_oxygen_contrasts,"output/F1_oxygen_contrasts.csv", row.names = FALSE)
anova_F1fert=Anova(lmerF1fert, type = 2, test.statistic = "LR")
write.csv(anova_F1fert,"output/F1_fertility_anova.csv")

# Highlight the genetic background x temperature combinations with a significant oxygen contrast
cld_F1fert <- F1_means %>%
  left_join(dplyr::select(F1_oxygen_contrasts, temperature, stock, p.value), by = c("temperature","stock")) %>%
  mutate(highlights = ifelse(p.value < 0.05, 1, 0))

# Plot F1 Fertility -------------------------------------------------------

## Plotting results:
#Making stressor Variables continuous 
cld_F1fert$temp_mod=ifelse(cld_F1fert$temperature=="Low",18,25)
cld_F1fert$temperature=ifelse(cld_F1fert$temperature=="Low","18°C","25°C")
cld_F1fert$oxy_mod=ifelse(cld_F1fert$oxy=="Low",8,21)


stock_order=c("508","42","57","391","491")
highlighted_data4<- filter(cld_F1fert, highlights > 0)
c("#1b9e77","#d95f02","#7570b3","#66a61e","#e7298a")

##GxE F1 Fertility
# Estimated marginal means on the response scale (offspring per female); nonsignificant oxygen contrasts faded
F1_fert_gxe_map  <- ggplot(cld_F1fert, aes(x=oxy_mod, y=rate,col=factor(stock,levels = stock_order), alpha=factor(highlights, levels = c(0,1)))) +
  facet_wrap(~temp_mod, labeller = labeller(temp_mod =c("18" = "18°C","25" = "25°C"))) +
  xlab("Oxygen") + theme(plot.title = element_blank()) +
  ylab(expression(paste("Adult offspring per ",F[1]," female"))) +
  scale_x_continuous(limits=c(7.5,21.5),breaks=c(8,21),labels=c("8%","21%")) +
  theme_classic()+ scale_color_manual( values = c("#1b9e77","#d95f02","#7570b3","#66a61e","#e7298a"))+
  scale_alpha_manual(values = c("0" = 0.3, "1" = 1), guide = "none") +
  geom_errorbar(aes(x = oxy_mod, ymin = asymp.LCL, ymax = asymp.UCL,
                    group = stock, color = factor(stock, levels = stock_order)),
                width = 0.1, linewidth = 2) +
  geom_line(aes(group = stock), linewidth = 2, lineend = "round")+ theme(legend.title=element_blank())
F1_fert_gxe_map

#ggsave("figures/Figure4A.png",F1_fert_gxe_map,dpi = 600,width = 6.5,height = 4.5,units = "in")


# F2 Fertility ------------------------------------------------------------

fer_bc <- merged[, c("vial", "day", "completion_time","treatment", "stock", "num_offspring", "number_bc_females", "comments_f1col", "commentsBC", "comments")]
fer_bc$completion_time= as.Date(fer_bc$completion_time, "%m/%d/%y")
fer_bc_vial <- aggregate(num_offspring~vial+day+treatment+stock+number_bc_females+completion_time, FUN=sum,data=fer_bc)

##Summary to identify any vial/day with more than 7 days recorded
DaySummary <- aggregate(completion_time~vial+day, FUN=length,data=fer_bc_vial)
TotalSummary <- aggregate(num_offspring~vial+day, FUN=sum,data=fer_bc_vial)

##removing extra days
bc_filtered <- fer_bc_vial %>%
  group_by(vial,day) %>%
  mutate(
    first_entry_date = min(completion_time),
    cutoff_date = first_entry_date + 6   # seven calendar days per brood vial, as for F1
  ) %>%
  filter(completion_time <= cutoff_date) %>%
  ungroup() %>%
  dplyr::select(-first_entry_date, -cutoff_date)

fer_bc_vial <- aggregate(num_offspring~vial+day+treatment+stock+number_bc_females, FUN=sum,data=bc_filtered)
fer_bc_vial$fertility <- fer_bc_vial$num_offspring/fer_bc_vial$number_bc_females
fer_bc_vial$fertility <- as.integer(fer_bc_vial$fertility)
fer_bc_vial$oxygen=ifelse(fer_bc_vial$treatment=="Combined","Low",ifelse(fer_bc_vial$treatment=="Hypoxia","Low","Control"))
fer_bc_vial$temperature=ifelse(fer_bc_vial$treatment=="Control","Control",ifelse(fer_bc_vial$treatment=="Hypoxia","Control","Low"))
BCFertility_summary <- summary_by(fertility ~ stock + oxygen + temperature, data=fer_bc_vial, FUN=fun)
#dispersion test
dispersion_test(fer_bc_vial$fertility)
gf = goodfit(fer_bc_vial$fertility,type= "poisson", method= "ML")
plot(gf, main="Count data vs Poisson distribution")
summary(gf)
##Like F1 fertility, the probability is 0

#F2 model: Poisson GLMM of offspring counts per brood vial, with log(number of backcross females)
#as an offset (estimates are offspring per female per brood), random intercepts for vial and brood (day).
#Type II Wald chi-square tests.
fit_bcfer=glmer(num_offspring~(1|day) +(1|vial)+ temperature*oxygen*stock + offset(log(number_bc_females)),data=fer_bc_vial,family=poisson(link = "log"),control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5)))
print(summary(fit_bcfer))
ferbc_stats=Anova(fit_bcfer, test="Chisq")
ferbc_stats
write.csv(ferbc_stats,"output/F2_fertility_anova.csv")


plot(fit_bcfer)
lmfer<- emmeans(fit_bcfer, ~ oxygen*temperature*stock, offset = 0)
lmfer2 <- as.data.frame(summary(lmfer, infer=c(TRUE,FALSE), type="response"))
write.csv(lmfer2,"output/F2_fertility_means.csv", row.names = FALSE)
F2_oxygen_contrasts <- as.data.frame(summary(contrast(emmeans(fit_bcfer, ~ oxygen|temperature*stock, offset = 0),
                                                      method = "revpairwise", adjust = "none"),
                                             infer=c(TRUE,TRUE), type="response"))
F2_oxygen_contrasts$pct_change <- 100*(F2_oxygen_contrasts$ratio - 1)
write.csv(F2_oxygen_contrasts,"output/F2_oxygen_contrasts.csv", row.names = FALSE)

#Sample sizes reported in the Results
F1_F2_counts <- data.frame(
  generation = c("F1","F2"),
  vials = c(nrow(F1_fert_by_vial), nrow(fer_bc_vial)),
  crosses = c(nrow(F1_fert_by_vial), length(unique(fer_bc_vial$vial))),
  mothers = c(sum(F1_fert_by_vial$number_females), NA),
  offspring = c(sum(F1_fert_by_vial$number_flies), sum(fer_bc_vial$num_offspring)))
write.csv(F1_F2_counts,"output/F1_F2_sample_counts.csv", row.names = FALSE)

cld_fer <- lmfer2 %>%
  left_join(dplyr::select(F2_oxygen_contrasts, temperature, stock, p.value), by = c("temperature","stock")) %>%
  mutate(highlights = ifelse(p.value < 0.05, 1, 0))

# Plotting results: -------------------
#Fertility_summary$temp_mod=ifelse(Fertility_summary$temperature=="Low",18,25)
#Fertility_summary$temperature=ifelse(Fertility_summary$temperature=="Low","18°C","25°C")
#Fertility_summary$oxy_mod=ifelse(Fertility_summary$oxy=="Low",8,21)
#Fertility_summary <- Fertility_summary %>%
#  mutate(temp_day = paste(temp_mod, sep = "_"))

cld_fer$temp_mod=ifelse(cld_fer$temperature=="Low",18,25)
cld_fer$temperature=ifelse(cld_fer$temperature=="Low","18°C","25°C")
cld_fer$oxy_mod=ifelse(cld_fer$oxy=="Low",8,21)


stock_order=c("508","42","57","391","491")
highlighted_data5<- filter(cld_fer, highlights > 0)

##GxE BC Fertility
Figure4B  <- ggplot(cld_fer, aes(x=oxy_mod, y=rate,col=factor(stock,levels = stock_order), alpha=factor(highlights, levels = c(0,1)))) +
  facet_wrap(~temp_mod, labeller = labeller(temp_mod =c("18" = "18°C","25" = "25°C"))) +
  xlab("Oxygen") + theme(plot.title = element_blank()) +
  ylab(expression(paste("Adult offspring per ",F[2]," female"))) +
  scale_x_continuous(limits=c(7.5,21.5),breaks=c(8,21),labels=c("8%","21%")) +
  theme_classic()+ scale_color_manual( values = c("#1b9e77","#d95f02","#7570b3","#66a61e","#e7298a"))+
  scale_alpha_manual(values = c("0" = 0.3, "1" = 1), guide = "none", drop = FALSE) +
  geom_line(aes(group = stock), linewidth = 2, lineend = "round")+ theme(legend.title=element_blank()) +
          geom_errorbar(aes(x = oxy_mod, ymin = asymp.LCL, ymax = asymp.UCL,
                    group = stock, color = factor(stock, levels = stock_order)),
                width = 0.1, linewidth = 2)
Figure4B

#ggsave("figures/Figure4B.png",Figure4B,dpi = 600,width = 6.5,height = 4.5,units = "in")


# Final Multi-panel Plot --------------------------------------------------

library(cowplot)
library(patchwork)

# Remove x-axis label and text from top plot
F1_fert_gxe_map_clean <- F1_fert_gxe_map + 
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

# Extract legend from the working plot
legend <- get_legend(F1_fert_gxe_map)

# Create the stacked plots without any legend
F1_nolegend <- F1_fert_gxe_map_clean + theme(legend.position = "none")
Figure4B_nolegend <- Figure4B + theme(legend.position = "none")

stacked <- plot_grid(
  F1_nolegend,
  Figure4B_nolegend,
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
  rel_heights = c(0.85, 1.3)  # make bottom panel slightly taller to compensate for x-axis
)

ggsave("figures/Figure4_Combined.png", combined, dpi = 600, width = 6.5, height = 9, units = "in")
# Vector version at the Elsevier 1.5-column width (140 mm) for final layout
ggsave("figures/Figure4_Combined.pdf", combined, width = 140, height = 145, units = "mm", device = cairo_pdf)
