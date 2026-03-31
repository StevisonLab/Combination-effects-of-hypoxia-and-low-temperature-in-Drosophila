#Load packages
library(xfun)

##F1 moms
Moms <- read.csv("rawdata/F1_Crosses.csv", header = TRUE,
                 colClasses = c("character", # `Completion time`
                                "factor", # Name
                                "character",    # `Date of the cross`
                                "factor",    # treatment
                                "factor", #Stock
                                "character",    # `Female Virgin Vial Number`
                                "numeric",   #`Male Virgin Vial Number`
                                "numeric",   # Moms
                                "numeric",    # Dads
                                "numeric",   # vial
                                "character"),   # Comments
                 col.names = c("completion_time_f1cross",
                               "crossed_by",
                               "date_cross",
                               "treatment",
                               "stock",
                               "female_virgin_vial",
                               "male_virgin_vial",
                               "number_females",
                               "number_males",
                               "F1_cross_vial_num",
                               "comments_F1"))

##F1 collections this does not includes the fecundity, it is only for the ones that
##were collected
F1col <- read.csv("rawdata/F1_Virgin_Collections.csv", na= "N/A", header = TRUE,
                  colClasses = c("character", # `Completion time`
                                 "factor", # Name
                                 "factor",    # Sex
                                 "numeric",    # Number_flies
                                 "numeric", # Vial_ID
                                 "character",    # Comments
                                 "numeric"),   # Vial
                  col.names = c("completion_time_col",
                                "collected_by",
                                "sex",
                                "number_flies_f1col",
                                "vial_f1col_num",
                                "comments_f1col",
                                "F1_cross_vial_num")) 

##BC moms
Moms_BC <- read.csv("rawdata/BackCrosses.csv", header = TRUE,
                    colClasses = c("character", # `Start time`
                                   "character", # Completion time
                                   "factor",    # Name
                                   "character",    # Date of the cross
                                   "factor", # Dads_BC
                                   "character",    # Vial_number
                                   "numeric", #Moms_BC
                                   "numeric", #Number of males
                                   "numeric", #BC_number
                                   "character"),   # comments
                    col.names = c("start_time_bc",
                                  "completion_time_BC",
                                  "BCrossed_by",
                                  "date_BC",
                                  "stock_bc",
                                  "vial_f1col_num",
                                  "number_bc_females",
                                  "number_bc_males",
                                  "BC_vial_num",
                                  "commentsBC"))


##F1 fecundity includes collected and non collected
F1_fecundity <- read.csv("rawdata/F1_Fecundity_Dup_rem.csv", header = TRUE,
                    colClasses = c("character", # Completion time
                                   "factor",    # Name
                                   "factor",    # Sex
                                   "numeric", # Number_flies
                                   "numeric", #Vial ID
                                   "character", #Comments
                                   "numeric"), #Vial
                    col.names = c("completion_time_fec",
                                  "count_by",
                                  "sex",
                                  "number_flies",
                                  "vial_f1col_num",
                                  "commentsFec",
                                  "F1_cross_vial_num"))

##Merge F1 fecundity with F1 moms
F1_fec <- merge(F1_fecundity, Moms, by = "F1_cross_vial_num")

##F1 moms with F1 collections (key for BC)
F1 <- merge(F1col, Moms, by = "F1_cross_vial_num")

#divide treatments, to get a 2x2 between variables
F1$oxygen=ifelse(F1$treatment=="Hypoxia + Control Temp (8% O2 + 25 C)","Low",ifelse(F1$treatment=="Hypoxia + Low Temp (8% O2 + 18 C)","Low","Control"))
F1$temperature=ifelse(F1$treatment=="Hypoxia + Control Temp (8% O2 + 25 C)","Control",ifelse(F1$treatment=="Normoxia + Control Temp (21% O2 + 25 C)","Control","Low"))
F1$Chillcoma=ifelse(F1$stock=="42","29.07",ifelse(F1$stock=="57","24.59", ifelse(F1$stock=="391","12.74", ifelse(F1$stock=="491","11.93", "29.21"))))
F1$Paraquat=ifelse(F1$stock=="42","8.22",ifelse(F1$stock=="57","12.34", ifelse(F1$stock=="391","18.05", ifelse(F1$stock=="491","25.86", "12.57"))))

##find duplicates and remove them
F1$vial_f1col_num[duplicated(F1$vial_f1col_num)]
F1 <- subset(F1, F1$vial_f1col_num!=404, select = c(1:21))
F1 <- subset(F1, F1$vial_f1col_num!=405, select = c(1:21))
F1 <- subset(F1, F1$vial_f1col_num!=406, select = c(1:21))
F1 <- subset(F1, F1$vial_f1col_num!=407, select = c(1:21))
F1 <- subset(F1, F1$vial_f1col_num!=408, select = c(1:21))

##BCrosses made with more than 1 vial need to be change to a single vial number
Moms_BC$vial_f1col_num = ifelse(Moms_BC$vial_f1col_num=="175-195","175",ifelse(Moms_BC$vial_f1col_num=="169-201","169",ifelse(Moms_BC$vial_f1col_num=="178-200", "178",ifelse(Moms_BC$vial_f1col_num=="152-235","152",ifelse(Moms_BC$vial_f1col_num=="305-313","305",ifelse(Moms_BC$vial_f1col_num=="312-295","312",ifelse(Moms_BC$vial_f1col_num=="311-294","311", ifelse(Moms_BC$vial_f1col_num=="327-292", "327", ifelse(Moms_BC$vial_f1col_num=="610-522", "610",ifelse(Moms_BC$vial_f1col_num=="433-478", "433", ifelse(Moms_BC$vial_f1col_num=="431-466", "431", ifelse(Moms_BC$vial_f1col_num=="843-703", "843", Moms_BC$vial_f1col_num))))))))))))

##BC with F1 key
BC <- merge(Moms_BC, F1, by = "vial_f1col_num")

rawdata <- read.csv("rawdata/Hypoxia_Phenotyping_9_2_no_email_ALL.csv", header= TRUE,
                    colClasses = c("character", # start time
                                   "character", # completion time
                                   "factor",    # name
                                   "character", #last modified time
                                   "factor",    # vial number
                                   "factor",   #day (letter of the vial)
                                   "integer",   # number of females (total)
                                   "factor",    # presence of males
                                   "numeric",   # number wt-wt-wt-wt  0000
                                   "numeric",   # number mt-mt-mt-mt  1111
                                   "numeric",   # number y-wt-wt-wt   1000
                                   "numeric",   # number wt-cv-wt-wt  0100
                                   "numeric",   # number wt-wt-v-wt   0010
                                   "numeric",   # number wt-wt-wt-f   0001
                                   "numeric",   # number y-cv-wt-wt   1100
                                   "numeric",   # number y-cv-v-wt    1110
                                   "numeric",   # number y-wt-v-wt    1010
                                   "numeric",   # number y-wt-wt-f    1001
                                   "numeric",   # number wt-wt-v-f    0011
                                   "numeric",   # number wt-cv-v-f    0111
                                   "numeric",   # number wt-cv-v-wt   0110
                                   "numeric",   # number wt-cv-wt-f   0101
                                   "numeric",   # number y-wt-v-f     1011
                                   "numeric",   # number y-cv-wt-f    1101
                                   "character"), #comments (notes and observations)
                    col.names = c("start_time",
                                  "completion_time",
                                  "observer",
                                  "modified_time",
                                  "vial",
                                  "day",
                                  "num_females",
                                  "M_present",
                                  "wt-wt-wt-wt",
                                  "y-cv-v-f",
                                  "y-wt-wt-wt",
                                  "wt-cv-wt-wt",
                                  "wt-wt-v-wt",
                                  "wt-wt-wt-f",
                                  "y-cv-wt-wt",
                                  "y-cv-v-wt",
                                  "y-wt-v-wt",
                                  "y-wt-wt-f",
                                  "wt-wt-v-f",
                                  "wt-cv-v-f",
                                  "wt-cv-v-wt",
                                  "wt-cv-wt-f",
                                  "y-wt-v-f",
                                  "y-cv-wt-f",
                                  "comments"))

#get sum of males
for (i in 1:length(rawdata$num_females)) {
  rawdata$num_males[i]=sum(c(rawdata$wt.wt.wt.wt[i],rawdata$mt.mt.mt.mt[i],rawdata$y.wt.wt.wt[i],rawdata$wt.cv.wt.wt[i],rawdata$wt.wt.v.wt[i],rawdata$wt.wt.wt.f[i],rawdata$y.cv.wt.wt[i],rawdata$y.cv.v.wt[i],rawdata$y.wt.v.wt[i],rawdata$y.wt.wt.f[i],rawdata$wt.wt.v.f[i],rawdata$wt.cv.v.f[i],rawdata$wt.cv.v.wt[i],rawdata$wt.cv.wt.f[i],rawdata$y.wt.v.f[i],rawdata$y.cv.wt.f[i]),na.rm=T)
}

rawdata$num_offspring=rawdata$num_females+rawdata$num_males

#FIX DATES
#collapse entries from same day together
date=str_split(rawdata$start_time," ",simplify=T)
rawdata$date=date[,1]
unique(sort(rawdata$date))

#now fix comments with dates
rawdata$newdate=ifelse(is_blank(rawdata$comments),rawdata$date,rawdata$comments)
date_comments <- c("21-Sep" = "9/21/23",
                   "9/18/23" = "9/18/23",
                   "9/12/23" = "9/12/23",
                   "928" = "9/28/23",
                   "927" = "9/27/23",
                   "926" = "9/26/23",
                   "925" = "9/25/23",
                   "920" = "9/20/23",
                   "924" = "9/24/23",
                   "923" = "9/23/23",
                   "922" = "9/22/23",
                   "921" = "9/21/23",
                   "25-Sep" = "9/25/23",
                   "13-Sep" = "9/13/23",
                   "14-Sep" = "9/14/23",
                   "15-Sep" = "9/15/23",
                   "16-Sep" = "9/16/23",
                   "17-Sep" = "9/17/23",
                   "18-Sep" = "9/18/23",
                   "19-Sep" = "9/19/23",
                   "20-Sep" = "9/20/23",
                   "22-Sep" = "9/22/23",
                   "23-Sep" = "9/23/23",
                   "24-Sep" = "9/24/23",
                   "26-Sep" = "9/26/23",
                   "27-Sep" = "9/27/23",
                   "28-Sep" = "9/28/23",
                   "29-Sep" = "9/29/23",
                   "30-Sep" = "9/30/23",
                   "2-Oct" = "10/2/23",
                   "9/11" = "9/11/23",
                   "102" = "10/02/23",
                   "104" = "10/04/23",
                   "105" = "10/05/23",
                   "929" = "9/29/23",
                   "1 damaged wing 9/20 " = "9/20/23",
                   "1 with damaged wing 9/18" = "9/18/23",
                   "1 with damaged wings 9/18" = "9/18/23",
                   "1 with damaged wings 9/20" = "9/20/23",
                   "1 with damaged wings 9/26" = "9/26/23",
                   "White eyed male - 9/19" = "9/19/23",
                   "928 Absolute zero" = "9/28/23",
                   "925 Contaminated" = "9/25/23",
                   "925 Absolute Zero" = "9/25/23",
                   "922 Weird adults. Necrosis?" = "9/22/23",
                   "2 with damaged wings 9/26" = "9/26/23",
                   "2 with damaged wings 9/19" = "9/19/23",
                   "2 with damaged wings 9/19" = "9/19/23",
                   "922 \"Weird adults. Necrosis?\"" = "9/22/23",
                   "925 Absolute zero" = "9/25/23",
                   "09/29/23 1 unreliable (wings wet/crumpled)" = "9/29/23",
                   "09/29/23. 1 unreliable (wings wet/crumpled)" = "9/29/23",
                   "1 with damaged wings" = "9/29/23",
                   "+1 male bad wings" = "9/12/23",
                   "0" = "9/14/23",
                   "1 damaged wing " = "9/14/23",
                   "1 make DW" = "9/13/23",
                   "1 male wings damage" = "9/13/23",
                   "1 unreliable, wet/crumpled wings" = "9/25/23",
                   "1 unreliable, wings were wet/crumpled" = "9/29/23")


rawdata$datetest <- ifelse(rawdata$newdate %in% names(date_comments), date_comments[rawdata$newdate], rawdata$date)


#rawdata$datetest=ifelse(rawdata$newdate=="21-Sep","9/21/23",ifelse(rawdata$newdate=="9/18/23","9/18/23",ifelse(rawdata$newdate=="928","9/28/23",ifelse(rawdata$newdate=="927","9/27/23",ifelse(rawdata$newdate=="926","9/26/23",ifelse(rawdata$newdate=="925","9/25/23",ifelse(rawdata$newdate=="920","9/20/23",ifelse(rawdata$newdate=="924","9/24/23",ifelse(rawdata$newdate=="923","9/23/23",ifelse(rawdata$newdate=="922","9/22/23",ifelse(rawdata$newdate=="921","9/21/23",ifelse(rawdata$newdate=="25-Sep","9/25/23",ifelse(rawdata$newdate=="13-Sep","9/13/23",ifelse(rawdata$newdate=="14-Sep","9/14/23",ifelse(rawdata$newdate=="15-Sep","9/15/23",ifelse(rawdata$newdate=="16-Sep","9/16/23",ifelse(rawdata$newdate=="17-Sep","9/17/23",ifelse(rawdata$newdate=="18-Sep","9/18/23",ifelse(rawdata$newdate=="19-Sep","9/19/23",ifelse(rawdata$newdate=="20-Sep","9/20/23",ifelse(rawdata$newdate=="21-Sep","9/21/23",ifelse(rawdata$newdate=="22-Sep","9/22/23",ifelse(rawdata$newdate=="23-Sep","9/23/23",ifelse(rawdata$newdate=="24-Sep","9/24/23",ifelse(rawdata$newdate=="25-Sep","9/25/23",ifelse(rawdata$newdate=="26-Sep","9/26/23",ifelse(rawdata$newdate=="27-Sep","9/27/23",ifelse(rawdata$newdate=="9/27/23","9/27/23",ifelse(rawdata$newdate=="28-Sep","9/28/23",ifelse(rawdata$newdate=="29-Sep","9/29/23",ifelse(rawdata$newdate=="30-Sep","9/30/23",ifelse(rawdata$newdate=="2-Oct","10/2/23",ifelse(rawdata$newdate=="9/11","9/11/23",ifelse(rawdata$newdate=="102","10/02/23", ifelse(rawdata$newdate=="104","10/04/23", ifelse(rawdata$newdate=="105","10/05/23", ifelse(rawdata$newdate=="929","9/29/23", 
#  ifelse(rawdata$newdate=="1 damaged wing 9/20 ","9/20/23", ifelse(rawdata$newdate=="1 with damaged wing 9/18","9/18/23",ifelse(rawdata$newdate=="1 with damaged wings 9/18","9/18/23",ifelse(rawdata$newdate=="1 with damaged wings 9/20","9/20/23",ifelse(rawdata$newdate=="1 with damaged wings 9/26","9/26/23",ifelse(rawdata$newdate=="White eyed male - 9/19","9/19/23",ifelse(rawdata$newdate=="928 Absolute zero","9/28/23",ifelse(rawdata$newdate=="925 Contaminated","9/25/23",ifelse(rawdata$newdate=="925 Absolute Zero","9/25/23",ifelse(rawdata$newdate=="922 Weird adults. Necrosis?","9/22/23",ifelse(rawdata$newdate=="2 with damaged wings 9/26","9/26/23",ifelse(rawdata$newdate=="2 with damaged wings 9/19","9/19/23",ifelse(rawdata$newdate=="2 with damaged wings 9/19","9/19/23",
#  ifelse(rawdata$newdate=="922 \"Weird adults. Necrosis?\"","9/22/23",ifelse(rawdata$newdate=="925 Absolute zero","9/25/23",ifelse(rawdata$newdate=="09/29/23 1 unreliable (wings wet/crumpled)","9/29/23",ifelse(rawdata$newdate=="09/29/23. 1 unreliable (wings wet/crumpled)","9/29/23", rawdata$newdate))))))))))))))))))))))))))))))))))))))))))))))))))))))
count_unique <- function(x) length(unique(x))

unique(sort(rawdata$datetest))
test=rawdata[,c("comments","datetest")]
test=subset(test,!is_blank(test$comments))
test=unique(test)

rawdata <- rawdata %>%
  mutate(datetest = as.Date(datetest, format = "%m/%d/%y"))
#Merge phenotyping data with cross information

merged <- merge(rawdata, BC, by.x = "vial", by.y = "BC_vial_num") #raw data from pheno-cleanup
bc_summary = summaryBy(F1_cross_vial_num~oxygen+temperature+stock,data=merged,FUN = count_unique)
crosses_summary = summaryBy(vial~oxygen+temperature+stock,data=merged,FUN = count_unique)
##Check if F1 dad is BC dad for control and contaminated
merged$DadCheck = (ifelse(merged$stock_bc != merged$stock, "no", "yes"))
merged$ContCheck = (ifelse(merged$comments_F1 == "CONTAMINATED", "no", "yes"))
toremove <- subset(merged, merged$DadCheck == "no" | merged$ContCheck == "no", select = c(vial_f1col_num, vial, F1_cross_vial_num,DadCheck,ContCheck))
unique(toremove)
##remove vials that do not meet the criteria
merged<-subset(merged, merged$DadCheck=="yes", select = c(1:61))
merged<-subset(merged, merged$ContCheck=="yes", select = c(1:61))


#rename treatments
merged$treatment=ifelse(merged$treatment=="Hypoxia + Control Temp (8% O2 + 25 C)","Hypoxia",ifelse(merged$treatment=="Hypoxia + Low Temp (8% O2 + 18 C)","Combined",ifelse(merged$treatment=="Normoxia + Control Temp (21% O2 + 25 C)","Control","ColdTemp")))
merged[is.na(merged)] <- 0

write_csv(merged, "rawdata/merged.csv")
