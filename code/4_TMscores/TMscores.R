# Purpose: Mean differences (vaccine minus placebo) in standardized TM-scores 
# Method:  Linear regressions
# Input:   702 primary endpoints and binary features
# Output:  csv and PDF files
# Author:  Li Li
# Date:    Dec 15, 2025



rm(list=ls(all=TRUE))
here::i_am("README.md")
repoDir <- here::here()
dataDir <- file.path(repoDir, "adata")
codeDir <- file.path(repoDir, "code/4_TMscores")
outputDir <- file.path(repoDir, "code/4_TMscores/output")
figureDir <- file.path(repoDir, "figures")
tableDir <- file.path(repoDir, "tables")


library(tidyverse)
library(plyr)
library(grid)
library(gridExtra)
library(gtable)


source(file.path(repoDir, "code/common.R"))
source(file.path(repoDir, "code/4_TMscores/utils.R"))

dat <- dat %>%
  mutate(tx=as.numeric(TRT01P=="T1"), 
         eventTime = HIV24fu, 
         eventInd = HIV24)
################################################################################################
#exclude all male participants
dat <- dat %>% filter(., SEX == "F") 
################################################################################################


riskScore <- read_csv(file.path(repoDir, "adata", "riskScore_F_all.csv"))
adsl <- read_csv(file.path(repoDir, "adata", "adsl.csv"))


adsl <- left_join(adsl, riskScore[, c("USUBJID", "RSCORE", "RSCORCAT")], by = "USUBJID")
dat <- left_join(dat, dplyr::select(adsl, all_of(c("SUBJID", "AGE", "RSCORE", "RSCORCAT"))), by = "SUBJID")

dat$age <- dat$AGE
dat$bmi <- dat$BMIBL
dat$riskscore <- dat$RSCORE

# mark variables to be analyzed
marks1 <- grep("tm.score.region", colnames(dat), value = TRUE)
marks2 <- grep("tm.score.hxb2", colnames(dat), value = TRUE)
marks3 <- grep("hxb2Pos", colnames(dat), value = TRUE)
marks3 <- marks3[!marks3 %in% marks2]
marks <- c(marks1, marks2, marks3)
#restrict marks2 to the set James sent
sitestokeep <- read_csv(file.path(repoDir, "adata", "sites_to_keep_v1.csv"))$V1
marks2 <- marks2[marks2 %in% sitestokeep]

# keep marks with <=10% NAs among primary endpoints
dat1 <- filter(dat, eventInd == 1)
marks_keep <- purrr::keep(marks, function(m, df){
  return(mean(is.na(df[, m])) <= 0.1)
}, df = dat1)

marks <- marks_keep

DataSub <- dplyr::select(dat1, all_of(c("eventTime","eventInd","tx","age", "bmi", "riskscore", marks)))


df <- sapply(1:length(marks), function(i){
  data1 <- dplyr::select(DataSub,all_of(c("eventTime","eventInd","tx","age", "bmi", "riskscore", marks[i])))
  colnames(data1) <- c("eventTime","eventInd","tx", "age", "bmi", "riskscore","mark")
  data1 <- filter(data1, eventInd == 1)
  data1$age <- (data1$age - mean(data1$age, na.rm = TRUE))/sd(data1$age)
  data1$bmi <- (data1$bmi - mean(data1$bmi, na.rm = TRUE))/sd(data1$bmi)
  data1$riskscore <- (data1$riskscore - mean(data1$riskscore, na.rm = TRUE))/sd(data1$riskscore)
  
  # complete-case analysis, i.e., discard cases with a missing mark
  data1 <- subset(data1, !(eventInd==1 & is.na(mark)))
  data1$mark <- (data1$mark - min(data1$mark))/(max(data1$mark) - min(data1$mark))
  
  lmfit <-lm(mark ~ tx + age + bmi + riskscore, data = data1)
  betaest = summary(lmfit)$coefficients["tx", "Estimate"]
 
  return(c(marks[i], betaest))
  
})
df <- data.frame(t(df))
colnames(df) <- c("marks_keep", "beta")
p_df_set1<- read_csv(file.path(tableDir, "WestfallYoungAdjPvalues_TMscores_lm_set1.csv"))
p_df_set2<- read_csv(file.path(tableDir, "WestfallYoungAdjPvalues_TMscores_lm_set2.csv"))
p_df_set3<- read_csv(file.path(tableDir, "WestfallYoungAdjPvalues_TMscores_lm_set3.csv"))
p_df <- rbind(p_df_set1, p_df_set2, p_df_set3)
colnames(p_df)[1] <- "marks_keep"
df <- left_join(df, p_df, by = "marks_keep")
p <- list()
i <- 0

df$beta <- as.numeric(df$beta)

#for(set in c(1, 2, 3)){
for(set in c(1, 2, 3)){
  if(set==1){
    marks_set <- marks1
    xlab = "Mean Difference in Standardized TM Score\n(Vaccine vs. Placebo) for Env Protein Variable Regions"
  }else if(set==2){
    marks_set <- marks2
    xlab = "Mean Difference in Standardized TM Score\n(Vaccine vs. Placebo) for Spherical Region Centered on Site"
  }else{
    marks_set <- marks3
    xlab = "Mean Difference in Standardized TM Score\n(Vaccine vs. Placebo) for Linear Regions of Env"
  }
  df_set <- filter(df, marks_keep %in% marks_set)
  
  p <- volcano_plot_beta(df_set, xlab = xlab)
  
  ggsave(file.path(figureDir, paste0("volcano_plot_TMscore_lm_set", set, ".pdf")), 
         plot = p, height = 7, width = 8)
  
}


