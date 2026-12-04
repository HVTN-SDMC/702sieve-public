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
figureDir <- file.path(repoDir, "figures")
tableDir <- file.path(repoDir, "tables")


library(tidyverse)
library(plyr)
library(grid)
library(gridExtra)
library(gtable)


source(file.path(repoDir, "code/common.R"))
source(file.path(repoDir, "code/4_TMscores/p.adj.perm2.R"))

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
marks2 <- grep("tm.score.hxb2", colnames(dat), value = TRUE) # spherical region
marks3 <- grep("hxb2Pos", colnames(dat), value = TRUE) # linear region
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


nPerm <- 1000

lm.permuTest <- function(nsim = nPerm,
                         formula = mark ~ tx + age + bmi + riskscore,
                         data) {
  
  # Use the same complete-case dataset for every fit
  mf <- model.frame(formula, data = data, na.action = na.pass)
  data <- data[complete.cases(mf), , drop = FALSE]
  
  # Assumes tx is numeric and has a single regression coefficient
  get_scaled_beta <- function(dat) {
    fit <- lm(formula, data = dat, na.action = na.fail)
    coef(summary(fit))["tx", "t value"]
  }
  
  # Observed beta / SE(beta)
  beta_scaled <- get_scaled_beta(data)
  
  # Permuted beta / SE(beta)
  betas_scaled <- numeric(nsim)
  
  for (i in seq_len(nsim)) {
    pdata <- data
    pdata$tx <- sample(data$tx, replace = FALSE)
    betas_scaled[i] <- get_scaled_beta(pdata)
  }
  
  # Two-sided Monte Carlo permutation p-value
  (1 + sum(abs(betas_scaled) >= abs(beta_scaled))) / (nsim + 1)
}

# Compute p-values from data sets with resampled marks --------------------
marks <- marks_keep
DataSub_all <- dplyr::select(dat1, all_of(c("eventTime","eventInd","tx", "age", "bmi", "riskscore", marks)))
# get the p-values for individual permutations of the observed marks
# the first vector in 'pvals' stores unadjusted p-values based on original data



for(set in c(1, 2, 3)){
  if(set==1){
    marks_set <- marks1
  }else if(set==2){
    marks_set <- marks2
  }else{
    marks_set <- marks3
  }
  
  DataSub <- dplyr::select(DataSub_all, all_of(c("eventTime","eventInd","tx", "age", "bmi", "riskscore", marks_set)))
  pvals <- lapply(1:(nPerm + 1), function(seed){
    set.seed(seed)
    print(seed)
    # permute the marks observed or missing in cases
    idx <- sample(1:sum(DataSub$eventInd))
    
    # 'pvals1' is a vector of p-values (one for each mark variable) for the single permutation
    pvals1 <- sapply(1:length(marks_set), function(i){
      data1 <- dplyr::select(DataSub,all_of(c("eventTime","eventInd","tx","age", "bmi", "riskscore", marks_set[i])))
      colnames(data1) <- c("eventTime","eventInd","tx", "age", "bmi", "riskscore","mark")
      data1 <- filter(data1, eventInd == 1)
      data1$age <- (data1$age - mean(data1$age, na.rm = TRUE))/sd(data1$age)
      data1$bmi <- (data1$bmi - mean(data1$bmi, na.rm = TRUE))/sd(data1$bmi)
      data1$riskscore <- (data1$riskscore - mean(data1$riskscore, na.rm = TRUE))/sd(data1$riskscore)
      
      # apply the permutation
      if (seed>1){
        data1$tx[data1$eventInd==1] <- data1$tx[data1$eventInd==1][idx]  
      }
      
      # complete-case analysis, i.e., discard cases with a missing mark
      data1 <- subset(data1, !(eventInd==1 & is.na(mark)))
      data1$mark <- (data1$mark - min(data1$mark))/(max(data1$mark) - min(data1$mark))
      
      dat.pm <- data.frame("mark" = data1$mark, "tx" = data1$tx, "age" = data1$age, "bmi" = data1$bmi,
                           "riskscore" = data1$riskscore)
      
      p.mark.pm <- lm.permuTest(formula = as.formula("mark ~ tx + age + bmi + riskscore"),
                                data = dat.pm)
      
      return(p.mark.pm)
    })
    
    names(pvals1) <- marks_set
    return(pvals1)
  })
  
  pvals <- do.call(rbind, pvals)
  # Apply Westfall and Young (1993) to obtain adjusted p-values -------------
  pvals.adj <- p.adj.perm2(p.unadj=pvals[1, ], p.perms=pvals[-1, ], alpha=1)
  mark <- as.vector(row.names(pvals.adj))
  npvals.adj <- data.frame(mark,pvals.adj )
  write.csv(npvals.adj, file=file.path(tableDir, paste0("WestfallYoungAdjPvalues_TMscores_lm_set", set, ".csv")), row.names=FALSE)
  save(pvals, file=file.path(tableDir, paste0("WestfallYoungPermPvalues_TMscores_lm_set", set, ".RData")))
  
}

