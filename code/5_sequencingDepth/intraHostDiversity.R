#Compare viral load between vaccine and placebo
rm(list=ls(all=TRUE))
here::i_am("README.md")
repoDir <- here::here()
dataDir <- file.path(repoDir, "adata")
figureDir <- file.path(repoDir, "figures")

source(file.path(repoDir, "code/5_sequencingDepth/utils.R"))
source(file.path(repoDir, "code/common.R"))

dat_702 <- dat 
riskScore <- read_csv(file.path(dataDir, "riskScore_F_all.csv"))
adsl <- read_csv(file.path(dataDir, "adsl.csv"))
adsl <- left_join(adsl, riskScore[, c("USUBJID", "RSCORE", "RSCORCAT")], by = "USUBJID")
dat_702 <- left_join(dat_702, dplyr::select(adsl, all_of(c("SUBJID", "AGE", "RSCORE", "RSCORCAT"))), by = "SUBJID")
dat_702 <- dat_702 %>% filter(., SEX == "F") 
dat_702 <- dat_702 %>%
  filter(HIV24 == 1)%>%
  dplyr::select(all_of(c("SUBJID", "TRT01P", "AGE", "BMIBL", "RSCORE", "transmitted.founder.status.tier2"))) %>%
  mutate(tx = as.numeric(TRT01P =="T1"))

envHDdf <- read.csv(file.path(dataDir, "v702_HDoutputStats.csv"))

dat_702 <- left_join(dat_702, envHDdf[,c("SUBJID", "meanHD.perNT", "meanHD.perDay")], by = "SUBJID")
dat_702$age <- dat_702$AGE
dat_702$bmi <- dat_702$BMIBL
dat_702$riskscoresl <- dat_702$RSCORE


#linear regression on meanHD.perNT for single lineage/multiple lineage
p.meanHD.perNT <- NULL
p.meanHD.perDay <- NULL
counts <- tibble("feature" = character(),"lineage" = character(), "vaccine" = numeric(), "placebo" = numeric())
for(s in c("Single", "Multi")){
  dat <- filter(dat_702, !is.na(meanHD.perNT) & transmitted.founder.status.tier2 == s)
  W = dplyr::select(dat, all_of(c("age", "bmi","riskscoresl")))
  dat$age <- (W$age - mean(W$age, na.rm = TRUE))/sd(W$age)
  dat$bmi <- (W$bmi - mean(W$bmi, na.rm = TRUE))/sd(W$bmi)
  dat$riskscoresl <- (W$riskscoresl - mean(W$riskscoresl, na.rm = TRUE))/sd(W$riskscoresl)
  
  fit <- qlm.permuTest(formula = as.formula("meanHD.perNT ~ tx + age + bmi + riskscoresl"),
                       data = dat)
  p.meanHD.perNT[s] <- fit$P
  
  fit <- qlm.permuTest(formula = as.formula("meanHD.perDay ~ tx + age + bmi + riskscoresl"),
                       data = dat)
  p.meanHD.perDay[s] <- fit$P
  
  counts <- add_row(.data = counts, "feature" = "meanHD", "lineage" = s, "vaccine" = sum(dat$tx==1), "placebo" = sum(dat$tx==0))
  
}

p.meanHD.perNT 
p.meanHD.perDay


