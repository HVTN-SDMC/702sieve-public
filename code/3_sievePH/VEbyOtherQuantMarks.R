# Purpose: Estimation of hazard ratio-based VE by Tier 1 feature type 4-7 
#          Considers primary endpoints, and the PP cohort is the analysis cohort
#          Hypothesis testing; plotting
#          Time of the first RNA positive sample used as the failure time variable
# Method:  Juraska andn Gilbert (Biometrics, 2013)
#          R package sievePH, version 1.0.3 on Github
# Input:   702 primary endpoints and mark variables specified above
# Output:  PDF files, each containing a single plot
# Author:  Li Li
# Date:    1/5, 2023

rm(list=ls(all=TRUE))
here::i_am("README.md")
repoDir <- here::here()
dataDir <- file.path(repoDir, "adata")
codeDir <- file.path(repoDir, "code/3_sievePH")
figureDir <- file.path(repoDir, "figures")
tableDir <- file.path(repoDir, "tables")

source(file.path(codeDir,"forest.R"))
source(file.path(codeDir,"Utils.R"))

library(tidyverse)
library(sievePH)
library(grid)
library(gridExtra)
library(gtable)
source(file.path(codeDir, "ggplot.summary.sievePH.R"))
source(file.path(repoDir, "code/common.R"))

dat <- dat %>%
  mutate(tx=as.numeric(TRT01P=="T1"), 
         eventTime = HIV24fu, 
         eventInd = HIV24)
dat <- select(dat, all_of(c("tx", "eventTime", "eventInd", length_tier1, numSequon_tier1, charge_tier1, numCysteines_tier1,"cysteine.count.gp160.tier2")))

quantitativeMark_tier1 <- read.csv(file.path(repoDir, paste0("tables/varquantitativeMarksScreenedIn_tier1",".csv"))) 
quantitativeMark_tier2 <- read.csv(file.path(repoDir, paste0("tables/varquantitativeMarksScreenedIn_tier2",".csv"))) 

# mark variable names
markName <- c(quantitativeMark_tier1$x, "cysteine.count.gp160.tier2")

# axis labels
xLab <- case_when(markName=="length.hypervariable.V1.tier1" ~ "Length of V1",
                  markName=="length.hypervariable.V2.tier1" ~ "Length of V2",
                  markName=="length.hypervariable.V4.tier1" ~ "Length of V4",
                  markName=="length.hypervariable.V5.tier1" ~ "Length of V5",
                  markName=="num.sequons.V1.tier1" ~ "Number of Sequons in V1",
                  markName=="num.sequons.V2.tier1" ~ "Number of Sequons in V2",
                  markName=="num.sequons.V3.tier1" ~ "Number of Sequons in V3",
                  markName=="num.sequons.V4.tier1" ~ "Number of Sequons in V4",
                  markName=="num.sequons.V5.tier1" ~ "Number of Sequons in V5",
                  markName=="num.sequons.CD4bs.Loop.D.tier1" ~ "Number of Sequons in CD4bs + Loop D",
                  markName=="charge.V1V2.tier1" ~ "Electrochemical Charge of V1V2",
                  markName=="charge.V3.tier1" ~ "Electrochemical Charge of V3",
                  markName=="charge.V4.tier1" ~ "Electrochemical Charge of V4",
                  markName=="charge.V5.tier1" ~ "Electrochemical Charge of V5",
                  markName == "cysteine.count.V1.tier1" ~ "Cysteine Count in V1",
                  markName == "cysteine.count.gp160.tier2" ~ "Cysteine Count in gp160")

# strings included in file names
markFileString <- gsub(".", "_", markName, fixed=TRUE)

# initialize vectors of p-values
pHRconstancy <- pHRunity <- NULL

# percentage of placebo endpoints with v4 charge greater than 2
dat1 <- select(dat, tx, eventTime, eventInd, mark="charge.V4.tier1")
dat1$mark <- ifelse(dat1$eventInd==0, NA, dat1$mark)
dat1 <- filter(dat1, !(eventInd==1 & is.na(mark)))

table(dat1$tx, dat1$mark)
table(dat1$tx, dat1$mark>=2)
table(dat1$tx, dat1$mark<=0)


for (i in 1:length(markName)){
  #i = 13 is V4 charge
  dat1 <- select(dat, tx, eventTime, eventInd, mark=markName[i])
  
  # convert mark values for non-primary endpoints to NA
  dat1$mark <- ifelse(dat1$eventInd==0, NA, dat1$mark)
  
  # complete-case analysis, i.e., discard cases with a missing mark
  dat1 <- filter(dat1, !(eventInd==1 & is.na(mark)))
  
  # fit the mark-specific HR model
  markGrid <- sort(unique(na.omit(dat1$mark)))
  fit <- with(dat1, sievePH(eventTime=eventTime, eventInd=eventInd, mark=mark, tx=tx))
  sfit <- summary(fit, markGrid=markGrid, sieveAlternative="twoSided")
  
  #RR scale
  ans <- sfit$te
  ans$TE <- 1- ans$TE
  ans$LB <- 1- ans$LB
  ans$UB <- 1- ans$UB
  ans$est <- paste0(round(ans$TE*100,1), " (", round(ans$LB*100,1), ", ", round(ans$UB*100,1), ")")
  # 2-sided Wald test of {H0: VE(v)=0 for all v}
  pHRunity <- c(pHRunity, sfit$pWald.HRunity.2sided)
  
  # 2-sided Wald test of {H0: VE(v)=VE for all v} against {H1: VE(v) varies with v}
  pHRconstancy <- c(pHRconstancy, sfit$pWald.HRconstant.2sided)
  
  xLim <- range(dat1$mark, na.rm=TRUE)
  
  plotHeights <- c(0.32, 0.68)
  ggsave.width <- 0.7 * 7.3
  ggsave.height <- 0.7 * 6.5
  title <- NULL
  
  p.df1 <- read_csv(file=file.path(tableDir, "WestfallYoungAdjPvalues_tier2Type2and4and5.csv"), show_col_types=FALSE)
  p.df2 <- read_csv(file=file.path(tableDir, "WestfallYoungAdjPvalues_tier1Type4to7.csv"), show_col_types=FALSE)
  p.df <- rbind(p.df1, p.df2)
  p.df <- filter(p.df, mark%in%markName)
  
  p <- as.numeric(p.df[p.df$mark==markName[i], c("p.unadj", "p.FWER", "p.FDR")])
  if(is.na(p[1])){
    unajustedP = sfit$pWald.HRconstant.2sided
    fmt.p <- ifelse(unajustedP<0.001, "< 0.001", paste0("= ", format(unajustedP, digits=2, nsmall=2)))
    subtitle <- paste0("Two-Sided Unadjusted Sieve P ", fmt.p)
  }else{
    fmt.p <-  sapply(p, function(x){ ifelse(x<0.001, "< 0.001", paste0("= ", format(x, digits=2, nsmall=2))) })
    subtitle <- paste0("Two-Sided Unadjusted Sieve P ", fmt.p[1], "\nFWER P ", fmt.p[2], ", FDR P ", fmt.p[3])
  }
  ylimL <- min(c(sfit$te$TE, -0.4))
  p <- ggplot(sfit, 
              mark=dat1$mark, 
              tx=dat1$tx, 
              xlim=xLim,
              ylim=c(ylimL, 1),
              xtickAt=NULL,
              xtickLab=NULL,
              ytickAt=seq(-1, 1, by=0.2),
              ytickLab=seq(-100, 100, by=20),
              xlab=xLab[i],
              ylab="Vaccine Efficacy (%)",
              axisLabSize=15.5,
              legendLabSize=12,
              txLab=c("Placebo", "Vaccine"),
              jitterFactor=0.1,
              title=title,
              subtitle=subtitle,
              subtitleSize=13,
              estLineSize=1.8,
              ciLineSize=1.4,
              pointSize=2.1,
              plotHeights=plotHeights)
  
  
  ggsave(filename=file.path(figureDir, paste0("702_sievePH_VE_", markFileString[i], "_PP",".pdf")), width=0.9*7, height=0.9*6.3)
  
}

pVals <- tibble(markName, pHRunity, pHRconstancy)
save(pVals, file=file.path(tableDir, paste0("702_sievePH_pValues_otherQuantMarks", ".RData")))


i=13
dat1 <- select(dat, tx, eventTime, eventInd, mark=markName[i])

# convert mark values for non-primary endpoints to NA
dat1$mark <- ifelse(dat1$eventInd==0, NA, dat1$mark)

# complete-case analysis, i.e., discard cases with a missing mark
dat1 <- filter(dat1, !(eventInd==1 & is.na(mark)))

# fit the mark-specific HR model
markGrid <- sort(unique(na.omit(dat1$mark)))
fit_sievePH <- with(dat1, sievePH(eventTime=eventTime, eventInd=eventInd, mark=mark, tx=tx))
sfit_sievePH  <- summary(fit_sievePH , markGrid=markGrid, sieveAlternative="twoSided")

output <- sfit_sievePH$te
output$TE <- round(output$TE*100,1)
output$LB <- round(output$LB*100,1)
output$UB <- round(output$UB*100,1)
output$est <- paste(output$TE, " (", output$LB,", ", output$UB, ")", sep = "")
write.csv(output[,c(1,5)], file.path(tableDir, "electrochemichalChargeV4.csv"))

#nonparametric fitting for v4 charge
dat1$eventTime <- (dat1$eventTime + 1)/7
hband <- 10*sqrt(var((dat1$mark - min(dat1$mark, na.rm = TRUE))/(max(dat1$mark, na.rm = TRUE) 
           - min(dat1$mark, na.rm = TRUE)), na.rm = TRUE))*sum(dat1$eventInd)^{-1/3}
fit <- with(dat1, kernel_sievePH(eventTime=eventTime, eventInd=eventInd, mark=mark, tx=tx, hband = hband,
                                 nvgrid = 50, seed = 1, nboot = NULL))

#dichotomize V4
dat1$nmark <- ifelse(dat1$mark >=0, 1, 0)
VEtable <- tibble(mark = character(), inc = character(), VE = numeric(), LB = numeric(), UB = numeric(), p = numeric())

for(i in c(1,0)){
  
  fitData <- mutate(dat1, newStatus = as.numeric((!is.na(nmark)) & nmark==i))
  counts <- data.summary(fitData)
  
  cox<- coxph(Surv(eventTime, newStatus) ~ tx, data=fitData)
  scox <- summary(cox)$coef
  VE <- 1 - scox[2]
  LB <- 1 - exp(scox[1] + qnorm(0.975)*scox[3])
  UB <- 1 - exp(scox[1] - qnorm(0.975)*scox[3])
  p <- scox[5]
  vaccineCases <- counts$vaccineCases[paste(i)]
  placeboCases <- counts$placeboCases[paste(i)]
  vaccineIncRate <- counts$vaccineIncRate[paste(i)]
  placeboIncRate <- counts$placeboIncRate[paste(i)]
  
  VEtable<- add_row(. = VEtable, 
                      mark = ifelse(i==0, "0", "1"),
                      inc = paste0(vaccineCases," (",vaccineIncRate,")", " vs. ",
                                   placeboCases," (",placeboIncRate,")"),
                      VE = VE, LB = LB, UB = UB, p = p
  )}
lunnMcneilP <- with(fitData, lunnMcneilTest(eventTime,eventInd,nmark+1,tx))$coef[3,5]

VE <- tibble(feature = character(), cases = character(), VE = character(),mean = numeric(), ll = numeric(), ul = numeric(),
             P = character(), diffP = character())
VE <- add_row(VE, feature = "", cases = "", VE = "" , mean = NA, ll = NA, ul = NA, P = "",
              diffP = format.p(lunnMcneilP))

VE <- add_row(VE, feature  = "V4 Charge >=0", cases = VEtable$inc[1],
              VE = paste0(format.VE(VEtable$VE[1]), " (", format.VE(VEtable$LB[1]),", ",format.VE(VEtable$UB[1]),")") ,
              
              mean = VEtable$VE[1]*100, ll = VEtable$LB[1]*100, ul = VEtable$UB[1]*100,
              P = format.p(VEtable$p[1]), diffP = "")
VE <- add_row(VE, feature = "V4 Charge <0", cases = VEtable$inc[2],
              VE = paste0(format.VE(VEtable$VE[2]), " (", format.VE(VEtable$LB[2]),", ",format.VE(VEtable$UB[2]),")") ,
              mean = VEtable$VE[2]*100, ll = VEtable$LB[2]*100, ul = VEtable$UB[2]*100,
              P = format.p(VEtable$p[2]), diffP = "")
header.plot <- c("Seq\nFeature", "No. of Cases (V vs. P)\n(Incidence per 100 PYRs)", "VE(%)(95% CI)", "Two-sided\nP-value", "Differential VE\nUnadjusted P-value")
p <- forestWrap ( VE, c(4,5,6), header.plot, xlim = c(-100, 100), 
                  x_ticks_at = c(-100, -50, 0, 50, 100), xlab = "VE (%) (95% CI)", 
                  ci_cols = rep(c("black","royalblue", "darkred"),dim(VE)[1]/3),
                  nrows_underline = NULL,
                  insertHeaderText = NULL)

