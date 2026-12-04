# Purpose: Estimation of hazard ratio-based VE by each Tier 1 and Tier 2 binary features (in SAP Table 5); 
#          Hypothesis testing; plotting
#          Time of the first RNA positive sample used as the failure time variable
# Method:  Lunn and McNeil (1995)
# Input:   702 primary endpoints and binary features
# Output:  csv and PDF files
# Author:  Li Li
# Date:    Dec 20, 2023



rm(list=ls(all=TRUE))
here::i_am("README.md")
repoDir <- here::here()
dataDir <- file.path(repoDir, "adata")
codeDir <- file.path(repoDir, "code/2_sieveBinary")
figureDir <- file.path(repoDir, "figures")
tableDir <- file.path(repoDir, "tables")


source(file.path(codeDir,"lunnMcneil.R"))
source(file.path(codeDir,"sieveBinaryUtils.R"))
source(file.path(codeDir,"forest.R"))
library(tidyverse)
library(plyr)
library(grid)
library(gridExtra)
library(gtable)

loadFile = FALSE

source(file.path(repoDir, "code/common.R"))

dat <- dat %>%
  mutate(tx=as.numeric(TRT01P=="T1"), 
         lineageLabel = as.numeric(transmitted.founder.status.tier2=="Multi"),
         eventTime = HIV24fu, 
         eventInd = HIV24)



alvacMatchScreenedIn_tier1 <- read.csv(file.path(repoDir, paste0("tables/varprimaryRmatchvsMismatch_tier1",".csv")))
residueScreenedIn_tier1 <- read.csv(file.path(repoDir, paste0("tables/varresiduePresentAbsent_tier1",".csv")))
sequonScreenedIn_tier1 <- read.csv(file.path(repoDir, paste0("tables/varsequonPresentAbsent_tier1",".csv")))
c1086matchScreenedIn_tier1 <- read.csv(file.path(repoDir, paste0("tables/varc1086RmatchvsMismatch_tier1",".csv")))
cTV1matchScreenedIn_tier1 <- read.csv(file.path(repoDir, paste0("tables/varcTV1RmatchvsMismatch_tier1",".csv")))

alvacMatchScreenedIn_tier2 <- read.csv(file.path(repoDir, paste0("tables/varprimaryRmatchvsMismatch_tier2",".csv")))
residueScreenedIn_tier2 <- read.csv(file.path(repoDir, paste0("tables/varresiduePresentAbsent_tier2",".csv")))
c1086matchScreenedIn_tier2 <- read.csv(file.path(repoDir, paste0("tables/varc1086RmatchvsMismatch_tier2",".csv")))
cTV1matchScreenedIn_tier2 <- read.csv(file.path(repoDir, paste0("tables/varcTV1RmatchvsMismatch_tier2",".csv")))


####################################################################################




binaryMarks <- c(alvacMatchScreenedIn_tier1$x, residueScreenedIn_tier1$x, sequonScreenedIn_tier1$x,  c1086matchScreenedIn_tier1$x,
                 cTV1matchScreenedIn_tier1$x, alvacMatchScreenedIn_tier2$x, residueScreenedIn_tier2$x, c1086matchScreenedIn_tier2$x,
                 cTV1matchScreenedIn_tier2$x, "lineageLabel", "hxb2.755.is.I", "hxb2.755.is.L","hxb2.755.is.F")



#use competing risks survival models to obtain VE for all binary marks
if(loadFile == TRUE){
  load(file.path(tableDir, paste0("binaryMarkVE.RData")))
}else{
  binaryResultList <- list()
  for(mark in binaryMarks){
    fitData <- dplyr::select(dat, all_of(c("eventTime","eventInd",mark,"tx")))
    colnames(fitData) <- c("eventTime","eventInd","mark","tx")
    #convert mark values for non-primary endpoints through tau to NA
    fitData$mark[fitData$eventInd==0] <- NA
    
    # complete-case analysis, i.e., discard cases with a missing mark
    fitData <- filter(fitData, !(eventInd==1 & is.na(mark)))
    counts <- data.summary(fitData, "mark")
    #mark-specific cox regression
    fitTable <- tibble(mark = character(), inc = character(), VE = numeric(), LB = numeric(), UB = numeric(), p = numeric())
    
    for(i in c(1,0)){
      
      fitDataMS <- mutate(fitData, newStatus = as.numeric((!is.na(mark)) & mark==i))
      cox<- coxph(Surv(eventTime, newStatus) ~ tx, data=fitDataMS)
      scox <- summary(cox)$coef
      VE <- 1 - scox[2]
      LB <- 1 - exp(scox[1] + qnorm(0.975)*scox[3])
      UB <- 1 - exp(scox[1] - qnorm(0.975)*scox[3])
      p <- scox[5]
      vaccineCases <- counts$vaccineCases[paste(i)]
      placeboCases <- counts$placeboCases[paste(i)]
      vaccineIncRate <- counts$vaccineIncRate[paste(i)]
      placeboIncRate <- counts$placeboIncRate[paste(i)]
      
      fitTable <- add_row(. = fitTable, 
                          mark = ifelse(i==0, "0", "1"),
                          inc = paste0(vaccineCases," (",vaccineIncRate,")", " vs. ",
                                       placeboCases," (",placeboIncRate,")"),
                          VE = VE, LB = LB, UB = UB, p = p
      )
      
    }
    
    lunnMcneilP <- with(fitData, lunnMcneilTest(eventTime,eventInd,mark+1,tx))$coef[3,5]
    binaryResultList[[mark]] <- list(VEtable = fitTable, diffP = lunnMcneilP)
  }
save(binaryResultList, file=file.path(tableDir, paste0("binaryMarkVE.RData")))
}




#Table and graphic summary for tier 2 type 1 and 3
WestfallYoungAdjPvalues_tier2Type3 <- read.csv(file=file.path(repoDir,"tables", paste0("WestfallYoungAdjPvalues_tier2Type3.csv")))
colnames(WestfallYoungAdjPvalues_tier2Type3) <- c("X", "p.unadj","p.FWER","p.FDR")
WestfallYoungAdjPvalues_tier2Type1 <- read.csv(file=file.path(repoDir,"tables", paste0("WestfallYoungAdjPvalues_tier2Type1.csv")))
colnames(WestfallYoungAdjPvalues_tier2Type1 ) <- c("X", "p.unadj","p.FWER","p.FDR")


primaryVE_tier2 = table.VE.match.w.adjP(binaryResultList,marks = alvacMatchScreenedIn_tier2$x,WestfallYoungAdjPvalues_tier2Type3, forestplot = FALSE, Insert = "Primary Insert")
c1086matchVE_tier2 = table.VE.match.wo.adjP (binaryResultList,marks = c1086matchScreenedIn_tier2$x, forestplot = FALSE, Insert = "C.1086")
cTV1matchVE_tier2 = table.VE.match.wo.adjP (binaryResultList,marks = cTV1matchScreenedIn_tier2$x, forestplot = FALSE, Insert = "C.TV1")
residue_scanning_tier2 <- table.VE.residue(binaryResultList, residueScreenedIn_tier2$x, WestfallYoungAdjPvalues_tier2Type1, forestplot = FALSE)

aggpvaluesPlot (WestfallYoungAdjPvalues_tier2Type3, alvacMatchScreenedIn_tier2$x, adj = TRUE, 
                topText = "Tier 2: Sieve Effect Test P-values (Hazard-based VE)\nMatch/Mismatch the Primary Insert", 
                bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
                yLab = "Differential VE 2-Sided P-value", 
                figureDir = figureDir, figWidth = 8.5, figHeight = 8, 
                fileName = "aggPvaluePlots_matchVsMismatchPrimaryInsert_tier2.pdf")

diffPvalues <- data.frame(X = names(binaryResultList), p.unadj = laply(binaryResultList, function(list){list$diffP}))
aggpvaluesPlot (diffPvalues, c1086matchScreenedIn_tier2$x, adj = FALSE, 
                topText = "Tier 2: Sieve Effect Test P-values (Hazard-based VE)\nMatch/Mismatch C.1086", 
                bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
                yLab = "Differential VE 2-Sided P-value", 
                figureDir = figureDir, figWidth = 8.5, figHeight = 8, 
                fileName = "aggPvaluePlots_matchVsMismatchC1086_tier2.pdf")

aggpvaluesPlot (diffPvalues, cTV1matchScreenedIn_tier2$x, adj = FALSE, 
                topText = "Tier 2: Sieve Effect Test P-values (Hazard-based VE)\nMatch/Mismatch C.TV1", 
                bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
                yLab = "Differential VE 2-Sided P-value", 
                figureDir = figureDir, figWidth = 8.5, figHeight = 8, 
                fileName = "aggPvaluePlots_matchVsMismatchCTV1_tier2.pdf")


write.csv(primaryVE_tier2, file.path(tableDir, paste0("primaryVE_tier2", ".csv")),row.names = FALSE)
write.csv(c1086matchVE_tier2, file.path(tableDir, paste0("c1086matchVE_tier2", ".csv")),row.names = FALSE)
write.csv(cTV1matchVE_tier2, file.path(tableDir, paste0("cTV1matchVE_tier2", ".csv")),row.names = FALSE)
write.csv(residue_scanning_tier2[,-1], file.path(tableDir, paste0("residue_scanning_tier2", ".csv")),row.names = FALSE)


#Forest plot
residue_scanning_tier2_fp <- table.VE.residue(binaryResultList, residueScreenedIn_tier2$x, WestfallYoungAdjPvalues_tier2Type1, forestplot = TRUE)
residue_scanning_tier2_fp$mark <- laply(residue_scanning_tier2_fp$mark, function (x)strsplit(x, split = "\\.")[[1]][2])
residue_scanning_tier2$mark <- laply(residue_scanning_tier2$mark, function (x)strsplit(x, split = "\\.")[[1]][2])

#Item-specific summary
aaPos <- unique(laply(colnames(dat)[(grepl("\\.is.",colnames(dat))) &(! (grepl("sequon",colnames(dat))))],function(list)strsplit(list,split="\\.")[[1]][[2]]))
loc <- function(string,pattern){
  seq = seq(1:length(string))
  output = NULL
  for(i in 1:length(pattern)){
    output[i] = seq[string == pattern[i]]
  }
  return(output)
}
tier2TypeA <- aaPos[loc(aaPos,"160"):loc(aaPos,"180")] 
tier2TypeB <- sort(c(aaPos[loc(aaPos,"364"):loc(aaPos,"374")], aaPos[loc(aaPos,"234")],aaPos[loc(aaPos,"421"):loc(aaPos,"435")], 
                     aaPos[loc(aaPos,"455"):loc(aaPos,"459")], aaPos[loc(aaPos,"466"):loc(aaPos,"477")],
                     aaPos[loc(aaPos,"197"):loc(aaPos,"207")], aaPos[loc(aaPos,"425"):loc(aaPos,"437")],
                     aaPos[loc(aaPos,"274"):loc(aaPos,"283")]))
tier2TypeC <- aaPos[loc(aaPos,"295"):loc(aaPos,"322")] 
tier2TypeD <- c(aaPos[loc(aaPos,"466"):loc(aaPos,"470")]) 

write.csv(filter(residue_scanning_tier2, mark %in% tier2TypeA)[,-1], file.path(tableDir, paste0("residue_scanning_tier2_typeA", ".csv")),row.names = FALSE)
write.csv(filter(residue_scanning_tier2, mark %in% tier2TypeB)[,-1], file.path(tableDir, paste0("residue_scanning_tier2_typeB", ".csv")),row.names = FALSE)
write.csv(filter(residue_scanning_tier2, mark %in% tier2TypeC)[,-1], file.path(tableDir, paste0("residue_scanning_tier2_typeC", ".csv")),row.names = FALSE)
write.csv(filter(residue_scanning_tier2, mark %in% tier2TypeD)[,-1], file.path(tableDir, paste0("residue_scanning_tier2_typeD", ".csv")),row.names = FALSE)

write.csv(filter(residue_scanning_tier2_fp, mark %in% tier2TypeA)[,-1], file.path(tableDir, paste0("residue_scanning_tier2_typeA_fp", ".csv")),row.names = FALSE)
write.csv(filter(residue_scanning_tier2_fp, mark %in% tier2TypeB)[,-1], file.path(tableDir, paste0("residue_scanning_tier2_typeB_fp", ".csv")),row.names = FALSE)
write.csv(filter(residue_scanning_tier2_fp, mark %in% tier2TypeC)[,-1], file.path(tableDir, paste0("residue_scanning_tier2_typeC_fp", ".csv")),row.names = FALSE)
write.csv(filter(residue_scanning_tier2_fp, mark %in% tier2TypeD)[,-1], file.path(tableDir, paste0("residue_scanning_tier2_typeD_fp", ".csv")),row.names = FALSE)



forestplotBinary (filter(residue_scanning_tier2_fp, mark %in% tier2TypeA)[,-1], "VE_residue_scanning_tier2_typeA.pdf", figureDir, height1 = 0.23)
forestplotBinary (filter(residue_scanning_tier2_fp, mark %in% tier2TypeB)[,-1], "VE_residue_scanning_tier2_typeB.pdf", figureDir, height1 = 0.23)
forestplotBinary (filter(residue_scanning_tier2_fp, mark %in% tier2TypeC)[,-1], "VE_residue_scanning_tier2_typeC.pdf", figureDir, height1 = 0.23)
forestplotBinary (filter(residue_scanning_tier2_fp, mark %in% tier2TypeD)[,-1], "VE_residue_scanning_tier2_typeD.pdf", figureDir, height1 = 0.23, height2 = 5)

residueScreenedIn_tier2$y <- laply(residueScreenedIn_tier2$x, function(w)strsplit(w, split = "\\.")[[1]][2])
aggpvaluesPlot (WestfallYoungAdjPvalues_tier2Type1, filter(residueScreenedIn_tier2, y %in% tier2TypeA)$x, adj = TRUE, 
                topText = "Tier 2: Sieve Effect Test P-values (Hazard-based VE)\nResidue Present/Absent\nV2 Linear Eptiope", 
                bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
                yLab = "Differential VE 2-Sided P-value", 
                figureDir = figureDir, figWidth = 8.5, figHeight = 6, 
                fileName = "aggPvaluePlots_residueScanning_tier2_typeA.pdf")
aggpvaluesPlot (WestfallYoungAdjPvalues_tier2Type1, filter(residueScreenedIn_tier2, y %in% tier2TypeB)$x, adj = TRUE, 
                topText = "Tier 2: Sieve Effect Test P-values (Hazard-based VE)\nResidue Present/Absent\nCD4 Contact Eptiopes", 
                bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
                yLab = "Differential VE 2-Sided P-value", 
                figureDir = figureDir, figWidth = 8.5, figHeight = 6, 
                fileName = "aggPvaluePlots_residueScanning_tier2_typeB.pdf")
aggpvaluesPlot (WestfallYoungAdjPvalues_tier2Type1, filter(residueScreenedIn_tier2, y %in% tier2TypeC)$x, adj = TRUE, 
                topText = "Tier 2: Sieve Effect Test P-values (Hazard-based VE)\nResidue Present/Absent\nV3 Region", 
                bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
                yLab = "Differential VE 2-Sided P-value", 
                figureDir = figureDir, figWidth = 8.5, figHeight = 6, 
                fileName = "aggPvaluePlots_residueScanning_tier2_typeC.pdf")
aggpvaluesPlot (WestfallYoungAdjPvalues_tier2Type1, filter(residueScreenedIn_tier2, y %in% tier2TypeD)$x, adj = TRUE, 
                topText = "Tier 2: Sieve Effect Test P-values (Hazard-based VE)\nResidue Present/Absent\nV5 Linear Eptiope", 
                bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
                yLab = "Differential VE 2-Sided P-value", 
                figureDir = figureDir, figWidth = 8.5, figHeight = 6, 
                fileName = "aggPvaluePlots_residueScanning_tier2_typeD.pdf")


# Tier 1 
WestfallYoungAdjPvalues_tier1Type1to3 <- read.csv(file=file.path(repoDir,"tables", paste0("WestfallYoungAdjPvalues_tier1Type1to3.csv")))
colnames(WestfallYoungAdjPvalues_tier1Type1to3) <- c("X", "p.unadj","p.FWER","p.FDR")
primaryVE_tier1 = table.VE.match.w.adjP(binaryResultList,marks = alvacMatchScreenedIn_tier1$x,WestfallYoungAdjPvalues_tier1Type1to3, forestplot = TRUE, Insert = "Primary Insert")
c1086matchVE_tier1 = table.VE.match.wo.adjP (binaryResultList,marks = c1086matchScreenedIn_tier1$x, forestplot = TRUE, Insert = "C.1086")
cTV1matchVE_tier1 = table.VE.match.wo.adjP (binaryResultList,marks = cTV1matchScreenedIn_tier1$x, forestplot = TRUE, Insert = "C.TV1")
residue_scanning_tier1 <- table.VE.residue(binaryResultList, residueScreenedIn_tier1$x, WestfallYoungAdjPvalues_tier1Type1to3, forestplot = TRUE)

sequon_tier1 <- table.VE.sequon(binaryResultList, sequonScreenedIn_tier1$x, WestfallYoungAdjPvalues_tier1Type1to3, forestplot = TRUE)

alvacMatchScreenedIn_tier1$y <- laply(alvacMatchScreenedIn_tier1$x, function(w)strsplit(w, split = "\\.")[[1]][2])
residueScreenedIn_tier1$y <- laply(residueScreenedIn_tier1$x, function(w)strsplit(w, split = "\\.")[[1]][2])
RV144 <- c(6, 19, 169, 181, 307, 268, 307, 317, 343, 353, 369, 379)
CD4bs <- c(97, 122, 364, 369, 424)

# aggpvaluesPlot (WestfallYoungAdjPvalues_tier1Type1to3, filter(alvacMatchScreenedIn_tier1, y%in% RV144)$x, adj = TRUE, 
#                 topText = "Tier 1: Sieve Effect Test P-values (Hazard-based VE)\nMatch/Mismatch the Primary Insert\nRV144 Primary Sieve Sites", 
#                 bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
#                 yLab = "Differential VE 2-Sided P-value", 
#                 figureDir = figureDir, figWidth = 8.5, figHeight = 6, 
#                 fileName = "aggPvaluePlots_matchVsMismatchPrimaryInsert_tier1_typeA.pdf")
# aggpvaluesPlot (WestfallYoungAdjPvalues_tier1Type1to3, filter(alvacMatchScreenedIn_tier1, y%in% CD4bs)$x, adj = TRUE, 
#                 topText = "Tier 1: Sieve Effect Test P-values (Hazard-based VE)\nMatch/Mismatch the Primary Insert\nCD4 Binding Site Contacts", 
#                 bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
#                 yLab = "Differential VE 2-Sided P-value", 
#                 figureDir = figureDir, figWidth = 8.5, figHeight = 6, 
#                 fileName = "aggPvaluePlots_matchVsMismatchPrimaryInsert_tier1_typeB.pdf")
# 
# aggpvaluesPlot (WestfallYoungAdjPvalues_tier1Type1to3, alvacMatchScreenedIn_tier1$x, adj = TRUE, 
#                 topText = "Tier 1: Sieve Effect Test P-values (Hazard-based VE)\nMatch/Mismatch the Primary Insert", 
#                 bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
#                 yLab = "Differential VE 2-Sided P-value", 
#                 figureDir = figureDir, figWidth = 8.5, figHeight = 6, 
#                 fileName = "aggPvaluePlots_matchVsMismatchPrimaryInsert_tier1.pdf")

aggpvaluesPlot (WestfallYoungAdjPvalues_tier1Type1to3, filter(residueScreenedIn_tier1, y %in% RV144)$x, adj = TRUE, 
                topText = "Tier 1: Sieve Effect Test P-values (Hazard-based VE)\nResidue Present/Absent\nRV144 Primary Sieve Sites", 
                bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
                yLab = "Differential VE 2-Sided P-value", 
                figureDir = figureDir, figWidth = 8.5, figHeight = 6, 
                fileName = "aggPvaluePlots_residueScanning_tier1_RV144.pdf")

aggpvaluesPlot (WestfallYoungAdjPvalues_tier1Type1to3, filter(residueScreenedIn_tier1, !y %in% RV144)$x, adj = TRUE, 
                topText = "Tier 1: Sieve Effect Test P-values (Hazard-based VE)\nResidue Present/Absent\nCD4 Binding Site Contacts", 
                bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
                yLab = "Differential VE 2-Sided P-value", 
                figureDir = figureDir, figWidth = 8.5, figHeight = 6, 
                fileName = "aggPvaluePlots_residueScanning_tier1_CD4bs.pdf")


aggpvaluesPlot (WestfallYoungAdjPvalues_tier1Type1to3, sequonScreenedIn_tier1$x, adj = TRUE, 
                topText = "Tier 1: Sieve Effect Test P-values (Hazard-based VE)\nSequon Present/Absent", 
                bottomText = "Env HXB2 Position", sizeText = 16, panelHeight = 2.2,
                yLab = "Differential VE 2-Sided P-value", 
                figureDir = figureDir, figWidth = 8.5, figHeight = 6, 
                fileName = "aggPvaluePlots_sequon_tier1.pdf")


# primaryVE_tier1$mark <- laply(primaryVE_tier1$mark, function (x)strsplit(x, split = "\\.")[[1]][2])
# 
# forestplotBinary (filter(primaryVE_tier1, mark %in% RV144)[,-1], "VE_match_mismatch_tier1_rv144.pdf", figureDir, width = 11)
# forestplotBinary (filter(primaryVE_tier1, mark %in% CD4bs)[,-1], "VE_match_mismatch_tier1_CD4bs.pdf", figureDir, width = 11, height2 = 3)
# 
# forestplotBinary (primaryVE_tier1[,-1], "VE_match_mismatch_tier1.pdf", figureDir, width = 11)
forestplotBinary (residue_scanning_tier1[,-1], "VE_residue_scanning_tier1.pdf", figureDir, height1 = 0.22, height2 = 0)
forestplotBinary (sequon_tier1[,-1], "VE_sequon_tier1.pdf", figureDir,width = 10, height1 = 0.23, height2 = 0)
forestplotBinary.wo.adjP(c1086matchVE_tier1[,-1], "VE_match_mismatch_tier1_c1086.pdf", figureDir)
forestplotBinary.wo.adjP(cTV1matchVE_tier1[,-1], "VE_match_mismatch_tier1_cTV1.pdf", figureDir)


primaryVE_tier1 = table.VE.match.w.adjP(binaryResultList,marks = alvacMatchScreenedIn_tier1$x,WestfallYoungAdjPvalues_tier1Type1to3, forestplot = FALSE, Insert = "Primary Insert")
c1086matchVE_tier1 = table.VE.match.wo.adjP (binaryResultList,marks = c1086matchScreenedIn_tier1$x, forestplot = FALSE, Insert = "C.1086")
cTV1matchVE_tier1 = table.VE.match.wo.adjP (binaryResultList,marks = cTV1matchScreenedIn_tier1$x, forestplot = FALSE, Insert = "C.TV1")
residue_scanning_tier1 <- table.VE.residue(binaryResultList, residueScreenedIn_tier1$x, WestfallYoungAdjPvalues_tier1Type1to3, forestplot = FALSE)
sequon_tier1 <- table.VE.sequon(binaryResultList, sequonScreenedIn_tier1$x, WestfallYoungAdjPvalues_tier1Type1to3, forestplot = FALSE)

write.csv(c1086matchVE_tier1, file.path(tableDir, paste0("c1086matchVE_tier1", ".csv")),row.names = FALSE)
write.csv(cTV1matchVE_tier1, file.path(tableDir, paste0("cTV1matchVE_tier1", ".csv")),row.names = FALSE)
write.csv(primaryVE_tier1, file.path(tableDir, paste0("primaryVE_tier1", ".csv")),row.names = FALSE)
write.csv(residue_scanning_tier1[,-1], file.path(tableDir, paste0("residue_scanning_tier1", ".csv")),row.names = FALSE)
residue_scanning_tier1$mark <- laply(residue_scanning_tier1$mark, function (x)strsplit(x, split = "\\.")[[1]][2])
write.csv(filter(residue_scanning_tier1, mark %in% RV144)[,-1], file.path(tableDir, paste0("residue_scanning_tier1_RV144.csv")),row.names = FALSE)
write.csv(filter(residue_scanning_tier1, !mark %in% RV144)[,-1], file.path(tableDir, paste0("residue_scanning_tier1_CD4bs.csv")),row.names = FALSE)

write.csv(sequon_tier1, file.path(tableDir, paste0("sequon_tier1", ".csv")),row.names = FALSE)

#single vs multiple lineage
fit <- binaryResultList$lineageLabel
VEtable <- fit$VEtable
VE <- tibble(feature = character(), cases = character(), VE = character(),mean = numeric(), ll = numeric(), ul = numeric(),
             P = character(), diffP = character())
VE <- add_row(VE, feature = "", cases = "", VE = "" , mean = NA, ll = NA, ul = NA, P = "",
              diffP = format.p(fit$diffP))

VE <- add_row(VE, feature  = "Multiple Founders", cases = VEtable$inc[1],
              VE = paste0(format.VE(VEtable$VE[1]), " (", format.VE(VEtable$LB[1]),", ",format.VE(VEtable$UB[1]),")") ,
              
              mean = VEtable$VE[1]*100, ll = VEtable$LB[1]*100, ul = VEtable$UB[1]*100,
              P = format.p(VEtable$p[1]), diffP = "")
VE <- add_row(VE, feature = "Single Founder", cases = VEtable$inc[2],
              VE = paste0(format.VE(VEtable$VE[2]), " (", format.VE(VEtable$LB[2]),", ",format.VE(VEtable$UB[2]),")") ,
              mean = VEtable$VE[2]*100, ll = VEtable$LB[2]*100, ul = VEtable$UB[2]*100,
              P = format.p(VEtable$p[2]), diffP = "")
header.plot <- c("Seq\nFeature", "No. of Cases (V vs. P)\n(Incidence per 100 PYRs)", "VE(%)(95% CI)", "Two-sided\nP-value", "Differential VE\nUnadjusted P-value")
p <- forestWrap ( VE, c(4,5,6), header.plot, xlim = c(-100, 100), 
                  x_ticks_at = c(-100, -50, 0, 50, 100), xlab = "VE (%) (95% CI)", 
                  ci_cols = rep(c("black","royalblue", "darkred"),dim(VE)[1]/3),
                  nrows_underline = NULL,
                  insertHeaderText = NULL)

ggplot2::ggsave(filename = "VE_singleVsMultipleFounder.pdf", 
                plot = p, 
                path = figureDir,
                dpi = 320,
                width = 9, height = 2,units = "in")  

#posthoc analysis
isAA755 <- colnames(dat)[grepl("755",colnames(dat))]
VE <- tibble(mark = character(), position = character(),residue = character(), cases = character(), VE = character(), mean = numeric(),
             ll = numeric(), ul = numeric(), P = character(), 
             diffP = character())
for(mark in isAA755){
  VEtable <- binaryResultList[[mark]]$VEtable
  y = strsplit(mark,split="\\.")[[1]]
  pos <- y[2]
  residue <- y[4]
  unadjp <- binaryResultList[[mark]]$diffP
  VE <- add_row(VE, 
                mark = mark,
                position = pos,
                residue = "",
                cases = "",
                VE = "",
                mean = NA, ll = NA, ul = NA, P = "",
                diffP = format.p(unadjp))
  
  VE <- add_row(VE, 
                mark = mark,
                position = "",
                residue = residue,
                cases = VEtable$inc[1],
                VE = paste0(format.VE(VEtable$VE[1]), " (", format.VE(VEtable$LB[1]),", ",format.VE(VEtable$UB[1]),")") ,
                mean = VEtable$VE[1]*100, ll = VEtable$LB[1]*100, ul = VEtable$UB[1]*100,P = format.p(VEtable$p[1]), 
                diffP = "")
  VE <- add_row(VE, 
                mark = mark,
                position = "",
                residue = paste0 ("Not ", residue),
                cases = VEtable$inc[2],
                VE = paste0(format.VE(VEtable$VE[2]), " (", format.VE(VEtable$LB[2]),", ",format.VE(VEtable$UB[2]),")") ,
                mean = VEtable$VE[2]*100, ll = VEtable$LB[2]*100, ul = VEtable$UB[2]*100,P = format.p(VEtable$p[2]), 
                diffP = "")
}

header.plot <- c("HXB2\nPosition", "Seq\nFeature", "No. of Cases (V vs. P)\n(Incidence per 100 PYRs)", "VE(%)(95% CI)", "Two-sided\nP-value", "Differential VE\nUnadjusted P-value")
p <- forestWrap ( VE[,-1], c(5,6,7), header.plot, xlim = c(-100, 100), 
                  x_ticks_at = c(-100, -50, 0, 50, 100), xlab = "VE (%) (95% CI)", 
                  ci_cols = rep(c("black","royalblue", "darkred"),3),
                  nrows_underline = NULL,
                  insertHeaderText = NULL)

ggplot2::ggsave(filename = "VE_isAA755.pdf", 
                plot = p, 
                path = figureDir,
                dpi = 320,
                width = 9, height = 3,units = "in") 


#forest plot for site 166 and 277
#hxb2.166.is.K.tier2,hxb2.166.is.R.tier2
# hxb2.277.is.I.tier2, hxb2.277.is.L.tier2
WestfallYoungAdjPvalues <- read.csv(file=file.path(repoDir,"tables", paste0("WestfallYoungAdjPvalues_tier2Type1.csv")))
colnames(WestfallYoungAdjPvalues) <- c("X", "p.unadj","p.FWER","p.FDR")

marks <- c("hxb2.166.is.K.tier2","hxb2.166.is.R.tier2", "hxb2.277.is.I.tier2", "hxb2.277.is.L.tier2")
VE <- tibble(mark = character(), position = character(),residue = character(), cases = character(), VE = character(), mean = numeric(),
             ll = numeric(), ul = numeric(), P = character(), 
             diffP = character(), FWER = character(), Qvalue = character() )
for(mark in marks){
  VEtable <- binaryResultList[[mark]]$VEtable
  y = strsplit(mark,split="\\.")[[1]]
  pos <- y[2]
  residue <- y[4]
  unadjp <- binaryResultList[[mark]]$diffP
  fdr = subset(WestfallYoungAdjPvalues, X==mark)$"p.FDR"
  holm = subset(WestfallYoungAdjPvalues, X==mark)$"p.FWER"
  Qvalue = format.p(fdr)
  if(fdr <= 0.2 & unadjp <= 0.05){Qvalue = paste0(Qvalue,"*")}
  
  VE <- add_row(VE, 
                mark = mark,
                position = pos,
                residue = "",
                cases = "",
                VE = "",
                mean = NA, ll = NA, ul = NA, P = "",
                diffP = format.p(binaryResultList[[mark]]$diffP), 
                FWER = format.p(holm), Qvalue = Qvalue)
  
  VE <- add_row(VE, 
                mark = mark,
                position = "",
                residue = residue,
                cases = VEtable$inc[1],
                VE = paste0(format.VE(VEtable$VE[1]), " (", format.VE(VEtable$LB[1]),", ",format.VE(VEtable$UB[1]),")") ,
                mean = VEtable$VE[1]*100, ll = VEtable$LB[1]*100, ul = VEtable$UB[1]*100,P = format.p(VEtable$p[1]), 
                diffP = "", 
                FWER = "",Qvalue = "")
  VE <- add_row(VE, 
                mark = mark,
                position = "",
                residue = paste0 ("Not ", residue),
                cases = VEtable$inc[2],
                VE = paste0(format.VE(VEtable$VE[2]), " (", format.VE(VEtable$LB[2]),", ",format.VE(VEtable$UB[2]),")") ,
                mean = VEtable$VE[2]*100, ll = VEtable$LB[2]*100, ul = VEtable$UB[2]*100,P = format.p(VEtable$p[2]), 
                diffP = "", 
                FWER = "", Qvalue = "")
}

header.plot <- c("HXB2\nPosition", "Seq\nFeature", "No. of Cases (V vs. P)\n(Incidence per 100 PYRs)", "VE(%)(95% CI)", "Two-sided\nP-value", "P-value", "FWER\nP-value","Q-value")
p <- forestWrap ( VE[,-1], c(5,6,7), header.plot, xlim = c(-100, 100), 
                  x_ticks_at = c(-100, -50, 0, 50, 100), xlab = "VE (%) (95% CI)", 
                  ci_cols = rep(c("black","royalblue", "darkred"),dim(VE)[1]/3),
                  nrows_underline = NULL,
                  insertHeaderText = "Two-sided Differential VE",
                  insertHeaderTextCol = c(7:9))

ggplot2::ggsave(filename = paste0("tier2Type1site_166_277.pdf"), 
                plot = p, 
                path = figureDir,
                dpi = 320,
                width = 10, height = 0.25*(length(VE$mean)+4),units = "in")
