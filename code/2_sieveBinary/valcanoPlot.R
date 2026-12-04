# Purpose: Volcano plot showing the difference in the log HR for the two values of the mark (as the effect size) 
# on the x-axis and –log10 differential VE unadjusted 2-sided p-value on the y-axis. 
# A dashed horizontal line could run through 0.05.
# Author:  Li Li
# Date:    Jan 16, 2024

rm(list=ls(all=TRUE))
here::i_am("README.md")
repoDir <- here::here()
dataDir <- file.path(repoDir, "adata")
codeDir <- file.path(repoDir, "code/2_sieveBinary")
outputDir <- file.path(repoDir, "code/2_sieveBinary/output")
figureDir <- file.path(repoDir, "figures")
tableDir <- file.path(repoDir, "tables")

library(tidyverse)
source(file.path(repoDir, "code/common.R"))
source(file.path(codeDir,"sieveBinaryUtils.R"))
dat <- dat %>%
  mutate(tx=as.numeric(TRT01P=="T1"), 
         lineageLabel = as.numeric(transmitted.founder.status.tier2=="Multi"),
         eventTime = HIV24fu, 
         eventInd = HIV24)



load(file.path(outputDir, paste0("binaryMarkVE",".RData")))


#tier 2 type 1 volcano plot
WestfallYoungAdjPvalues_tier2Type3 <- read.csv(file=file.path(tableDir, paste0("WestfallYoungAdjPvalues_tier2Type3.csv")))
colnames(WestfallYoungAdjPvalues_tier2Type3) <- c("X", "p.unadj","p.FWER","p.FDR")
WestfallYoungAdjPvalues_tier2Type1 <- read.csv(file=file.path(tableDir, paste0("WestfallYoungAdjPvalues_tier2Type1.csv")))
colnames(WestfallYoungAdjPvalues_tier2Type1 ) <- c("X", "p.unadj","p.FWER","p.FDR")
alvacMatchScreenedIn_tier2 <- read.csv(file.path(tableDir, paste0("varprimaryRmatchvsMismatch_tier2",".csv")))
residueScreenedIn_tier2 <- read.csv(file.path(tableDir, paste0("varresiduePresentAbsent_tier2",".csv")))

tier2Features <- list("primaryInsert" = alvacMatchScreenedIn_tier2$x, "posIs" = residueScreenedIn_tier2$x)
for(feature in c("primaryInsert", "posIs")){
  
  tier2VE.feature <- binaryResultList[names(binaryResultList) %in% tier2Features[[feature]]]
  plot.df <- tibble("mark" = character(),"haplotype"= character() ,"difflogHR" = numeric(), 
                    "neglog10unadjustedp" = numeric(), "unadjustedp" = numeric(), 
                    "fwer" = character(), "fdr" = character(),"labeltest" = character())
  for(i in 1:length( tier2VE.feature)){
    resulti = tier2VE.feature[[i]]
    VEi = resulti$VEtable$VE
    marki = names(tier2VE.feature)[i]
    markPosi = strsplit(marki, split = "\\.")[[1]][2]
    if(feature == "posIs"){
      haplotypei = strsplit(marki, split = "\\.")[[1]][4]
      haplotypei = paste0(haplotypei, " vs. Not ", haplotypei)
      pvaluesi = filter(WestfallYoungAdjPvalues_tier2Type1, X == marki)
    }else{
      haplotypei = "Match vs. Mismatch"
      pvaluesi = filter(WestfallYoungAdjPvalues_tier2Type3, X == marki)
    }
    difflogHRi = log(1-VEi[1]) -  log(1-VEi[2])
    
    neglog10unadjustedpi = -log10(pvaluesi$p.unadj)
    plot.df <- add_row(.data = plot.df, "mark" = markPosi,"haplotype"= haplotypei ,"difflogHR" = difflogHRi, 
                       "neglog10unadjustedp" = neglog10unadjustedpi, 
                       "unadjustedp" = pvaluesi$p.unadj, "fwer" = format.p0(pvaluesi$p.FWER), 
                       "fdr" = format.p0(pvaluesi$p.FDR),
                       "labeltest" = paste0("HXB2 Pos. ", markPosi,"; ", haplotypei,"\n",
                                            "FWER P", format.p2(pvaluesi$p.FWER),"; ",
                                            "Q", format.p2(pvaluesi$p.FDR)))
    
  }
  
  plotLabel <- case_when(feature == "primaryInsert" ~ "Tier 2 Residue Match vs. Mismatch the Primary Insert",
                         feature == "posIs" ~ "Tier 2 Residue Presence vs. Absence")
  p <- ggplot()+
    geom_point(aes(x = difflogHR, y = neglog10unadjustedp), size = 4, alpha = 0.5, 
               data = filter(plot.df, unadjustedp > 0.05))+
    geom_point(aes(x = difflogHR, y = neglog10unadjustedp), size = 4, alpha = 1, color = "red",
               data = filter(plot.df, unadjustedp <= 0.05))+
    #geom_text(aes(x = difflogHR, y = neglog10unadjustedp, label = labeltest), nudge_y = 0.25, 
    #        data = filter(plot.df, 10^(-neglog10unadjustedp) <= 0.05))+
    ggrepel::geom_text_repel(aes(x = difflogHR, y = neglog10unadjustedp, label = labeltest),
                             data = filter(plot.df, unadjustedp <= 0.05), size = 4.5, 
                             force = 10, seed = 0, lineheight = 0.85)+
    
    ylab("Differential VE Unadjusted 2-Sided P-value")+
    xlab("Difference in Log Hazard Ratio")+
    scale_x_continuous(limits = c(-3, 3), breaks = c( -2,-1,0,1, 2), minor_breaks = NULL)+
    scale_y_continuous(limits = c(0, max(-log10(plot.df$unadjustedp)+0.2, 3)), breaks = -log10(c(1, 0.5, 0.2, 0.1,  0.05, 0.01, 0.02, 0.001)),
                       labels = c(1, 0.5, 0.2, 0.1,  0.05, 0.01, 0.02, 0.001), minor_breaks = NULL)+
    theme_bw()+
    ggtitle(plotLabel)+
    theme(plot.title = element_text(hjust = 0.5, vjust = 2, size = 18),
          axis.title.x = element_text(size = 18),
          axis.title.y = element_text(size = 18),
          axis.text.x = element_text(size = 17, colour = "black"),
          axis.text.y = element_text(size = 17, colour = "black"))
  
  ggplot2::ggsave(filename = paste0("tier2_", feature, "_Volcano", ".pdf"), 
                  plot = p, 
                  path = figureDir,
                  width=7.5, height=7)
}






#tier 1 volcano plot
WestfallYoungAdjPvalues_tier1Type1to3 <- read.csv(file=file.path(tableDir, paste0("WestfallYoungAdjPvalues_tier1Type1to3.csv")))
colnames(WestfallYoungAdjPvalues_tier1Type1to3) <- c("X", "p.unadj","p.FWER","p.FDR")
alvacMatchScreenedIn_tier1 <- read.csv(file.path(tableDir, paste0("varprimaryRmatchvsMismatch_tier1",".csv")))
residueScreenedIn_tier1 <- read.csv(file.path(tableDir, paste0("varresiduePresentAbsent_tier1",".csv")))

tier1Features <- list("primaryInsert" = alvacMatchScreenedIn_tier1$x, "posIs" = residueScreenedIn_tier1$x)

for(feature in c( "posIs")){
  
  tier1VE.feature <- binaryResultList[names(binaryResultList) %in% tier1Features[[feature]]]
  plot.df <- tibble("mark" = character(),"haplotype"= character() ,"difflogHR" = numeric(), 
                    "neglog10unadjustedp" = numeric(), "unadjustedp" = numeric(), 
                    "fwer" = character(), "fdr" = character(),"labeltest" = character())
  for(i in 1:length( tier1VE.feature)){
    resulti = tier1VE.feature[[i]]
    VEi = resulti$VEtable$VE
    marki = names(tier1VE.feature)[i]
    markPosi = strsplit(marki, split = "\\.")[[1]][2]
    if(feature == "posIs"){
      haplotypei = strsplit(marki, split = "\\.")[[1]][4]
      haplotypei = paste0(haplotypei, " vs. Not ", haplotypei)
    }else{
      haplotypei = "Match vs. Mismatch"
    }
    difflogHRi = log(1-VEi[1]) -  log(1-VEi[2])
    pvaluesi = filter(WestfallYoungAdjPvalues_tier1Type1to3, X == marki)
    neglog10unadjustedpi = -log10(pvaluesi$p.unadj)
    plot.df <- add_row(.data = plot.df, "mark" = markPosi,"haplotype"= haplotypei ,"difflogHR" = difflogHRi, 
                       "neglog10unadjustedp" = neglog10unadjustedpi, 
                       "unadjustedp" = pvaluesi$p.unadj, "fwer" = format.p0(pvaluesi$p.FWER), 
                       "fdr" = format.p0(pvaluesi$p.FDR),
                       "labeltest" = paste0("HXB2 Pos. ", markPosi,"; ", haplotypei,"\n",
                                            "FWER P", format.p2(pvaluesi$p.FWER),"; ",
                                            "Q", format.p2(pvaluesi$p.FDR)))
    
  }
  
  plotLabel <- case_when(feature == "primaryInsert" ~ "Tier 1 Residue Match vs. Mismatch the Primary Insert",
                         feature == "posIs" ~ "Tier 1 Residue Presence vs. Absence")
  p <- ggplot()+
    geom_point(aes(x = difflogHR, y = neglog10unadjustedp), size = 4, alpha = 0.5, 
               data = filter(plot.df, unadjustedp > 0.05))+
    geom_point(aes(x = difflogHR, y = neglog10unadjustedp), size = 4, alpha = 1, color = "red",
               data = filter(plot.df, unadjustedp <= 0.05))+
    ggrepel::geom_text_repel(aes(x = difflogHR, y = neglog10unadjustedp, label = labeltest),
                             data = filter(plot.df, unadjustedp <= 0.05), size = 4.5, 
                             force = 10, seed = 0, lineheight = 0.85)+
    
    ylab("Differential VE Unadjusted 2-Sided P-value")+
    xlab("Difference in Log Hazard Ratio")+
    scale_x_continuous(limits = c(-3, 3), breaks = c(-2,-1,0,1, 2), minor_breaks = NULL)+
    scale_y_continuous(limits = c(0, max(-log10(plot.df$unadjustedp)+0.2, 3)), breaks = -log10(c(1, 0.5, 0.2, 0.1,  0.05, 0.01, 0.02, 0.001)),
                       labels = c(1, 0.5, 0.2, 0.1,  0.05, 0.01, 0.02, 0.001), minor_breaks = NULL)+
    theme_bw()+
    ggtitle(plotLabel)+
    theme(plot.title = element_text(hjust = 0.5, vjust = 2, size = 18),
          axis.title.x = element_text(size = 18),
          axis.title.y = element_text(size = 18),
          axis.text.x = element_text(size = 17, colour = "black"),
          axis.text.y = element_text(size = 17, colour = "black"))
  
  ggplot2::ggsave(filename = paste0("tier1_", feature, "_Volcano", ".pdf"), 
                  plot = p, 
                  path = figureDir,
                  width=7, height=7)
}