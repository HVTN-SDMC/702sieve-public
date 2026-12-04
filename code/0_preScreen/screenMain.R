# Setting directory paths -------------------------------------------------
rm(list=ls(all=TRUE))
here::i_am("README.md")
repoDir <- here::here()
dataDir <- file.path(repoDir, "adata")
codeDir <- file.path(repoDir, "code/0_preScreen")
figureDir <- file.path(repoDir, "figures")
tableDir <- file.path(repoDir, "tables")

library(tidyverse)
library(plyr)
source(file.path(codeDir, "screenUtils.R"))
source(file.path(codeDir, "get_minvar.R"))

#read in data and mark names
source(file.path(repoDir, "code/common.R"))
dat$subjid <- dat$SUBJID
dat$armdesc <- ifelse(dat$TRT01P == "T1", "Vaccine", "Placebo")
dat$hiv1event <- dat$HIV24


dat_c <- filter(dat, HIV24==1&!is.na(hxb2.1.1mer.96ZM651.match.tier2))

tab <- table(dat_c$hiv1event, dat_c$TRT01P)
n = dim(dat_c)[1]
n.vx = tab[1,"T1"]


#tier1 binary
tier1.binary.cutoff <- get.minvar (n, n.vx, p=(length(alvacMatch_tier1)+ length(posIsAA_tier1) + length(sequon_tier1)), fwer=0.05) 
#tier 1 quantiative
tier1.quantitative.cutoff <- get.minvar (n, n.vx, p=(length(length_tier1)+ length(numSequon_tier1) + length(charge_tier1) + length(numCysteines_tier1)), fwer=0.05) 

#tier2 binary
tier2.match.cutoff <- get.minvar (n, n.vx, p=(length(alvacMatch_tier2)), fwer=0.05) 
tier2.residue.cutoff <- get.minvar (n, n.vx, p=length(posIsAA_tier2), fwer=0.05)
tier2.match.cutoff
tier2.residue.cutoff 


#tier 2 quantitative
tier2.quantitative.cutoff <- get.minvar (n, n.vx, p=(length(hd_tier2)+ 1), fwer=0.05) 


#screen binary tier 1 marks 
featureScreen.MatchvsMismatch(dat_c, alvacMatch_tier1, alvacMatchNewName_tier1, cutoff = tier1.binary.cutoff, tableDir, figureDir, "primaryRmatchvsMismatch_tier1", "Primary Insert Match\nvs. Mismatch at position")
featureScreen.MatchvsMismatch(dat_c, c1086match_tier1, c1086matchNewName_tier1, cutoff = tier1.binary.cutoff, tableDir, figureDir, "c1086RmatchvsMismatch_tier1", "1086.C Match vs. Mismatch\nat Position")
featureScreen.MatchvsMismatch(dat_c, cTV1match_tier1, cTV1matchNewName_tier1, cutoff = tier1.binary.cutoff, tableDir, figureDir, "cTV1RmatchvsMismatch_tier1", "TV1.C Match vs. Mismatch\nat Position")
featureScreen.presentVsAbsent(dat_c, posIsAA_tier1, posIsAAnewName_tier1, cutoff = tier1.binary.cutoff, tableDir, figureDir, "residuePresentAbsent_tier1", "Amino Acid Present vs.\nAbsent at Position")
featureScreen.presentVsAbsent(dat_c, sequon_tier1, sequonNewName_tier1, cutoff = tier1.binary.cutoff, tableDir, figureDir, "sequonPresentAbsent_tier1", "Presence vs. Absence of a Sequon\nStarting at Position")

#screen binary tier 2 marks 
featureScreen.MatchvsMismatch(dat_c, alvacMatch_tier2, alvacMatchNewName_tier2, cutoff = tier2.match.cutoff, tableDir, figureDir, "primaryRmatchvsMismatch_tier2", "Primary Insert Match\nvs. Mismatch at position")
featureScreen.MatchvsMismatch(dat_c, c1086match_tier2, c1086matchNewName_tier2, cutoff = tier2.match.cutoff, tableDir, figureDir, "c1086RmatchvsMismatch_tier2", "1086.C Match vs. Mismatch\nat Position")
featureScreen.MatchvsMismatch(dat_c, cTV1match_tier2, cTV1matchNewName_tier2, cutoff = tier2.match.cutoff, tableDir, figureDir, "cTV1RmatchvsMismatch_tier2", "TV1.C Match vs. Mismatch\nat Position")
featureScreen.presentVsAbsent(dat_c, posIsAA_tier2, posIsAAnewName_tier2, cutoff =tier2.residue.cutoff, tableDir, figureDir, "residuePresentAbsent_tier2", "Amino Acid Present vs.\nAbsent at Position")


alvacMatchScreenedIn <- read.csv(file.path(tableDir, paste0("primaryRmatchvsMismatch_tier1",".csv")))
c1086matchScreenedIn <- read.csv(file.path(tableDir, paste0("c1086RmatchvsMismatch_tier1",".csv")))
cTV1matchScreenedIn <- read.csv(file.path(tableDir, paste0("cTV1RmatchvsMismatch_tier1",".csv")))
matchScreenedIn <- rbind(alvacMatchScreenedIn, c1086matchScreenedIn, cTV1matchScreenedIn)
matchScreenedIn <- data.frame(insert = c("Primary Insert", "1086.C ", "TV1.C" ), matchScreenedIn)
write.csv(matchScreenedIn, file.path(tableDir, paste0("matchVsMismatchScreenedIn_tier1",".csv")),row.names=FALSE)  

alvacMatchScreenedIn <- read.csv(file.path(tableDir, paste0("primaryRmatchvsMismatch_tier2",".csv")))
c1086matchScreenedIn <- read.csv(file.path(tableDir, paste0("c1086RmatchvsMismatch_tier2",".csv")))
cTV1matchScreenedIn <- read.csv(file.path(tableDir, paste0("cTV1RmatchvsMismatch_tier2",".csv")))
matchScreenedIn <- rbind(alvacMatchScreenedIn, c1086matchScreenedIn, cTV1matchScreenedIn)
matchScreenedIn <- data.frame(insert = c("Primary Insert", "1086.C ", "TV1.C" ), matchScreenedIn)
write.csv(matchScreenedIn, file.path(tableDir, paste0("matchVsMismatchScreenedIn_tier2",".csv")),row.names=FALSE)  

#96ZM651.C + LAI.B  


#screen tier 1 quantitative marks
quantitativeMarks_tier1 <- c(length_tier1, numSequon_tier1, charge_tier1, numCysteines_tier1)
quantitativeMarks_tier1_screened_in <- lapply(quantitativeMarks_tier1, function(x){
  data_mark <- dat_c[, x]
  tab <- table( data_mark)
  #calculate the total of cases that have the mark value that is different from the most frequent mark value
  y <- sum(tab) - max(tab)
  if(y >= tier1.quantitative.cutoff)
    return(TRUE)
  else return(FALSE)
})
write.csv(quantitativeMarks_tier1[unlist(quantitativeMarks_tier1_screened_in)], file.path(tableDir, paste0("varquantitativeMarksScreenedIn_tier1",".csv")),row.names=FALSE) 

#barplot/histogram 
markName = quantitativeMarks_tier1
xLab <- case_when(markName=="length.hypervariable.V1.tier1" ~ "Length of V1",
                  markName=="length.hypervariable.V2.tier1" ~ "Length of V2",
                  markName=="length.hypervariable.V4.tier1" ~ "Length of V4",
                  markName=="length.hypervariable.V5.tier1" ~ "Length of V5",
                  markName=="num.sequons.V1.tier1" ~ "Number of Sequons in V1",
                  markName=="num.sequons.V2.tier1" ~ "Number of Sequons in V2",
                  markName=="num.sequons.V3.tier1" ~ "Number of Sequons in V3",
                  markName=="num.sequons.V4.tier1" ~ "Number of Sequons in V4",
                  markName=="num.sequons.V5.tier1" ~ "Number of Sequons in V5",
                  markName=="num.sequons.CD4bs.Loop.D.tier1" ~ "Number of Sequons in\nCD4bs + Loop D",
                  markName=="charge.V1V2.tier1" ~ "Electrochemical Charge of V1V2",
                  markName=="charge.V3.tier1" ~ "Electrochemical Charge of V3",
                  markName=="charge.V4.tier1" ~ "Electrochemical Charge of V4",
                  markName=="charge.V5.tier1" ~ "Electrochemical Charge of V5",
                  markName == "cysteine.count.V1.tier1" ~ "Cysteine Count in V1",
                  markName == "cysteine.count.V2.tier1" ~ "Cysteine Count in V2",
                  markName == "cysteine.count.V3.tier1" ~ "Cysteine Count in V3",
                  markName == "cysteine.count.V4.tier1" ~ "Cysteine Count in V4",
                  markName == "cysteine.count.V5.tier1" ~ "Cysteine Count in V5")
names(xLab) <- markName
common_theme <- theme_bw()+theme(axis.title.x = element_text(size = 15, margin = margin(t = 10)),
                                 axis.title.y = element_text(size = 15, margin = margin(r = 10)),
                                 axis.text.x = element_text(size = 13, colour = "black"),
                                 axis.text.y = element_text(size = 13, colour = "black"))




p <- list()
for(i in 1:length(markName)){
  plotData <- dat_c[,markName[i]]
  colnames(plotData) <- "mark"
  if(length(unique(plotData$mark)) > 1){
    pace = max(round((max(plotData$mark) - min(plotData$mark))/7,0),1)
    b <- seq(min(plotData$mark), max(plotData$mark), pace)
     p[[i]] <- ggplot(plotData, aes(x = mark)) + geom_bar(fill = "transparent",width = 0.5, color = "black")+
      xlab(xLab[markName[i]])+common_theme+scale_x_continuous(limits = c(min(b)-1, max(b)+1), breaks = b, minor_breaks = NULL)+
      ylab("Number of Primary Endpoints")
    
  }
 if(length(unique(plotData$mark))==1){
   a = unique(plotData$mark)
   p[[i]] <- ggplot(plotData, aes(x = mark)) + geom_bar(fill = "transparent", width = 0.3, color = "black")+
     xlab(xLab[markName[i]])+common_theme+ scale_x_continuous(limits = c(a-1,a+1), breaks = c(a-1, a, a+1), minor_breaks = NULL)+
     ylab("Number of Primary Endpoints")
 }
}

#length
p_length <- ggpubr::ggarrange(p[[1]], p[[2]],p[[3]], p[[4]], ncol=2, nrow=2)
p_num_sequons <- ggpubr::ggarrange(p[[5]], p[[6]],p[[7]], p[[8]], p[[9]], p[[10]], ncol=2, nrow=3)
p_charge <- ggpubr::ggarrange(p[[11]], p[[12]],p[[13]], p[[14]], ncol=2, nrow=2)
p_cysteine <- ggpubr::ggarrange(p[[15]], p[[16]],p[[17]], p[[18]], p[[19]], ncol=2, nrow=3)

ggplot2::ggsave(filename = "length.pdf", plot = p_length, path = figureDir,
                dpi = 320, width = 7.5, height = 7.5, units = "in") 
ggplot2::ggsave(filename = "num_sequons.pdf", plot = p_num_sequons, path = figureDir,
                dpi = 320, width = 7.5, height = 10, units = "in") 
ggplot2::ggsave(filename = "charge.pdf", plot = p_charge, path = figureDir,
                dpi = 320, width = 7.5, height = 7.5, units = "in") 
ggplot2::ggsave(filename = "cysteine.pdf", plot = p_cysteine, path = figureDir,
                dpi = 320, width = 7.5, height = 10, units = "in") 

#screen tier 2 quantitative marks
quantitativeMarks_tier2 <- c(hd_tier2, numCysteines_tier2)
quantitativeMarks_tier2_screened_in <- lapply(quantitativeMarks_tier2, function(x){
  data_mark <- dat_c[, x]
  tab <- table( data_mark)
  #calculate the total of cases that have the mark value that is different from the most frequent mark value
  y <- sum(tab) - max(tab)
  if(y >= tier1.quantitative.cutoff)
    return(TRUE)
  else return(FALSE)
})
write.csv(quantitativeMarks_tier2[unlist(quantitativeMarks_tier2_screened_in)], file.path(tableDir, paste0("varquantitativeMarksScreenedIn_tier2",".csv")),row.names=FALSE) 

markName <- c(grep("hdist", colnames(dat), value=TRUE), "cysteine.count.gp160.tier2")
# axis labels
xLab <- case_when(markName =="hdist.zspace.1086.gp120.tier2" ~ "PC-weighted Hamming\nDistance to C.1086",
                  markName =="hdist.zspace.TV1.gp120.tier2" ~ "PC-weighted Hamming\nDistance to C.TV1",
                  markName=="hdist.zspace.96ZM651.V2.linear.epitope.tier2" ~ "V2 Linear Epitope PC-weighted\nHamming Distance to the Primary Insert",
                  markName=="hdist.zspace.96ZM651.CD4.binding.site.tier2" ~ "CD4 Contact Epitopes PC-weighted\nHamming Distance to the Primary Insert",
                  markName=="hdist.zspace.96ZM651.V5.tier2" ~ "V5 PC-weighted Hamming\nDistance to the Primary Insert",
                  markName=="hdist.zspace.96ZM651.V3.tier2" ~ "V3 PC-weighted Hamming\nDistance to the Primary Insert",
                  markName=="hdist.zspace.96ZM651.tier2" ~ "PC-weighted Hamming\nDistance to the Primary Insert",
                  markName == "cysteine.count.gp160.tier2" ~ "Cysteine Count in gp160")

names(xLab) <- markName

p <- list()
for(i in 1:length(markName)){
  plotData <- dat_c[,markName[i]]
  colnames(plotData) <- "mark"
  if(markName[i] == "cysteine.count.gp160.tier2"){
    p[[i]] <- ggplot(plotData, aes(x = mark)) + geom_bar(fill = "transparent", width=0.5, color = "black")+
      xlab(xLab[markName[i]])+common_theme+scale_x_continuous(breaks = seq(-100, 100, 1), minor_breaks = NULL)+
      ylab("Number of Primary Endpoints")
    
  }else{
    
    p[[i]] <- ggplot(plotData, aes(x = mark)) + geom_histogram(bins = 20, fill = "transparent", color = "black")+
      xlab(xLab[markName[i]])+common_theme+
      ylab("Number of Primary Endpoints")
    
    
  }
  
}


#length
p_hist1 <- ggpubr::ggarrange(p[[1]], p[[2]],p[[3]], p[[4]], ncol=2, nrow=2)
p_hist2 <- ggpubr::ggarrange(p[[5]], p[[6]], p[[7]], ncol=2, nrow=2)
p_other <- ggpubr::ggarrange(p[[8]], ncol=1, nrow=1)

ggplot2::ggsave(filename = "hist1.pdf", plot = p_hist1, path = figureDir,
                dpi = 320, width = 9, height = 7.5, units = "in") 
ggplot2::ggsave(filename = "hist2.pdf", plot = p_hist2, path = figureDir,
                dpi = 320, width = 9, height = 7.5, units = "in") 

ggplot2::ggsave(filename = "other.pdf", plot = p_other, path = figureDir,
                dpi = 320, width = 6, height = 6, units = "in") 


#Table 1
dat_o <- read_csv(file.path(dataDir, datFile))
#exclude all male participants
dat_o <- dat_o %>% filter(., SEX == "F")
tab1 <- tibble(no = character(), vaccine = numeric(), placebo = numeric(), total = numeric())
tab1 <- add_row(.data = tab1, no = "No. of Primary Endpoints", vaccine = sum(dat_o$HIV24[dat_o$TRT01P == "T1"]), 
                placebo = sum(dat_o$HIV24[dat_o$TRT01P == "P2"]), total = sum(dat_o$HIV24))
tab1 <- add_row(.data = tab1, no = "No. of Primary Endpoints with Available First RNA+Sample Env Sequence Data",
                vaccine = sum(dat_o$HIV24[dat_o$TRT01P == "T1" &!is.na(dat_o$hxb2.1.1mer.96ZM651.match.tier2)]), 
                placebo = sum(dat_o$HIV24[dat_o$TRT01P == "P2" &!is.na(dat_o$hxb2.1.1mer.96ZM651.match.tier2)]), 
                total = sum(dat_o$HIV24[!is.na(dat_o$hxb2.1.1mer.96ZM651.match.tier2)]))
write.csv(tab1, file.path(tableDir, "tab1.csv"), row.names = FALSE)


