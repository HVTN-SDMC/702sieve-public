datFile <- "HVTN_702_sieve_data_final_no_artifacts_v8.csv"
dat <- read_csv(file.path(dataDir, datFile))
#exclude all male participants and cases with missing sequence
dat <- dat %>% filter(., SEX == "F") %>% filter(., !(HIV24==1&is.na(hxb2.78.1mer.96ZM651.match.tier2)))
vaccineInsertMap <- read.csv(file.path(dataDir, "v702_vaccine_insert_map.csv"))

#remove match/mismatch that have residues in the indicators of residues for tier 1
posIsAA.tier1 <- colnames(dat)[grepl(".is.",colnames(dat)) & grepl("tier1",colnames(dat))& grepl("hxb2",colnames(dat)) &(!grepl("is.sequon.tier1",colnames(dat)))]

posIsPosLetter.tier1 <- plyr::ldply(posIsAA.tier1 , function(x){
  list = strsplit(x, split = "\\.")[[1]]
  return(c(list[2],list[4]))}
)

subExclude <- rep(FALSE, length(posIsAA.tier1))

for(i in 1:length(posIsAA.tier1)){
  pos = posIsPosLetter.tier1$V1[i]
  residue = posIsPosLetter.tier1$V2[i]
  insertMap <- filter(vaccineInsertMap, HXB2.Position==pos)
  if(residue %in% insertMap[1, 4:5]){
    subExclude[i] = TRUE
  }else{
    subExclude[i] = FALSE
  }
}

posToexcludeFromMatch.tier1 <- unique(posIsPosLetter.tier1[subExclude,]$V1)
varToexcludeFromMatch.tier1 <- paste("hxb2.", posToexcludeFromMatch.tier1, ".1mer.96ZM651.match.tier1", sep = "")
dat <- dplyr::select(dat, !all_of(varToexcludeFromMatch.tier1))

# PosIsAAnotToInclude.tier1<- posIsAA.tier1[subExclude]
# dat <- dplyr::select(dat, !all_of(PosIsAAnotToInclude.tier1))

#remove residues that are complementary to other residues
posIsAA.tier1 <- colnames(dat)[grepl(".is.",colnames(dat)) & grepl("tier1",colnames(dat))& grepl("hxb2",colnames(dat)) &(!grepl("is.sequon.tier1",colnames(dat)))]
posIsPosLetter.tier1 <- plyr::ldply(posIsAA.tier1 , function(x){
  list = strsplit(x, split = "\\.")[[1]]
  return(c(list[2],list[4]))}
)
uniquePos <- unique(posIsPosLetter.tier1$V1)
posFreq <- plyr::ldply(uniquePos, function(x){sum(posIsPosLetter.tier1$V1 == x)})
posFreq <- data.frame(HXB2.Position = uniquePos, freq = posFreq$V1)

subExclude <- rep(FALSE, length(posIsAA.tier1))   # TRUE = keep
for(i in 1:length(posIsAA.tier1)){
  pos = posIsPosLetter.tier1$V1[i]
  residue = posIsPosLetter.tier1$V2[i]
  posFreqsub <- filter(posFreq, HXB2.Position == pos)
  insertMap <- filter(vaccineInsertMap, HXB2.Position==pos)
  #single remaining residue: dominating/redundant, so keep
  if(posFreqsub$freq == 1){
    subExclude[i] = FALSE
  }
  #two residues at the position are exactly complementary, keep the first, drop the second
  if(posFreqsub$freq == 2){
    residues <- filter(posIsPosLetter.tier1, V1 == pos)
    if(residue == residues$V2[2]){
      subExclude[i] = TRUE
    }else{
      subExclude[i] = FALSE
    }
    
  }
}
PosIsAAnotToInclude.tier1<- posIsAA.tier1[subExclude]
dat <- dplyr::select(dat, !all_of(PosIsAAnotToInclude.tier1))


#remove vaccine match/mismatch that are in the residue scanning for tier 2
posIsAA.tier2 <- colnames(dat)[grepl(".is.",colnames(dat)) & grepl("tier2",colnames(dat))& grepl("hxb2",colnames(dat))]
posIsPosLetter.tier2 <- plyr::ldply(posIsAA.tier2 , function(x){
  list = strsplit(x, split = "\\.")[[1]]
  return(c(list[2],list[4]))}
)
matchExclude <- rep(FALSE, length(posIsAA.tier2))
for(i in 1:length(posIsAA.tier2)){
  pos = posIsPosLetter.tier2$V1[i]
  residue = posIsPosLetter.tier2$V2[i]
  insertMap <- filter(vaccineInsertMap, HXB2.Position==pos)
  if(residue %in% insertMap[1, 4:5]){
    matchExclude[i] = TRUE # if the residue is vaccine insert residue, do not include the matching vs mismatch vaccine insert indicator at the position
  }else{
    matchExclude[i] = FALSE
  }
}
posToexcludeFromMatch.tier2 <- unique(posIsPosLetter.tier2[!matchExclude,]$V1)
varToexcludeFromMatch.tier2 <- paste("hxb2.", posToexcludeFromMatch.tier2, ".1mer.96ZM651.match.tier2", sep = "")
dat <- dplyr::select(dat, !all_of(varToexcludeFromMatch.tier2))
# PosIsAAnotToInclude.tier2<- posIsAA.tier2[matchExclude]
# dat <- dplyr::select(dat, !all_of(PosIsAAnotToInclude.tier2))

#remove residues that are complementary to other residues in tier 2
posIsAA.tier2 <- colnames(dat)[grepl(".is.",colnames(dat)) & grepl("tier2",colnames(dat))& grepl("hxb2",colnames(dat))]
posIsPosLetter.tier2 <- plyr::ldply(posIsAA.tier2 , function(x){
  list = strsplit(x, split = "\\.")[[1]]
  return(c(list[2],list[4]))}
)
uniquePos <- unique(posIsPosLetter.tier2$V1)
posFreq <- plyr::ldply(uniquePos, function(x){sum(posIsPosLetter.tier2$V1 == x)})
posFreq <- data.frame(HXB2.Position = uniquePos, freq = posFreq$V1)

subExclude <- rep(FALSE, length(posIsAA.tier2))   # TRUE = keep
for(i in 1:length(posIsAA.tier2)){
  pos = posIsPosLetter.tier2$V1[i]
  residue = posIsPosLetter.tier2$V2[i]
  posFreqsub <- filter(posFreq, HXB2.Position == pos)
  #single remaining residue: dominating/redundant, so keep
  if(posFreqsub$freq == 1){
    subExclude[i] = FALSE
  }
  #two residues at the position are exactly complementary, keep the first, drop the second
  if(posFreqsub$freq == 2){
    residues <- filter(posIsPosLetter.tier2, V1 == pos)
    if(residue == residues$V2[2]){
      subExclude[i] = TRUE
    }else{
      subExclude[i] = FALSE
    }
    
  }
}
PosIsAAnotToInclude.tier2<- posIsAA.tier2[subExclude]
dat <- dplyr::select(dat, !all_of(PosIsAAnotToInclude.tier2))






#variable names of different types of marks

alvacMatch_tier1 <-  colnames(dat)[grepl("1mer.96ZM651.match.tier1",colnames(dat))]
alvacMatchNewName_tier1 <- plyr::laply(strsplit(alvacMatch_tier1, split = ".", fixed = TRUE) , function(list){paste0(list[2])})
posIsAA_tier1 <- colnames(dat)[grepl(".is.",colnames(dat)) & grepl("hxb2",colnames(dat)) & grepl("tier1",colnames(dat)) &(!grepl("is.sequon.tier1",colnames(dat)))]
posIsAAnewName_tier1 <- plyr::laply(strsplit(posIsAA_tier1, split = ".", fixed = TRUE) , function(list){paste0(list[2],list[4])})
c1086match_tier1 <- colnames(dat)[grepl("1mer.1086.match.tier1",colnames(dat))]
c1086matchNewName_tier1 <- plyr::laply(strsplit(c1086match_tier1, split = ".", fixed = TRUE) , function(list){paste0(list[2])})
cTV1match_tier1 <- colnames(dat)[grepl("1mer.TV1.match.tier1",colnames(dat))]
cTV1matchNewName_tier1 <- plyr::laply(strsplit(cTV1match_tier1, split = ".", fixed = TRUE) , function(list){paste0(list[2])})

sequon_tier1 <- colnames(dat)[grepl("is.sequon.tier1",colnames(dat))]
sequonNewName_tier1 <- plyr::laply(strsplit(sequon_tier1, split = ".", fixed = TRUE) , function(list){paste0(list[2])})
length_tier1 <- colnames(dat)[grepl("length.hypervariable",colnames(dat))]
numSequon_tier1 <- colnames(dat)[grepl("num.sequons",colnames(dat))]
charge_tier1 <- colnames(dat)[grepl("charge",colnames(dat))]
numCysteines_tier1 <- colnames(dat)[grepl("cysteine",colnames(dat)) & grepl("tier1",colnames(dat))]

#because not every site was scanned, there are still match/mismatch variables to the primary insert screened in
alvacMatch_tier2 <-  colnames(dat)[grepl("1mer.96ZM651.match.tier2",colnames(dat))]
alvacMatchNewName_tier2 <- plyr::laply(strsplit(alvacMatch_tier2, split = ".", fixed = TRUE) , function(list){paste0(list[2])})
c1086match_tier2 <- colnames(dat)[grepl("1mer.1086.match.tier2",colnames(dat))]
c1086matchNewName_tier2 <- plyr::laply(strsplit(c1086match_tier2, split = ".", fixed = TRUE) , function(list){paste0(list[2])})
cTV1match_tier2 <- colnames(dat)[grepl("1mer.TV1.match.tier2",colnames(dat))]
cTV1matchNewName_tier2 <- plyr::laply(strsplit(cTV1match_tier2, split = ".", fixed = TRUE) , function(list){paste0(list[2])})
posIsAA_tier2 <- colnames(dat)[grepl(".is.",colnames(dat)) & grepl("hxb2",colnames(dat)) & grepl("tier2",colnames(dat))]
posIsAAnewName_tier2 <- plyr::laply(strsplit(posIsAA_tier2, split = ".", fixed = TRUE) , function(list){paste0(list[2],list[4])})
hd_tier2 <- colnames(dat)[grepl("hdist",colnames(dat))]
numCysteines_tier2 <- colnames(dat)[grepl("cysteine",colnames(dat)) & grepl("tier2",colnames(dat))]


