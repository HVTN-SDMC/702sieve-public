

#data summary
data.summary <- function(markData){

  fit.data.cases <- subset(markData,eventInd==1)
  
  table.cases <- table(fit.data.cases$nmark, fit.data.cases$tx)
  #the order is 0-1 for mark and 0-1 for armLabel
  #number of cases per person-years
  vaccinePersonYears <- sum(markData$eventTime[markData$tx==1])/365.25
  placeboPersonYears <- sum(markData$eventTime[markData$tx==0])/365.25
  
  vaccineIncRate <- round(table.cases[,"1"]/vaccinePersonYears*100,1)
  placeboIncRate <- round(table.cases[,"0"]/placeboPersonYears*100,1)
  
  vaccineCases <- table.cases[,"1"]
  placeboCases <- table.cases[,"0"]
  
  return(list(vaccineCases = vaccineCases, placeboCases = placeboCases, 
              vaccineIncRate = vaccineIncRate, 
              placeboIncRate = placeboIncRate))
}

#Format VE estimate or the CI of VE to show percentages with one digit after zero
format.VE <- function(VE){

  if(as.numeric(VE) < (-10)){return("-Inf")}
  else{
    return(as.character(format(round(as.numeric(VE)*100,1),nsmall=1)))
  }}

#' Convert a p-value to a string and if it is less than 0.001, return '<0.001'
#' @param p An p-value
#' @example paste.p(0.1)
format.p <- function(p){if(as.numeric(p)<0.001){return("< 0.001")}else{return(as.character(format(as.numeric(p),digits=2)))}}

#' locate the position of a pattern in a vector of string
loc <- function(stringVec, pattern){
  seq = 1:length(stringVec)
  return(seq[stringVec %in% pattern])
}



           
format.p0 <- function(p, ndigits=2){
  pp <- NULL
  for(i in 1:length(p)){
    if(is.na(p[i])){
      pp[i] <- "--"
    }else{
      if(p[i]<0.001){pp[i] <- " < 0.001"}
      else if (p[i]==1){pp[i] <- "1"}
      else{pp[i] <-as.character(format(as.numeric(p[i]),digits=ndigits,nsmall=ndigits))
      if(pp[i] == "1.00"){pp[i]="1"}
      }
    }
  }
  return (pp)
}
format.p2 <- function(p, ndigits=2){
  pp <- NULL
  for(i in 1:length(p)){
    if(is.na(p[i])){
      pp[i] <- "--"
    }else{
      if(p[i]<0.001){pp[i] <- " < 0.001"}
      else if (p[i]==1){pp[i] <- "= 1"}
      else{pp[i] <-paste0(" = ",as.character(format(as.numeric(p[i]),digits=ndigits,nsmall=ndigits)))
           if(pp[i]== " = 1.00") {pp[i]= " = 1"}}
    }
  }
  return (pp)
}

forestplotBinary <- function(forestTable, fileName, outputDir, width = 11, height1 = 0.25, height2 = 1){
  header.plot <- c("HXB2\nPosition", "Seq\nFeature", "No. of Cases (V vs. P)\n(Incidence per 100 PYRs)", "VE(%)(95% CI)", "Two-sided\nP-value", "P-value", "FWER\nP-value","Q-value")
  p <- forestWrap ( forestTable, c(5,6,7), header.plot, xlim = c(-30, 100), 
                    x_ticks_at = c(-20, 0, 20, 40, 60, 80), xlab = "VE (%) (95% CI)", 
                    ci_cols = rep(c("black","royalblue", "darkred"),dim(forestTable)[1]/3),
                    nrows_underline = NULL,
                    insertHeaderText = "Two-sided Differential VE",
                    insertHeaderTextCol = c(7:9))
  
  ggplot2::ggsave(filename = fileName, 
                  plot = p, 
                  path = outputDir,
                  dpi = 320,
                  width = width, height = height1*(length(forestTable$mean)+height2),units = "in")  
}

forestplotBinary.wo.adjP <- function(forestTable, fileName, outputDir, width = 9, height1 = 0.25, height2 = 1){
  header.plot <- c("HXB2\nPosition", "Seq\nFeature", "No. of Cases (V vs. P)\n(Incidence per 100 PYRs)", "VE(%)(95% CI)", "Two-sided\nP-value", "Differential VE\nP-value")
  p <- forestWrap ( forestTable, c(5,6,7), header.plot, xlim = c(-30, 100), 
                    x_ticks_at = c(-20, 0, 20, 40, 60, 80), xlab = "VE (%) (95% CI)", 
                    ci_cols = rep(c("black","royalblue", "darkred"),dim(forestTable)[1]/3),
                    nrows_underline = NULL,
                    insertHeaderText = NULL,
                    insertHeaderTextCol = NULL)
  
  ggplot2::ggsave(filename = fileName, 
                  plot = p, 
                  path = outputDir,
                  dpi = 320,
                  width = width, height = height1*(length(forestTable$mean)+height2),units = "in")  
}


# Lunn and McNeil (1995, Biometrics)
# this implementation assumes 2 failure types in addition to censoring
# the 2-sided test of {H0: VE against failure type 0 = VE against failure type 1} is evaluated using the
# the 2-sided interaction p-value for the term 'dbltreatment:dbldelta'

# INPUT:
# flrtime- right-censored failure time
# flrstatus- indicator of observed infection (1=yes, 0=no)
# flrtype- indicator of failure type (positive integers; cencode=0; no NAs)
# for censorings, flrtype can be either NA or the value of one of the two failure types (in the duplicated
# data-set, there will be two entries for each censoring, one for each failure type)
# Vx- Vaccination status (0=placebo, 1=vaccine)

library(survival)

lunnMcneilTest <- function(flrtime,flrstatus,flrtype,Vx) {
  flrtype <- ifelse(is.na(flrtype), flrtype, ifelse(flrtype>0, flrtype-1, NA))
  # flrtype = 0 or 1
  # Evaluate  H0: VE(type 0) = VE(type 1) via the Lunn and McNeil (1995, Biometrics) trick:
  currdelta <- flrstatus
  dblfutime <- c(flrtime,flrtime)
  dblfustat <- c(currdelta,rep(0,length(currdelta)))
  dbltreatment <- c(Vx,Vx)
  #firstdelta <- ifelse(currdelta==0 | (!is.na(flrtype) & flrtype==0),1,0)
  firstdelta <- ifelse(is.na(flrtype), 0, flrtype)
  seconddelta <- 1 - firstdelta
  dbldelta <- c(firstdelta,seconddelta)
  
  fit <- coxph(Surv(dblfutime,dblfustat) ~ dbltreatment*dbldelta)
  return(summary(fit))
}

# stratified Lunn and McNeil test
lunnMcneilTestS <- function(flrtime,flrstatus,flrtype,Vx,stratVar) {
  #browser()
  flrtype <- ifelse(is.na(flrtype), flrtype, ifelse(flrtype>0, flrtype-1, NA))
  # flrtype = 0 or 1
  # Evaluate  H0: VE(type 0) = VE(type 1) via the Lunn and McNeil (1995, Biometrics) trick:
  currdelta <- flrstatus
  dblfutime <- c(flrtime,flrtime)
  dblfustat <- c(currdelta,rep(0,length(currdelta)))
  dbltreatment <- c(Vx,Vx)
  dblStratVar <- rep(stratVar, 2)
  #firstdelta <- ifelse(currdelta==0 | (!is.na(flrtype) & flrtype==0),1,0)
  firstdelta <- ifelse(is.na(flrtype), 0, flrtype)
  seconddelta <- 1 - firstdelta
  dbldelta <- c(firstdelta,seconddelta)
  
  fit <- coxph(Surv(dblfutime,dblfustat) ~ dbltreatment*dbldelta + strata(dblStratVar))
  return(summary(fit))
}

lunnMcneilTest3gt <- function(ftime, fstatus, ftype, vaccine, stratVar=NULL, stratified=FALSE){
  # x is a scalar (one of 0,1,2); r is a scalar (one of 1,2)
  f <- function(x, r){
    s <- 0:2
    idx <- which(s==x)
    return(s[-idx][r])
  }
  
  # the '...M' variables denote the multiplicated data-set
  ftimeM <- rep(ftime, 3)
  fstatusM <- c(fstatus, rep(0,2*length(fstatus)))
  ftype <- ifelse(is.na(ftype), 0, ftype)
  ftypeM <- c(ftype, sapply(ftype, f, r=1), sapply(ftype, f, r=2))
  vaccineM <- rep(vaccine, 3)
  
  if (stratified){
    stratVarM <- rep(stratVar, 3)
    fit <- coxph(Surv(ftimeM, fstatusM) ~ vaccineM * ftypeM + strata(stratVarM))
  } else {
    fit <- coxph(Surv(ftimeM, fstatusM) ~ vaccineM*ftypeM)  
  }
  
  return(summary(fit))
}