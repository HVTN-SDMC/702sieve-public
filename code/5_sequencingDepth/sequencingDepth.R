rm(list=ls(all=TRUE))
here::i_am("README.md")
repoDir <- here::here()
dataDir <- file.path(repoDir, "adata")
figureDir <- file.path(repoDir, "figures")

source(file.path(repoDir, "code/5_sequencingDepth/utils.R"))
source(file.path(repoDir, "code/common.R"))

library(scales)
library(ggpubr)
library(tidyverse)
library(MASS)
library(plyr)
library(haven)


riskScore <- read_csv(file.path(repoDir, "adata", "riskScore_F_all.csv"))
adsl <- read_csv(file.path(repoDir, "adata", "adsl.csv"))
adsl <- left_join(adsl, riskScore[, c("USUBJID", "RSCORE", "RSCORCAT")], by = "USUBJID")
dat <- left_join(dat, dplyr::select(adsl, all_of(c("SUBJID", "AGE", "RSCORE", "RSCORCAT"))), by = "SUBJID")


################################################################################################
#exclude all male participants
dat <- dat %>% filter(., SEX == "F") 
################################################################################################
dat0 <- dat %>%
  filter(HIV24 == 1)%>%
  dplyr::select(all_of(c("SUBJID", "TRT01P","depth.aa", "depth.nt", "AGE", "BMIBL", "RSCORE"))) %>%
  mutate(tx = as.numeric(TRT01P =="T1"))

dat0$armdesc <- ifelse(dat0$tx ==1, "Vaccine", "Placebo")
dat0$armdesc <- factor(dat0$armdesc, levels = c("Vaccine", "Placebo"))
dat0$age <- dat0$AGE
dat0$bmi <- dat0$BMIBL
dat0$riskscore <- dat0$RSCORE
#sequence depth 
dat1 <- filter(dat0, !is.na(depth.aa))
W = dplyr::select(dat1, all_of(c("age", "bmi", "riskscore")))
W$bmi <- (W$bmi - mean(W$bmi, na.rm = TRUE))/sd(W$bmi)
W$age <- (W$age - mean(W$age, na.rm = TRUE))/sd(W$age)
W$riskscore <- (W$riskscore - mean(W$riskscore, na.rm = TRUE))/sd(W$riskscore)


dat.pm <- data.frame("depth.aa" = dat1$depth.aa, "tx" = dat1$tx, "age" = W$age, "bmi" = W$bmi, "riskscore" = W$riskscore)
p.seq.depth.aa.pm <- qlm.permuTest(formula = as.formula("depth.aa ~ tx + age + bmi + riskscore"),
                                  data = dat.pm)$P

mean(dat.pm$depth.aa[dat.pm$tx==1], na.rm = TRUE)
mean(dat.pm$depth.aa[dat.pm$tx==0], na.rm = TRUE)


n_vc <- sum(!is.na(dat0$depth.aa[dat0$armdesc == "Vaccine"]))
n_pl <- sum(!is.na(dat0$depth.aa[dat0$armdesc == "Placebo"]))
set.seed(1)
p <- ggplot() +
  geom_violin(aes(x = armdesc, y = depth.aa), data = dat1) + 
  geom_boxplot(aes(x = armdesc, y = depth.aa), width = 0.2, data = dat1)+
  geom_jitter(aes(x = armdesc, y = depth.aa),width = 0.2, data = dat1)+
  theme_bw()+
  ylab("Amino Acid Sequencing Depth") + 
  xlab("")+
  scale_y_continuous(breaks = seq(0, 1200, 200), limits = c(0, 1400), labels = seq(0, 1200, 200))+
  geom_segment(aes(x = 2, xend = 2, y = 1280, yend = 1300))+
  geom_segment(aes(x = 1, xend = 1, y = 1280, yend = 1300))+
  geom_segment(aes(x = 1, xend = 2, y = 1300, yend = 1300))+
  annotate (geom = "text", x = 1.5, y = 1340, label = paste0("P", 
                                                    format.p(p.seq.depth.aa.pm)), size = 6)+
  annotate (geom = "text", x = 1, y = 1240, label = paste0("n = ", n_vc), size = 6)+
  annotate (geom = "text", x = 2, y = 1240, label = paste0("n = ", n_pl), size = 6)+
  theme(legend.title = element_blank(),
        plot.margin = unit(c(0.5,0.5,0.5,0.5), "cm"),
        legend.position = c(0.8, 0.95),
        legend.direction = "horizontal",
        legend.text = element_text (size = 16),
        title = element_text(size = 14),
        axis.title.x =  element_text (size = 20),
        axis.title.y =  element_text (size = 20, vjust = +2),
        axis.text.x =  element_text (size = 20),
        axis.text.y =  element_text (size = 20))

ggsave(file.path(figureDir, "AASeqdepthbyTreatment.pdf"), 
       plot = p, height = 7, width = 7)

################
#nt
dat1 <- filter(dat0, !is.na(depth.nt))
W = dplyr::select(dat1, all_of(c("age", "bmi", "riskscore")))
W$bmi <- (W$bmi - mean(W$bmi, na.rm = TRUE))/sd(W$bmi)
W$age <- (W$age - mean(W$age, na.rm = TRUE))/sd(W$age)
W$riskscore <- (W$riskscore - mean(W$riskscore, na.rm = TRUE))/sd(W$riskscore)


dat.pm <- data.frame("depth.nt" = dat1$depth.nt, "tx" = dat1$tx, "age" = W$age, "bmi" = W$bmi, "riskscore" = W$riskscore)
p.seq.depth.nt.pm <- qlm.permuTest(formula = as.formula("depth.nt ~ tx + age + bmi + riskscore"),
                                  data = dat.pm)$P
n_vc <- sum(!is.na(dat0$depth.nt[dat0$armdesc == "Vaccine"]))
n_pl <- sum(!is.na(dat0$depth.nt[dat0$armdesc == "Placebo"]))
set.seed(1)
p <- ggplot() +
  geom_violin(aes(x = armdesc, y = depth.nt), data = dat1) + 
  geom_boxplot(aes(x = armdesc, y = depth.nt), width = 0.2, data = dat1)+
  geom_jitter(aes(x = armdesc, y = depth.nt),width = 0.2, data = dat1)+
  theme_bw()+
  ylab("Nucleotide Sequencing Depth") + 
  xlab("")+
  scale_y_continuous(breaks = seq(0, 1400, 200), limits = c(0, 1700), labels = seq(0, 1400, 200))+
  geom_segment(aes(x = 2, xend = 2, y = 1580, yend = 1600))+
  geom_segment(aes(x = 1, xend = 1, y = 1580, yend = 1600))+
  geom_segment(aes(x = 1, xend = 2, y = 1600, yend = 1600))+
  annotate (geom = "text", x = 1.5, y = 1670, label = paste0("P", 
                                                             format.p(p.seq.depth.nt.pm)), size = 6)+
  annotate (geom = "text", x = 1, y = 1540, label = paste0("n = ", n_vc), size = 6)+
  annotate (geom = "text", x = 2, y = 1540, label = paste0("n = ", n_pl), size = 6)+
  theme(legend.title = element_blank(),
        plot.margin = unit(c(0.5,0.5,0.5,0.5), "cm"),
        legend.position = c(0.8, 0.95),
        legend.direction = "horizontal",
        legend.text = element_text (size = 16),
        title = element_text(size = 14),
        axis.title.x =  element_text (size = 20),
        axis.title.y =  element_text (size = 20, vjust = +2),
        axis.text.x =  element_text (size = 20),
        axis.text.y =  element_text (size = 20))


ggsave(file.path(figureDir, "NTSeqdepthbyTreatment.pdf"), 
       plot = p, height = 7, width = 7)


