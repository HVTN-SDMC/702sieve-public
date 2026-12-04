## Genotypic sieve analysis in the HVTN 702 trial
*R* code implementing data analyses that generated figures and tables in the manuscript

Giorgi, et al., *Genotypic Analysis of HIV Envelope Sequences in the ALVAC/gp120 with MF59 HVTN 702 Preventive Vaccine Efficacy Trial*.

### 1. System requirements and installation guide 

Unless otherwise specified, the software was tested on macOS Sequoia 15.6.1 running *R* version 4.4.3.
R packages required for analyses are listed in the renv.lock file. To restore all the *R* packages specified in the renv.lock file, follow the instructions below:

 * Install required version of *R*.  
 * Clone or download the repository to your local machine and open it as an RStudio project.
 * Install *R* package "renv".  
 * Run renv::restore(). It creates the folder *renv/library/* and installs packages or links recorded in renv.lock file into the project library.
  
### 2. Data access

Requests for access to the study data can be submitted through Yale Open Data Access [YODA] Project site at `http://yoda.yale.edu`. 
The data sharing policy of Johnson & Johnson is available at `https://innovativemedicine.jnj.com/our-innovation/clinical-trials/transparency`. 

### 3. Main programs and *R* files required for each analysis

* `code/0_preScreen/screenMain.R`: performs the minimum variability filter  
* `code/1_westfallYoung/sieveWestfallYoungPermPvals.R`: performs sieve analyses and p-value adjustment
* `code/2_sieveBinary/sieveBinaryMain.R`: summarizes sieve analyses for binary features of Env amino acid sequences
* `code/3_sievePH/VEbyHammingDist.R` and `code/3_sievePH/VEbyOtherQuantMarks.R`: plot sieve analysis results for continuous-valued features of Env amino acid sequences
* `code/4_TMscore/TMscoreWestfallYoungPermPvals.R`: TM score analysis comparing the TM scores of vaccine endpoints to placebo endpoints using linear regressions and p-value adjustment
* `code/4_TMscore/TMscore.R`: plots TM score analysis 
* `code/5_sequencingDepth/sequencingDepth.R`: generates violin and boxplots for sequencing depths and computes p-values for comparing vaccine to placebo
* `code/5_sequencingDepth/intraHostDiversity.R`: compare intra-host viral diversity measurements for single lineage and multiple lineage primary endpoints bewteen vaccine and placebo

### 4. How to run the *R* files

  Each script file should run in less than 10 minutes except for `code/1_westfallYoung/sieveWestfallYoungPermPvals.R` and 
  `code/4_TMscore/TMscoreWestfallYoungPermPvalse.R` which may require several hours to complete.  Outputs are saved
  as either figures (PDF files in the `figures` directory) or tables (CSV files in the `tables` directory). 
  Outputs from `code/4_multiseq/cox_multiseq_hvtn705_sieve_analysis.Rmd` are placed in the same folder as the code.
  
  From the command line, starting in the `code` directory, run the following commands:

    R CMD BATCH 0_preScreen/screenMain.R &
    R CMD BATCH 1_westfallYoung/sieveWestfallYoungPermPvals.R &
    R CMD BATCH 2_sieveBinary/sieveBinaryMain.R &
    R CMD BATCH 3_sievePH/VEbyHammingDist.R &
    R CMD BATCH 3_sievePH/VEbyOtherQuantMarks.R &
    R CMD BATCH 4_TMscore/TMscoreWestfallYoungPermPvalse.R &
    R CMD BATCH 4_TMscore/TMscore.R
    R CMD BATCH 5_sequencingDepth/sequencingDepth.R`
    R CMD BATCH 5_sequencingDepth/intraHostDiversity.R

### 5. Mapping from Code to main figures and tables

#### Figure 3 
 - `code/1_westfallYoung/sieveWestfallYoungPermPvals.R` generates the adjusted p-values in panel A and C
   - `tables/WestfallYoungAdjPvalues_tier1Type5to7.csv` contains the adjusted sieve test p-values 
 - `code/3_sievePH/VEbyOtherQuantMarks.R` generates the plots panel A
   - `figures/702_sievePH_VE_charge_V4_tier1_PP.pdf` contains the Vaccine efficacy (VE) by V4 electrochemical charge.  
 - `code/2_sieveBinary/sieveBinaryMain.R` generates the plots panel C
   - `figures/tier2Type1site_166_277.pdf` contains the Vaccine efficacy (VE) by residue features at site 166 and 277.    
  