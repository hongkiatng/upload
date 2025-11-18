# This code provides an example on how to generate the case/control file in a format accepted
# by our upload portal. 

# The code works on a data.frame called "APC" containing the following columns 
# participant_id <- self-explanatory
# diag01, diag02 ... diag20 <- diagnoses, for example ICD-10 codes
# In the following code we simulate data in the correct format but you can amend this code
# by loading in your data and replacing the variable names with column names from your data as necessary):

# PLEASE NOTE:  this code assumes ICD codes are cleaned and have had the dots (.) removed, which
#               is how UK Biobank and Genomics England data is prepared
#               the code uses %like% to match our EXPAND codes, which is a regex matcher 
#               and will NOT work properly with dots, which expand to any character in regex matching
#               If your data has ICD codes with dots, a different match function will need to be used

rm(list=ls())
library(readxl)
library(tidyverse)
library(data.table)

#Load in relevant phenotype mapping sheet (example ICD-10)
SGC<-read_excel("SGC_Phenotype_Mapping.xlsx",sheet='ICD9')

# Simulate data in the correct format (so not needed when running on your data)
APC<-data.frame(
  participant_id = sort(sample(seq(500),500,replace = TRUE)),
  diag01=sample( c(gsub(".","",SGC$Code,fixed=TRUE),rep(NA,1000)), 500),
  diag02=sample( c(gsub(".","",SGC$Code,fixed=TRUE),rep(NA,1000)), 500),
  diag20=sample( c(gsub(".","",SGC$Code,fixed=TRUE),rep(NA,1000)), 500)
)

APC
SGC

names(APC)[ grep("^diag", names(APC)) ] # Important to ensure correct columns are being picked
APC.ICD9<-APC[,grep("^diag", names(APC))] 

outputlist<-list()
for (d in unique(SGC$SGC_Name)){
  print(c("Pheno=",d))
  SGC.d <- SGC %>% filter(SGC_Name %in% d) # %in% rather than ==, which has unusual behavior with NA
  SGC.d.exact <- SGC.d %>% filter(Extraction %in% "EXACT") %>% pull(Code)
  SGC.d.expand <-  SGC.d %>% filter(Extraction %in% "EXPAND") %>% pull(Code)
  SGC.d.exact.formatted <- gsub(".","",SGC.d.exact,fixed=TRUE)
  SGC.d.expand.formatted <- gsub(".","",SGC.d.expand,fixed=TRUE)
  #print(SGC.d.exact.formatted)
  #print(SGC.d.expand.formatted)

  # initialise variables to be saved
  pheno.cases<-c()
  codes.used<-c()
  codes.numbers<-c()
  
  # get exact matches
  for (exact.code in SGC.d.exact.formatted){
    print(c("Exact code=",exact.code))
    exact.matches<-
      apply(APC.ICD9, 1,
            function(c) any(c %in% exact.code))
    print(table(exact.matches))
    participant.exact.matches<-unique(APC[exact.matches,"participant_id"])
    print(c("Participants:",length(participant.exact.matches)))
    pheno.cases<-unique(c(pheno.cases,participant.exact.matches))
    print(c("Running total:", length(pheno.cases)))
    
    # record code breakdown of exact matches
    if (length(participant.exact.matches)>0){
      codes.used<-c(codes.used, exact.code)
      codes.numbers<-c(codes.numbers, length(participant.exact.matches))
    }
  }
  
  # get expand matches
  for (expansion in SGC.d.expand.formatted){
    print(expansion)
    expand.matches<-
      apply(APC.ICD9, 1,
            function(c) any(c %like% paste0("^",expansion) ))
    print(table(expand.matches))
    participant.expand.matches<-unique(APC[expand.matches,"participant_id"])
    print(c("Participants",length(participant.expand.matches)))
    pheno.cases<-unique(c(pheno.cases,participant.expand.matches))
    print(c("Running total:",length(pheno.cases)))
    
    # get breakdown of codes for "expand" matches <- not super efficient
    # 1. first get all codes that expansion matches to
    all.expansion.codes<-c(as.matrix(
      APC.ICD9[expand.matches,]
    ))
    all.expansion.codes.sorted<-sort(unique(na.exclude(all.expansion.codes)))
    all.expansion.codes.sorted.correct<-
      all.expansion.codes.sorted[all.expansion.codes.sorted %like% paste0("^",expansion) ]
    
    print(all.expansion.codes.sorted.correct)
    
    # 2. iterate through codes to see how many participants match
    for (x.code.count in all.expansion.codes.sorted.correct){
      print(x.code.count)
      x.matches<-
        apply(APC.ICD9, 1,
              function(c) any(c %in% x.code.count))
      # record breakdown
      codes.used<-c(codes.used,x.code.count)
      codes.numbers<-c(codes.numbers, 
                       length(unique(APC[x.matches,"participant_id"])))
    }
  }
  
  # define controls: here we use everyone in the data not matching the phenotype
  # (this may be different in your cohort)
  all_participants<-unique(APC$participant_id)
  pheno.controls<-all_participants[!all_participants %in% pheno.cases]
  
  # add data to output
  print(c(d,length(pheno.cases),length(pheno.controls)))
  print(codes.used)
  print(codes.numbers)
  outputlist<-rbind(outputlist,
                    c(d,
                      length(pheno.cases),
                      length(pheno.controls),
                      paste(codes.used,codes.numbers,sep=':',collapse=';')
                      ))
}

outputlist
data.out <- as.data.frame(outputlist)
names(data.out) <- c("SGC_pheno","Cases","Controls","Breakdown")
data.out <- apply(data.out,2,as.character)
write.table(data.out, "ICD9_results.txt")
