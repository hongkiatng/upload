rm(list=ls())
.libPaths(c( .libPaths(), "[PATH TO WORKSPACE APPS"))
library(tidyverse)
library(Rlabkey)
library(readxl)
library(data.table)

SGC.pheno.path<-"[INSERT PATH]"

run_name<-"APC-AE-OP"
output.dir.summary<-paste0("[INSERT PATH]/",run_name,"/")
output.dir.pheno<-paste0(output.dir.summary, "pheno/")
output.dir.summary
output.dir.pheno

SGC<-read_excel(SGC.pheno.path,sheet="ICD10")
head(SGC)

RD <- #[LABKEY FUNCTION TO GET RARE DISEASE PARTICIPANTS]
RD.relatives<- 
  RD %>% filter(participant_type %in% "Relative")
dim(RD.relatives)[1]

RD.aff <- #[LABKEY FUNCTION TO GET RARE DISEASE AFFECTED STATUS]

AggV2.participants <- #[LABKEY FUNCTION TO GET GENOTYPED INDIVIDUALS]
head(AggV2.participants)
dim(AggV2.participants)
length(unique(AggV2.participants$participant_id))
length(unique(AggV2.participants$platekey))
table(AggV2.participants$type)
names(AggV2.participants)

AggV2.participants.proc <-
  AggV2.participants %>%
  
  #change encoding of phenotypic sex
  mutate( participant_phenotypic_sex = case_when(
    participant_phenotypic_sex == "Female" ~ "XX",
    participant_phenotypic_sex == "Male" ~ "XY"
  )
  ) %>%
  
  #require phenotypic and inferred ploidy consistency, filter for XX and XY only, select unrelated participants
  filter(participant_phenotypic_sex == illumina_ploidy & (illumina_ploidy == 'XY'|illumina_ploidy == 'XX') & participant_id %in% RD.relatives$participant_id) %>%
  
  #re-code sex as 0 and 1
  mutate( sex = case_when(
    illumina_ploidy == "XY" ~ 0,
    illumina_ploidy == "XX" ~ 1
  )
  )
dim(AggV2.participants.proc)
length(unique(AggV2.participants.proc$participant_id))
table(AggV2.participants.proc$sex)
dim(AggV2.participants.proc)
anc<-c("european","south_asian","african","east_asian","american")
for (a in anc){
  print(a)
  print(sum(AggV2.participants[,paste0("pred_",a,"_ancestries")]>0.8))
  print(sum(AggV2.participants.proc[,paste0("pred_",a,"_ancestries")]>0.8))
}
dim(AggV2.participants.proc)
table(AggV2.participants.proc$sex)
table(AggV2.participants.proc$sex)["0"]
table(AggV2.participants.proc$sex)["1"]

cohort_desc<-paste0("Only rare disease relatives considered: N=",dim(RD.relatives)[1],
                    "\nGenotyped in AggV2: N=", dim(AggV2.participants.proc)[1],
                    "\n",table(AggV2.participants.proc$sex)["0"], " males; ",
                    table(AggV2.participants.proc$sex)["1"], " females")
cohort_desc
write(cohort_desc, paste0(output.dir.summary, run_name, "_cohort_desc.txt"))
write.table(AggV2.participants.proc$participant_id,
            paste0(output.dir.summary, run_name, "_samples_used.txt"),
            row.names = FALSE)

AE <- #[LABKEY FUNCTION TO GET A&E DATA]
dim(AE)
AE<-AE %>% filter(participant_id %in% AggV2.participants.proc$participant_id)
dim(AE)
table(AE$diag_all)
AE.flat<-
  AE %>% separate_longer_delim(diag_all, delim = "|") %>%
  filter(diag_all!='') %>%
  filter( !grepl("^[[:digit:]]", diag_all))
  
dim(AE.flat)
sort(unique(AE.flat$diag_all))

APC<- #[LABKEY FUNCTION TO GET APC DATA]

print(length(unique(APC$participant_id)))
print(length(unique(AggV2.participants.proc$participant_id)))
APC<-APC %>%
  filter(participant_id %in% AggV2.participants.proc$participant_id)
print(length(unique(APC$participant_id)))

APC.flat<-
  APC %>% separate_longer_delim(diag_all, delim = "|") %>%
  filter(diag_all!='')

head(APC.flat)

# COMBINE DATA FROM DIFFERENT SOURCES
COMBINED<-rbind(AE.flat,APC.flat)
dim(AE.flat)
dim(APC.flat)
dim(COMBINED)

male_genotyped<-AggV2.participants.proc %>% filter(sex %in% 0) %>%
  pull(participant_id)
female_genotyped<-AggV2.participants.proc %>% filter(sex %in% 1) %>%
  pull(participant_id)
print(c(length(male_genotyped),length(female_genotyped)))

COMBINED.MALE<-COMBINED %>% filter(participant_id %in% male_genotyped)
COMBINED.FEMALE<-COMBINED %>% filter(participant_id %in% female_genotyped)

COMBINED.ICD10<-gsub("[-+ADXZ*~!/ ]*$","",COMBINED$diag_all)
COMBINED.ICD10.MALE<-gsub("[-+ADXZ*~!/ ]*$","",COMBINED.MALE$diag_all)
COMBINED.ICD10.FEMALE<-gsub("[-+ADXZ*~!/ ]*$","",COMBINED.FEMALE$diag_all)

# GET CASE CONTROL COUNTS
outputlist<-list()
for (sex_setting in c("all","male","female")){
  
  # initialise variables based on sex
  if (sex_setting %in% "all"){
    FRAME<-COMBINED
    FRAME.ICD10<-COMBINED.ICD10
    FULL_PARTICIPANTS<-AggV2.participants.proc$participant_id
  } else if (sex_setting %in% "male"){
    FRAME<-COMBINED.MALE
    FRAME.ICD10<-COMBINED.ICD10.MALE
    FULL_PARTICIPANTS<-male_genotyped
  } else if (sex_setting %in% "female"){
    FRAME<-COMBINED.FEMALE
    FRAME.ICD10<-COMBINED.ICD10.FEMALE
    FULL_PARTICIPANTS<-female_genotyped
  }
  print(c("Setting=",sex_setting))
  print(c("Genotyped=",length(FULL_PARTICIPANTS)))
  print(c("DATA=",dim(FRAME),dim(FRAME.ICD10)))
  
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
      exact.matches<-FRAME.ICD10 %in% exact.code
      print(table(exact.matches))
      
      participant.exact.matches<-unique(FRAME[exact.matches,"participant_id"])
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
      print(c("Expand code=",expansion))
      expand.matches<-FRAME.ICD10 %like% paste0("^",expansion)
      print(table(expand.matches))
      participant.expand.matches<-unique(FRAME[expand.matches,"participant_id"])
      pheno.cases<-unique(c(pheno.cases,participant.expand.matches))
      print(c("Participants",length(participant.expand.matches),
              "Running total:",length(pheno.cases)))
      
      # get breakdown of codes for "expand" matches <- not super efficient
      # 1. first get all codes that expansion matches to
      all.expansion.codes<-c(
        FRAME.ICD10[expand.matches]
      )
      all.expansion.codes.sorted<-sort(unique(na.exclude(all.expansion.codes)))
      all.expansion.codes.sorted.correct<-
        all.expansion.codes.sorted[all.expansion.codes.sorted %like% paste0("^",expansion) ]
      print(all.expansion.codes.sorted.correct)
      #print(all.expansion.codes.sorted.proc)
      
      # 2. iterate through codes to see how many participants match
      for (x.code.count in all.expansion.codes.sorted.correct){
        print(x.code.count)
        x.matches<-FRAME.ICD10 %in% x.code.count
        # record breakdown 
        codes.used<-c(codes.used,x.code.count)
        codes.numbers<-c(codes.numbers, 
                         length(unique(FRAME[x.matches,"participant_id"])))
      }
    }
    
    # define controls
    pheno.controls<-AggV2.participants.proc %>%
      filter((participant_id %in% FULL_PARTICIPANTS) &
               (!participant_id %in% pheno.cases)) %>%
      pull(participant_id)
    
    stopifnot(length(pheno.cases)==length(unique(pheno.cases)))
    stopifnot(length(pheno.controls)==length(unique(pheno.controls)))
    # output data
    print(c(sex_setting,d,length(pheno.cases),length(pheno.controls)))
    print(codes.used)
    codes.numbers.proc<-codes.numbers
    codes.numbers.proc[ codes.numbers.proc<5 ] <- "<5"
    print(codes.numbers)
    print(codes.numbers.proc)
    outputlist<-rbind(outputlist,
                      c(sex_setting,
                        d,
                        length(pheno.cases),
                        length(pheno.controls),
                        paste(codes.used,codes.numbers.proc,sep=':',collapse=';')
                      ))
    write.table(pheno.cases,paste0(output.dir.pheno,d,"_", run_name, ".",sex_setting,".id"),
                row.names = FALSE,col.names = c("ID"))
    #break
  }
}

outputlist
data.out<-as.data.frame(outputlist)
names(data.out)<-c("Sex","SGC_pheno","Cases","Controls","Breakdown")
data.out %>% arrange(as.character(SGC_pheno))

# WRITE CASE CONTROL NUMBERS
for (sex_setting in c("all","male","female")){
  if (sex_setting %in% "all"){
    max_controls<-length(AggV2.participants.proc$participant_id)
  } else if (sex_setting %in% "male"){
    max_controls<-length(male_genotyped)
  } else if (sex_setting %in% "female"){
    max_controls<-length(female_genotyped)
  }
  data.out.sex <- data.out %>% filter(Sex %in% sex_setting) %>%
    select(-Sex)
  data.out.sex<-data.out.sex %>%
    mutate(Controls = ifelse((Cases!=0) & (Cases<5),
                             max_controls-5,
                             Controls),
           Cases = ifelse((Cases!=0) & (Cases<5),"<5",Cases)
    )
  data.out.sex<-apply(data.out.sex,2,as.character)
  write.table(data.out.sex,
              paste0(output.dir.summary,"Cases_",run_name, ".",
                     sex_setting,".txt"),
              row.names = FALSE)
  
}


# do co-occurrence
names(SGC)
all.dis<-unique(SGC$SGC_Name)
seq(length(all.dis))
output.co<-list()
for (sex_setting in c("all","male","female")){
  for (i in seq(length(all.dis))){
    d.i<-all.dis[i]
    #print(c(sex_setting,d.i))
    case_path.i<-paste0(output.dir.pheno, d.i, "_", run_name, ".", sex_setting, ".id")
    case.i<-read.table(case_path.i,header = 1)
    #print(length(case.i$ID))
    for (j in seq(length(all.dis))){
      if (i>=j){
        next
      }
      d.j<-all.dis[j]
      print(c(sex_setting,d.i,d.j))
      case_path.j<-paste0(output.dir.pheno, d.j, "_", run_name, ".", sex_setting, ".id")
      case.j<-read.table(case_path.j,header = 1)
      co.occ<-intersect(case.i$ID,case.j$ID)
      stopifnot(length(co.occ)==length(unique(co.occ)))
      print(c(i,j,length(case.i$ID),length(case.j$ID),length(co.occ)))
      output.co<-rbind(output.co,c(
        s=sex_setting,
        p1=d.i,
        p2=d.j,
        co=length(co.occ)
        ))
    }
  }
  #break
}

# WRITE CO-OCCURRENCE
co.data<-as.data.frame(output.co)
head(co.data)
dim(co.data)
co.data.fil<-
  co.data %>%
  mutate(co = ifelse((co!=0) & (co<5),"<5",co)) %>%
  apply(.,2,as.character) %>% as.data.frame()
head(co.data.fil)
table(co.data.fil$co)
names(table(co.data.fil$co))
co.data.fil.m<-co.data.fil %>% filter(s %in% "male")
co.data.fil.f<-co.data.fil %>% filter(s %in% "female") 
dim(co.data.fil.m)
dim(co.data.fil.f)
write.table(co.data.fil.m, 
            paste0(output.dir.summary,"Co-occ_",run_name,".male.txt"),
            row.names = FALSE
)
write.table(co.data.fil.f, 
            paste0(output.dir.summary,"Co-occ_",run_name,".female.txt"),
            row.names = FALSE
)
head(co.data.fil.m)
head(co.data.fil.f)
co.data %>% filter(co>0)



# testing the regex substitution used above
all.possible.codes<-sort(unique(c(as.matrix(APC[,grep("^diag",names(APC))]))))
all.processed.codes<-gsub("[-+ADXZ*~!/ ]*$","",all.possible.codes)
paste(all.possible.codes,all.processed.codes)[1:2500]
paste(all.possible.codes,all.processed.codes)[2500:5000]
paste(all.possible.codes,all.processed.codes)[5000:7500]
print(unique(all.processed.codes))

