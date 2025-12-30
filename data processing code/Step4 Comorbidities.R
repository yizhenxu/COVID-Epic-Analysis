library(tidyverse)
library(lubridate)
library(janitor)
library(knitr)
library(kableExtra)
#install.packages("comorbidity")
library(comorbidity)

# on SAFE
usrinfo = "WIN\\yxu143" # username for ODBC
con = dbConnect(odbc::odbc(), 
                Driver = "SQL Server", 
                Server = "ESMPMDBPR4.win.ad.jhu.edu",
                Database = "COVID_Projection",
                user = usrinfo, 
                Trusted_Connection = "True")  
dbListTables(con)


getdb <- function(this_query){
  rs_odbc = dbSendQuery(con, this_query)
  rs = dbFetch(rs_odbc); dbClearResult(rs_odbc)
  rs %>% as_tibble() %>% clean_names() %>% mutate(osler_id = as.character(osler_id)) %>% return
  #con %>% dbSendQuery(this_query) %>% dbFetch %>% dbClearResult %>% as_tibble() %>% clean_names() %>% mutate(osler_id = as.character(osler_id)) %>% return
}

where_to_save = 'S:/COVID_LDA/data/raw_data_from_projection'


### pull labs from derived_lab_results database and save as RDS locally

x = "raw_comorbidities"
emr = getdb('SELECT osler_id, icd10list, last_date, first_date FROM derived_emr_diagnosis_info WHERE OSLER_ID IN (SELECT OSLER_ID FROM curated_IPEvents)')
outfile = paste0(where_to_save, "/",x,".rds")
saveRDS(emr, outfile)

### close db connection

dbDisconnect(con)
rm(con)

if(0){
  ### create new dir for cleaned data indexed by date
  to_dir = paste0("S:/COVID_LDA/data/data", Sys.Date()) 
  dir.create(to_dir, showWarnings = FALSE)
}

to_dir = "S:/COVID_LDA/data/data2021-09-13"

##################start######################

where_to_save = 'S:/COVID_LDA/data/raw_data_from_projection'

### load raw data pulled from projection

emr = readRDS(paste0(where_to_save, "/","raw_comorbidities",".rds"))
admit_dates =  readRDS(paste0(where_to_save, "/",'admit_dates',".rds")) 

# Limit diagnoses to those that are recorded as having an onset within 2 days of admission
emr = emr %>% as_tibble() %>% left_join(admit_dates)  %>%
  mutate(diagnosis_date = case_when(!is.na(last_date)~ as.Date(last_date),
                                    !is.na(first_date) ~ as.Date(first_date))) %>%
  mutate(time_from_diagnosis = as.numeric(difftime(admit_time, diagnosis_date, units = 'days'))) %>%
  filter(time_from_diagnosis >= -2) %>%
  select(osler_id, icd10list) %>% arrange(osler_id)

#Create a long list of ICD-10 codes
icd10_splits = str_split(emr$icd10list, ",")
ncodes = sapply(icd10_splits , length)
icd10_codes = data.frame(osler_id = rep(emr$osler_id, ncodes), icd10list = unlist(icd10_splits)) %>%
  filter(icd10list != "") %>%
  distinct() %>%
  arrange(osler_id, icd10list) %>%
  as_tibble() %>%
  mutate_if(is.factor, as.character)

#Identify other comorbidities that aren't in other indices
comorbidities_from_icd10 =
  icd10_codes %>%
  mutate(code_number = as.numeric(substr(icd10list, 2, 3))) %>%
  mutate(asthma = grepl("^J45", icd10list),
         copd = grepl("^J44", icd10list),
         chronic_pulm_disease = grepl("^I27.8|^I27.9|^J40|^J41|^J42|^J43|^J44|^J45|^J46|^J47|^J60|^J61|^J62|^J63|^J64|^J65|^J66|^J67|^J68.4|^J70.1|^J70.3|^J81.1|^J82|^J84|^J98.4", icd10list),
         htn = grepl("^I10|^I11|^I12|^I13|^I15", icd10list),
         diab_typeI = grepl("^E10", icd10list),
         diab_typeII = grepl("^E11", icd10list),
         diab_any = grepl("^E08|^E09|^E10|^E11|^E13|^E14", icd10list),
         cardiovasc = grepl("^I25|^I48|^I49|^I50|^I63|^I65|^I67|^I70|^I71|^I72|^I73|^I74|^I75|^I76|^I77|^I78|^I79", icd10list),
         malig = (grepl("^C|^R85|^R87", icd10list)) | (grepl("^D", icd10list) & code_number < 50),
         immunosuppressed = grepl("^D80|^D81|^D82|^D83|^D84|^D86|^D89|^D89.9|^Z92.25", icd10list),
         hiv = grepl("^B20|^B22|^B24", icd10list),
         dialysis = grepl("^Z99.2", icd10list),
         pregnancy = grepl("^Z34", icd10list),
         ckd = grepl("N18", icd10list),
         esrd = grepl("N18.6", icd10list),
         transplant = grepl("Z94", icd10list),
         liver_disease = grepl("^K70|^K71|^K72|^K73|^K74|^K75|^K76|^K77|^B18|^I85|^I86.4|^Z94.4", icd10list)) %>%
  select(-code_number, -icd10list) %>%
  group_by(osler_id) %>% 
  summarise_all(~ifelse(sum(.) >= 1, 1, 0)) %>%
  arrange(osler_id) %>%
  ungroup()
## Warning: Problem with `mutate()` input `code_number`.
## i NAs introduced by coercion
## i Input `code_number` is `as.numeric(substr(icd10list, 2, 3))`.
## Warning in mask$eval_all_mutate(dots[[i]]): NAs introduced by coercion
### charlson & elixhauser
#elixhauser index
elixhauser10 =
  comorbidity(x = icd10_codes, id = "osler_id", code = "icd10list", score = "elixhauser", icd = "icd10", assign0 = TRUE) %>%
  rename(`Congestive heart failure` = chf,
         `Cardiac arrhythmias` = carit,
         `Valvular disease` = valv,
         `Pulmonary circulation disorders` = pcd,
         `Peripheral vascular disorders` = pvd,
         `Hypertension (uncomplicated)` = hypunc,
         `Hypertension (complicated)` = hypc,
         `Paralysis`= para,
         `Other neurologic disorders` = ond,
         `Chronic pulmonary disease` = cpd,
         `Diabetes (Uncomplicated)` = diabunc,
         `Diabetes (Complicated)` = diabc,
         `Hypothyroidism` = hypothy,
         `Renal failure` = rf,
         `Liver disease elix` = ld,
         `Peptic ulcer disease (excluding bleeding)` = pud,
         `AIDS/HIV infection` = aids,
         `Lymphoma` = lymph,
         `Metastatic cancer` = metacanc,
         `Solid tumor without metastasis` = solidtum,
         `Rheumatoid arthritis/collagen vascular diseases` = rheumd,
         `Coagulopathy` = coag,
         `Obesity` = obes,
         `Weight loss` = wloss,
         `Fluid and electrolyte disorders` = fed,
         `Blood loss anemia` = blane,
         `Deficiency anemia` = dane,
         `Alcohol abuse` = alcohol,
         `Drug use` = drug,
         `Psychoses` = psycho,
         `Depression` = depre,
         elix_score_non_weighted = score,
         elix_index_non_weighted = index) 


#charlson index
charlson10 = comorbidity(x = icd10_codes, id = "osler_id", code = "icd10list", score = "charlson",
                          icd = "icd10", assign0 = TRUE) %>% 
  rename(`Acute myocardial infarction` = ami,
         `Congestive heart failure c` = chf,
         `Peripheral vascular disease` = pvd,
         `Cerebrovascular disease` = cevd,
         `Dementia` = dementia,
         `COPD` = copd,
         `Rheumatoid disease` = rheumd,
         `Peptic ulcer disease` = pud,
         `Mild liver disease` = mld,
         `Diabetes without complications` = diab,
         `Diabetes with complications` = diabwc,
         `Hemiplegia or Paraplegia` = hp,
         `Cancer` = canc,
         `Moderate or severe liver disease` = msld,
         `Metastatic solid tumor` = metacanc,
         `AIDS/HIV` = aids,
         charlson_score_non_weighted = score,
         charlson_index_non_weighted = index,
         charlson_score_weighted = wscore,
         charlson_index_weighted = windex)

comorbidities = comorbidities_from_icd10 %>% left_join(elixhauser10) %>% left_join(charlson10) %>% clean_names() %>% 
  mutate(immunosuppressed_or_transplant = if_else(immunosuppressed == 1 | transplant == 1,1,0))

comorbidities %>% saveRDS(paste0(to_dir,'/comorbidities.rds'))


gc()
