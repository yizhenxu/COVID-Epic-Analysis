################################################################################################
### Labs data
### osler_id: ID
### time: specimen taken time (may be specimen received time for some entries, contain missingness)
### lab_name: lab name, manually created for some (code line 152)
### base_name: component base name, from the database
### unit: measurement unit
### value: lab measurement value
### lab_location: location where lab was done
### out_of_range: takes value in {Above, Below, Observed}, i.e. "Above" indicates true value > the value entry
################################################################################################
library(tidyverse)
library(DBI)
library(odbc)
library(janitor)#clean_names()
#sort(unique(odbcListDrivers()[[1]]))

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
  con %>% dbSendQuery(this_query) %>% dbFetch%>% as_tibble() %>% clean_names() %>% mutate(osler_id = as.character(osler_id)) %>% return
  #dbClearResult()
}


where_to_save = 'S:/COVID_LDA/data/raw_data_from_projection'


### pull labs from derived_lab_results database and save as RDS locally

x = "derived_lab_results"
labs_of_interest = getdb('SELECT osler_id, component_name, component_base_name, reference_unit, ord_num_value, ord_value, specimen_taken_time, specimen_recv_time, ref_normal_vals,reference_low,reference_high, proc_id,proc_code,component_id,loinc_code,
                            result_time, lab_status, resulting_lab, result_flag FROM derived_lab_results WHERE OSLER_ID IN (SELECT OSLER_ID FROM curated_IPEvents)')
outfile = paste0(where_to_save, "/",x,".rds")
saveRDS(labs_of_interest, outfile)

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

### load saved RDS

labs_of_interest =  readRDS( outfile )

# WBC
wbc <- 'wbc'

# Absolute lymphocyte count 
lymph <- c('lymphoabs', 'lymphabsman')

#hemoglobin
hemoglobin <- 'hgb'

# Platelet count 
platelet_count <- 'plt'

#albumin
albumin <- 'albumin'

# AST
ast <- 'ast'

# bilirubin
### ASK ABOUT THIS (direct vs total vs indirect)
bilirubin <- 'bilitot'

# CK
ck <- 'ck'

#pro-bnp
pro_bnp <- 'probnp'

#procalcitonin
procalcitonin <- 'pct'

#hba1c 
hba1c <- 'hgba1c'

# EKG QTc
### not sure on this
ekg_qtc <- 'qtccal'

# D-dimer 
d_dimer <- 'ddimer'

# fibrinogen 
fibrinogen <- 'fibrinogen'
# CRP 
crp <- 'crp'

# LDH 
ldh <- 'ldh'

# ESR 
esr <- 'sedrate'

# Ferritin 
ferritin <- 'ferritin'
# IL-6 
il6 <- c('il6', 'interl6')
# ALT 
alt <- 'alt'

# Creatinine 
creatinine <- 'creatinine'

### GFR african american
gfraa <- 'gfraa'

### GFR non african-american
gfrna <- 'gfrna'

# Troponin I  & T
troponini <- 'troponini'
troponint <- 'troponint'

# Arterial pH 
arterial_ph <- 'phart'

# PaO2 (not for graphing) 
pao2 <- 'po2art'

# Physiologic variables to potentially graph 
# 
# PaO2/FIO2 (for patients on mechanical ventilation) 
paos_fio2_ratio <- "pao2fio2"

lab_base_names <- c(albumin, ast, alt, arterial_ph,
                    bilirubin, ck, creatinine, gfraa, gfrna, crp,
                    d_dimer, ekg_qtc, esr,ferritin,
                    fibrinogen, hba1c, hemoglobin,
                    il6, ldh, lymph, pao2, paos_fio2_ratio, platelet_count, 
                    pro_bnp, procalcitonin, troponini, troponint, wbc)

labs_of_interest <-
  labs_of_interest %>% mutate(base_name = tolower(component_base_name)) %>%
  filter(base_name %in% lab_base_names) %>%
  mutate(lab_name = case_when(base_name %in% albumin ~ 'Albumin',
                              base_name %in% ast ~ 'AST',
                              base_name %in% alt ~ "ALT",
                              base_name %in% arterial_ph ~ "Arterial pH",
                              base_name %in% bilirubin ~ "Bilirubin",
                              base_name %in% ck ~ "CK",
                              base_name %in% creatinine ~ "Creatinine",
                              base_name %in% gfraa ~ 'GFR_AA',
                              base_name %in% gfrna ~ 'GFR_NAA',
                              base_name %in% crp ~ "CRP",
                              base_name %in% d_dimer ~ "D-Dimer",
                              base_name %in% ekg_qtc ~ "EKG QTc",
                              base_name %in% esr ~ "ESR",
                              base_name %in% ferritin ~ "Ferritin",
                              base_name %in% fibrinogen ~ "Fibrinogen",
                              base_name %in% hba1c ~ "HbA1C",
                              base_name %in% hemoglobin ~ "Hemoglobin",
                              base_name %in% il6 ~ "IL6",
                              base_name %in% ldh ~ "LDH",
                              base_name %in% lymph ~ "Absolute Lymphocyte Count",
                              base_name %in% pao2 ~ "Arterial PaO2",
                              base_name %in% paos_fio2_ratio ~ "PaO2/FIO2",
                              base_name %in% platelet_count ~ "Platelet Count",
                              base_name %in% pro_bnp ~ "Pro-BNP",
                              base_name %in% procalcitonin ~ "Procalcitonin",
                              base_name %in% troponini ~ "Troponin I",
                              base_name %in% troponint ~ "Troponin T",
                              base_name %in% wbc ~ "WBC"))

dim(labs_of_interest) # 6421073 -> 1343652 rows

# fix lab values
# ord_num_value being 9999999 indicates ord_values that aren't numbers, i.e. begin with "<", ">", or strings such as "Hemolyzed" or "see below"
# bad_ord_vals <- c('see', 'see comment', 'see below', 'unable to calculate',
#                   'appear normal.', "not measured clumps on slide.",
#                   'note', 'comment', 'do not report', 'lipemic',
#                   '@carr', '@dnr', 'do not report', 'hemolyzed', 'tnp',
#                   'few', 'many', 'moderate', "***.**", '@lip', 'n/a')
# fix lab value with ".." and select ord values that begin with "<", ">", or a number
labs_of_interest  <-
  labs_of_interest %>%
  filter(!is.na(ord_value), !is.na(ord_num_value)) %>%
  mutate(ord_value = gsub("\\.\\.", ".", ord_value)) %>%
  filter(substr(ord_value, 1, 1) %in% c("<", ">", as.character(0:9))) # 1343652 -> 1324794 rows

# mark whether labs are out of range, and assign numeric value accordingly
# for values above & below limit, using the limit of quantification
# warnings from 4 NA's, those are special cases with "@" sign, neglect for now
labs_of_interest  <-
  labs_of_interest %>%
  mutate(out_of_range = case_when(substr(ord_value, 1, 1) == "<" ~ "Below",
                                  substr(ord_value, 1, 1) == ">" ~ "Above",
                                  substr(ord_value, 1, 1) %in% as.character(0:9) ~ "Observed")) %>%
  mutate(ord_num_value = case_when(out_of_range == "Below" ~ as.numeric(gsub("<", "", ord_value)),
                                   out_of_range == "Above" ~ as.numeric(gsub(">", "", ord_value)),
                                   ord_num_value == 9999999 ~ as.numeric(ord_value),
                                   TRUE ~ ord_num_value)) 


# Create normalized units for each test (if necessary); not sure if this is needed for current analyses
labs_of_interest <- 
  labs_of_interest %>%
  filter(!is.na(ord_num_value)) %>%
  mutate(ord_num_value_norm = case_when(lab_name == "Absolute Lymphocyte Count" & reference_unit == "cells/ul" ~ ord_num_value * .001,
                                        lab_name == "CRP" & reference_unit == "mg/l" ~ ord_num_value * .1,
                                        TRUE ~ ord_num_value)) %>%
  mutate(reference_unit_norm = case_when(lab_name == "Absolute Lymphocyte Count" ~ "k/cu mm",
                                         lab_name == "ALT" ~ "u/l",
                                         lab_name == "AST" ~ "u/l",
                                         lab_name == "CRP" ~ "mg/dl",
                                         lab_name == "D-Dimer" ~ "mg/l",
                                         lab_name == "ESR"~ "mm/hr",
                                         lab_name == "HbA1C"~ "%",
                                         lab_name == 'Hemoglobin' ~ 'g/dl',
                                         lab_name == "LDH" ~ "u/l",
                                         lab_name == "Platelet Count" ~ "k/cu mm",
                                         lab_name == "WBC" ~ "k/cu mm",
                                         grepl('GFR', lab_name) ~ "ml/min",
                                         TRUE ~ reference_unit))


# Check for rounded specimen taken times, if rounded, replace with specimen received time
# may still be some missing values
labs_of_interest <-
  labs_of_interest %>%
  mutate(speciment_taken_time_rounded = format(specimen_taken_time, "%H:%M:%S") == "00:00:00") %>%
  mutate(lab_time = case_when(!speciment_taken_time_rounded ~ specimen_taken_time,
                              TRUE ~ specimen_recv_time)) %>%
  filter(!is.na(lab_time)) # 1322827 rows

# potentially some creatinine labs are recorded as umol/L
labs_of_interest <-
  labs_of_interest %>%
  mutate(ord_num_value_norm = ifelse(ord_num_value_norm >= 25 & lab_name == "Creatinine",
                                     ord_num_value_norm * .0113, ord_num_value_norm ))

# and finally clean up column names
labs_of_interest <-
  labs_of_interest %>%
  select(osler_id, time = lab_time, lab_name, base_name, unit = reference_unit_norm,
         value = ord_num_value_norm, lab_location = resulting_lab,
         out_of_range) 

readr::write_rds(labs_of_interest, paste0(to_dir, "/labs_of_interest.rds"))
#readr::write_csv(labs_of_interest, paste0(to_dir, "/labs_of_interest.csv"))

gc()

if(0){
  ### More cleaning (not done yet, need race and admit time)
  ### read in zeger demographics to subset to Osler IDs and also to get correct GFR value
  
  colnames(zeger_table) <- tolower(colnames(zeger_table))
  
  zeger_ids <- zeger_table$osler_id
  zeger_labs <- filter(labs_of_interest,
                       osler_id %in% zeger_ids)
  ### filter so that GFR gets correctly assigned, based on race
  zeger_labs <-
    zeger_labs %>%
    left_join(select(zeger_table, osler_id, race = race_c, admit_time), by = 'osler_id') %>%
    mutate(lab_name = case_when(!grepl("GFR", lab_name) ~ lab_name,
                                lab_name == "GFR_AA" & race == 2 ~ "GFR",
                                lab_name == "GFR_NAA" & race != 2 ~ "GFR",
                                TRUE ~ 'GFR_DONOTUSE')) %>%
    filter(lab_name != "GFR_DONOTUSE")
  ### finally add in time from admission
  zeger_labs <- 
    zeger_labs %>%
    mutate(time_from_admit = as.numeric(difftime(time, admit_time, units = 'days'))) %>%
    select(osler_id, time, time_from_admit, everything())
  
  write_dataset(zeger_labs, "labs_of_interest_zeger_table")
  
}