library(tidyverse)
library(lubridate)
library(janitor)
library(DBI)
library(odbc)
library(RODBCDBI)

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

#Pull datasets from multiple tables on Covid_Projection

sx_hist = getdb("SELECT * FROM derived_social_history_changes WHERE OSLER_ID IN (SELECT OSLER_ID FROM curated_IPEvents)") #social history
outfile = paste0(where_to_save, "/","sx_history",".rds")
saveRDS(sx_hist, outfile)

demog_tab = getdb("SELECT osler_id, stateabbr, ethnic_group, gender FROM derived_epic_patient WHERE OSLER_ID IN (SELECT OSLER_ID FROM curated_IPEvents)") #demographics
outfile = paste0(where_to_save, "/","demog_tab",".rds")
saveRDS(demog_tab, outfile)

zt_dem = getdb("SELECT osler_id, age, sex_c, race_c, hispanic_c FROM curated_IPEvents")  #age, sex, race, and hipsanic
outfile = paste0(where_to_save, "/","zt_dem",".rds")
saveRDS(zt_dem, outfile)

bmi_tab = getdb("SELECT osler_id, meas_value, meas_name, recorded_time FROM derived_epic_vitals WHERE meas_name = 'R BMI' AND OSLER_ID IN (SELECT OSLER_ID FROM curated_IPEvents)") #BMI comes from curate_IPEvents
outfile = paste0(where_to_save, "/","bmi_tab",".rds")
saveRDS(bmi_tab, outfile)

#Grab only the inpatient encounters that are relevant
inpatient_encounters = getdb("SELECT * FROM derived_inpatient_encounters INNER JOIN 
                              (SELECT OSLER_ID, init_pat_enc_csn_id, init_hosp_loc_abbr, admit_time FROM curated_IPEvents) cip ON 
                              (cip.OSLER_ID = derived_inpatient_encounters.osler_ID AND
                              cip.init_pat_enc_csn_id = derived_inpatient_encounters.pat_enc_csn_id)")
outfile = paste0(where_to_save, "/","inpatient_encounters",".rds")
saveRDS(inpatient_encounters, outfile)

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

sx_hist = readRDS(paste0(where_to_save, "/","sx_history",".rds"))
demog_tab = readRDS(paste0(where_to_save, "/","demog_tab",".rds"))
zt_dem = readRDS(paste0(where_to_save, "/","zt_dem",".rds"))
bmi_tab = readRDS(paste0(where_to_save, "/","bmi_tab",".rds"))
inpatient_encounters = readRDS(paste0(where_to_save, "/","inpatient_encounters",".rds"))

# reduce to 20 columns
sx_hist = sx_hist %>% select(osler_id, pat_enc_date_real, pat_enc_csn_id, contact_date, contains("tobacco"), contains("smok"), contains("alcohol"))  #social history

admit_details = inpatient_encounters  %>%
  rename(admit_hospital = init_hosp_loc_abbr) %>%
  mutate(admit_date = ymd_hms(admit_time) %>% date(),
         admit_source = case_when(grepl('Nursing Facility', admit_source) ~ "Nursing facility",
                                  grepl('Law Enforcement', admit_source) ~ "Court or Law Enforcement",
                                  grepl('Physician', admit_source) ~ 'Physicians office or clinic',
                                  grepl('Home or Workplace', admit_source) ~ 'Home or Workplace or Non-Health Care Facility',
                                  grepl('Unknown', admit_source) ~ 'Unknown',
                                  TRUE ~ "Healthcare Facility")) %>%
  mutate(admit_source = ifelse(admit_source == 'Unknown', NA, admit_source),
         snf_admit = if_else(admit_source == 'Nursing facility',1,0))%>% 
  select(osler_id, admit_date, admit_source,admit_hospital,snf_admit) 


smoking_status = sx_hist %>% mutate(smoking =  case_when(
  smoking_tobacco_use %in% c("Never Smoker", "Passive Smoke Exposure - Never Smoker") ~ "Never Smoker",
  smoking_tobacco_use == "Former Smoker" ~ "Former Smoker",
  smoking_tobacco_use %in% c("Smoker, Current Status Unknown","Light Tobacco Smoker", "Heavy Tobacco Smoker", "Current Some Day Smoker", "Current Every Day Smoker") ~ "Current Smoker",
  smoking_tobacco_use == "Smoker, Current Status Unknown" ~ "Current Smoker",
  smoking_tobacco_use %in% c("Never Assessed", "Unknown If Ever Smoked", NA) ~ "Unknown")) %>%
  mutate(smoking = ordered(smoking,levels = c('Unknown','Never Smoker','Former Smoker','Current Smoker'))) %>% 
  group_by(osler_id) %>% summarise(smoking = max(smoking)) %>% mutate(smoking = as.character(smoking))

# code the alcohol use
alcohol = sx_hist %>% mutate(alcohol_status = case_when(
  alcohol_use %in% c("Never", "No", "Not Currently") ~ "No",
  alcohol_use %in% c("Not Asked", NA) ~ "Unknown",
  alcohol_use %in% "Yes" ~ "Yes")) %>% 
  mutate(alcohol_status = ordered(alcohol_status, levels = c("Unknown","No", "Yes"))) %>% 
  group_by(osler_id) %>% summarise(alcohol_status = max(alcohol_status)) %>% mutate(alcohol_status = as.character(alcohol_status))

demog_tab = demog_tab %>%  mutate(maryland_resident = ifelse(stateabbr == 'MD', "Yes", 'No'), 
                                   ethnic_group = ifelse(grepl("Hispanic", ethnic_group), ethnic_group, NA)) %>% select(-stateabbr)

### refactor sex & race
zt_dem$sex = recode(zt_dem$sex_c,
                     `1` = "Female",
                     `2` = "Male",
                     `3` = "Unknown",
                     `4` = "Other",
                     `5` = "Nonbinary",
                     `951` = "x",
                     `999` = "Other")
### refactor sex & race
zt_dem$race = recode(zt_dem$race_c,
                      `1` = "White or Caucasian",
                      `2` = "Black",
                      `3` = "American Indian or Alaska Native",
                      `4` = "Asian",
                      `5` = "Native Hawaiian or Other Pacific Islander",
                      `6` = "Other",
                      `7` = "Patient Refused",
                      `8` = "Unknown",
                      `9` = "Two or more races",
                      `10` = "Declined to answer",
                      `11` = "Hispanic",
                      `12` = "Native Hawaiian",
                      `13` = "Other Pacific Islander")

### Remove bad observations and set age to missing
zt_dem =  zt_dem %>% filter(!is.na(osler_id)) %>%  mutate(age = ifelse(age > 120, NA, age))

bmi_tab = bmi_tab %>%  filter(meas_value <90,meas_value>=10) %>%
  group_by(osler_id) %>% filter(recorded_time == min(recorded_time)) %>% select(osler_id,meas_value) %>% 
  rename(bmi = meas_value) 

baseline_features = zt_dem %>% select(osler_id, age, sex, race) %>% left_join(demog_tab) %>% left_join(smoking_status) %>% 
  left_join(alcohol) %>% left_join(bmi_tab) %>% left_join(admit_details) %>%
  mutate(race_ethnicity_full = case_when(
    ethnic_group == 'Hispanic' & !(race %in% c('Asian', 'Black')) ~ 'Hispanic',
    race == 'White or Caucasian' ~ 'Non-Hispanic white',
    TRUE ~ race)) 

common_race_ethnicity = baseline_features %>% group_by(race_ethnicity_full) %>% summarise(n=n(),perc = n/nrow(.)) %>% filter(perc > 0.04) %>% select(race_ethnicity_full) %>% pull

baseline_features = baseline_features %>% mutate(race_ethnicity = if_else(race_ethnicity_full %in% common_race_ethnicity,race_ethnicity_full,'Other or unknown'))

baseline_features %>% saveRDS(paste0(to_dir,'/baseline_features','.rds'))

gc()

