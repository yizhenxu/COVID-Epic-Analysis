################################################################################################
### Vitals and WHO score data
################################################################################################

# Notes:
# 1. our analyses used average daily spo2-fio2 ratio, while template used min
# 2. what kind of daily summary did our group members used for the vital measurements?

library(tidyverse)
library(DBI)
library(odbc)
library(RODBCDBI)
library(janitor)
library(lubridate)
library(kableExtra)
library(grid)

# on SAFE
usrinfo = "WIN\\yxu143" # username for ODBC
con = dbConnect(odbc::odbc(), 
                Driver = "SQL Server", 
                Server = "ESMPMDBPR4.win.ad.jhu.edu",
                Database = "COVID_Projection",
                user = usrinfo, 
                Trusted_Connection = "True")  
dbListTables(con)

### assisting functions for data pull

getdb <- function(this_query){
  rs_odbc = dbSendQuery(con, this_query)
  rs = dbFetch(rs_odbc); dbClearResult(rs_odbc)
  rs %>% as_tibble() %>% clean_names() %>% mutate(osler_id = as.character(osler_id)) %>% return
  #con %>% dbSendQuery(this_query) %>% dbFetch %>% dbClearResult %>% as_tibble() %>% clean_names() %>% mutate(osler_id = as.character(osler_id)) %>% return
}

getdb_meta <- function(this_query){
  rs_odbc = dbSendQuery(con, this_query)
  rs = dbFetch(rs_odbc); dbClearResult(rs_odbc)
  rs %>% as_tibble() %>% clean_names() %>% return
}

### pull data for creating vitals

where_to_save = 'S:/COVID_LDA/data/raw_data_from_projection'

vitals_raw = getdb('SELECT * FROM Covid_Vitals WHERE OSLER_ID IN (SELECT OSLER_ID FROM curated_IPEvents)')
outfile = paste0(where_to_save, "/","vitals",".rds")
saveRDS(vitals_raw, outfile)

admit_dates = getdb('SELECT osler_id, admit_time FROM curated_IPEvents')
outfile = paste0(where_to_save, "/",'admit_dates',".rds")
saveRDS(admit_dates, outfile)

ip_events = getdb('SELECT * FROM curated_IPEvents')
outfile = paste0(where_to_save, "/",'ip_events',".rds")
saveRDS(ip_events, outfile)

meta_data = getdb_meta('SELECT * FROM projection_metadata')
outfile = paste0(where_to_save, "/",'meta_data',".rds")
saveRDS(meta_data, outfile)

### close db connection

dbDisconnect(con)

if(0){
  ### create new dir for cleaned data indexed by date
  to_dir = paste0("S:/COVID_LDA/data/data", Sys.Date()) 
  dir.create(to_dir, showWarnings = FALSE)
}

to_dir = "S:/COVID_LDA/data/data2021-09-13"
##################start######################



where_to_save = 'S:/COVID_LDA/data/raw_data_from_projection'

### load raw data pulled from projection

# where_to_save = 'S:/COVID_LDA/data/raw_data_from_projection'
vitals_raw = readRDS(paste0(where_to_save, "/","vitals",".rds"))
ip_events = readRDS(paste0(where_to_save, "/",'ip_events',".rds")) 

# projected time of curated IP events
#meta_data = readRDS(paste0(where_to_save, "/",'meta_data',".rds"))  
#ip_events_pull_dt = meta_data %>% filter(table == 'dbo.curated_IPEvents') %>% select(projected) %>% pull

ip_events_pull_dt = max(ip_events$admit_time)

### Convert flow rate to FiO2
flow_to_fio2 <- function(flow) {
  fio2 <- case_when(flow <= 6 ~ 20 + 4*flow,
                    flow > 6 & flow <= 10 ~ 44 + (80-44)/4 * (flow - 6),
                    flow > 10 & flow <= 15 ~ 80 + (90-80)/5 * (flow - 10))
  return(fio2)
}

### Time to severe illness or death (in days)
# admission date and time of patients in curated IP events
admit_times = ip_events %>% mutate(admit_time = ymd_hms(admit_time)) %>% select(osler_id,admit_time) 
# time from admission to nippv, hiflow, vent, ivpressor, ecmo, death, discharge, and data closure 
ip_events_rel = ip_events %>% select(osler_id,admit_time,nippv_rx,hiflow_rx,vent_start,ivpressor_rx,ecmo_rx,death_time,final_hosp_disch_time) %>% 
  mutate(time_to_obs_cutoff = ip_events_pull_dt) %>% 
  mutate(across(c(nippv_rx,hiflow_rx,vent_start,ivpressor_rx,ecmo_rx,death_time,final_hosp_disch_time,time_to_obs_cutoff),
                ~as.numeric(difftime(., admit_time, units = 'days')))) %>%  select(-admit_time) 

### Preprocess death and discharge times
# if death happens <= discharge time + 7 days, it is death, reset discharge time to death time
# if death happens > discharge time + 7 days, it is discharge, set death to NA
ip_events = ip_events %>% ungroup %>% mutate(tmp = as.numeric(difftime(death_time, final_hosp_disch_time, units = 'days'))) %>%
  mutate(final_hosp_disch_time = if_else(!is.na(tmp) & tmp <= 7, death_time, final_hosp_disch_time)) %>% 
  mutate(death_time =if_else(!is.na(tmp) & tmp > 7 , NA_POSIXct_, death_time))


if(0){
  # some are negative, i.e. vented before admission -- transferred to JHH
  apply(ip_events_rel[,-1],2,function(x) mean(x<0,na.rm=TRUE))
  # unique long format of time from admission to severe events including death (nippv, hiflow, vent, ecmo, death)
  time_to_sev_death = ip_events_rel %>% select(osler_id,nippv_rx,hiflow_rx,vent_start,ecmo_rx,death_time) %>% pivot_longer(-osler_id) %>% filter(!is.na(value)) %>% 
    group_by(osler_id) %>% filter(value == min(value)) %>% rename(time_to_sev_death = value) %>% select(-name) %>% distinct
  summary(time_to_sev_death) 
}

################## vitals long ######################

if(0){
  vitals_raw = vitals_raw %>% rename(fio2_pct = fi_o2_pct) %>% left_join(admit_times) %>%
    mutate(fio2_pct = ifelse(fio2_pct > 100 | fio2_pct < 20, NA, fio2_pct),
           flow_lmin = flow_lmin %>% ifelse(. > 100, NA, .) %>% ifelse(. == fio2_pct & !is.na(fio2_pct), NA, .) %>% ifelse(o2_device == 'None-RoomAir', 0, .),
           fio2_pct = ifelse(!is.na(fio2_pct), fio2_pct, flow_to_fio2(flow_lmin)),
           fio2 = fio2_pct / 100,
           spo2_fio2_ratio = pulse_ox_sat / fio2,
           time_from_admit = as.numeric(difftime(recorded_time, admit_time, units = 'days'))) %>%
    select(-fio2_pct,-admit_time,-recorded_time) %>% 
    select(-record_type, -rhythm, -temp_src, -o2_device, -ends_with("gtt")) %>% 
    pivot_longer(-osler_id, names_to = "vital_sign") %>% filter(!is.na(value)) 
}

vitals_long = vitals_raw %>% rename(fio2_pct = fi_o2_pct) %>% left_join(admit_times) %>%
  mutate(fio2_pct = ifelse(fio2_pct > 100 | fio2_pct < 20, NA, fio2_pct),
         flow_lmin = flow_lmin %>% ifelse(. > 100, NA, .) %>% ifelse(. == fio2_pct & !is.na(fio2_pct), NA, .) %>% ifelse(o2_device == 'None-RoomAir', 0, .),
         fio2_pct = ifelse(!is.na(fio2_pct), fio2_pct, flow_to_fio2(flow_lmin)),
         fio2 = fio2_pct / 100,
         spo2_fio2_ratio = pulse_ox_sat / fio2,
         time_from_admit = as.numeric(difftime(recorded_time, admit_time, units = 'days'))) %>%
  select(-fio2_pct,-admit_time,-recorded_time) %>% 
  select(-record_type, -rhythm, -temp_src) %>%
  pivot_longer(-c(osler_id, time_from_admit, o2_device), names_to = "vital_sign", values_to = "value") %>%
  filter(!is.na(value)) %>%
  arrange(osler_id, time_from_admit) %>% 
  mutate(vital_sign = case_when(
    vital_sign %in% c('sbp_cuff','sbp_aline') ~ 'sbp',
    vital_sign %in% c('dbp_cuff','dbp_aline') ~ 'dbp',
    vital_sign %in% c('map_cuff','map_aline') ~ 'map',
    vital_sign %in% c('norepinephrine_gtt','vasopressin_gtt','phenylephrine_gtt','epinephrine_gtt','dobutamine_gtt') ~ 'pressors',
    T ~ vital_sign
  )) %>% 
  filter(!is.na(value), !str_detect(vital_sign, "gtt"))

#vitals_long %>% ggplot(aes(x=value)) + geom_histogram() + facet_wrap(vars(vital_sign), scales="free")

readr::write_rds(vitals_long, paste0(to_dir, "/vitals_long.rds"))
readr::write_csv(vitals_long, paste0(to_dir, "/vitals_long.csv"))

##################oxygentations long######################

### Clean oxygenation data by O2 device

ox_vitals_wide = vitals_raw %>% rename(fio2_pct = fi_o2_pct) %>% left_join(admit_times) %>%
  mutate(fio2_pct = ifelse(fio2_pct > 100 | fio2_pct < 20, NA, fio2_pct),
         flow_lmin = flow_lmin %>% ifelse(. > 100, NA, .) %>% ifelse(. == fio2_pct & !is.na(fio2_pct), NA, .) %>% ifelse(o2_device == 'None-RoomAir', 0, .),
         fio2_pct = ifelse(!is.na(fio2_pct), fio2_pct, flow_to_fio2(flow_lmin)),
         fio2 = fio2_pct / 100,
         spo2_fio2_ratio = pulse_ox_sat / fio2,
         time_from_admit = as.numeric(difftime(recorded_time, admit_time, units = 'days'))) %>%
  select(osler_id, time_from_admit, o2_device, pulse_ox_sat,spo2_fio2_ratio,fio2,flow_lmin,peep_cm_h2o) %>%
  filter(!all(is.na(c( pulse_ox_sat,spo2_fio2_ratio,fio2,flow_lmin,peep_cm_h2o)))) %>%
  mutate(time_day = floor(time_from_admit))
         
### Important! carry backward/forward of oxygen vitals only within a day
# factor levels for o2 device: 
# https://slidetodoc.com/oxygen-therapy-nur-422-overview-introduction-indications-oxygen/
# https://oxygenmd.com/oxygen-delivery-methods/
# min: spo2fio2 ratio, pulse
# max: fio2, o2 device, flow_lmin, peep_cm_h2o

mmin = function(target) {
  if(all(is.na(target))) {return(NA)}
  else(return(min(target,na.rm = T)))
}

my_first = function(x){
  a = na.omit(x)
  if(length(a) == 0){
    return(NA)
  } else {
    return(first(a))
  }
}

ox_vitals = ox_vitals_wide %>% group_by(osler_id) %>% arrange(osler_id,time_from_admit) %>% fill(fio2,.direction = "downup") %>% ungroup %>%
  mutate(spo2_fio2_ratio = if_else(is.na(spo2_fio2_ratio),pulse_ox_sat/fio2,spo2_fio2_ratio) ) %>%
  group_by(osler_id, time_day) %>% mutate(spo2_first =  my_first(spo2_fio2_ratio ), spo2_ave = mean(spo2_fio2_ratio, na.rm=T))%>% ungroup %>%
  select(-time_from_admit) %>% distinct %>%
  group_by(osler_id,fio2) %>% arrange(osler_id, time_day) %>% fill(o2_device,.direction = "downup") %>%
  mutate(o2_device = tolower(o2_device)) %>% 
  mutate(o2_device =  case_when(is.na(o2_device) & flow_lmin > 15 ~ 'hfnc',
                                o2_device=='manual ventilation'   ~ 'ventilator',
                                o2_device=="bvm"                  ~ 'mask',
                                TRUE                      ~ o2_device) %>%
           factor(levels = c('none-roomair','nasal cannula','transtracheal o2 catheter','mask','trach (hme)','trach collar','venturi trach collar','hfnc','nippv','ventilator'),ordered = T)) %>% 
  group_by(osler_id) %>% arrange(osler_id,time_day) %>% fill(o2_device,.direction = "downup") %>% ungroup %>%
  filter(!is.na(o2_device)) %>% 
  mutate(fio2 =  if_else(is.na(fio2),-1.0,fio2),
         across(c(peep_cm_h2o,flow_lmin,), ~if_else(is.na(.),-1L,as.integer(.))),
         across(c(spo2_fio2_ratio,pulse_ox_sat), ~if_else(is.na(.),9999L,as.integer(.)))
  ) %>%
  group_by(osler_id,time_day) %>% filter(spo2_fio2_ratio == min(spo2_fio2_ratio)) %>%
  group_by(osler_id,time_day) %>% filter(fio2 == max(fio2)) %>%
  group_by(osler_id,time_day) %>% filter(o2_device == max(o2_device)) %>% 
  group_by(osler_id,time_day) %>% filter(flow_lmin == max(flow_lmin)) %>%
  group_by(osler_id,time_day) %>% filter(pulse_ox_sat == min(pulse_ox_sat)) %>%
  group_by(osler_id,time_day) %>% filter(peep_cm_h2o == max(peep_cm_h2o)) %>%
  mutate(fio2 =  if_else(fio2==-1.0,NA_real_,fio2),
         across(c(peep_cm_h2o,flow_lmin), ~if_else(. == -1,NA_integer_,.)),
         across(c(spo2_fio2_ratio,pulse_ox_sat), ~if_else(. == 9999,NA_integer_,.))
  ) %>% distinct 

if(0){
  # check difference in distribution between the first and the min spo2 ratio
  pdat = ox_vitals %>% ungroup %>% select(osler_id,spo2_fio2_ratio,spo2_ave,spo2_first) %>% 
    pivot_longer(-osler_id, names_to = "spo2_ratio")
  ggplot(pdat,aes(x=value)) + 
    geom_histogram(data = subset(pdat,spo2_ratio=="spo2_first"), fill = "red", alpha = 0.2) +
    geom_histogram(data = subset(pdat,spo2_ratio=="spo2_fio2_ratio"), fill = "green", alpha = 0.2)

  #  ox_vitals %>% select(-time_day, -o2_device) %>% pivot_longer(-osler_id, names_to = "vital_sign") %>% filter(!is.na(value)) %>% ggplot(aes(x=value)) + geom_histogram(bins = 90) + facet_wrap(vars(vital_sign), scales="free")
  #  ox_vitals %>% distinct %>% group_by(o2_device) %>% summarise(n=n(), perc=(distinct(.,osler_id) %>% nrow)) 
}

### Clean non-oxygen vitals

# Summarize vital signs by most extreme values by day
sum_by_min_vitals_list <- c('sbp','dbp','map','pulse_ox_sat','spo2_fio2_ratio')
sum_by_max_vitals_list <- c('fio2','pulse','resp_rate','temp_c','flow_lmin','pressors','peep_cm_h2o')

mmax = function(target) {
  if(all(is.na(target))) {return(NA)}
  else(return(max(target,na.rm = T)))
}
mmin = function(target) {
  if(all(is.na(target))) {return(NA)}
  else(return(min(target,na.rm = T)))
}

non_ox_vitals = vitals_long %>% filter(vital_sign %in% c('pulse','sbp','dbp','map','pressors','resp_rate','temp_c')) %>% 
  mutate(time_day = floor(time_from_admit)) %>% 
  group_by(osler_id,vital_sign,time_day) %>% 
  summarise(max_val = mmax(value),min_val = mmin(value)) %>%
  mutate(val = if_else(vital_sign %in% sum_by_min_vitals_list,min_val,max_val)) %>% select(-max_val,-min_val) %>% 
  pivot_wider(names_from = 'vital_sign',values_from = 'val')  %>%
  mutate(pressors = if_else(pressors >0,T,F) %>% if_else(is.na(.),F,.))

hd_times = ip_events %>% select(osler_id,int_dialysis_rx,int_dialysis_end,crrt_rx,crrt_end) %>% 
  mutate(int_dialysis_end = if_else(int_dialysis_end < int_dialysis_rx,int_dialysis_rx,int_dialysis_end)) %>%
  pivot_longer(-osler_id) %>% filter(!is.na(value)) %>% left_join(admit_times) %>% 
  mutate(time_from_admit = as.numeric(difftime(value, admit_time, units = 'days'))) %>%
  mutate(time_day = floor(time_from_admit) %>% if_else(.<0,0,.)) %>% select(osler_id,name,time_day)

crrt = hd_times %>% filter(str_detect(name,'crrt')) %>% 
  mutate(time_day = if_else(name == 'crrt_end',time_day + 1,time_day),crrt = if_else(name == 'crrt_rx',T,F)) %>% select(-name)

ihd = hd_times %>% filter(str_detect(name,'int_dialysis')) %>% 
  mutate(time_day = if_else(name == 'int_dialysis_end',time_day + 1,time_day),ihd = if_else(name == 'int_dialysis_rx',T,F)) %>% select(-name)

init_dnr_dni_times = ip_events %>%  select(osler_id, admit_time, init_dnr_dni) %>%
  mutate(time_day = floor(as.numeric( difftime(init_dnr_dni, admit_time, units = 'days'))) %>% if_else(.<0,0,.)) %>% 
  select(osler_id,time_day) %>% filter(!is.na(time_day)) %>% mutate(dnr_dni = T)

ecmo_times = ip_events %>% select(osler_id,ecmo_rx,ecmo_end) %>% pivot_longer(-osler_id) %>% filter(!is.na(value)) %>% left_join(admit_times) %>% 
  mutate(time_from_admit = as.numeric(difftime(value, admit_time, units = 'days'))) %>%
  mutate(time_day = floor(time_from_admit) %>% if_else(.<0,0,.) ) %>% select(osler_id,name,time_day) %>% 
  mutate(time_day = if_else(name == 'ecmo_end',time_day + 1,time_day), ecmo = if_else(name == 'ecmo_rx',T,F)) %>% select(-name)

# censored ppl
after_obs = ip_events %>% filter(is.na(final_hosp_disch_time)) %>% select(osler_id, admit_time) %>%
  mutate(time_day = floor(as.numeric( difftime(ip_events_pull_dt, admit_time, units = 'days'))) %>% if_else(.<0,0,.)) %>% 
  select(osler_id,time_day) %>% filter(!is.na(time_day)) %>% mutate(after_obs = T)

# discharged + censored
dc_times = ip_events %>%  select(osler_id, admit_time, final_hosp_disch_time) %>%
  mutate(time_day = floor(as.numeric( difftime(final_hosp_disch_time, admit_time, units = 'days'))) %>% if_else(.<0,0,.) ) %>% 
  select(osler_id,time_day) %>% filter(!is.na(time_day)) %>% mutate(dc = T) %>%
  bind_rows(after_obs %>% select(-after_obs) %>% mutate(dc = F))

death_times = ip_events %>%  select(osler_id, admit_time, death_time) %>%
  mutate(time_day = floor(as.numeric( difftime(death_time, admit_time, units = 'days'))) %>% if_else(.<0,0,.) ) %>% 
  select(osler_id,time_day) %>% filter(!is.na(time_day)) %>% mutate(died = T)

### DO NOT PUSH CENSOR/DISCHARGE ONE DAY BEYOND THE RECORD DAY
ID_no_day0_events = dc_times$osler_id[dc_times$time_day !=0]
admit_df = dc_times %>% mutate(admitted = !dc) %>% select(-dc) %>% bind_rows(tibble(osler_id = ID_no_day0_events,time_day=0,admitted = T)) %>% arrange(osler_id,time_day)

if(0){
  year = ip_events %>% select(admit_time) 
  ip_events %>% mutate(year = year(admit_time), month=month(admit_time), admit_month_year = paste(year, month,"15", sep="-") %>% ymd()) %>% select(admit_time, year, month, admit_month_year) %>% group_by(admit_month_year) %>% summarize(n=n()) %>% 
    ggplot(aes(x=admit_month_year, y=n)) + geom_line()
}

vitals = non_ox_vitals %>% full_join(ox_vitals) 
## Joining, by = c("osler_id", "q6")

vitals = vitals %>% mutate(x = T) %>% select(osler_id,x) %>% distinct %>% full_join(tibble(x = T,time_day = c(0:42))) %>% select(-x) %>%
    left_join(vitals) 
if(0){
  View(a%>% filter(osler_id == "05692bfa-3e3d-46b7-ad0a-bb27f2004838"))
  View(vitals%>% filter(osler_id == "05692bfa-3e3d-46b7-ad0a-bb27f2004838"))
}
  
# carry forward of o2_device within ID does not change anything here
# o2_device from vitals are recorded very frequently in vitals_raw
wsl3 = list(vitals,crrt,ihd,ecmo_times,init_dnr_dni_times,death_times,admit_df,dc_times,after_obs) %>% reduce(left_join) %>% 
  group_by(osler_id) %>% 
  fill(c('crrt','ihd','ecmo','dnr_dni','died','dc','admitted','after_obs'),.direction = "down") %>% ungroup %>%
  mutate_at(c('crrt','ihd','ecmo','dnr_dni','died','dc','admitted','after_obs'),~if_else(is.na(.),F,.)) %>% 
  group_by(osler_id) %>% arrange(osler_id,time_day) %>% fill(o2_device,.direction = "down") %>% ungroup %>%
  mutate(o2_device = if_else(admitted,o2_device,NA_integer_)) %>% 
  mutate(hd = crrt | ihd, vent = o2_device == 'ventilator', 
         who_score = case_when(
           died ~ 10,
           vent & spo2_fio2_ratio < 200 & (pressors | hd | ecmo) ~ 9,
           vent & (spo2_fio2_ratio < 200 | pressors) ~ 8,
           vent  ~ 7,
           (o2_device == 'hfnc') | (o2_device == 'nippv' & fio2 > 0.28) ~ 6,
           o2_device != 'none-roomair' ~ 5,
           o2_device == 'none-roomair' ~ 4
         ),
         who_score_extend = who_score,
         i.sev_died = if_else(who_score>=6,1,0),
         admit_status = case_when(
           after_obs ~ 'admitted, after observation period',
           died ~ 'deceased',
           admitted ~ 'admitted',
           dc ~ 'discharged'
         )) %>% 
  group_by(osler_id) %>% arrange(osler_id,time_day) %>% fill(who_score_extend) %>% 
  mutate(who_score_cum_max = cummax(who_score_extend),
         e.sev_died = if_else(who_score_cum_max>=6,1,0)) %>% ungroup

if(0){
  View(wsl3 %>% filter(osler_id == "0008eed3-55c7-4750-9db4-7c8abdb5c27e"))
  View(ip_events %>% filter(admit_time > ip_events_pull_dt) )
  # there are 6838 ppl in ip_events but only 6722 ppl with vitals
  View(ip_events %>% filter(!(osler_id %in% unique(vitals$osler_id))))
}

wsl3 %>% saveRDS(paste0(to_dir,'/vitals_who','.rds'))

gc()

if(0){
  # check point
  View(wsl3 %>% filter(osler_id=="5c832ee6-813c-4620-9571-a6a57d6c8f75"))
  View(vitals_raw %>% filter(osler_id=="5c832ee6-813c-4620-9571-a6a57d6c8f75"))
  View(ox_vitals %>% filter(osler_id=="5c832ee6-813c-4620-9571-a6a57d6c8f75"))
  View(vitals %>% filter(osler_id=="5c832ee6-813c-4620-9571-a6a57d6c8f75"))
  
  View(admit_df %>% filter(osler_id=="5c832ee6-813c-4620-9571-a6a57d6c8f75"))
  View(dc_times %>% filter(osler_id=="5c832ee6-813c-4620-9571-a6a57d6c8f75"))
  
}