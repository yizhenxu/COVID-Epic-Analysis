library(tidyverse)
library(lubridate)
library(janitor)
library(splines)
library(data.table)
source("S://COVID_LDA//myfun.R")

if(0){
  ### create new dir for cleaned data indexed by date
  to_dir = paste0("S:/COVID_LDA/data/data", Sys.Date()) 
  dir.create(to_dir, showWarnings = FALSE)
}

to_dir = "S:/COVID_LDA/data/data2021-09-13"
where_to_save = 'S:/COVID_LDA/data/raw_data_from_projection'

baseline_features = readRDS(paste0(to_dir,'/baseline_features','.rds'))
comorbidities = readRDS(paste0(to_dir,'/comorbidities.rds'))
wsl3 = readRDS(paste0(to_dir,'/vitals_who','.rds'))

ip_events = readRDS(paste0(where_to_save, "/",'ip_events',".rds")) 
ip_events_pull_dt = max(ip_events$admit_time)
ip_events_rel = ip_events %>% select(osler_id,admit_time,nippv_rx,hiflow_rx,vent_start,ivpressor_rx,ecmo_rx,death_time,final_hosp_disch_time) %>% 
  mutate(time_to_obs_cutoff = ip_events_pull_dt) %>% 
  mutate(across(c(nippv_rx,hiflow_rx,vent_start,ivpressor_rx,ecmo_rx,death_time,final_hosp_disch_time,time_to_obs_cutoff),
                ~as.numeric(difftime(., admit_time, units = 'days')))) %>%  select(-admit_time) %>%
  ungroup %>% group_by(osler_id) %>%
  mutate(critical_ill_preadmit = sum((!is.na(nippv_rx) & (nippv_rx < 0))+(!is.na(hiflow_rx) & (hiflow_rx < 0))+(!is.na(vent_start) & (vent_start < 0))+(!is.na(ivpressor_rx) & (ivpressor_rx < 0)) + (!is.na(ecmo_rx) & (ecmo_rx < 0)))) %>%
  mutate(critical_ill_preadmit = 1*(critical_ill_preadmit>=1))

### Intervention (`A_ind`): Indicator of intervention (nippv, hiflow, or vent), in {0,1}
### Initiation of intervention (`A_model`): Indicator of the first intervention being initiated before or at the record day; NA if already initiated
### Time since initiation (`t_Si`): number of days after the initiation of intervention 
### A: counting process of the first ventilation
### Atime: A_extend x t_Si
joined = wsl3 %>% select(osler_id, time_day, admit_status, died, dc, who_score, o2_device, spo2_fio2_ratio, spo2_first, dnr_dni) %>%
  ungroup %>%  group_by(osler_id) %>% mutate(dc_ind = cumsum(dc)) %>% ungroup %>%
  filter(dc_ind <= 1) %>% select(-dc_ind) %>%
  mutate(A_ind = 1*(who_score %in% c(6,7,8,9)) %>% if_else(is.na(.),F,.))  %>%
  group_by(osler_id) %>% mutate(A_model_tmp = cumsum(A_ind) ) %>% ungroup %>%
  group_by(osler_id) %>% mutate(A_model = cumsum(A_model_tmp) %>%as.integer(.) %>% if_else(. > 1,NA_integer_,.)) %>% ungroup %>%   
  select(-A_model_tmp) %>%
  mutate(tmp = if_else(is.na(A_model), 0L, A_model)) %>%
  group_by(osler_id) %>% mutate(Si = if_else(tmp == 1, time_day, 1000) %>% min(.) )%>% ungroup %>% 
  mutate(Atime = (time_day - Si )%>% if_else(.<0,0,.)) %>% select(-tmp) %>%
  mutate(A = A_model) %>%
  group_by(osler_id) %>% fill('A',.direction = "down") %>% ungroup %>%
  group_by(osler_id) %>% mutate(Alag = lag(A,default = 0)) %>% ungroup
  
# outcome Y(t): Quantile-quantile normalized min SAO2-FIO2 ratio
# covariate Y(t-1):  Quantile-quantile normalized min SAO2-FIO2 ratio of the previous day, using the first SAO2-FIO2 ratio for t=0

refY = unlist(joined %>% select(spo2_fio2_ratio) %>% filter(!is.na(.)))
joined = joined %>% ungroup %>%
  mutate(Yq = scalevec_ref(spo2_fio2_ratio, refY), tmp = scalevec_ref(spo2_first, refY) ) %>%
  group_by(osler_id) %>% mutate(Yq_lag = lag(Yq)) %>% ungroup %>%
  mutate(Yq_lag = if_else(time_day == 0, tmp, Yq_lag)) %>% ungroup %>% select(-tmp)

### Process endpoint variables
### If is.na(Yqlag), delete rows
### E: competing events of died/discharged/hospitalized at the record day
### E_model: the E to put into the model as the outcome (excluding the NA's)
joined = joined %>% 
  mutate(E = if_else(admit_status == "discharged", 1, if_else(admit_status == "deceased", 2, 0))) %>%
  mutate(E_model = if_else(is.na(Yq_lag), NA_real_, E))

# 576 deaths, 5660 discharge, 6883 ppl in total

### Join comorbidities, baseline variables, critically ill pre-admission

joined = joined %>% 
  left_join(baseline_features %>% select(osler_id, age, sex,race,ethnic_group,gender,maryland_resident,smoking,alcohol_status,bmi,admit_source,admit_hospital,snf_admit) )%>%
  left_join(comorbidities%>% select(osler_id, charlson_score_non_weighted)) %>% 
  left_join(ip_events_rel %>% select(osler_id, critical_ill_preadmit))

### Variable definition
# rceth: 1 non-hispanic white, 2 non-hispanic black, 3 hispanic, and others
# male: 0 female, 1 male
# alc: 1 yes, 2 no, and others
# smk: 1 smoker, 2 never smoker, and others
# bmi: 1 underweight, 2 healthy, 3 overweight, 4 obese, and missing
# age: centered at 65 years old, increment by every 10 years
# maryland_resident: 1 yes, and no
# snf_admit: 1 yes, and others (0 or missing)
# critical_ill_preadmit: 1 if on nippv/hiflow/vent/ivpressor/ecmo prior to admission, and no

joined = joined %>% ungroup %>%
  mutate(rceth_1 = 1*(race == "White or Caucasian" & ethnic_group=="Not Hispanic") %>% if_else(is.na(.), F,.),
         rceth_2 = 1*(race == "Black" & ethnic_group=="Not Hispanic") %>% if_else(is.na(.), F,.),
         rceth_3 = 1*(ethnic_group=="Hispanic") %>% if_else(is.na(.), F,.)) %>%
  select(-race, -ethnic_group) %>%
  mutate(male = 1*(gender == "Male")) %>%
  select(-gender) %>%
  mutate(alc_1 = 1*(alcohol_status == "Yes") %>% if_else(is.na(.), F,.),
         alc_2 = 1*(alcohol_status == "No") %>% if_else(is.na(.), F,.)) %>%
  select(-alcohol_status) %>%
  mutate(smk_1 = 1*(smoking %in% c("Former Smoker","Current Smoker"))%>% if_else(is.na(.), F,.),
         smk_2 = 1*(smoking == "Never Smoker")%>% if_else(is.na(.), F,.)) %>%
  select(-smoking) %>%
  mutate(bmi = as.numeric(bmi)) %>%
  mutate(bmi_1 = 1*(bmi < 18.5) %>% if_else(is.na(.), F,.),
         bmi_2 = 1*(bmi >= 18.5 & bmi < 25) %>% if_else(is.na(.), F,.),
         bmi_3 = 1*( bmi >= 25 & bmi < 30) %>% if_else(is.na(.), F,.),
         bmi_4 = 1*(bmi >=30) %>% if_else(is.na(.), F,.),
         bmi_NA = 1*(is.na(bmi))) %>%
  select(-bmi) %>%
  mutate(age = (age-65)/10) %>% 
  mutate(maryland_resident = 1*(maryland_resident=="Yes")) %>%
  mutate(snf_admit = 1*(snf_admit ==1) %>% if_else(is.na(.), F,.))

save(joined, file = paste0(to_dir, "/joined_data.RData"))
#load(paste0(to_dir, "/joined_data.RData"))

if(0){
  # Notes
  
  View(joined %>% filter(!is.na(Yq) & is.na(Yq_lag)) ) # 108 ppl
  # do we exclude them entirely? 
  # how many of them are they on invasive intervention?
  # how many observations (recorded Yt) do they have?
  
  # check how critical_ill_preadmit connect to death and intervention
  tmp = as.data.table(joined)
  tmp[,.N,by=list(rceth_1,rceth_2,rceth_3)]
  tmp[,.N,by=male]
  tmp[,.N,by=list(alc_1,alc_2)]
  tmp[,.N,by=list(bmi_1,bmi_2,bmi_3,bmi_4)]
  a = joined %>% filter(time_day == 0) %>% select(critical_ill_preadmit)
  joined = joined %>%group_by(osler_id) %>% mutate(death_ind = max(died) )
  b = joined %>% ungroup %>% filter(time_day == 0) %>% select(death_ind)
  joined = joined %>% mutate(A = 1*(who_score %in% c(6,7,8,9))) %>%
    group_by(osler_id) %>% mutate(vent_ind = max(A) )
  c = joined %>% ungroup %>% filter(time_day == 0) %>% select(vent_ind)
  
  table(unlist(a),unlist(b))
  t = table(unlist(a),unlist(c))
  t/apply(t,1,sum)
  
  # going from original to normalized and back to original scale does not give us the same 
  # spo2_first vector
  # because the reference vector spo2_fio2_ratio does not contain all values of spo2_first
  b = joined$spo2_fio2_ratio; b = b[!is.na(b)]
  e = joined$spo2_first; e = e[!is.na(e)]
  a = scalevec_ref(e,b)
  plot(a, b);hist(a)
  d = backscale_ref(a,b)
  hist(d-e) # (-1.5, 1) on a scale of 34 to 500
  c1 <- rgb(0,216,230,max = 255, alpha = 30, names = "lt.blue")
  c2 <- rgb(255,0,203, max = 255, alpha = 30, names = "lt.pink")
  hist(d,col = c1);hist(e,col=c2,add=T)
  
}


### Exclusion criteria

# check missingness of baseline covariates V -- no missingness, pass check
dat = as.data.table(joined)
V = c( "age" , "rceth_1", "rceth_2", "rceth_3", "male" ,
       "alc_1" , "smk_1", 
       "bmi_1","bmi_3","bmi_4", "bmi_NA",
       "charlson_score_non_weighted", "critical_ill_preadmit",
       "maryland_resident", "snf_admit")  
misind1 = c()
for(v in V){
  misind1 = c(misind1, which(is.na(dat[, get(v)])))
  print(c(v,sum(is.na(dat[, get(v)])), sum(is.na(dat[is.na(get(v)), Yq])) ))
  #number of missingness, number of outcome missing 
}
# Exclude those with missing age (1 person w 2 records)
misid = unique(dat[unique(misind1),osler_id])
dat = dat[!(osler_id %in% misid ),] #63456 rows, 6882 ppl

if(0){
  # more checking
  # People who did not survive beyond admission 
  dat[, lday := time_day[.N], by = osler_id]
  dat[lday==0, .N, E] # 613 discharged and 67 died at admission
  # how many on intervention at admission?
  dat[time_day == 0, .N, A] # 821 out of 6882 ppl were on trt on day 0
  # how many on intervention eventually?
  table(a = dat[, max(A), by=osler_id]$V1) # 1568 ppl
}

### Define natural splines 
### of time $ns(t, \nu)$ and time since first ventilation $ns(t-S_i, \nu)$ for the extended data, based on knots and boundaries derived before the extending the data in step 1
# Create additional records for pooled logistic regression

idlist = unique(dat$osler_id)
nid = length(idlist) 
nday = 42

X0 = c("age" , "rceth_1", "rceth_2", "rceth_3", "male" ,
       "alc_1" , "smk_1", 
       "bmi_1","bmi_3","bmi_4", "bmi_NA",
       "charlson_score_non_weighted", "critical_ill_preadmit",
       "maryland_resident", "snf_admit")
Xt = c( "A_model", "Yq", "E_model")

keyv = c("osler_id", "time_day")


# Step 2. Define time splines 
# Define time splines: nu_t for t, nu_ts for Atime, nu_yqlag for Yq_lag
nu_t = 4; nu_ts = 2; nu_yqlag = 2; nday = 42
# ns knots for t and t-s
ft = ns(dat[, time_day], df = nu_t, Boundary.knots = c(0,nday))
ft_s = ns(dat[Atime > 0, Atime], df = nu_ts, Boundary.knots = c(0,nday))
fyqlag = ns(dat[,Yq_lag], df = nu_yqlag)

# ns for t and t-s
tmp = data.frame(ns(dat$time_day, knots = attr(ft,"knots"), Boundary.knots = attr(ft,"Boundary.knots")) )
dat[, paste0("t",1:nu_t) := tmp]

tmp = data.frame(ns(dat$Atime, knots = attr(ft_s,"knots"), Boundary.knots =  attr(ft_s,"Boundary.knots")) )
dat[, paste0("t_s",1:nu_ts) := tmp]

tmp = data.frame(ns(dat$Yq_lag, knots = attr(fyqlag,"knots"), Boundary.knots = attr(fyqlag,"Boundary.knots")) )
dat[, paste0("Yqlag",1:nu_yqlag) := tmp]


#######################################################

# assign fake ID
count = dat[,.N,osler_id]$N
dat[, fID := rep(1:length(count), times = count)]

dat[, AYqlag1 := Alag*Yqlag1]
dat[, AYqlag2 := Alag*Yqlag2]

filename = "mod_data_TrtMod_20210923"
save(refY, dat, file = paste0("S:/COVID_LDA/code/yxu/2021analyses/",filename,".RData")) # added Alag
save(dat, file = paste0("S:/COVID_LDA/code/yxu/2021analyses/",filename,"_dat.RData"))
# dat is original joined data (22211 records)
# res1 is joined data for pooled regression (16319 records)


#####################################################################
######################################################################



if(0){
  ############# neglect labs for now
  labs = readRDS(paste0(to_dir, "/labs_of_interest.rds"))
  ip_events = readRDS('S:/COVID_LDA/data/raw_data_from_projection/ip_events.rds') 
  admit_times = ip_events %>% mutate(admit_time = ymd_hms(admit_time)) %>% select(osler_id,admit_time) 
  
  labs = labs %>% left_join(admit_times) %>%
    mutate(time_day = as.numeric(difftime(time, admit_time, units = 'days')) %>% floor)
  
  summary(labs$time_day)
  #############
  
}