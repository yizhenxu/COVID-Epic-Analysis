setwd("./Storage/yxu143/persistent/LDA Project Forward/2021analyses")
#setwd("S:\\COVID_LDA\\code\\yxu\\2021analyses")

library(rstan);library(data.table); library(tidyverse); library(splines); library(zoo)
library(parallel) # for mclapply
library(Rcpp) # install.packages("RcppArmadillo")
Rcpp::sourceCpp("cfun_working.cpp")
#source("Code3 Imputation_functions.R")

# global parameters
nit = 1000
nwup = 500
nchain = 4
npost = (nit-nwup)*nchain
seednum = 1

nrf = 5
Tl = 21 # max time_day


#load("S:\\COVID_LDA\\code\\yxu\\2021analyses\\mod_data_TrtMod_20210923.RData")
load("mod_data_TrtMod_20210923.RData")
tdat = copy(dat)
rm(dat)

# exclude critically_ill_preadmit == 1
tdat = tdat[critical_ill_preadmit == 0,]

# restrict time span
tdat = tdat[time_day > 0 & time_day <= 21,]

# exclude people with non-consecutive outcome measurements
tmp = copy(tdat)
tmp[, ct := sum(!is.na(Yq)), by=fID]
tmp = tmp[!is.na(Yq),]
tmp[, maxt := max(time_day), by=fID]
excID = unique(tmp[maxt!=ct,fID]); rm(tmp)
`%ni%` <- Negate(`%in%`)
tdat = tdat[fID %ni% excID,]

# make sure each included person has at least one record contributing to modeling all of (Y,A,E)
tdat[is.na(Yq_lag) & !is.na(A_model), A_model := NA]
tdat[, numY := sum(!is.na(Yq)), by = fID]
tdat[, numA := sum(!is.na(A_model)), by = fID]
tdat[, numE := sum(!is.na(E_model)), by = fID]
tdat = tdat[numY>0 & numA>0 & numE>0,]# 63456, 6882 ppl -> 34004, 4909 ppl

# define 1df interaction
tdat[, AYqlag := Alag*Yq_lag]

# center charlson score
tdat[, charlson := charlson_score_non_weighted/11]

# redefine fID
tdat[, fID := rep(1:length(unique(osler_id)), as.numeric(table(osler_id)))]

# define intercept
tdat[, int := 1]

tdatV = tdat %>% select(fID, int,
                    age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                    charlson, critical_ill_preadmit, 
                    maryland_resident, snf_admit,
                    alc_1, smk_1) %>% distinct
tdat = tdat %>% select(fID, spo2_fio2_ratio, time_day, t1,t2,t3,t4,
                       E_model, Yq, A_model, Si,
                       Atime, Yq_lag,  AYqlag,
                       Yqlag1, Yqlag2, AYqlag1, AYqlag2)
tdat = tdat %>% mutate(x = T) %>% select(fID,x) %>% distinct %>% full_join(tibble(x = T,time_day = c(1:Tl))) %>% select(-x) %>%
  left_join(tdat) %>% left_join(tdatV)
rm(tdatV)

tmp = data.frame(ns(tdat$time_day, knots = c(2,6,14), Boundary.knots =c(0,42)) )
tdat[, paste0("t",1:4) := tmp]


### resample data
length(unique(tdat[Si ==0,fID])) # 0 ppl initiated trt t == 0
length(unique(tdat[Si > 0 & Si < 1000,fID])) # 691 ppl initiated trt t>0
length(unique(tdat[Si == 1000,fID])) # 4164 ppl never initiated trt before data closure

#trtID0 = unique(tdat[Si == 0, fID]) 
trtID1 = unique(tdat[Si > 0 & Si < 1000, fID]) 
nontrtID = unique(tdat[Si == 1000, fID]) 

set.seed(seednum)

IDset = sort(c(sample(nontrtID, 500, replace = F),
               sample(trtID1, 500, replace = F)))

vdat = tdat[fID %ni% IDset,]# validation set
tdat = tdat[fID %in% IDset,]# training set

length(unique(tdat[Si ==0,fID])) # 0 ppl initiated trt t == 0
length(unique(tdat[Si > 0 & Si < 1000,fID])) # 500 ppl initiated trt t>0
length(unique(tdat[Si == 1000,fID])) # 500 ppl never initiated trt before data closure

length(unique(vdat[Si ==0,fID])) # 0 ppl initiated trt t == 0
length(unique(vdat[Si > 0 & Si < 1000,fID])) # 191 ppl initiated trt t>0
length(unique(vdat[Si == 1000,fID])) # 3664 ppl never initiated trt before data closure


# further trim down vdat to include only 1000 ppl never initiated trt
trtID1 = unique(vdat[Si > 0 & Si < 1000, fID]) 
nontrtID = unique(vdat[Si == 1000, fID]) 
IDset = sort(c(sample(nontrtID, 200, replace = F),
               trtID1))
vdat = vdat[fID %in% IDset,]

#############################################
attempt = 21
#setwd("S:/COVID_LDA/code/yxu/2021analyses/Model_202109")
#load(paste0("~/WINDOWS/uvdi/Downloads/0930mod1_attempt",attempt,".RData"))

#setwd("./workspace/Storage/yxu143/persistent/LDA Project Forward/2021analyses")
load(paste0("0930mod1_attempt",attempt,".RData"))

res = rstan::extract(fit, permuted = T)


# need to check two things:
# 1. Yq_lag at t = condTl cannot be missing
# 2. any missingness in Yq between day 1 to day condTl-1? 
#    need special processing of the likelihood if there is any missingness

i=1; tdat_i = tdat[fID==i ,]
impl1 = imputei(tdat, seednum = 10, i , a = 5, condTl = 3, bA = 0, res, attempt = 21)
impl2 = imputei(tdat, seednum = 10, i , a = 10, condTl = 3, bA = 0, res, attempt = 21)

png(paste0(getwd(),"/i",i,"type",attempt,"bA",bA,"condTl",condTl,".png"), width = 700, height = 400) 
#full plot parameterization: m=npost, tick=0, greyscale=0.05, fullobs = T

par(mfrow = c(1,2))
demoplot(m=npost, tick=0, greyscale=0.05, fullobs = T, 
         Yimpl =  backscale_ref(impl1[(Tl+1):(2*Tl),],refY), 
         Eimpl = impl1[1:Tl,], 
         Yiall_og = backscale_ref(tdat_i$Yq, refY), 
         endstatus = max(tdat_i$E_model, na.rm=T))

demoplot(m=npost, tick=0, greyscale=0.05, fullobs = F, 
         Yimpl =  backscale_ref(impl2[(Tl+1):(2*Tl),],refY), 
         Eimpl = impl2[1:Tl,], 
         Yiall_og = backscale_ref(tdat_i$Yq, refY), 
         endstatus = max(tdat_i$E_model, na.rm=T))

dev.off()



Eimpl = impl1[1:Tl,]
Yimpl =  backscale_ref(impl1[(Tl+1):(2*Tl),],refY)
tdat_i = tdat[fID==i ,]
endstatus = max(tdat_i$E_model, na.rm=T)
Yiall_og = backscale_ref(tdat_i$Yq, refY)
demoplot(m=20, tick=0.1, greyscale=1, fullobs = T, Yimpl, Eimpl, Yiall_og, endstatus)


######################################################

### Check 1 -- passed!

# For two regimes initiation on day 5 vs day 10, conditional on history up to day 2 (condTl = 3)
# the imputed trajectories for overlapped days with same history (day 3,4,5) should be the same 
# for each jth simulation, under the same seed, bA, and model (attempt)

impl5  = imputei(tdat,seednum = 10, i = 1, a = 5, condTl = 3, bA = 0, res, attempt = 21)
impl10 = imputei(tdat,seednum = 10, i = 1, a = 10, condTl = 3, bA = 0, res, attempt = 21)

all(impl5[c(3:5,Tl+3:5),] == impl10[c(3:5,Tl+3:5),], na.rm=T) #TRUE

### Check 2 -- seems alright

# Does the backscaled Yq match the original spo2 ratio?
tdat[fID==1,c("time_day","spo2_fio2_ratio", "Yq"), with=F]
Yimpl =  backscale_ref(impl[(Tl+1):(2*Tl),],refY)
View(cbind(impl[(Tl+1):(2*Tl),1], Yimpl[,1]))

### Check 3 

# Range of spo2-fio2 ratio when discharge or death happen? look at tdat
event_biomarker = tdat[!is.na(E_model) & E_model > 0,  spo2_fio2_ratio]
summary(event_biomarker)
#Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
#32.0   328.0   460.0   378.6   475.0   500.0     138 
mean(event_biomarker <= 200 , na.rm=T) # 13.67%
rm(event_biomarker)

### Create a function for plotting

### For investigating influence via RF, have to do probabilistic sequence of treatment assignment
### instead of deterministic seq, b/c we hope to see how parameters influence counterfactuals
### but not actual static treatment assignment, which is not likely in reality. 
### Outcome being cumulative hazard of 14 days mortality, factors being baseline characteristics,
### <bA's>, betas, Gs -- all that does not vary by time since admission.
### 

library(zoo)
na.locf(Eimp[1,], direction = "down")
Eimpfill = t(apply(Eimp, 1, function(x) na.locf(x)))

impmat = compare_next_impute(tdat, seednum=10, i=3, condTl=5, bA=0, 
                             res, attempt=21)
compare_next_plot(m=200,tick=0, greyscale=0.08, fullobs=T, 
                   impmat, backscale = F, tdat, i=3)

x = tdat$Yq_lag
plot()
res$beta_A[,18]

         
# subset of posteriors
# Eimp into a verctor
# no setNA
# na.locf of Eimp matrix for calculating cumulative discharge/death
# given (i,j,h), h be history, i be person, j be impute forward length, summarize 
#   the contribution to MSE, pE1, and pE2 for each lth posterior, i.e. 3 vectors of length npost
#   SET Tl to MAX J, return 3 x npost x maxJ for each run of imputei for person i and history h
# subset npost and add Tl to argument
#
impl5  = imputei(tdat,seednum = 10, i = 1, a = 5, condTl = 3, bA = 0, res, attempt = 21)
impl10 = imputei(tdat,seednum = 10, i = 6, a = NULL, condTl = 1, bA = 0, res, attempt = 21)



# training set accuracy

dat = copy(tdat)

set.seed(1)
post_idx = sort(sample(1:npost, 1000, replace = F))

idlist = unique(dat$fID)
hvec = c(2,4,6)
jvec = c(2,4,6)

pdf("Accuracy_t.pdf")
attempt = 21 # var = 1
load(paste0("0930mod1_attempt",attempt,".RData"))
res = rstan::extract(fit, permuted = T)

pdS = calc_accuracy(dat, idlist, post_idx, res, hvec, jvec,attempt, bA = NA)
pdS$Time = paste0(pdS$j+pdS$h, "|", pdS$h)
pdS$Time <- as.character(pdS$Time)
pdS$Time <- factor(pdS$Time, levels=unique(pdS$Time))
pS = ggplot(pdS, aes(x=Time, y=Accuracy, colour=Outcome)) +
  geom_errorbar(aes(ymin=p025, ymax=p975), width=.1) +  
  geom_point() +
  geom_point(aes(y=observed, colour=Outcome))
plot(pS)

attempt = 22 # var = 0.01
load(paste0("0930mod1_attempt",attempt,".RData"))
res = rstan::extract(fit, permuted = T)

pdS = calc_accuracy(dat, idlist, post_idx, res, hvec, jvec,attempt, bA = NA)
pdS$Time = paste0(pdS$j+pdS$h, "|", pdS$h)
pdS$Time <- as.character(pdS$Time)
pdS$Time <- factor(pdS$Time, levels=unique(pdS$Time))
pS = ggplot(pdS, aes(x=Time, y=Accuracy, colour=Outcome)) +
  geom_errorbar(aes(ymin=p025, ymax=p975), width=.1) +  
  geom_point() +
  geom_point(aes(y=observed, colour=Outcome))
plot(pS)
dev.off()

# validation set accuracy

dat = copy(vdat)

set.seed(1)
post_idx = sort(sample(1:npost, 1000, replace = F))

idlist = unique(dat$fID)
hvec = c(2,4,6)
jvec = c(2,4,6)

pdf("Accuracy_v.pdf")
attempt = 21 # var = 1
load(paste0("0930mod1_attempt",attempt,".RData"))
res = rstan::extract(fit, permuted = T)

pdS = calc_accuracy(dat, idlist, post_idx, res, hvec, jvec,attempt, bA = NA)
pdS$Time = paste0(pdS$j+pdS$h, "|", pdS$h)
pdS$Time <- as.character(pdS$Time)
pdS$Time <- factor(pdS$Time, levels=unique(pdS$Time))
pS = ggplot(pdS, aes(x=Time, y=Accuracy, colour=Outcome)) +
  geom_errorbar(aes(ymin=p025, ymax=p975), width=.1) +  
  geom_point() +
  geom_point(aes(y=observed, colour=Outcome))
plot(pS)

attempt = 22 # var = 0.01
load(paste0("0930mod1_attempt",attempt,".RData"))
res = rstan::extract(fit, permuted = T)

pdS = calc_accuracy(dat, idlist, post_idx, res, hvec, jvec,attempt, bA = NA)
pdS$Time = paste0(pdS$j+pdS$h, "|", pdS$h)
pdS$Time <- as.character(pdS$Time)
pdS$Time <- factor(pdS$Time, levels=unique(pdS$Time))
pS = ggplot(pdS, aes(x=Time, y=Accuracy, colour=Outcome)) +
  geom_errorbar(aes(ymin=p025, ymax=p975), width=.1) +  
  geom_point() +
  geom_point(aes(y=observed, colour=Outcome))
plot(pS)
dev.off()



# FINAL validation set accuracy

dat = copy(vdat)

set.seed(1)
post_idx = sort(sample(1:npost, 1000, replace = F))

idlist = unique(dat$fID)
hvec = c(2,4,6)
jvec = c(2,4,6)

pdf("Accuracy_var1_v.pdf")
attempt = 21 # var = 1
load(paste0("0930mod1_attempt",attempt,".RData"))
res = rstan::extract(fit, permuted = T)

for(bA in c(-0.67,0,0.67,NA)){
  pdS = calc_accuracy(dat, idlist, post_idx, res, hvec, jvec,attempt, bA)
  pdS$Time = paste0(pdS$j+pdS$h, "|", pdS$h)
  pdS$Time <- as.character(pdS$Time)
  pdS$Time <- factor(pdS$Time, levels=unique(pdS$Time))
  pS = ggplot(pdS, aes(x=Time, y=Accuracy, colour=Outcome)) +
    geom_errorbar(aes(ymin=p025, ymax=p975), width=.1) +  
    geom_point() +
    geom_point(aes(y=observed, colour=Outcome))
  plot(pS)
}
dev.off()

pdf("Accuracy_varp01_v.pdf")
attempt = 22 # var = 0.01
load(paste0("0930mod1_attempt",attempt,".RData"))
res = rstan::extract(fit, permuted = T)

for(bA in c(-0.067,0,0.067,NA)){
  pdS = calc_accuracy(dat, idlist, post_idx, res, hvec, jvec,attempt, bA )
  pdS$Time = paste0(pdS$j+pdS$h, "|", pdS$h)
  pdS$Time <- as.character(pdS$Time)
  pdS$Time <- factor(pdS$Time, levels=unique(pdS$Time))
  pS = ggplot(pdS, aes(x=Time, y=Accuracy, colour=Outcome)) +
    geom_errorbar(aes(ymin=p025, ymax=p975), width=.1) +  
    geom_point() +
    geom_point(aes(y=observed, colour=Outcome))
  plot(pS)
}
dev.off()
