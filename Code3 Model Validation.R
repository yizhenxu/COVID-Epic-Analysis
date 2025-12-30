setwd("./Storage/yxu143/persistent/LDA Project Forward/2021analyses")
#setwd("S:\\COVID_LDA\\code\\yxu\\2021analyses")

library(Rcpp) # install.packages("RcppArmadillo")
Rcpp::sourceCpp("cfun_final.cpp")

source("Code3 Model Validation Functions.R")

# global parameters
nit = 1000
nwup = 500
nchain = 4
npost = (nit-nwup)*nchain
seednum = 1

nrf = 5
Tl = 21 # max time_day


#load("S:\\COVID_LDA\\code\\yxu\\2021analyses\\mod_data_TrtMod_20210923.RData")
load("mod_data_TrtMod_20210923.RData");
library(data.table); library(tidyverse); library(splines); library(zoo)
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
trtID1 = unique(tdat[Si > 0 & Si < 1000, fID]) 
nontrtID = unique(tdat[Si == 1000, fID]) 

set.seed(seednum)

IDset = sort(c(sample(nontrtID, 500, replace = F),
               sample(trtID1, 500, replace = F)))

vdat = tdat[fID %ni% IDset,]# validation set (those not in training set)
tdat = tdat[fID %in% IDset,]# training set

# further trim down vdat to include only 1000 ppl never initiated trt
trtID1 = unique(vdat[Si > 0 & Si < 1000, fID]) 
nontrtID = unique(vdat[Si == 1000, fID]) 
IDset = sort(c(sample(nontrtID, 200, replace = F),
               trtID1))
vdat = vdat[fID %in% IDset,]


length(unique(vdat[Si ==0,fID])) # 0 ppl initiated trt t == 0
length(unique(vdat[Si > 0 & Si < 1000,fID])) # 191 ppl initiated trt t>0
length(unique(vdat[Si == 1000,fID])) # 200 ppl never initiated trt before data closure

#############################################
#############################################

#setwd("S:/COVID_LDA/code/yxu/2021analyses/Model_202109")
#load(paste0("~/WINDOWS/uvdi/Downloads/20220123mod1_attempt",attempt,".RData"))

#setwd("./workspace/Storage/yxu143/persistent/LDA Project Forward/2021analyses")

# validation set accuracy under bA and bE variance being 1 and 0.01

library(parallel) # for mclapply
library(zoo) # for na.locf

dat = copy(vdat)

set.seed(1)
post_idx = sort(sample(1:npost, 1000, replace = F))

idlist = unique(dat$fID)
hvec = c(2,4,6)
jvec = c(2,4,6)

# MSE for biomarker, Correct classification rate for events 
pdf("Accuracy_var1_v_20220123.pdf")
attempt = 21 # var = 1
load(paste0("20220123mod1_attempt",attempt,".RData"))
res = rstan::extract(fit, permuted = T)
bA = NA # use observed A sequence. Alternatively, bA %in% c(-0.67,0,0.67)
pdS = calc_accuracy(dat, idlist, post_idx, res, hvec, jvec,attempt, bA)
pdS$Time = paste0(pdS$j+pdS$h, "|", pdS$h)
pdS$Time <- as.character(pdS$Time)
pdS$Time <- factor(pdS$Time, levels=unique(pdS$Time))
pS = ggplot(pdS, aes(x=Time, y=Accuracy, colour=Outcome)) +
  geom_errorbar(aes(ymin=p025, ymax=p975), width=.1) +  
  geom_point() +
  geom_point(aes(y=observed, colour=Outcome),shape = 2)
plot(pS)
dev.off()

pdf("Accuracy_varp01_v_20220123.pdf")
attempt = 22 # var = 0.01
load(paste0("20220123mod1_attempt",attempt,".RData"))
res = rstan::extract(fit, permuted = T)

bA = NA # use observed A sequence. Alternatively, bA %in% c(-0.067,0,0.067)
pdS = calc_accuracy(dat, idlist, post_idx, res, hvec, jvec,attempt, bA )
pdS$Time = paste0(pdS$j+pdS$h, "|", pdS$h)
pdS$Time <- as.character(pdS$Time)
pdS$Time <- factor(pdS$Time, levels=unique(pdS$Time))
pS = ggplot(pdS, aes(x=Time, y=Accuracy, colour=Outcome)) +
  geom_errorbar(aes(ymin=p025, ymax=p975), width=.1) +  
  geom_point() +
  geom_point(aes(y=observed, colour=Outcome),shape = 2)
plot(pS)

dev.off()


# AUC

attempt = 21 # var = 1
load(paste0("20220123mod1_attempt",attempt,".RData"))
res = rstan::extract(fit, permuted = T)
bA = NA # use observed A sequence. Alternatively, bA %in% c(-0.67,0,0.67)
auc1 = calc_AUC_bayes(dat, idlist, post_idx, res, hvec, jvec,attempt, bA)
auc3 = calc_AUC_freq(dat, idlist, post_idx, res, hvec, jvec,attempt, bA)

attempt = 22 # var = 0.01
load(paste0("20220123mod1_attempt",attempt,".RData"))
res = rstan::extract(fit, permuted = T)
bA = NA # use observed A sequence. Alternatively, bA %in% c(-0.67,0,0.67)
auc2 = calc_AUC_bayes(dat, idlist, post_idx, res, hvec, jvec,attempt, bA)
auc4 = calc_AUC_freq(dat, idlist, post_idx, res, hvec, jvec,attempt, bA)

auc_bayes = cbind(t(auc1[[1]]), t(auc2[[1]]))
print(noquote(auc_bayes))

auc_freq = round(cbind(t(auc3), t(auc4)),2)
print(noquote(auc_freq))
