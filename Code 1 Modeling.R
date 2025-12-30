# a) covariates include all baseline features, 4 df time, 1 df Atime, 2 df Yqlag
# b) critical_ill_preadmit == 0, time window [1,21]
# c) sample Sigma as in Stan tutorial, tau*L*L'*tau with cauchy for tau and LKJ prior for L
# d) shared random intercept between E1 (+bE) and E2 (-bE), bE_0
# e) resample data -- 500 no trt, 500 trt after day 0
#    every included person need to have at least one obs for Y, A, and E

# attempt 21: restrict var(bA_0) = var(bE_0) = 1 
# attempt 22: restrict var(bA_0) = var(bE_0) = 0.01

if(attempt == 21){
  nit = 1000
  nwup = 500
  seednum = 1
  
  nrf = 5
  
  setwd("./Storage/yxu143/persistent/LDA Project Forward/2021analyses")
  setwd("./workspace/Storage/yxu143/persistent/LDA Project Forward/2021analyses")
  #setwd("S:\\COVID_LDA\\code\\yxu\\2021analyses")
  library(rstan);library(data.table)
  
  #load("S:\\COVID_LDA\\code\\yxu\\2021analyses\\mod_data_TrtMod_20210923.RData")
  load("mod_data_TrtMod_20210923.RData")  # for refY
  load("mod_data_TrtMod_20210923_dat.RData") # for dat with t_s splines
  tdat = copy(dat)
  rm(dat)
  
  # exclude critically_ill_preadmit == 1
  tdat = tdat[critical_ill_preadmit == 0,]
  
  # restrict time span
  tdat = tdat[time_day > 0 & time_day <= 21,]
  
  # make sure each included person has at least one record contributing to modeling all of (Y,A,E)
  tdat[is.na(Yq_lag) & !is.na(A_model), A_model := NA]
  tdat[, numY := sum(!is.na(Yq)), by = fID]
  tdat[, numA := sum(!is.na(A_model)), by = fID]
  tdat[, numE := sum(!is.na(E_model)), by = fID]
  tdat = tdat[numY>0 & numA>0 & numE>0,]# 63456, 6882 ppl -> 34004, 4909 ppl
  
  
  ### resample data
  length(unique(tdat[Si ==0,fID])) # 494 ppl initiated trt t == 0
  length(unique(tdat[Si > 0 & Si < 1000,fID])) # 699 ppl initiated trt t>0
  length(unique(tdat[Si == 1000,fID])) # 4210 ppl never initiated trt before data closure
  
  #trtID0 = unique(tdat[Si == 0, fID]) 
  trtID1 = unique(tdat[Si > 0 & Si < 1000, fID]) 
  nontrtID = unique(tdat[Si == 1000, fID]) 
  
  set.seed(seednum)
  
  IDset = sort(c(sample(nontrtID, 500, replace = F),
                 sample(trtID1, 500, replace = F)))
  tdat = tdat[fID %in% IDset,]
  
  # define 1df interaction
  tdat[, AYqlag := Alag*Yq_lag]
  
  # center charlson score
  tdat[, charlson := charlson_score_non_weighted/11]
  
  # redefine fID
  tdat[, fID := rep(1:length(unique(osler_id)), as.numeric(table(osler_id)))]
  
  #E
  tmp = tdat[!is.na(E_model) & !is.na(Yq_lag),list(fID, time_day, E_model, 
                                                   age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                                                   charlson, critical_ill_preadmit, 
                                                   maryland_resident, snf_admit,
                                                   alc_1, smk_1,
                                                   t1,t2,t3,t4, t_s1,t_s2, Yq_lag,  AYqlag,
                                                   Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xE = tmp[,list(age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                 charlson, snf_admit, alc_1, smk_1, 
                 t1,t2,t3,t4,  t_s1, t_s2, Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xE = as.matrix(xE)
  xE = cbind(1,xE); colnames(xE)[1] = "int"
  EID = tmp$fID
  Evec = tmp$E
  
  #Y
  tmp = tdat[!is.na(Yq) & !is.na(Yq_lag),list(fID, time_day, Yq, 
                             age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                             charlson, critical_ill_preadmit, 
                             maryland_resident, snf_admit,
                             alc_1, smk_1,
                             t1,t2,t3,t4, t_s1, t_s2, Atime,
                             Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xY = tmp[,list(age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                 charlson, snf_admit, alc_1, smk_1, 
                 t1,t2,t3,t4, t_s1, t_s2,Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xY = as.matrix(xY)
  xY = cbind(1,xY); colnames(xY)[1] = "int"
  zY = cbind(tmp$time_day, tmp$Atime)
  YID = tmp$fID
  Yvec = tmp$Yq
  
  #A
  tmp = tdat[!is.na(A_model) & !is.na(Yq_lag),list(fID, time_day, A_model, 
                                                   age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                                                   charlson, critical_ill_preadmit, 
                                                   maryland_resident, snf_admit,
                                                   alc_1, smk_1,
                                                   t1,t2,t3,t4,  Yq_lag, Yqlag1, Yqlag2)]
  
  xA = tmp[, list(age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                  charlson, snf_admit, alc_1, smk_1, 
                  t1,t2,t3,t4, Yqlag1, Yqlag2)] 
  xA = as.matrix(xA)
  xA = cbind(1,xA); colnames(xA)[1] = "int"
  AID = tmp$fID
  Avec = tmp$A_model
  
  dat = list(Nsubs = max(tdat$fID),
             Nobs_E = nrow(xE), Npreds_E = ncol(xE), subject_E = EID,
             Nobs_Y = nrow(xY), Npreds_Y = ncol(xY), subject_Y = YID,
             Nobs_A = nrow(xA), Npreds_A = ncol(xA), subject_A = AID,
             nU = nrf,
             K = 2, 
             E = Evec+1, x_E = xE,
             Y = Yvec, x_Y = xY, z_Y = zY,
             A = Avec, x_A = xA )
  
  rm(tdat,tmp,xA,xE,xY,zY,AID,Avec,YID,Yvec,EID,Evec)
  gc()
  
  scode = "
data {
  int<lower=0> Nsubs;

  int<lower=0> Nobs_E;
  int<lower=0> Npreds_E;
  int<lower=1, upper=Nsubs> subject_E[Nobs_E];

  int<lower=0> Nobs_Y;
  int<lower=0> Npreds_Y;
  int<lower=1, upper=Nsubs> subject_Y[Nobs_Y];

  int<lower=0> Nobs_A;
  int<lower=0> Npreds_A;
  int<lower=1, upper=Nsubs> subject_A[Nobs_A];

  int<lower=0> nU; // number of random coefficients, K+4s

  int<lower=0> K; // number of categorical latents, 2
  int<lower=1, upper=1+K> E[Nobs_E];
  matrix[Nobs_E,Npreds_E] x_E;

  vector[Nobs_Y] Y;
  matrix[Nobs_Y,Npreds_Y] x_Y;
  matrix[Nobs_Y,2] z_Y;

  int<lower=0, upper=1> A[Nobs_A];
  matrix[Nobs_A,Npreds_A] x_A;

}
parameters {

  matrix[nU, Nsubs] z;
  cholesky_factor_corr[nU] L_Omega;

  //changed for fixed Gcat
  vector<lower=0,upper=pi()/2>[3] tau_unif;

  vector[Npreds_E] beta_E[K];

  vector[Npreds_Y] beta_Y;
  real<lower=0> var_e; // variance of e in Y equation

  vector[Npreds_A] beta_A;

}
transformed parameters {

  matrix[Nsubs, nU] U; // b0(E1),...,b0(EK), b0(Y), b1(Y), b2(Y), b0(A)
  vector<lower=0>[nU] tau;     // prior scale
  cov_matrix[nU] Sig;
  matrix[nU,nU] tauL;
  
  matrix[Nobs_E,K] x_beta_E;
  real<lower=0> psi[Nobs_E,K+1];
  vector<lower=0,upper=1>[K+1] prob_E[Nobs_E];

  vector[Nobs_Y] x_beta_Y;
  real<lower=0> sd_e; // sd; sqrt of var_e

  vector[Nobs_A] x_beta_A;
  
  //changed for fixed Gcat
  for (k in 1:3) tau[k+1] = 2.5 * tan(tau_unif[k]); // Cauchy(0,2.5)|tau[k]>0
  tau[1] = 1; //E
  tau[nU] = 1; //A
  
  tauL = diag_pre_multiply(tau,L_Omega);
  Sig = tcrossprod(tauL);
  
  U = (tauL * z)'; // U[n] ~ N(0, diag(tau)*L*L'*diag(tau))

  for(n in 1:Nobs_E){
    x_beta_E[n,1] = x_E[n] * beta_E[1] + U[subject_E[n],1];
    x_beta_E[n,2] = x_E[n] * beta_E[2] - U[subject_E[n],1];
  }

  // softmax for prob_E
  for(n in 1:Nobs_E){
    psi[n,1] = 1;
    for(k in 2:(K+1)){
      psi[n,k] = exp(x_beta_E[n,k-1]);
      psi[n,1] = psi[n,1] + psi[n,k];
    }
    prob_E[n,1] = 1/psi[n,1];
     for(k in 2:(K+1)){
       prob_E[n,k] = psi[n,k]*prob_E[n,1];
    }
  }

  for(n in 1:Nobs_Y){
    x_beta_Y[n] = x_Y[n] * beta_Y + U[subject_Y[n],2] + z_Y[n,1]*U[subject_Y[n],3] + z_Y[n,2]*U[subject_Y[n],4];
  }

  for(n in 1:Nobs_A){
    x_beta_A[n] = x_A[n] * beta_A + U[subject_A[n],nU];
  }

  sd_e = sqrt(var_e); // sd_e in Y~normal(.,sd_e), var_e used for sampling

}
model {

  to_vector(z) ~ normal(0,1);
  L_Omega ~ lkj_corr_cholesky(2);

  for(n in 1:Nobs_E){
    E[n] ~ categorical(prob_E[n]);
  }

  Y ~ normal( x_beta_Y, sd_e );

  A ~ bernoulli_logit( x_beta_A );

  for(k in 1:K){
    beta_E[k] ~ normal(0,10); // mean, sd
  }
  beta_Y ~ normal(0,10);
  beta_A ~ normal(0,10);

  var_e ~ inv_gamma(0.01,0.01);

}
"

# Delete existing mod.stan
fn <- "mod21.stan"
if (file.exists(fn))  file.remove(fn)

# Write a new one
writeLines(scode, fn)
rstan:::rstudio_stanc(fn)

options(mc.cores = 4) #parallel::detectCores()
fit = stan(file = "mod21.stan", data = dat,
           pars = c("var_e","beta_E","beta_A","beta_Y","Sig") , include = T,
           chains = 4, iter = nit, warmup = nwup, thin = 1, seed = seednum)
res = extract(fit, permuted = T)
save(fit,res, file  = "20220316mod1_attempt21.RData")

}

if(attempt == 22){
  nit = 1000
  nwup = 500
  seednum = 1
  
  nrf = 5
  
  setwd("./Storage/yxu143/persistent/LDA Project Forward/2021analyses")
  setwd("./workspace/Storage/yxu143/persistent/LDA Project Forward/2021analyses")
  #setwd("S:\\COVID_LDA\\code\\yxu\\2021analyses")
  library(rstan);library(data.table)
  
  #load("S:\\COVID_LDA\\code\\yxu\\2021analyses\\mod_data_TrtMod_20210923.RData")
  load("mod_data_TrtMod_20210923.RData")  # for refY
  load("mod_data_TrtMod_20210923_dat.RData") # for dat with t_s splines
  tdat = copy(dat)
  rm(dat)
  
  # exclude critically_ill_preadmit == 1
  tdat = tdat[critical_ill_preadmit == 0,]
  
  # restrict time span
  tdat = tdat[time_day > 0 & time_day <= 21,]
  
  # make sure each included person has at least one record contributing to modeling all of (Y,A,E)
  tdat[is.na(Yq_lag) & !is.na(A_model), A_model := NA]
  tdat[, numY := sum(!is.na(Yq)), by = fID]
  tdat[, numA := sum(!is.na(A_model)), by = fID]
  tdat[, numE := sum(!is.na(E_model)), by = fID]
  tdat = tdat[numY>0 & numA>0 & numE>0,]# 63456, 6882 ppl -> 34004, 4909 ppl
  
  
  ### resample data
  length(unique(tdat[Si ==0,fID])) # 494 ppl initiated trt t == 0
  length(unique(tdat[Si > 0 & Si < 1000,fID])) # 699 ppl initiated trt t>0
  length(unique(tdat[Si == 1000,fID])) # 4210 ppl never initiated trt before data closure
  
  #trtID0 = unique(tdat[Si == 0, fID]) 
  trtID1 = unique(tdat[Si > 0 & Si < 1000, fID]) 
  nontrtID = unique(tdat[Si == 1000, fID]) 
  
  set.seed(seednum)
  
  IDset = sort(c(sample(nontrtID, 500, replace = F),
                 sample(trtID1, 500, replace = F)))
  tdat = tdat[fID %in% IDset,]
  
  # define 1df interaction
  tdat[, AYqlag := Alag*Yq_lag]
  
  # center charlson score
  tdat[, charlson := charlson_score_non_weighted/11]
  
  # redefine fID
  tdat[, fID := rep(1:length(unique(osler_id)), as.numeric(table(osler_id)))]
  
  #E
  tmp = tdat[!is.na(E_model) & !is.na(Yq_lag),list(fID, time_day, E_model, 
                                                   age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                                                   charlson, critical_ill_preadmit, 
                                                   maryland_resident, snf_admit,
                                                   alc_1, smk_1,
                                                   t1,t2,t3,t4, t_s1, t_s2, Yq_lag,  AYqlag,
                                                   Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xE = tmp[,list(age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                 charlson, snf_admit, alc_1, smk_1, 
                 t1,t2,t3,t4, t_s1, t_s2, Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xE = as.matrix(xE)
  xE = cbind(1,xE); colnames(xE)[1] = "int"
  EID = tmp$fID
  Evec = tmp$E
  
  #Y
  tmp = tdat[!is.na(Yq) & !is.na(Yq_lag),list(fID, time_day, Yq, 
                             age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                             charlson, critical_ill_preadmit, 
                             maryland_resident, snf_admit,
                             alc_1, smk_1,
                             t1,t2,t3,t4, t_s1, t_s2, Atime,
                             Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xY = tmp[,list(age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                 charlson, snf_admit, alc_1, smk_1, 
                 t1,t2,t3,t4, t_s1, t_s2,Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xY = as.matrix(xY)
  xY = cbind(1,xY); colnames(xY)[1] = "int"
  zY = cbind(tmp$time_day, tmp$Atime)
  YID = tmp$fID
  Yvec = tmp$Yq
  
  #A
  tmp = tdat[!is.na(A_model) & !is.na(Yq_lag),list(fID, time_day, A_model, 
                                                   age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                                                   charlson, critical_ill_preadmit, 
                                                   maryland_resident, snf_admit,
                                                   alc_1, smk_1,
                                                   t1,t2,t3,t4,  Yq_lag, Yqlag1, Yqlag2)]
  
  xA = tmp[, list(age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                  charlson, snf_admit, alc_1, smk_1, 
                  t1,t2,t3,t4, Yqlag1, Yqlag2)] 
  xA = as.matrix(xA)
  xA = cbind(1,xA); colnames(xA)[1] = "int"
  AID = tmp$fID
  Avec = tmp$A_model
  
  dat = list(Nsubs = max(tdat$fID),
             Nobs_E = nrow(xE), Npreds_E = ncol(xE), subject_E = EID,
             Nobs_Y = nrow(xY), Npreds_Y = ncol(xY), subject_Y = YID,
             Nobs_A = nrow(xA), Npreds_A = ncol(xA), subject_A = AID,
             nU = nrf,
             K = 2, 
             E = Evec+1, x_E = xE,
             Y = Yvec, x_Y = xY, z_Y = zY,
             A = Avec, x_A = xA )
  
  rm(tdat,tmp,xA,xE,xY,zY,AID,Avec,YID,Yvec,EID,Evec)
  gc()
  
  scode = "
data {
  int<lower=0> Nsubs;

  int<lower=0> Nobs_E;
  int<lower=0> Npreds_E;
  int<lower=1, upper=Nsubs> subject_E[Nobs_E];

  int<lower=0> Nobs_Y;
  int<lower=0> Npreds_Y;
  int<lower=1, upper=Nsubs> subject_Y[Nobs_Y];

  int<lower=0> Nobs_A;
  int<lower=0> Npreds_A;
  int<lower=1, upper=Nsubs> subject_A[Nobs_A];

  int<lower=0> nU; // number of random coefficients, K+4s

  int<lower=0> K; // number of categorical latents, 2
  int<lower=1, upper=1+K> E[Nobs_E];
  matrix[Nobs_E,Npreds_E] x_E;

  vector[Nobs_Y] Y;
  matrix[Nobs_Y,Npreds_Y] x_Y;
  matrix[Nobs_Y,2] z_Y;

  int<lower=0, upper=1> A[Nobs_A];
  matrix[Nobs_A,Npreds_A] x_A;

}
parameters {

  matrix[nU, Nsubs] z;
  cholesky_factor_corr[nU] L_Omega;

  //changed for fixed Gcat
  vector<lower=0,upper=pi()/2>[3] tau_unif;

  vector[Npreds_E] beta_E[K];

  vector[Npreds_Y] beta_Y;
  real<lower=0> var_e; // variance of e in Y equation

  vector[Npreds_A] beta_A;

}
transformed parameters {

  matrix[Nsubs, nU] U; // b0(E1),...,b0(EK), b0(Y), b1(Y), b2(Y), b0(A)
  vector<lower=0>[nU] tau;     // prior scale
  cov_matrix[nU] Sig;
  matrix[nU,nU] tauL;
  
  matrix[Nobs_E,K] x_beta_E;
  real<lower=0> psi[Nobs_E,K+1];
  vector<lower=0,upper=1>[K+1] prob_E[Nobs_E];

  vector[Nobs_Y] x_beta_Y;
  real<lower=0> sd_e; // sd; sqrt of var_e

  vector[Nobs_A] x_beta_A;
  
  //changed for fixed Gcat
  for (k in 1:3) tau[k+1] = 2.5 * tan(tau_unif[k]); // Cauchy(0,2.5)|tau[k]>0
  tau[1] = 0.1; //E
  tau[nU] = 0.1; //A
  
  tauL = diag_pre_multiply(tau,L_Omega);
  Sig = tcrossprod(tauL);
  
  U = (tauL * z)'; // U[n] ~ N(0, diag(tau)*L*L'*diag(tau))

  for(n in 1:Nobs_E){
    x_beta_E[n,1] = x_E[n] * beta_E[1] + U[subject_E[n],1];
    x_beta_E[n,2] = x_E[n] * beta_E[2] - U[subject_E[n],1];
  }

  // softmax for prob_E
  for(n in 1:Nobs_E){
    psi[n,1] = 1;
    for(k in 2:(K+1)){
      psi[n,k] = exp(x_beta_E[n,k-1]);
      psi[n,1] = psi[n,1] + psi[n,k];
    }
    prob_E[n,1] = 1/psi[n,1];
     for(k in 2:(K+1)){
       prob_E[n,k] = psi[n,k]*prob_E[n,1];
    }
  }

  for(n in 1:Nobs_Y){
    x_beta_Y[n] = x_Y[n] * beta_Y + U[subject_Y[n],2] + z_Y[n,1]*U[subject_Y[n],3] + z_Y[n,2]*U[subject_Y[n],4];
  }

  for(n in 1:Nobs_A){
    x_beta_A[n] = x_A[n] * beta_A + U[subject_A[n],nU];
  }

  sd_e = sqrt(var_e); // sd_e in Y~normal(.,sd_e), var_e used for sampling

}
model {

  to_vector(z) ~ normal(0,1);
  L_Omega ~ lkj_corr_cholesky(2);

  for(n in 1:Nobs_E){
    E[n] ~ categorical(prob_E[n]);
  }

  Y ~ normal( x_beta_Y, sd_e );

  A ~ bernoulli_logit( x_beta_A );

  for(k in 1:K){
    beta_E[k] ~ normal(0,10); // mean, sd
  }
  beta_Y ~ normal(0,10);
  beta_A ~ normal(0,10);

  var_e ~ inv_gamma(0.01,0.01);

}
"

# Delete existing mod.stan
fn <- "mod22.stan"
if (file.exists(fn))  file.remove(fn)

# Write a new one
writeLines(scode, fn)
rstan:::rstudio_stanc(fn)

options(mc.cores = 4) #parallel::detectCores()
fit = stan(file = "mod22.stan", data = dat,
           pars = c("var_e","beta_E","beta_A","beta_Y","Sig") , include = T,
           chains = 4, iter = nit, warmup = nwup, thin = 1, seed = seednum)
res = extract(fit, permuted = T)
save(fit, res, file  = "20220316mod1_attempt22.RData")

}

if(attempt == 23){
  nit = 1000
  nwup = 500
  seednum = 1
  
  nrf = 3
  
  setwd("./Storage/yxu143/persistent/LDA Project Forward/2021analyses")
  setwd("./workspace/Storage/yxu143/persistent/LDA Project Forward/2021analyses")
  #setwd("S:\\COVID_LDA\\code\\yxu\\2021analyses")
  library(rstan);library(data.table)
  
  #load("S:\\COVID_LDA\\code\\yxu\\2021analyses\\mod_data_TrtMod_20210923.RData")
  load("mod_data_TrtMod_20210923.RData")  # for refY
  load("mod_data_TrtMod_20210923_dat.RData") # for dat with t_s splines
  tdat = copy(dat)
  rm(dat)
  
  # exclude critically_ill_preadmit == 1
  tdat = tdat[critical_ill_preadmit == 0,]
  
  # restrict time span
  tdat = tdat[time_day > 0 & time_day <= 21,]
  
  # make sure each included person has at least one record contributing to modeling all of (Y,A,E)
  tdat[is.na(Yq_lag) & !is.na(A_model), A_model := NA]
  tdat[, numY := sum(!is.na(Yq)), by = fID]
  tdat[, numA := sum(!is.na(A_model)), by = fID]
  tdat[, numE := sum(!is.na(E_model)), by = fID]
  tdat = tdat[numY>0 & numA>0 & numE>0,]# 63456, 6882 ppl -> 34004, 4909 ppl
  
  
  ### resample data
  length(unique(tdat[Si ==0,fID])) # 494 ppl initiated trt t == 0
  length(unique(tdat[Si > 0 & Si < 1000,fID])) # 699 ppl initiated trt t>0
  length(unique(tdat[Si == 1000,fID])) # 4210 ppl never initiated trt before data closure
  
  #trtID0 = unique(tdat[Si == 0, fID]) 
  trtID1 = unique(tdat[Si > 0 & Si < 1000, fID]) 
  nontrtID = unique(tdat[Si == 1000, fID]) 
  
  set.seed(seednum)
  
  IDset = sort(c(sample(nontrtID, 500, replace = F),
                 sample(trtID1, 500, replace = F)))
  tdat = tdat[fID %in% IDset,]
  
  # define 1df interaction
  tdat[, AYqlag := Alag*Yq_lag]
  
  # center charlson score
  tdat[, charlson := charlson_score_non_weighted/11]
  
  # redefine fID
  tdat[, fID := rep(1:length(unique(osler_id)), as.numeric(table(osler_id)))]
  
  #E
  tmp = tdat[!is.na(E_model) & !is.na(Yq_lag),list(fID, time_day, E_model, 
                                                   age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                                                   charlson, critical_ill_preadmit, 
                                                   maryland_resident, snf_admit,
                                                   alc_1, smk_1,
                                                   t1,t2,t3,t4, t_s1, t_s2, Yq_lag,  AYqlag,
                                                   Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xE = tmp[,list(age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                 charlson, snf_admit, alc_1, smk_1, 
                 t1,t2,t3,t4, t_s1, t_s2, Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xE = as.matrix(xE)
  xE = cbind(1,xE); colnames(xE)[1] = "int"
  EID = tmp$fID
  Evec = tmp$E
  
  #Y
  tmp = tdat[!is.na(Yq) & !is.na(Yq_lag),list(fID, time_day, Yq, 
                                              age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                                              charlson, critical_ill_preadmit, 
                                              maryland_resident, snf_admit,
                                              alc_1, smk_1,
                                              t1,t2,t3,t4, t_s1, t_s2, Atime,
                                              Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xY = tmp[,list(age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                 charlson, snf_admit, alc_1, smk_1, 
                 t1,t2,t3,t4, t_s1, t_s2,Yqlag1, Yqlag2, AYqlag1, AYqlag2)]
  xY = as.matrix(xY)
  xY = cbind(1,xY); colnames(xY)[1] = "int"
  zY = cbind(tmp$time_day, tmp$Atime)
  YID = tmp$fID
  Yvec = tmp$Yq
  
  #A
  tmp = tdat[!is.na(A_model) & !is.na(Yq_lag),list(fID, time_day, A_model, 
                                                   age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                                                   charlson, critical_ill_preadmit, 
                                                   maryland_resident, snf_admit,
                                                   alc_1, smk_1,
                                                   t1,t2,t3,t4,  Yq_lag, Yqlag1, Yqlag2)]
  
  xA = tmp[, list(age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                  charlson, snf_admit, alc_1, smk_1, 
                  t1,t2,t3,t4, Yqlag1, Yqlag2)] 
  xA = as.matrix(xA)
  xA = cbind(1,xA); colnames(xA)[1] = "int"
  AID = tmp$fID
  Avec = tmp$A_model
  
  dat = list(Nsubs = max(tdat$fID),
             Nobs_E = nrow(xE), Npreds_E = ncol(xE), subject_E = EID,
             Nobs_Y = nrow(xY), Npreds_Y = ncol(xY), subject_Y = YID,
             Nobs_A = nrow(xA), Npreds_A = ncol(xA), subject_A = AID,
             nU = nrf,
             K = 2, 
             E = Evec+1, x_E = xE,
             Y = Yvec, x_Y = xY, z_Y = zY,
             A = Avec, x_A = xA )
  
  rm(tdat,tmp,xA,xE,xY,zY,AID,Avec,YID,Yvec,EID,Evec)
  gc()
  
  scode = "
data {
  int<lower=0> Nsubs;

  int<lower=0> Nobs_E;
  int<lower=0> Npreds_E;
  int<lower=1, upper=Nsubs> subject_E[Nobs_E];

  int<lower=0> Nobs_Y;
  int<lower=0> Npreds_Y;
  int<lower=1, upper=Nsubs> subject_Y[Nobs_Y];

  int<lower=0> Nobs_A;
  int<lower=0> Npreds_A;
  int<lower=1, upper=Nsubs> subject_A[Nobs_A];

  int<lower=0> nU; // number of random coefficients, K+4s

  int<lower=0> K; // number of categorical latents, 2
  int<lower=1, upper=1+K> E[Nobs_E];
  matrix[Nobs_E,Npreds_E] x_E;

  vector[Nobs_Y] Y;
  matrix[Nobs_Y,Npreds_Y] x_Y;
  matrix[Nobs_Y,2] z_Y;

  int<lower=0, upper=1> A[Nobs_A];
  matrix[Nobs_A,Npreds_A] x_A;
}
parameters {

  matrix[nU, Nsubs] z;
  cholesky_factor_corr[nU] L_Omega;

  //changed for fixed Gcat
  vector<lower=0,upper=pi()/2>[3] tau_unif;

  vector[Npreds_E] beta_E[K];

  vector[Npreds_Y] beta_Y;
  real<lower=0> var_e; // variance of e in Y equation

  vector[Npreds_A] beta_A;

}
transformed parameters {

  matrix[Nsubs, nU] U; // b0(E1),...,b0(EK), b0(Y), b1(Y), b2(Y), b0(A)
  vector<lower=0>[nU] tau;     // prior scale
  
  cov_matrix[nU] Sig;
  matrix[nU,nU] tauL;
  
  matrix[Nobs_E,K] x_beta_E;
  real<lower=0> psi[Nobs_E,K+1];
  vector<lower=0,upper=1>[K+1] prob_E[Nobs_E];

  vector[Nobs_Y] x_beta_Y;
  real<lower=0> sd_e; // sd; sqrt of var_e

  vector[Nobs_A] x_beta_A;
  
  //changed for fixed Gcat
  for (k in 1:nU) tau[k] = 2.5 * tan(tau_unif[k]); // Cauchy(0,2.5)|tau[k]>0
  
  tauL = diag_pre_multiply(tau,L_Omega);
  Sig = tcrossprod(tauL);
  
  U = (tauL * z)'; // U[n] ~ N(0, diag(tau)*L*L'*diag(tau))

  for(n in 1:Nobs_E){
    for(k in 1:K){
      x_beta_E[n,k] = x_E[n] * beta_E[k];
    }
  }

  // softmax for prob_E
  for(n in 1:Nobs_E){
    psi[n,1] = 1;
    for(k in 2:(K+1)){
      psi[n,k] = exp(x_beta_E[n,k-1]);
      psi[n,1] = psi[n,1] + psi[n,k];
    }
    prob_E[n,1] = 1/psi[n,1];
     for(k in 2:(K+1)){
       prob_E[n,k] = psi[n,k]*prob_E[n,1];
    }
  }

  for(n in 1:Nobs_Y){
    x_beta_Y[n] = x_Y[n] * beta_Y + U[subject_Y[n],1] + z_Y[n,1]*U[subject_Y[n],2] + z_Y[n,2]*U[subject_Y[n],3];
  }

  for(n in 1:Nobs_A){
    x_beta_A[n] = x_A[n] * beta_A;
  }

  sd_e = sqrt(var_e); // sd_e in Y~normal(.,sd_e), var_e used for sampling

}
model {

  to_vector(z) ~ normal(0,1);
  L_Omega ~ lkj_corr_cholesky(2);

  for(n in 1:Nobs_E){
    E[n] ~ categorical(prob_E[n]);
  }

  Y ~ normal( x_beta_Y, sd_e );

  A ~ bernoulli_logit( x_beta_A );

  for(k in 1:K){
    beta_E[k] ~ normal(0,10); // mean, sd
  }
  beta_Y ~ normal(0,10);
  beta_A ~ normal(0,10);

  var_e ~ inv_gamma(0.01,0.01);

}
"

# Delete existing mod.stan
fn <- "mod23.stan"
if (file.exists(fn))  file.remove(fn)

# Write a new one
writeLines(scode, fn)
rstan:::rstudio_stanc(fn)

options(mc.cores = 4) #parallel::detectCores()
fit = stan(file = "mod23.stan", data = dat,
           pars = c("var_e","beta_E","beta_A","beta_Y","Sig") , include = T,
           chains = 4, iter = nit, warmup = nwup, thin = 1, seed = seednum)
res = extract(fit, permuted = T)
save(fit, res, file  = "20220316mod1_attempt23.RData")

}