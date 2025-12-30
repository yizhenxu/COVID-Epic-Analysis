
# post process imputed matrices such that entries after events are NA
set_last_NA = function(npost, Tl, mat, lenlist){
  pmat = lapply(1:npost, function(j){
    rj = mat[j,]
    if(!is.na(lenlist[j]) & lenlist[j]<Tl){
      rj[(lenlist[j]+1):Tl] = NA
    } 
    return(rj)})
  pmat = matrix(unlist(pmat),nrow = npost, byrow = T)
  return(pmat)
}

########## functions for model validation

# given deterministic regime (initiation on day a) and history on days [0,h],
# impute counterfactuals starting on day h+1
imputei_A = function(tdat, i, seednum, post_idx, h, J, res, attempt, bA = NA){
  library(data.table); library(zoo); library(rstan)
  
  tdat_i = tdat[fID==i,]
  if(is.na(tdat_i$Yq_lag[h+1])) return(NULL)
  
  npost = length(post_idx)#length(res$var_e)
  
  condTl = h+1 # h is the number of days of history
  Tl =  h+J #nrow(tdat_i) # number of days to be imputed
  tdat_i = tdat_i[1:Tl,]
  
  if(attempt %in% 21:22) nb = 5 # 21 for var(bE,bA) = 1, 22 for var(bE,bA) = 0.01
  
  # set to-be-imputed values to NA -- 
  # outcomes imputation starts on day condTl, covariates imputation starts on day condTl+1
  
  tdat_i[time_day > condTl, c('Atime', 'Yq_lag', 'Yqlag1', 'Yqlag2', 'AYqlag1', 'AYqlag2'):= NA]
  
  Si_obs = which(tdat_i$A_model==1) # observed treatment initiation time
  if(length(Si_obs) > 0){
    a = Si_obs
  } else {
    a = 1000
  }
  
  #if(is.na(tdat_i$Yq_lag[condTl])){
  #  stop("needs non-NA previous Y to start the imputation")
  #}
  
  # Define A and Alag based on given regime
  tdat_i[, A := c(rep(0, min(Tl,a-1)), rep(1, max(0,Tl-a+1))) ]
  tdat_i[, Atime :=  pmax(0, time_day-a)]
  tdat_i[, Alag :=  lag(A,default = 0)]
  
  
  # missing rows between day 1 and day h
  # a and h are previously associated with time_day, 
  # now linked to row number instead
  exclude = which(is.na(tdat_i$Yq_lag[1:h]))
  nexc = length(exclude)
  if(nexc>0){
    tdat_i = tdat_i[-exclude,]
    h = h - nexc
    condTl = h+1 # h is the number of days of history
    Tl =  h+J #nrow(tdat_i) # number of days to be imputed
    tdat_i = tdat_i[1:Tl,]
    a = a - nexc
  }
  
  xE = as.matrix(tdat_i[,list(int, age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                              charlson, snf_admit, alc_1, smk_1, 
                              t1,t2,t3,t4, Atime, Yqlag1, Yqlag2, AYqlag1, AYqlag2)])
  
  xY = as.matrix(tdat_i[,list(int, age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                              charlson, snf_admit, alc_1, smk_1, 
                              t1,t2,t3,t4, Atime, Yqlag1, Yqlag2, AYqlag1, AYqlag2)])
  
  zY = as.matrix(tdat_i[, list(time_day, Atime)])
  
  xA = as.matrix(tdat_i[, list(int, age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                               charlson, snf_admit, alc_1, smk_1, 
                               t1,t2,t3,t4, Yqlag1, Yqlag2)])

  set.seed(seednum)
  
  if(length(bA) == 1){
    if(!is.na(bA)){
      bA = rep(bA, length(post_idx))
    } else {
      if(attempt == 21) bA = rnorm(length(post_idx),0,1)
      if(attempt == 22) bA = rnorm(length(post_idx),0,0.1)
    }
  }
  
  rdE = matrix(runif(npost*Tl), nrow = npost)
  rdY = matrix(rnorm(npost*Tl), nrow = npost)
  rdb = matrix(rnorm(4*npost), ncol = npost)
  
  resi = impute_e_bA(npost, Tl, condTl,
                     bA,
                     matrix(tdat_i$Yq[1: max(1,(condTl-1))],ncol=1), 
                     matrix(tdat_i$A,ncol=1),
                     xY, 
                     zY, 
                     xA, 
                     xE, 
                     res$beta_Y[post_idx,], res$beta_A[post_idx,], res$beta_E[post_idx,,],
                     res$Sig[post_idx,,], res$var_e[post_idx],
                     c(-3.923011, 2.669758), c(-0.004011423),
                     rdE, rdY, rdb)
  tmp = apply(resi[[2]], 1, function(x){a = which(x>0); return(ifelse(length(a)==0, NA,a)) })
  Eimp = set_last_NA(npost, Tl, resi[[2]], tmp)
  Yimp = set_last_NA(npost, Tl, resi[[1]], tmp)
  
  Eimp = apply(Eimp,1,na.locf)
  #return(rbind(t(Eimp), t(Yimp)))
  return(rbind(Eimp[(h+1):Tl,], t(Yimp)[(h+1):Tl,]))
}


# given deterministic regime (initiation on day a) and history on days [0,h],
# impute counterfactuals starting on day h+1
imputei_A_auc = function(tdat, i, seednum, post_idx, h, J, res, attempt, bA = NA){
  library(data.table); library(zoo); library(rstan)
  
  tdat_i = tdat[fID==i,]
  if(is.na(tdat_i$Yq_lag[h+1])) return(NULL)
  
  npost = length(post_idx)#length(res$var_e)
  
  condTl = h+1 # h is the number of days of history
  Tl =  h+J #nrow(tdat_i) # number of days to be imputed
  tdat_i = tdat_i[1:Tl,]
  
  if(attempt %in% 21:22) nb = 5 # 21 for var(bE,bA) = 1, 22 for var(bE,bA) = 0.01
  
  # set to-be-imputed values to NA -- 
  # outcomes imputation starts on day condTl, covariates imputation starts on day condTl+1
  
  tdat_i[time_day > condTl, c('Atime', 'Yq_lag', 'Yqlag1', 'Yqlag2', 'AYqlag1', 'AYqlag2'):= NA]
  
  Si_obs = which(tdat_i$A_model==1) # observed treatment initiation time
  if(length(Si_obs) > 0){
    a = Si_obs
  } else {
    a = 1000
  }
  
  #if(is.na(tdat_i$Yq_lag[condTl])){
  #  stop("needs non-NA previous Y to start the imputation")
  #}
  
  # Define A and Alag based on given regime
  tdat_i[, A := c(rep(0, min(Tl,a-1)), rep(1, max(0,Tl-a+1))) ]
  tdat_i[, Atime :=  pmax(0, time_day-a)]
  tdat_i[, Alag :=  lag(A,default = 0)]
  
  
  # missing rows between day 1 and day h
  # a and h are previously associated with time_day, 
  # now linked to row number instead
  exclude = which(is.na(tdat_i$Yq_lag[1:h]))
  nexc = length(exclude)
  if(nexc>0){
    tdat_i = tdat_i[-exclude,]
    h = h - nexc
    condTl = h+1 # h is the number of days of history
    Tl =  h+J #nrow(tdat_i) # number of days to be imputed
    tdat_i = tdat_i[1:Tl,]
    a = a - nexc
  }
  
  xE = as.matrix(tdat_i[,list(int, age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                              charlson, snf_admit, alc_1, smk_1, 
                              t1,t2,t3,t4, Atime, Yqlag1, Yqlag2, AYqlag1, AYqlag2)])
  
  xY = as.matrix(tdat_i[,list(int, age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                              charlson, snf_admit, alc_1, smk_1, 
                              t1,t2,t3,t4, Atime, Yqlag1, Yqlag2, AYqlag1, AYqlag2)])
  
  zY = as.matrix(tdat_i[, list(time_day, Atime)])
  
  xA = as.matrix(tdat_i[, list(int, age, male, bmi_1, bmi_3, bmi_4, bmi_NA, rceth_1, rceth_2,
                               charlson, snf_admit, alc_1, smk_1, 
                               t1,t2,t3,t4, Yqlag1, Yqlag2)])
  
  set.seed(seednum)
  
  if(length(bA) == 1){
    if(!is.na(bA)){
      bA = rep(bA, length(post_idx))
    } else {
      if(attempt == 21) bA = rnorm(length(post_idx),0,1)
      if(attempt == 22) bA = rnorm(length(post_idx),0,0.1)
    }
  }
  
  rdY = matrix(rnorm(npost*Tl), nrow = npost)
  rdb = matrix(rnorm(4*npost), ncol = npost)
  
  pE = impute_e_bA_auc(npost, Tl, condTl,
                     bA,
                     matrix(tdat_i$Yq[1: max(1,(condTl-1))],ncol=1), 
                     matrix(tdat_i$A,ncol=1),
                     xY, 
                     zY, 
                     xA, 
                     xE, 
                     res$beta_Y[post_idx,], res$beta_A[post_idx,], res$beta_E[post_idx,,],
                     res$Sig[post_idx,,], res$var_e[post_idx],
                     c(-3.923011, 2.669758), c(-0.004011423),
                     rdY, rdb)
  
  # NEED TO POSTPROCESS -- pE contains P(E[t]=e|E[t-1]=0), e\in {0,1,2}
  # while the prob of observed E[t] being e = 1 is 
  #  sum_{0<k<=t} P(E[k]=1|E[k-1]=0) prod_{0<u<k} P(E[u]=0|E[u-1]=0)
  if(0){
    # j th posterior
    noeventp = c(1,cumprod(pE[[1]][j,condTl:(Tl-1)]))
    dschp = sum(noeventp * pE[[2]][j,condTl:Tl])
    deadp = sum(noeventp * pE[[3]][j,condTl:Tl])
    aucp = 1; # calc auc for each posterior draw
  }
  
  return(pE)
}

### functions for accuracy

summ  = function(x){
  x1 = sort(x); n = length(x)
  return(c(x1[floor(n*0.025)], mean(x1), x1[floor(n*0.975)]))
}

summ_CI  = function(x){
  x1 = sort(x); n = length(x)
  return(paste0( round(mean(x1),2), " (",
                 round(x1[floor(n*0.025)],2),", ",
                 round(x1[floor(n*0.975)],2),")"))
}

calc_accuracy = function(dat, idlist, post_idx, res, 
                         hvec, jvec, attempt, bA = NA){
  Yvec = c("Discharge", "Death", "Y")
  maxJ = max(jvec)
  S = length(Yvec)# number of outcomes
  H = length(hvec)# total number of history 
  J = length(jvec)# total number of projection forward
  pdS = as.data.frame(matrix(NA, nrow = S*J*H, ncol = 7))
  colnames(pdS) = c("Outcome", "h", "j", "observed", "p025", "Accuracy", "p975")
  #pdS = as.data.frame(matrix(NA, nrow = S*J, ncol = 6))
  #colnames(pdS) = c("Outcome", "h", "j", "p025", "Accuracy", "p975")
  pdS[,1] = rep(Yvec, each = H*J)
  pdS[,2] = rep(rep(hvec, each = J), S)
  pdS[,3] = rep(jvec, S*H)
  
  for(h in hvec){
    
    # posterior summaries
    ## impute
    t1 = Sys.time()
    implist = mclapply(idlist, function(id) {
      imputei_A(dat, id, seednum = id, post_idx, h, maxJ, res, attempt, bA)
    }, mc.cores = parallel::detectCores() / 2)  
    t2 = Sys.time()
    print(difftime(t2, t1, units = "secs"))
    
    x = implist
    null_set = sapply(x, is.null)
    x[null_set] <- NULL # remove NULL's
    xar = array( unlist(x), dim = c( 2*maxJ, length(post_idx), length(x) )) # 1st half E, 2nd half Y
    
    p1post = lapply(1:length(post_idx), function(l) apply(xar[jvec, l,],1,function(x) mean(x==1)))
    p1post = matrix(unlist(p1post), nrow = J)
    p2post = lapply(1:length(post_idx), function(l) apply(xar[jvec, l,],1,function(x) mean(x==2)))
    p2post = matrix(unlist(p2post), nrow = J)
    #nh = sum(!null_set)
    #phat = (p1post+p1)/(2*nh); z = (p1post-p1)/sqrt(phat*(1-phat)*2/nh)
    pdS[pdS$Outcome == "Discharge" & pdS$h == h & pdS$j %in% jvec, 5:7] = t(apply(p1post, 1, summ))
    pdS[pdS$Outcome == "Death" & pdS$h == h & pdS$j %in% jvec, 5:7] = t(apply(p2post, 1, summ))
    
    # observed discharge n death rates
    obs = matrix(dat[fID %in% idlist & time_day <= h+maxJ, E_model], nrow = h+maxJ)
    obs = matrix(apply(obs,2, function(x)na.locf(x,na.rm=F)), nrow = h+maxJ)
    obs = obs[h+jvec,!null_set]
    p1 = apply(obs, 1, function(x)mean(x==1))
    p2 = apply(obs, 1, function(x)mean(x==2))
    pdS[pdS$Outcome == "Discharge" & pdS$h == h & pdS$j %in% jvec, 4] = p1 
    pdS[pdS$Outcome == "Death" & pdS$h == h & pdS$j %in% jvec, 4] = p2
    
    # biomarker 
    obs = matrix(dat[fID %in% idlist & time_day <= h+maxJ, Yq], nrow = h+maxJ)
    obs = obs[h+jvec,!null_set]
    Ypost = lapply(1:length(post_idx), function(l) apply(xar[maxJ + jvec, l,]-obs,1,function(x) mean(x^2,na.rm=T)))
    Ypost = matrix(unlist(Ypost), nrow = J)
    pdS[pdS$Outcome == "Y" & pdS$h == h & pdS$j %in% jvec, 5:7] = t(apply(Ypost, 1, summ))
  }
  
  return(pdS)
}

eachAUC = function(pvec, obsY){
  uniqp = c(0,sort(unique(pvec)),1)
  roc = c()
  for(thrhd in uniqp){
    pred = 1*(pvec >= thrhd)
    TP = sum(pred==1 & obsY==1)
    FP = sum(pred==1 & obsY==0)
    FN = sum(pred==0 & obsY==1)
    TN = sum(pred==0 & obsY==0)
    TPR = TP/(TP+FN)
    FPR = FP/(FP+TN)
    roc = rbind(roc, c(FPR,TPR))
  }
  #plot(roc[,1],roc[,2])
  rectangle_roc = 0
  for(k in 1:(nrow(roc)-1)){
    rectangle_roc = rectangle_roc + (roc[k,1] - roc[k+1,1])*roc[k,2]
  }
  return(rectangle_roc)
}

AUC_per_post = function(xar, jvec, obs){
  maxJ = dim(xar)[1]
  noeventp = apply(xar[,1,], 2, function(u) c(1, cumprod(u[1:(maxJ-1)]))) #c(1,cumprod(pE[[1]][j,1:(maxJ-1)]))
  dschp = noeventp*xar[,2,]
  deadp = noeventp*xar[,3,]
  
  dschp_cum = apply(dschp, 2, cumsum)[jvec,] # jvec rows, id columns
  deadp_cum = apply(deadp, 2, cumsum)[jvec,]

  if(ncol(dschp_cum)!=ncol(obs)) print("Different number of individuals.")
  
  aucvec = matrix(NA,length(jvec),2)
  for(l in 1:length(jvec)){
    aucvec[l,1] = eachAUC(pvec = dschp_cum[l,], obsY = 1*(obs[l,]==1) )
    aucvec[l,2] = eachAUC(pvec = deadp_cum[l,], obsY = 1*(obs[l,]==2) )
  }
  return(aucvec)
}

calc_AUC_bayes = function(dat, idlist, post_idx, res, 
                         hvec, jvec, attempt, bA = NA){
 
  maxJ = max(jvec)
  aucCIs = c()
  dschvec = deadvec = c()
  for(h in hvec){
    
    # posterior summaries
    ## impute
    t1 = Sys.time()
    implist = mclapply(idlist, function(id) {
      imputei_A_auc(dat, id, seednum = id, post_idx, h, maxJ, res, attempt, bA)
    }, mc.cores = parallel::detectCores() / 2)  
    t2 = Sys.time()
    print(difftime(t2, t1, units = "secs"))
    
    x = implist
    null_set = sapply(x, is.null)
    x[null_set] <- NULL # remove NULL's

    # observed discharge n death rates
    obs = matrix(dat[fID %in% idlist & time_day <= h+maxJ, E_model], nrow = h+maxJ)
    obs = matrix(apply(obs,2, function(x)na.locf(x,na.rm=F)), nrow = h+maxJ)
    obs = obs[h+jvec,!null_set]
    
    xl = vector("list", length(post_idx))
    dsch_auc = matrix(NA, length(jvec), length(post_idx))
    dead_auc = matrix(NA, length(jvec), length(post_idx))
    
    for(j in 1:length(xl)){
      tmp = lapply(x, function(xi) c(xi[[1]][j,(h+1):(h+maxJ)],xi[[2]][j,(h+1):(h+maxJ)],xi[[3]][j,(h+1):(h+maxJ)]))
      # tmp[[i]] = c(p0[(h+1):(h+maxJ)],p1[(h+1):(h+maxJ)],p2[(h+1):(h+maxJ)]) from jth posterior draw
      
      xl[[j]] = array(unlist(tmp), dim = c(maxJ,3,length(x))) # jth posterior: time x E category x ID
      
      aucs = AUC_per_post(xl[[j]], jvec, obs)
      dsch_auc[,j] = aucs[,1]
      dead_auc[,j] = aucs[,2]
    }
    
    dschvec = rbind(dschvec, dsch_auc)
    deadvec = rbind(deadvec, dead_auc)
    
    aucCIs = cbind(aucCIs, 
                   rbind(apply(dsch_auc,1,summ_CI),
                         apply(dead_auc,1,summ_CI)) )
    
  }
  colnames(aucCIs) = unlist(lapply(hvec, function(h) paste0(jvec+h , "|",h)))
  rownames(aucCIs) = c("Discharge", "Death")
  
  rownames(dschvec) = rownames(deadvec) = unlist(lapply(hvec, function(h) paste0(jvec+h , "|",h)))
  return(list(aucCIs,dschvec,deadvec))
}

calc_AUC_freq = function(dat, idlist, post_idx, res, 
                         hvec, jvec, attempt, bA = NA){
  
  maxJ = max(jvec)
  aucCIs = c()

  for(h in hvec){
    
    # posterior summaries
    ## impute
    t1 = Sys.time()
    implist = mclapply(idlist, function(id) {
      imputei_A_auc(dat, id, seednum = id+1, post_idx, h, maxJ, res, attempt, bA)
    }, mc.cores = parallel::detectCores() / 2)  
    t2 = Sys.time()
    print(difftime(t2, t1, units = "secs"))
    
    x = implist
    null_set = sapply(x, is.null)
    x[null_set] <- NULL # remove NULL's
    
    # observed discharge n death rates
    obs = matrix(dat[fID %in% idlist & time_day <= h+maxJ, E_model], nrow = h+maxJ)
    obs = matrix(apply(obs,2, function(x)na.locf(x,na.rm=F)), nrow = h+maxJ)
    obs = obs[h+jvec,!null_set]
    
    xl = vector("list", length(post_idx))
    dsch_auc = matrix(NA, length(jvec), length(post_idx))
    dead_auc = matrix(NA, length(jvec), length(post_idx))
    
    tmp = lapply(x, function(xi) c(apply(xi[[1]][,(h+1):(h+maxJ)],2,mean),
                                   apply(xi[[2]][,(h+1):(h+maxJ)],2,mean),
                                   apply(xi[[3]][,(h+1):(h+maxJ)],2,mean)))
    xl = array(unlist(tmp), dim = c(maxJ,3,length(x)))
    aucs = AUC_per_post(xl, jvec, obs)
    
    aucCIs = cbind(aucCIs,
                   t(aucs))
    
  }
  colnames(aucCIs) = unlist(lapply(hvec, function(h) paste0(jvec+h , "|",h)))
  rownames(aucCIs) = c("Discharge", "Death")
  
  return(aucCIs)
}