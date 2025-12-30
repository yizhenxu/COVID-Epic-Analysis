mymerge = function(type, d1c, d2c, key, sharedX, id){ # sharedX: shared baseline covariates 
  d1 = copy(d1c); d2 = copy(d2c)
  setDT(d1); setDT(d2)
  if(length(key) == 1){
    setkey(d1, key); setkey(d2, key)
  } else {
    setkeyv(d1, key); setkeyv(d2, key)
  }
  
  if(length(sharedX) > 0){
    tmp = d2[, c(id,sharedX), with=F]; tmp = unique(tmp)
    d2[, (sharedX) := NULL]
  }
  
  if(type == "x")
    res = merge(d1, d2, all.x = T)
  if(type == "y")
    res = merge(d1, d2, all.y= T)
  if(type == "xy")
    res = merge(d1, d2, all = T)
  
  if(length(sharedX) > 0){
    if(length(key) == 1){
      setkey(res, id); setkey(tmp, id)
    } else {
      setkeyv(res, id); setkeyv(tmp, id)
    }
    res = merge(res, tmp, all.x = T)
  }
  return(res)
}

###################################################
if(0){
  scalevec <- function(mvec){as.data.frame(qqnorm(mvec))[, 1]}
  #scalevec <- function(mvec){mvec = mvec[!is.na(mvec)];qnorm(order(order(mvec))/length(mvec))}
  #scalevec1 <- function(mvec){qnorm(ppoints(length(mvec)))[order(order(mvec))]}
  
  scalevec_ref <- function(mvec, obs){ # obs is the reference
    obs = obs[!is.na(obs)]; n = length(obs)
    od = rank(obs)#order(order(obs))
    loc = unlist(lapply(mvec, function(x) which.min(abs(x - obs)) ) ) # take the order of the nearest in obs
    return(qnorm((od[loc] - 0.5) / length(obs) ) ) # the 0.5 comes from ppoints in qqnorm
  }
  backscale <- function(mvec, obs){
    obs = obs[!is.na(obs)]; obs = sort(obs); 
    mvec1 = mvec[!is.na(mvec)]; ind = which(!is.na(mvec))
    mvec[ind] = obs[ceiling(pnorm(mvec1)*length(obs))]
    return(mvec)}
}

scalevec_ref <- function(mvec, obs){ # obs is the reference
  obs = obs[!is.na(obs)]; n = length(obs)
  od = rank(obs)#order(order(obs))
  ind = which(!is.na(mvec)); mvec1 = mvec[ind]
  loc = unlist(lapply(mvec1, function(x) which.min(abs(x - obs)) ) ) # take the order of the nearest in obs
  mvec[ind] = qnorm(od[loc] / length(obs) )
  return(mvec) 
}
backscale_ref <- function(mvec, obs){
  obs = obs[!is.na(obs)]; obs = sort(obs); 
  mvec1 = mvec[!is.na(mvec)]; ind = which(!is.na(mvec))
  mvec[ind] = obs[round(pnorm(mvec1)*length(obs))]
  return(mvec)}

###################################################

reportCorr = function(mod, type = "G"){
  sf = summary(mod)
  if(type == "G"){
    G = sf$Gcovariances  
  }
  if(type == "R"){
    G = sf$Rcovariances  
  }
  
  p = sqrt(nrow(G))
  
  strn = rownames(G)
  strnl = strsplit(strn, ":")
  vecn = rep(NA,p)
  for(j in 1:p){
    if(length(strnl[[j]]) == 2){
      vecn[j] = strnl[[j]][1]  
    } else {
      vecn[j] = paste0(strnl[[j]][1], strnl[[j]][2])
    }
  }
  G = matrix(G[,1], p)
  colnames(G) = rownames(G) = vecn
  
  corm = diag(1/sqrt(diag(G))) %*% G %*% diag(1/sqrt(diag(G)))
  colnames(corm) = rownames(corm) = colnames(G)
  return(list(corm, G))
}


###################################################
# functions for projection forward

binarylogf = function(y,l){
  return(y*l - exp(1+exp(l)))
}

residlogf = function(e, R){
  return(-log(det(R))/2 - t(e)%*%solve(R)%*%e/2)
}

condN = function(X1, mu1, mu2, S){ # sampling X2|X1 when (X1,X2)~N[(mu1,mu2), S]
  l1 = length(mu1)
  ind1 = 1:l1; ind2 = (l1+1):ncol(S)
  S11 = S[ind1, ind1]
  S12 = S[ind1, ind2]
  S21 = S[ind2, ind1]
  S22 = S[ind2, ind2]
  d1 = matrix(X1 - mu1, ncol = 1)
  mu2_1 = mu2 + S21%*%solve(S11)%*%d1
  S2_1  = S22 - S21%*%solve(S11)%*%S12
  return(list(mu2_1, S2_1) )
}

joinmat = function(S11, S12, S21, S22){
  S = rbind(cbind(S11,S12), cbind(S21,S22))
  return(S)
}

#####################################

pred_plot = function(id, Xchar, pred){
  ind = which(as.character(Xchar$osler_id) == id & as.character(Xchar$V1) == "traitYq")
  pY = pred[ind,]
  odat = Xchar[ind,]
  status = "hospitalized"
  if(!is.na(odat[1,death_time])) status = "death"
  if(!is.na(odat[1,disch_time])) status = "discharged"
  ind = which(as.character(Xchar$osler_id) == id & Xchar$V1 == "traitdsch.1"); pdsch = inv.logit(as.matrix(pred[ind,]))
  pdschm = apply(pdsch,1,mean)
  ind = which(as.character(Xchar$osler_id) == id & Xchar$V1 == "traitdied.1"); pdie = inv.logit(as.matrix(pred[ind,]))
  pdiem = apply(pdie,1,mean)
  
  pdschmc = pdiemc = rep(1, length(pdschm))
  bbreaks = seq(0,1,1/(2*K))
  for(k in 2:(2*K) ){
    pdschmc[pdschm > bbreaks[k]] = k
    pdiemc[pdiem > bbreaks[k]] = k
  }
  
  pd = pdiem/pdschm
  pdc = rep(1, length(pd))
  bbreaks = seq(0,2,1/(2*K))
  for(k in 2:(2*K) ){
    pdc[pd > bbreaks[k]] = k
  }
  
  rg = range(c(range(pY),odat$Yq), na.rm=T)
  lrg = rg[2] - rg[1]; gap = lrg/6/3
  rg[1] = rg[1] - lrg/6
  plot(c(0,Tl), rg, type = "n", main = paste0("ID ", id, "\n status ", status, " on day ", odat[1,lday] ), xlab = "Days since admission", ylab = "SAO2/FIO2")
  
  rect(0:(Tl-1),  rep(rg[1]+2*gap, Tl), 1:Tl,  rep(rg[1]+3*gap, Tl), col =  colvec[pdschmc], border = F)
  rect(0:(Tl-1),  rep(rg[1]+gap, Tl), 1:Tl,  rep(rg[1]+2*gap, Tl), col =  colvec[pdiemc], border = F)
  
  rect(0:(Tl-1),  rep(rg[1], Tl), 1:Tl,  rep(rg[1]+gap, Tl), col =  colvec[pdc], border = F)
  
  for(j in 1:ncol(pY))
    lines(0:(Tl-1), pY[1:Tl, j], col = alpha("grey",0.1))
  lines(0:(Tl-1), odat[1:Tl, Yq], col = "black")
  
}


fixY_calc = function(id, Xcovi, rdm, fixm, betapost){
  
  colnames(Xcovi)[colnames(Xcovi) %in% paste0("t",1:4)] = paste0("ns(day, 4)",1:4)
  
  ### create newdata design matrix for fix effect, X, for each trait
  traits = unique(rdm[,1]) # unique traits
  if(sum(is.na(fixm[,1]))>0){ # if overall intercept exist
    ref = traits[! traits %in% fixm[is.na(fixm[,2]),1]]   # intercept reference trait
  }
  ### assume same Xtrait across traits #for(k in 1:length(frait)){ind = which(fixm[,1] == ftrait[k])}
  ind = which(as.character(fixm[,1]) ==  as.character(ref))
  fixmk = fixm[ind,] # having no intercept bc it is the ref level
  
  Xtrait = matrix(0, nrow(Xcovi), nrow(fixmk))
  
  for(j in 1:nrow(fixmk)){
    vname = fixmk[j,2]
    if(is.na(vname)){
      Xtrait[,j] = 1
    } else {
      vnameint = fixmk[j,3]
      if(is.na(vnameint)){
        Xtrait[,j] = Xcovi[,vname, with=F][[1]]
      } else {
        Xtrait[,j] = Xcovi[,vname, with=F][[1]]*Xcovi[,vnameint, with=F][[1]]
      }
    }
  }  
  
  ### make fix effect predictions for each trait in the order as for random effect
  for(yk in traits  ){
    ind = which(fixm[,1] == yk)
    betapost1 = betapost[, c(1, ind)]
    if(yk == ref){
      fixX = as(cbind(1, Xtrait), "sparseMatrix")
      fixY = fixX %*% t(betapost1)
    } else {
      fixX = as(cbind(1, 1, Xtrait), "sparseMatrix")
      fixY = rbind(fixY, fixX %*% t(betapost1) )
    }
  }
  return(fixY)
}

getsumm = function(x){
  lx = length(x)
  ci = sort(x)[c(ceiling(lx*0.025), floor(lx*0.975))]
  return(c(mean(x), ci))
}


pred_plot_projforw = function(id, Xchar, dct, pY, pdie, pdsch){
  ind = which(as.character(Xchar$osler_id) == id & as.character(Xchar$V1) == "traitYq")
  odat = Xchar[ind,]
  status = "hospitalized"
  if(!is.na(odat[1,death_time])) status = "death"
  if(!is.na(odat[1,disch_time])) status = "discharged"
  pdschm = apply(pdsch,1,mean)
  pdiem = apply(pdie,1,mean)
  
  pdschmc = pdiemc = rep(1, length(pdschm))
  bbreaks = seq(0,1,1/(2*K))
  for(k in 2:(2*K) ){
    pdschmc[pdschm > bbreaks[k]] = k
    pdiemc[pdiem > bbreaks[k]] = k
  }
  
  pd = pdiem/pdschm
  pdc = rep(1, length(pd))
  bbreaks = seq(0,2,1/(2*K))
  for(k in 2:(2*K) ){
    pdc[pd > bbreaks[k]] = k
  }
  
  rg = range(c(range(pY),odat$Yq), na.rm=T)
  lrg = rg[2] - rg[1]; gap = lrg/6/3
  rg[1] = rg[1] - lrg/6
  plot(c(0,Tl), rg, type = "n", main = paste0("ID ", id, "\n status ", status, " on day ", odat[1,lday] ), xlab = "Days since admission", ylab = "SAO2/FIO2")
  
  rect(0:(Tl-1),  rep(rg[1]+2*gap, Tl), 1:Tl,  rep(rg[1]+3*gap, Tl), col =  colvec[pdschmc], border = F)
  rect(0:(Tl-1),  rep(rg[1]+gap, Tl), 1:Tl,  rep(rg[1]+2*gap, Tl), col =  colvec[pdiemc], border = F)
  
  rect(0:(Tl-1),  rep(rg[1], Tl), 1:Tl,  rep(rg[1]+gap, Tl), col =  colvec[pdc], border = F)
  
  for(j in 1:ncol(pY))
    lines(0:(Tl-1), pY[1:Tl, j], col = alpha("grey",0.1))
  #lines(0:(Tl-1), odat[1:Tl, Yq], col = "black")
  lines(0:dct, odat[1:(dct+1), Yq], col = "black")
  
}