# create barplots for posterior estimates
# betas for Y, A, and E
# G
# standardized and raw 

library(rstan);library(data.table)

attempt = 21
#setwd("S:/COVID_LDA/code/yxu/2021analyses/Clean Analyses Code/Results")
setwd("S:/COVID_LDA/code/yxu/2021analyses/Model_202109")
load(paste0("~/WINDOWS/uvdi/Downloads/20220123mod1_attempt",attempt,".RData"))

setwd("./workspace/Storage/yxu143/persistent/LDA Project Forward/2021analyses")
load(paste0("20220123mod1_attempt",attempt,".RData"))

summ_standardized = function(x){ # standardized
  m = mean(x)
  s = sd(x)
  l = length(x)
  ci = sort(x)[round(l*c(0.025,0.975))]
  return(c(m/s, ci/s))
}

summ = function(x){ # not standardized
  m = mean(x)
  l = length(x)
  ci = sort(x)[round(l*c(0.025,0.975))]
  return(c(m, ci))
}


res = extract(fit, permuted = T) # fix at 1 

if(attempt == 20){
  # A
  xnameA = c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
             "White","Black" , "Charlson Score", "nursing home", "Alc", "Smk",
             "Time", "Previous Y")
  
  # Y
  xnameY = c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
             "White","Black" , "Charlson Score", "nursing home", "Alc", "Smk",
             "Time",  "Time Since Vent")
  
  # E
  xnameE = c(paste0(c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
                      "White","Black" , "Charlson Score", "nursing home", "Alc", "Smk", 
                      "Time", "Time Since Vent",
                      "Previous Y","Prev Vent x Prev Y"), " dsch"),
             paste0(c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
                      "White","Black" , "Charlson Score", "nursing home", "Alc", "Smk", 
                      "Time", "Time Since Vent",
                      "Previous Y","Prev Vent x Prev Y"), " dth")
  )
}

if(attempt %in% c(21,22)){
  # A
  xnameA = c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
             "White","Black" , "Charlson Score", "nursing home", "Alc", "Smk",
             paste0("ns(Time)",1:4), paste0("ns(Yprev)", 1:2))
  
  # Y
  xnameY = c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
             "White","Black" , "Charlson Score", "nursing home", "Alc", "Smk",
             paste0("ns(Time)",1:4),  "Time Since Vent",
             paste0("ns(Yprev)", 1:2), "Prev Vent x ns(Yprev)1","Prev Vent x ns(Yprev)2")
  
  # E
  xnameE = c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
             "White","Black" , "Charlson Score", "nursing home", "Alc", "Smk", 
             paste0("ns(Time)",1:4), "Time Since Vent",
             paste0("ns(Yprev)", 1:2), "Prev Vent x ns(Yprev)1","Prev Vent x ns(Yprev)2")
  
  if(0){
    xnameE = c(paste0(c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
                        "White","Black" , "Charlson Score", "nursing home", "Alc", "Smk", 
                        paste0("ns(Time)",1:4), "Time Since Vent",
                        paste0("ns(Yprev)", 1:2), "Prev Vent x ns(Yprev)1","Prev Vent x ns(Yprev)2"), " dsch"),
               paste0(c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
                        "White","Black" , "Charlson Score", "nursing home", "Alc", "Smk", 
                        paste0("ns(Time)",1:4), "Time Since Vent",
                        paste0("ns(Yprev)", 1:2), "Prev Vent x ns(Yprev)1","Prev Vent x ns(Yprev)2"), " dth")
    )
  }
}


xname = vector("list",4) 
names(xname) = c("Dsch","Dth","A","Y")
#xname[[1]] = xnameE; xname[[2]] = xnameA; xname[[3]] = xnameY
xname[[1]] = xnameE; xname[[2]] = xnameE; xname[[3]] = xnameA; xname[[4]] = xnameY
xlimvec = list(c(-25,22),c(-25,22),c(-15,10), c(-37,5))

#betas
pdf(paste0("postsumm",attempt,"_20220123.pdf"), width = 5, height = 8)

for(k in 1:4){
  
  if(k==1) bmat = res[[2]][,1,]
  if(k==2) bmat = res[[2]][,2,]
  if(k %in% c(3,4)) bmat = res[[k]]
  pm = apply(bmat, 2, summ_standardized)
  
  fontvec = rep(1, ncol(pm))
  fontvec[pm[2,]>0] = 2
  fontvec[pm[3,]<0] = 2
  
  library(plotrix)
  a = par("mar")
  b = par("mgp")
  
  par(mar = c(5,12,4,2)+0.1, mgp = c(5,1,0))
  plotCI( pm[1,],ncol(pm):1,li = pm[2,], ui = pm[3,], 
          yaxt = 'n', xlab = "", ylab = "", err = 'x',
          main = paste("beta", names(xname)[k]," standardized")
  )
  abline(v = 0, lty = 2)
  text(x = par("usr")[1]-0.3 , y = ncol(pm):1, las = 2,
       labels = xname[[k]], xpd = NA, adj = 1,
       font = fontvec)
  
  par(mar = a, mgp = b)
  
}

# G 

Gmat = res$Sig

format_pm = function(x){
  a = matrix(x,5,5)
  a[lower.tri(a,diag = T)]
}

pm = apply(Gmat,c(2,3), summ)
fpm = apply(pm, 1, format_pm)
fpm[fpm==Inf] = 0
fontvec = rep(1, ncol(fpm))
fontvec[fpm[,2]>0] = 2
fontvec[fpm[,3]<0] = 2

bs = c("bE", "bY0","bY1","bY2", "bA")
bsmat = c()
for(k in 1:(length(bs))){
  bsmat = c(bsmat, paste0(bs[k]," x ",bs[k:5]) )
}

library(plotrix)
a = par("mar")
b = par("mgp")

par(mar = c(5,12,4,2)+0.1, mgp = c(5,1,0))
plotCI( fpm[,1],nrow(fpm):1,li = fpm[,2], ui = fpm[,3], 
        yaxt = 'n', xlab = "", ylab = "", err = 'x',
        main = "G"
)
abline(v = 0, lty = 2)
text(x = par("usr")[1]-0.3 , y = nrow(fpm):1, las = 2,
     labels = bsmat, xpd = NA, adj = 1,
     font = fontvec)
par(mar = a, mgp = b)


if(0){
  for(k in 1:3){
    
    if(k==1) bmat = res[[2]][,1,]
    if(k==2) bmat = res[[2]][,2,]
    if(k %in% c(3,4)) bmat = res[[k]]
    pm = apply(bmat, 2, summ)
    
    fontvec = rep(1, ncol(pm))
    fontvec[pm[2,]>0] = 2
    fontvec[pm[3,]<0] = 2
    
    library(plotrix)
    a = par("mar")
    b = par("mgp")
    
    par(mar = c(5,12,4,2)+0.1, mgp = c(5,1,0))
    plotCI( pm[1,],ncol(pm):1,li = pm[2,], ui = pm[3,], 
            yaxt = 'n', xlab = "", ylab = "", err = 'x',
            main = paste("beta", names(xname)[k])
    )
    abline(v = 0, lty = 2)
    text(x = par("usr")[1]-0.3 , y = ncol(pm):1, las = 2,
         labels = xname[[k]], xpd = NA, adj = 1,
         font = fontvec)
    
    par(mar = a, mgp = b)
    
  }
  
  # G standardized
  
  Gmat = res$Sig
  
  format_pm = function(x){
    a = matrix(x,5,5)
    a[lower.tri(a,diag = T)]
  }
  
  pm = apply(Gmat,c(2,3), summ_standardized)
  fpm = apply(pm, 1, format_pm)
  fpm[fpm==Inf] = 0
  fontvec = rep(1, ncol(fpm))
  fontvec[fpm[,2]>0] = 2
  fontvec[fpm[,3]<0] = 2
  
  bs = c("bE", "bY0","bY1","bY2", "bA")
  bsmat = c()
  for(k in 1:(length(bs))){
    bsmat = c(bsmat, paste0(bs[k]," x ",bs[k:5]) )
  }
  
  library(plotrix)
  a = par("mar")
  b = par("mgp")
  
  par(mar = c(5,12,4,2)+0.1, mgp = c(5,1,0))
  plotCI( fpm[,1],nrow(fpm):1,li = fpm[,2], ui = fpm[,3], 
          yaxt = 'n', xlab = "", ylab = "", err = 'x',
          main = "G standardized"
  )
  abline(v = 0, lty = 2)
  text(x = par("usr")[1]-0.3 , y = nrow(fpm):1, las = 2,
       labels = bsmat, xpd = NA, adj = 1,
       font = fontvec)
  par(mar = a, mgp = b)
}
dev.off()

################################################################
################################################################
################################################################

library(rstan)
traceplot(fit,pars = "var_e", inc_warmup = F)
traceplot(fit,pars = "beta_E", inc_warmup = F)
traceplot(fit,pars = "beta_A", inc_warmup = F)
traceplot(fit,pars = "beta_Y", inc_warmup = F)
traceplot(fit,pars= "Sig", inc_warmup = F)
traceplot(fit,pars= "tau", inc_warmup = F)