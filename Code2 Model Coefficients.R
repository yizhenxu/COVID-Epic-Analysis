setwd("S:/COVID_LDA/code/yxu/2021analyses/Clean Analyses Code/Results_new")

library(magrittr)
library(ggplot2)
library(gridExtra)
library(grid)
#devtools::install_github("NightingaleHealth/ggforestplot")
library(ggforestplot)

source("S:\\TrajectoryAnalysis\\Yizhen\\geom_effect.R")


summ_standardized = function(x){ # standardized
  m = mean(x)
  s = sd(x)
  l = length(x)
  ci = sort(x)[round(l*c(0.025,0.975))]
  return(c(m/s, ci/s))
}


#attempt = 21; # 21 22 23
for(attempt in 21:23){
  
load(paste0("~\\WINDOWS\\uvdi\\Downloads\\20220316mod1_attempt",attempt,".RData"))


# A
xnameA = c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
           "White","Black" , "Charlson Score", "nursing home",  "Alcohol", "Smoking",
           paste0("ns(Time)",1:4), paste0("ns(Previous Y)", 1:2))

# Y
xnameY = c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
           "White","Black" , "Charlson Score", "nursing home", "Alcohol", "Smoking",
           paste0("ns(Time)",1:4),  paste0("ns(Time Since Vent)",1:2),
           paste0("ns(Previous Y)", 1:2), "Prev Vent x ns(Prev Y)1","Prev Vent x ns(Prev Y)2")

# E
xnameE = c("Intercept","Age", "Male", "Underweight", "Overweight", "Obese", "BMI NA", 
           "White","Black" , "Charlson Score", "nursing home", "Alcohol", "Smoking", 
           paste0("ns(Time)",1:4), paste0("ns(Time Since Vent)",1:2),
           paste0("ns(Previous Y)", 1:2), "Prev Vent x ns(Prev Y)1","Prev Vent x ns(Prev Y)2")


yn = names(res)[2:4]
plotd = matrix(NA, ncol = 10, nrow = length(xnameA)+length(xnameY)+2*length(xnameE) )
colnames(plotd) = c("Xname","resname","xname","Etype","beta","bmin","bmax","order","outcome","mark")
plotd = as.data.frame(plotd)

plotd[,1] = c(xnameA, xnameY, xnameE, xnameE)
plotd[,2] = c(rep("beta_A", length(xnameA)),rep("beta_Y", length(xnameY)),
              rep("beta_E", length(xnameE)),rep("beta_E", length(xnameE)))
plotd[,3] = c(rep("xnameA", length(xnameA)),rep("xnameY", length(xnameY)),
              rep("xnameE", length(xnameE)),rep("xnameE", length(xnameE)))
plotd[,4] = c(rep(0, length(xnameA)+length(xnameY)),
              rep(1, length(xnameE)),rep(2, length(xnameE)))
plotd[,9] = c(rep("Intervention", length(xnameA)),rep("Lung Score", length(xnameY)),
              rep("Discharge", length(xnameE)),rep("Death", length(xnameE)))

for(i in 1:nrow(plotd)){
  k = which(names(res) == plotd[i,2])
  x = plotd[i,1]
  xname = get(plotd[i,3])
  l = which(xname == x)
  if(plotd[i,2] == "beta_E"){
    samp = res[[k]][,plotd[i,4],l]
  } else {
    samp = res[[k]][,l]
  }
  
  plotd[i,5:7] = summ_standardized(samp)
}

plotd$mark = ifelse(plotd$bmin>0 | plotd$bmax <0,21,1)

tmp = length(xnameY) + 1
for(i in 1:length(xnameY)){
  idx = which(plotd[,1] == xnameY[i])
  plotd$order[idx] =  tmp-i
}

pdf(paste0("betas_attempt", attempt, ".pdf"))
ggplot(data = plotd, aes(x = beta, y = reorder(Xname,order))) +xlim(c(-26,38))+
  scale_shape_identity()+
  theme_forest() +
  geom_stripes(odd = "#33333333", even = "#00000000") +
  geom_vline(
    xintercept = 0,
    linetype = "solid",
    size = 0.4,
    colour = "black",alpha=0.6
  )+
  geom_effect(
    ggplot2::aes(
      xmin = bmin,
      xmax = bmax,
      colour = outcome,shape=mark
    ),
    position = ggstance::position_dodgev(height = 0.6)
  )+theme(legend.position="bottom")+ylab("")
dev.off()

rm(fit, res, plotd)
}

