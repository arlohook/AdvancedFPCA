library(refund)
library(fda)
library(MFPCA)
library(tidyverse)
library(reshape)
library(funData)
library(Matrix)
library(denseFLMM)
library(patchwork)
library(tidyfun)
library(viridis)

# read in data

setwd("./Claude Copy")

Gait120 = readRDS("Gait120.rds")

Meta = Gait120$Meta
Metrics = Gait120$Data

Meta %>% group_by(Subject) %>% slice(1) %>% ungroup() %>% summarise("Age_mu" = mean(Age), "Age_sd" = sd(Age),
                                                                    "Weight_mu" = mean(`BodyMass (Kg)`), 
                                                                    "Weight_sd" = sd(`BodyMass (Kg)`),
                                                                    "Height_mu" = mean(`Height (m)`), 
                                                                    "Height_sd" = sd(`Height (m)`))

# plot data
t = seq(0,1 , 0.01)


# smooth data
smooth.gcv = function(X){
  
  
  basis = create.fourier.basis(c(0,1), 101)
  lambdas = c(1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1, 1e+1, 1e+2, 1e+3, 1e+4, 1e+5)
  gcv = numeric(length(lambdas))
  
  for(i in lambdas){
    
    par = fdPar(basis, 2, i)
    fit = smooth.basis(t, X, par, dfscale = 1.2)
    
    gcv[which(lambdas == i)] = mean(fit$gcv)
    
  }
  
  bestpar = fdPar(basis, 2, lambdas[which.min(gcv)])
  bestfd = smooth.basis(t, X, bestpar)$fd
  print(lambdas[which.min(gcv)[1]])
  return(bestfd)  
  
}


Metrics.fd = lapply(Metrics, smooth.gcv)

Meta$Hip = tfd(t(eval.fd(t,Metrics.fd$Hip)), arg = t)
Meta$Knee = tfd(t(eval.fd(t,Metrics.fd$Knee)), arg = t)
Meta$Ankle = tfd(t(eval.fd(t,Metrics.fd$Ankle)), arg = t)
n = nrow(Meta)

colours = sample(turbo(n), n)

hip.plt = ggplot(Meta, aes(y = Hip, colour = Subject))+
  geom_spaghetti(alpha = 0.5)+
  theme_light()+
  scale_colour_manual(values = colours)+
  theme(legend.position = 'none')+
  labs(x = " ", y = "Degrees Flexion")

knee.plt = ggplot(Meta, aes(y = Knee, colour = Subject))+
  geom_spaghetti(alpha = 0.5)+
  theme_light()+
  scale_colour_manual(values = colours)+
  theme(legend.position = 'none')+
  labs(x = "Proportion of Gait Cycle", y = " ")

ankle.plt = ggplot(Meta, aes(y = Ankle, colour = Subject))+
  geom_spaghetti(alpha = 0.5)+
  theme_light()+
  scale_colour_manual(values = colours)+
  theme(legend.position = 'none')+
  labs(x = " ", y = "  ")

FIG1 = hip.plt + knee.plt + ankle.plt

FIG1

ggsave("PCA - Figure 1.jpg", FIG1, dpi = 300, height = 6, width = 16, units = 'cm')

# do univariate fpca

uni.fpca = lapply(Metrics.fd, function(x){pca.fd(x, nharm = 3)})


# do univariate multilevel fpca

id.char = as.character(Meta$Subject)

ml.uni.fpca = lapply(Metrics.fd, function(x){
  
  
  ev = t(eval.fd(t, x))
  
  mfpca.face(Y = ev, id = id.char, pve = 0.99, twoway = F)
  
  
})


# do multivariate fpca

mv.fd = lapply(Metrics.fd, function(x){
  
  fd2funData(x, t)
  
}) %>% multiFunData()

ux = list(list(type = 'fda', Metrics.fd[[1]]$basis), 
          list(type = 'fda', Metrics.fd[[2]]$basis), 
          list(type = 'fda', Metrics.fd[[3]]$basis))

mv.fpca = MFPCA(mv.fd, M = 5, uniExpansions = ux)


# do multivariate multi level fpca


source("mmfpca.R")


mlmvfpca = mmfpca(fdlist = Metrics.fd, id = Meta$Subject)

# look at skree plots

par(mfrow = c(2,3))
plot(cumsum(uni.fpca$Hip$values[1:5]))
plot(cumsum(mv.fpca$values/sum(mv.fpca$values)))
plot(cumsum(ml.uni.fpca$Hip$evalues$level1/sum(ml.uni.fpca$Hip$evalues$level1)))
plot(cumsum(ml.uni.fpca$Hip$evalues$level2/sum(ml.uni.fpca$Hip$evalues$level2)))
plot(mlmvfpca$eigenvalues$Between[1:5])
plot(mlmvfpca$eigenvalues$Within[1:5])

# extract all eigen functions for plotting

uni.eigs = lapply(uni.fpca, function(x){
  
  e = eval.fd(t, x$harmonics)
  
  colnames(e) = c("PC1_Pos", "PC2_Pos", "PC3_Pos")
  
  sd = apply(x$scores[,1:3], 2, sd)*2
  
  e = t(sd*t(e))
  
  mu = eval.fd(t, x$meanfd)
  
  e = apply(e, 2, function(k){k+mu})
  
  m = data.frame(melt(e))
  
  colnames(m) = c("t", "Component", "Value")
  m$t = rep(t, 3)
  
  e2 = eval.fd(t, x$harmonics)
  e2 = t(-1*sd*t(e2))
  
  e2 = apply(e2, 2, function(k){k+mu})
  
  colnames(e2) = c("PC1_Neg", "PC2_Neg", "PC3_Neg")
  
  m2 = data.frame(melt(e2))
  
  colnames(m2) = c("t", "Component", "Value")
  m2$t = rep(t, 3)
  
  m3 = data.frame(t, "Mu", mu)
  colnames(m3) = c("t", "Component", "Value")
  
  M = rbind(m,m2,m3)
  
  return(M)
  
})

uni.eigs = do.call(rbind, uni.eigs)

uni.eigs$Metric = rep(c("Hip", "Knee", "Ankle"), each = 707)
uni.eigs$Type = "Univariate"

ggplot(uni.eigs, aes(x = t, y = Value, colour = Component))+
  geom_line()+
  facet_wrap(~Metric)


mv.eigs = lapply(1:3, function(i){
  
  x = mv.fpca$functions[[i]]
  sd = apply(mv.fpca$scores[,1:3], 2, sd)*2
  
  e = t(x@X[1:3,])
  
  e = t(sd*t(e))
  
  mu = mv.fpca$meanFunction[[i]]@X
  
  e = apply(e, 2, function(k){k+mu})
  
  colnames(e) = c("PC1_Pos", "PC2_Pos", "PC3_Pos")
  
  m = data.frame(melt(e))
  
  colnames(m) = c("t", "Component", "Value")
  m$t = rep(t, 3)
  
  e2 = t(x@X[1:3,])
  
  e2= t(-1*sd*t(e2))
  
  e2 = apply(e2, 2, function(k){k+mu})
  
  colnames(e2) = c("PC1_Neg", "PC2_Neg", "PC3_Neg")
  
  m2 = data.frame(melt(e2))
  
  colnames(m2) = c("t", "Component", "Value")
  m2$t = rep(t, 3)
  
  m3 = data.frame(t, "Mu", c(mu))
  colnames(m3) = c("t", "Component", "Value")
  
  M = rbind(m,m2,m3)
  
  return(M)
  
})

mv.eigs = do.call(rbind, mv.eigs)

mv.eigs$Metric = rep(c("Hip", "Knee", "Ankle"), each = 707)
mv.eigs$Type = "Multivariate"

ggplot(mv.eigs, aes(x = t, y = Value, colour = Component))+
  geom_line()+
  facet_wrap(~Metric)


uni.bt.eigs = lapply(ml.uni.fpca, function(x){
  
  sd = apply(x$scores$level1[,1:3], 2, sd)*2
  mu = x$mu
  e = x$efunctions$level1[,1:3]
  
  colnames(e) = c("PC1_Pos", "PC2_Pos", "PC3_Pos")
  
  e = t(sd*t(e))
  
  e = apply(e, 2, function(k){k+mu})
  
  m = data.frame(melt(e))
  
  colnames(m) = c("t", "Component", "Value")
  m$t = rep(t, 3)
  
  #
  e2 = x$efunctions$level1[,1:3]
  
  colnames(e2) = c("PC1_Neg", "PC2_Neg", "PC3_Neg")
  
  e2 = t(-1*sd*t(e2))
  
  e2 = apply(e2, 2, function(k){k+mu})
  
  m2 = data.frame(melt(e2))
  
  colnames(m2) = c("t", "Component", "Value")
  m2$t = rep(t, 3)
  
  m3 = data.frame(t, "Mu", mu)
  colnames(m3) = c("t", "Component", "Value")
  
  M = rbind(m,m2,m3)
  
  return(M)
  
})

uni.bt.eigs = do.call(rbind, uni.bt.eigs)

uni.bt.eigs$Metric = rep(c("Hip", "Knee", "Ankle"), each = 707)
uni.bt.eigs$Type = "Univariate - Between"

ggplot(uni.bt.eigs, aes(x = t, y = Value, colour = Component))+
  geom_line()+
  facet_wrap(~Metric)


uni.wt.eigs = lapply(ml.uni.fpca, function(x){
  
  sd = apply(x$scores$level2[,1:3], 2, sd)*2
  mu = x$mu
  e = x$efunctions$level2[,1:3]
  
  colnames(e) = c("PC1_Pos", "PC2_Pos", "PC3_Pos")
  
  e = t(sd*t(e))
  
  e = apply(e, 2, function(k){k+mu})
  
  m = data.frame(melt(e))
  
  colnames(m) = c("t", "Component", "Value")
  m$t = rep(t, 3)
  
  #
  e2 = x$efunctions$level2[,1:3]
  
  colnames(e2) = c("PC1_Neg", "PC2_Neg", "PC3_Neg")
  
  e2 = t(-1*sd*t(e2))
  
  e2 = apply(e2, 2, function(k){k+mu})
  
  m2 = data.frame(melt(e2))
  
  colnames(m2) = c("t", "Component", "Value")
  m2$t = rep(t, 3)
  
  m3 = data.frame(t, "Mu", mu)
  colnames(m3) = c("t", "Component", "Value")
  
  M = rbind(m,m2,m3)
  
  return(M)
  
})


uni.wt.eigs = do.call(rbind, uni.wt.eigs)

uni.wt.eigs$Metric = rep(c("Hip", "Knee", "Ankle"), each = 707)
uni.wt.eigs$Type = "Univariate - Within"

ggplot(uni.wt.eigs, aes(x = t, y = Value, colour = Component))+
  geom_line()+
  facet_wrap(~Metric)


mv.bt.eigs = lapply(1:3, function(i){
  
  
  sd = apply(mlmvfpca$scores$Between[,1:3], 2, sd)*2
  
  e = mlmvfpca$eigenfunctions$Between[[i]][,1:3]
  
  e = t(sd*t(e))
  
  mu = mlmvfpca$mu[[i]]
  
  e = apply(e, 2, function(k){k+mu})
  
  colnames(e) = c("PC1_Pos", "PC2_Pos", "PC3_Pos")
  
  m = data.frame(melt(e))
  
  colnames(m) = c("t", "Component", "Value")
  m$t = rep(t, 3)
  
  e2 = mlmvfpca$eigenfunctions$Between[[i]][,1:3]
  
  e2= t(-1*sd*t(e2))
  
  e2 = apply(e2, 2, function(k){k+mu})
  
  colnames(e2) = c("PC1_Neg", "PC2_Neg", "PC3_Neg")
  
  m2 = data.frame(melt(e2))
  
  colnames(m2) = c("t", "Component", "Value")
  m2$t = rep(t, 3)
  
  m3 = data.frame(t, "Mu", c(mu))
  colnames(m3) = c("t", "Component", "Value")
  
  M = rbind(m,m2,m3)
  
  return(M)
  
  
})

mv.bt.eigs = do.call(rbind, mv.bt.eigs)

mv.bt.eigs$Metric = rep(c("Hip", "Knee", "Ankle"), each = 707)
mv.bt.eigs$Type = "Multivariate - Between"

ggplot(mv.bt.eigs, aes(x = t, y = Value, colour = Component))+
  geom_line()+
  facet_wrap(~Metric)


mv.wt.eigs = lapply(1:3, function(i){
  
  sd = apply(mlmvfpca$scores$Within[,1:3], 2, sd)*2
  
  e = mlmvfpca$eigenfunctions$Within[[i]][,1:3]
  
  e = t(sd*t(e))
  
  mu = mlmvfpca$mu[[i]]
  
  e = apply(e, 2, function(k){k+mu})
  
  colnames(e) = c("PC1_Pos", "PC2_Pos", "PC3_Pos")
  
  m = data.frame(melt(e))
  
  colnames(m) = c("t", "Component", "Value")
  m$t = rep(t, 3)
  
  e2 = mlmvfpca$eigenfunctions$Within[[i]][,1:3]
  
  e2= t(-1*sd*t(e2))
  
  e2 = apply(e2, 2, function(k){k+mu})
  
  colnames(e2) = c("PC1_Neg", "PC2_Neg", "PC3_Neg")
  
  m2 = data.frame(melt(e2))
  
  colnames(m2) = c("t", "Component", "Value")
  m2$t = rep(t, 3)
  
  m3 = data.frame(t, "Mu", c(mu))
  colnames(m3) = c("t", "Component", "Value")
  
  M = rbind(m,m2,m3)
  
  return(M)
})

mv.wt.eigs = do.call(rbind, mv.wt.eigs)

mv.wt.eigs$Metric = rep(c("Hip", "Knee", "Ankle"), each = 707)
mv.wt.eigs$Type = "Multivariate - Within"

ggplot(mv.wt.eigs, aes(x = t, y = Value, colour = Component))+
  geom_line()+
  facet_wrap(~Metric)


master = rbind(uni.eigs, mv.eigs, uni.bt.eigs, uni.wt.eigs, mv.bt.eigs, mv.wt.eigs)

master$Type = factor(master$Type, levels = c("Univariate", "Multivariate", "Univariate - Between", "Univariate - Within",
                                             "Multivariate - Between", "Multivariate - Within"), ordered = T)

master$Metric = factor(master$Metric, levels = c("Hip", "Knee", "Ankle"), ordered = T)

PC1 = ggplot(filter(master, Component %in% c("PC1_Pos", "PC1_Neg", "Mu")), 
       aes(x = t, y = Value, colour = Component))+
  geom_line()+
  theme_light()+
  labs(x = "Proportion of Gait Cycle", y = "Degrees Flexion")+
  scale_colour_manual(values = c(Mu = 'black', PC1_Pos = "red", PC1_Neg = "blue"))+
  scale_x_continuous(labels = c(0, 0.5, 1), breaks = c(0, 0.5, 1))+
  theme(legend.position = 'none')+
  facet_grid(rows = vars(Metric), cols = vars(Type), scales = 'free')
PC1

PC2 = ggplot(filter(master, Component %in% c("PC2_Pos", "PC2_Neg", "Mu")), 
             aes(x = t, y = Value, colour = Component))+
  geom_line()+
  theme_light()+
  labs(x = "Proportion of Gait Cycle", y = "Degrees Flexion")+
  scale_colour_manual(values = c(Mu = 'black', PC2_Pos = "red", PC2_Neg = "blue"))+
  scale_x_continuous(labels = c(0, 0.5, 1), breaks = c(0, 0.5, 1))+
  theme(legend.position = 'none')+
  facet_grid(rows = vars(Metric), cols = vars(Type), scales = 'free')
PC2

PC3 = ggplot(filter(master, Component %in% c("PC3_Pos", "PC3_Neg", "Mu")), 
             aes(x = t, y = Value, colour = Component))+
  geom_line()+
  theme_light()+
  labs(x = "Proportion of Gait Cycle", y = "Degrees Flexion")+
  scale_colour_manual(values = c(Mu = 'black', PC3_Pos = "red", PC3_Neg = "blue"))+
  scale_x_continuous(labels = c(0, 0.5, 1), breaks = c(0, 0.5, 1))+
  theme(legend.position = 'none')+
  facet_grid(rows = vars(Metric), cols = vars(Type), scales = 'free')
PC3

ggsave("PCA - Figure 2.jpg", PC1, dpi = 300, height = 18, width = 22, units = 'cm')
ggsave("PCA - Figure 3.jpg", PC2, dpi = 300, height = 18, width = 22, units = 'cm')
ggsave("PCA - Figure 5.jpg", PC3, dpi = 300, height = 18, width = 22, units = 'cm')


# extract variable contributions


MFPCA_extvarimp = function(mv.fpca){
  
  
  efs = lapply(mv.fpca$functions, function(K){t(getX(K))})
  wts = rep(0.01, nrow(efs$Hip))
  do.call(rbind, lapply(efs, function(X){
    apply(X[,1:3], 2, function(x){sum(x*x*wts)})
  }))
}

mv.fpca.varcon = MFPCA_extvarimp(mv.fpca)
mlmv.fpca.varcon.b = mlmvfpca$varimp$Between[,1:3]
mlmv.fpca.varcon.w = mlmvfpca$varimp$Within[,1:3]

varcons = round(rbind(mv.fpca.varcon, mlmv.fpca.varcon.b, mlmv.fpca.varcon.w),2)
varcons

# extract level contributions

ml.con = do.call(rbind, lapply(ml.uni.fpca, function(x){
  
  B = sum(x$evalues$level1)
  W = sum(x$evalues$level2)
  
  con = c(B, W)/(B+W)*0.99
  
}))



mlmv.con = c(sum(mlmvfpca$eigenvalues$Between), sum(mlmvfpca$eigenvalues$Within))/(sum(mlmvfpca$eigenvalues$Between) + sum(mlmvfpca$eigenvalues$Within))*0.99

lvl.con = round(rbind(ml.con, mlmv.con), 2)
lvl.con

# score plots

mvbetsc = left_join(data.frame("Subject" = levels(Meta$Subject), "FPC1" = mlmvfpca$scores$Between[,1]), Meta)

ggplot(mvbetsc, aes(x = Age, y = FPC1, colour = Subject))+
  geom_point()+
  theme_light()+
  theme(legend.position = 'none')
  labs(y = "FPC1 Between Score")

mvwitsd = data.frame(Meta, "FPC1mv" = mv.fpca$scores[,1],  "FPC1W" = mlmvfpca$scores$Within[,1]) %>% group_by(Subject) %>% summarise("Age" = mean(Age), "SDPC1W" = sd(FPC1W), "SDPC1mv" = sd(FPC1mv))


A = ggplot(mvwitsd, aes(x = Age, y = SDPC1mv, colour = Subject))+
  geom_point()+
  theme_light()+
  theme(legend.position = 'none')+
  labs(y = "FPC1 - Standard Deviation of Multivariate Scores")

B = ggplot(mvwitsd, aes(x = Age, y = SDPC1W, colour = Subject))+
  geom_point()+
  theme_light()+
  theme(legend.position = 'none')+
  labs(y = "FPC1 - Standard Deviation of Multivariate Within Scores")

C = A + B

ggsave("PCA - Figure 4.jpg", C, dpi = 300, height = 12, width = 24, units = 'cm')
