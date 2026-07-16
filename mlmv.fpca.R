require(fda)
require(reshape)
require(refund)
require(dplyr)

# fdlist: a list of fd objects created using the fda package
# id: a vector of the group identifier for each observation (must be a character NOT factor)


mlmv.fpca = function(fdlist, id, method = "sc"){
  
  
  
  matlist = lapply(fdlist, function(X){
    
    t = seq(X$basis$rangeval[1], X$basis$rangeval[2], length = 101)
    
    return(eval.fd(t, X))
    
  })
  
  if(method == "sc"){  
  unilist = lapply(1:length(matlist), function(i){
    
    X = matlist[[i]]
    t = seq(fdlist[[i]]$basis$rangeval[1], fdlist[[i]]$basis$rangeval[2], length = 101)
    
    mfpca.sc(Y = t(X), id = id, pve = 0.99, argvals = t)
    
  })
  }
  
  if(method == "face"){  
    unilist = lapply(1:length(matlist), function(i){
      
      X = matlist[[i]]
      t = seq(fdlist[[i]]$basis$rangeval[1], fdlist[[i]]$basis$rangeval[2], length = 101)
      
      mfpca.face(Y = t(X), id = id, pve = 0.99, argvals = t)
      
    })
  }
  
  uBS = c()
  uWS = c()
  
  for(i in 1:length(unilist)){
    uBS = cbind(uBS, unilist[[i]]$scores$level1)
    uWS = cbind(uWS, unilist[[i]]$scores$level2)
  }
    
  uBF = lapply(unilist, function(X){X$efunction$level1})
  uWF = lapply(unilist, function(X){X$efunction$level2})
  
  mvB = prcomp(uBS, center = F, scale = F)
  mvW = prcomp(uWS, center = F, scale = F)
  
 
  Bv = mvB$rotation
  Wv = mvW$rotation
  
  # extract var exp
  
  Bpve = mvB$sdev/sum(mvB$sdev)
  Wpve = mvW$sdev/sum(mvW$sdev)
  
  npc.b = which(cumsum(Bpve) >0.9999)[1]
  npc.w = which(cumsum(Wpve) >0.9999)[1]
  
  
  Bef = vector('list', length(fdlist))
  Wef = vector('list', length(fdlist))
  
  bcum = cumsum(unlist(lapply(unilist, function(X){
    length(X$evalues$level1)
  })))
  
  wcum = cumsum(unlist(lapply(unilist, function(X){
    length(X$evalues$level2)
  })))

  bi = 0
  wi = 0
  
  
  for(i in 1:length(fdlist)){
    
    bi = bi + 1
    wi = wi + 1
 
    Bef[[i]] = uBF[[i]] %*% Bv[bi:bcum[i], 1:npc.b]
    Wef[[i]] = uWF[[i]] %*% Wv[wi:wcum[i], 1:npc.w]
    
  
    bi = bcum[i]
    wi = wcum[i]
  }  
  
  mv.scores = list("Between" = mvB$x[,1:npc.b], "Within" = mvW$x[,1:npc.w])
  
  Brec = lapply(Bef, function(X){X %*% t(mv.scores$Between)})
  Wrec = lapply(Wef, function(X){X %*% t(mv.scores$Within)})
  
  id = factor(id)
  
  lvls = data.frame("id" = c(levels(id)), "indice" = 1:length(levels(id)))
  
  reference = left_join(data.frame("id" = id), lvls, by = "id")
  
  mean.funs = lapply(unilist, function(X){X$mu})
  
  reconstructed = vector('list', length = length(fdlist))
  
  for(i in 1:length(fdlist)){
    
    reconstructed[[i]] = apply(Brec[[i]][,reference$indice]+Wrec[[i]], 2, function(X){
      X+mean.funs[[i]]
    })
    
  }
    
  results = list("fdlist" = fdlist, "id" = id,
                 "unilist" = unilist, "mv.scores" = mv.scores,
                 "eigenfunctions" = list("Between" = Bef, "Within" = Wef),
                 "varprop" = list("Between" = Bpve[1:npc.b], "Within" = Wpve[1:npc.w]),
                 "reconstructed" = reconstructed)
    
  return(results)
  
  
}








