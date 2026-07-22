require(denseFLMM)
require(Matrix)
require(fda)


mmfpca = function(fdlist, id, pve = 0.99){
  
  
  nv = length(fdlist)
  N = length(id)
  J = length(unique(id))
  
  
  # mv mean fd
  
  mu = lapply(fdlist, function(x){
    t = seq(x$basis$rangeval[1], x$basis$rangeval[2], length = 101)
    eval.fd(t, mean.fd(x))
  })
  
  # concatenate centred data
  
  Y = t(do.call(rbind, lapply(fdlist, function(x){
    
    t = seq(x$basis$rangeval[1], x$basis$rangeval[2], length = 101)
    eval.fd(t, center.fd(x))
    
  })))
  
  # set up model matrix
  Z_list <- list(list(), list())
  Z_list[[1]][[1]] <- sparse.model.matrix(~ - 1 + id)
  Z_list[[2]][[1]] <- Diagonal(n = N)
  
  
  # assuming all fd is on the same domain
  
  ran = fdlist[[1]]$basis$rangeval
  pts = seq(ran[1], ran[2]*nv, length = ncol(Y))
  
  # implement denseFLMM
  dflm = denseFLMM(Y = Y, Zlist = Z_list, Zvars = NA, Lvec = c(J, N), G = 1, L = pve, gridpoints = pts)
  
  
  # extract components
  
  starts = seq(1, 101*nv, 101)
  ends = seq(0, 101*nv, 101)[-1]
  
  Bef = lapply(1:nv, function(i){
    
    dflm$phi[[1]][c(starts[i]:ends[i]),]
    
  })
  
  Wef = lapply(1:nv, function(i){
    
    dflm$phi[[2]][c(starts[i]:ends[i]),]
    
  })
  
  
  # extract scores
  
  Bsc = dflm$xi[[1]]
  Wsc = dflm$xi[[2]]
  
  
  # extract eigenvalues
  
  eigs = list("Between" = dflm$nu[[1]], "Within" = dflm$nu[[2]])
  
  # get var exp for each component at that level
  
  bvxp = dflm$nu[[1]]/sum(dflm$nu[[1]])
  wvxp = dflm$nu[[2]]/sum(dflm$nu[[2]])
  
  # reconstruct
  
  id_ord = left_join(data.frame("id" = id), data.frame("id" = levels(id), "j" = 1:length(levels(id))), by = "id")
  
  recon = lapply(1:nv, function(i){
    
    brec = Bef[[i]] %*% t(Bsc[id_ord$j,])
    wrec = Wef[[i]] %*% t(Wsc)
    apply(brec+wrec, 2, function(x){x+mu[[i]]})
    
  })
  
  # get variable importance for each component
  
  wts = 1/3 * ((ran[2]-ran[1])/(101-1)) * c(1,rep(c(4,2),(101-3)/2),4,1)
  bet.imp = do.call(rbind, lapply(Bef, function(x){
    
    apply(x, 2, function(k){sum(k*k*wts)})
    
  }))
  
  wit.imp = do.call(rbind, lapply(Wef, function(x){
    
    apply(x, 2, function(k){sum(k*k*wts)})
    
  }))
  
  return(list("fdlist" = fdlist, "id" = id, 
              "mu" = mu,
              "varprop" = list("Between" = bvxp, "Within" = wvxp),
              "scores" = list('Between' = Bsc, "Within" = Wsc),
              "eigenfunctions" = list("Between" = Bef, "Within" = Wef),
              "eigenvalues" = eigs,
              "varimp" = list("Between" = bet.imp, "Within" = wit.imp),
              "sigma" = dflm$sigma2,
              "reconstruction" = recon))
  
}