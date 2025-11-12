#####
#Variational E step - variable selection
#####

library(matrixStats)
expectStepVarSel <- function(X, model, prior, Kinit){

  alpha <- model$alpha
  eps <- model$eps
  c <- model$c
  nullphi <- model$nullphi
  
  N = dim(X)[1]
  D = dim(X)[2]
  K = length(model$alpha)
  maxNCat = dim(model$eps)[[2]]
  
  truealpha <- c(alpha, rep(prior$alpha, Kinit - K))
  
  Elogpi <- digamma(alpha) - digamma(sum(truealpha)) #k dim vector, expectation of log pi k
  
  Elogphi <- ElogphiCalc(eps, K, D, N, maxNCat, X)
  
  carray <- replicate(N, matrix(rep(c, K), ncol = D, byrow = TRUE), simplify="array") * Elogphi
  #array of c_i * Elogphi
  cmatrix <- cmatrixCalc(nullphi, X, c, N, D) #1 - c_i * phi_0ixni
  
  logrhonk <- logrhonkCalcVarSel(Elogpi, carray, cmatrix, K, D, N)
  lse <- rowLogSumExps(logrhonk)
  rnk <- rnkCalc(logrhonk, lse, N, K)
  
  labels <- apply(rnk, 1, which.max) #k with the highest responsibility is the cluster that zn is assigned to
  
  model$rnk <- rnk #update responsibilities in model
  model$labels <- labels #update labels in model
  
  return(model)
  

}
