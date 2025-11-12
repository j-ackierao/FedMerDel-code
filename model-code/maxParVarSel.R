#####
#Variational M Step - variable selection
#####
library(matrixStats)
maxStepParVarSel <- function(X, model, prior, B){
  #Model should contain all current parameters: parameters alpha, epsilon, rnk, labels
  #Need prior in this step as parameters from priors appear in the optimisation equations
  prioralpha <- prior$alpha
  prioreps <- prior$eps
  a <- prior$a
  
  rnk <- model$rnk
  c <- model$c
  nullphi <- model$nullphi
  
  N = dim(X)[1]
  D = dim(X)[2]
  K = length(model$alpha)
  maxNCat = dim(model$eps)[[2]]
  
  batch_indices <- split(1:N, cut(1:N, breaks = B, labels = FALSE))
  
  parCalc <- foreach(k = 1:B) %dorng% {
    idx <- batch_indices[[k]]
    rnkchunk <- rnk[idx,]
    
    alphaSums <- colSums(rnkchunk)
    
    epsSums <- epsCalcVarSel(K, maxNCat, D, (length(idx)), prioreps, X[idx,], rnkchunk, c) - prior$eps[1,1] #c is across P, so shouldn't affect parallelisation
    
    list(alphaSums, epsSums)
  }
  
  #Parameters for pi update - Dirichlet
  alpha <- prioralpha + Reduce(`+`, lapply(parCalc, '[[', 1))
  
  #Parameters for phi update - Dirichlet
  eps <- prior$eps[1,1] + Reduce(`+`, lapply(parCalc, '[[', 2))
  
  #Constants for eta calculations
  Elogdelta <- (digamma(c + a) - digamma(2*a + 1)) / B #As B of these get added together
  Elogminusdelta <- (digamma(1 - c + a) - digamma(2*a + 1)) / B #As B of these get added together
  
  parCalc2 <- foreach(k = 1:B) %dorng% {
    idx <- batch_indices[[k]]
    rnkchunk <- rnk[idx,]

    #only calculated for relevant Xs 
    Elogphi <- ElogphiCalc(eps, K, D, (length(idx)), maxNCat, X[idx,])
    lognullphi <- lognullphiCalc(nullphi, X[idx,], K, D, (length(idx))) #phi_0ixni
    
    logeta1Sums <- as.vector(logeta1Calc(Elogphi, rnkchunk, Elogdelta, K, D, (length(idx))))
    logeta2Sums <- as.vector(logeta2Calc(lognullphi, rnkchunk, Elogminusdelta, K, D, (length(idx))))

    list(logeta1Sums, logeta2Sums)
  }
  
  logeta1 <- Reduce(`+`, lapply(parCalc2, '[[', 1))
  logeta2 <- Reduce(`+`, lapply(parCalc2, '[[', 2))
  logetas <- matrix(c(logeta1, logeta2), nrow = D, ncol = 2)
  
  clse <- rowLogSumExps(logetas)
  c <- as.vector(cCalc(logeta1, clse, D))
  
  model$alpha <- alpha #update alpha* in model
  model$eps <- eps #update epsilon* in model
  model$c <- c #update c in model
  return(model)
}
