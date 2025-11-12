maxStepPar <- function(X, model, prior, B){
  
  prioralpha <- prior$alpha
  prioreps <- prior$eps
  rnk <- model$rnk
  
  N = dim(X)[1]
  D = dim(X)[2]
  K = length(model$alpha)
  nCat <- as.vector(apply(X, 2, max)) #number of categories in each variable
  maxNCat <- max(nCat)
  
  batch_indices <- split(1:N, cut(1:N, breaks = B, labels = FALSE))
  
  parCalc <- foreach(k = 1:B) %dorng% {
    idx <- batch_indices[[k]]
    rnkchunk <- rnk[idx,]
    
    alphaSums <- colSums(rnkchunk)
    
    epsSums <- epsCalc(K, maxNCat, D, (length(idx)), prioreps, X[idx,], rnkchunk) - prior$eps[1,1]
    
    list(alphaSums, epsSums)
  }
  
  
  #Parameters for pi update - Dirichlet
  alpha <- prioralpha + Reduce(`+`, lapply(parCalc, '[[', 1))
  
  #Parameters for phi update - Dirichlet
  eps <- prior$eps[1,1] + Reduce(`+`, lapply(parCalc, '[[', 2))
  
  model$alpha <- alpha #update alpha* in model
  model$eps <- eps #update epsilon* in model
  return(model)
}


#library(microbenchmark)
#benchmark_results <- microbenchmark(
#  Method1 = maxStepPar(X, model, prior, 4),             # Code block 1
#  Method2 = maxStep(X, model, prior),     # Code block 2
#  times = 100  # Number of iterations
#)

