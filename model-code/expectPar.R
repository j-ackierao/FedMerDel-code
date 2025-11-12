#Brief code for the benchmarking results - dataset used as 'X' was a generated dataset with N=20000 and the same parameters used in 'rebuttal_globmerge'
#Comparing expectStep with parallelisation for calculating the rnk values vs usual expectStep

source("VariationalEStep.R") #usual full E step
#B is number of cores

expectStepPar <- function(X, model, prior, Kinit, B){
  N = dim(X)[1]
  D = dim(X)[2]
  K = length(model$alpha)
  batch_size = floor(N/B)
  
  result_rnk <- matrix(0, nrow = N, ncol = K)
  batch_indices <- split(1:N, cut(1:N, breaks = B, labels = FALSE))

  modelpar2 <- foreach(k = 1:B) %dorng% {
    idx <- batch_indices[[k]]
    model = expectStep(X[idx,], model, prior, Kinit)
    model
  }
  
  for (k in 1:B){
    idx <- batch_indices[[k]]
    result_rnk[idx,] <- modelpar2[[k]]$rnk
  }
  
  model$labels = unlist(lapply(modelpar2, '[[', 3))
  #model$rnk <- do.call(rbind, lapply(modelpar2[1:B], function(x) x$rnk))
  model$rnk <- result_rnk
  
  return(model)
}

#library(microbenchmark)
#benchmark_results <- microbenchmark(
#  Method1 = expectStepPar(X, model, prior, Kinit, 4),             # Code block 1
#  Method2 = expectStep(X, model, prior, Kinit),     # Code block 2
#  times = 100  # Number of iterations
#)



