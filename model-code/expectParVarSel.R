#####
#Variational E step - variable selection
#####

source("VariationalEStep.R") #usual full E step
library(matrixStats)
expectStepParVarSel <- function(X, model, prior, Kinit, B){
  N = dim(X)[1]
  D = dim(X)[2]
  K = length(model$alpha)
  batch_size = floor(N/B)
  
  result_rnk <- matrix(0, nrow = N, ncol = K)
  batch_indices <- split(1:N, cut(1:N, breaks = B, labels = FALSE))
  
  modelpar2 <- foreach(k = 1:B) %dorng% {
    idx <- batch_indices[[k]]
    model = expectStepVarSel(X[idx,], model, prior, Kinit)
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
