#####
#ELBO calculation function - after M Step for efficiency
#####

ELBOCalcMStepPar <- function(X, model, prior, Kinit, B){
  N = dim(X)[1]
  D = dim(X)[2]
  K = length(model$alpha)
  maxNCat = dim(model$eps)[[2]]
  
  prior2 = list(alpha = rep(prior$alpha, K),
                eps = t(prior$eps))
  prioralpha <- prior2$alpha
  prioreps <- prior2$eps
  
  alpha <- model$alpha
  eps <- model$eps
  rnk <- model$rnk
  
  truealpha <- c(alpha, rep(prior$alpha, Kinit - K))
  trueprioralpha <- rep(prior$alpha, Kinit) #Take into account all priors in cluster
  
  Elogpi <- digamma(alpha) - digamma(sum(truealpha)) #Taken from E step
  ElogphiL <- ElogphiLCalc(eps, K, D, maxNCat)
  
  Tk <- alpha - prioralpha
  
  #(log) normalising constants of Dirichlet
  Cprioralpha <- lgamma(sum(trueprioralpha)) - sum(lgamma(prioralpha)) #elements of second term for zombie clusters cancel each other out
  Cpostalpha <- lgamma(sum(truealpha)) - sum(lgamma(alpha)) #elements of second term for zombie clusters cancel each other out
  Cprioreps <- CpriorepsCalc(prioreps, K, D, maxNCat)
  Cposteps <- CpostepsCalc(eps, K, D, maxNCat)
  
  #Matrix of epsilon parameters -1, where all 0's remain 0 (as these are unused parameters)
  priorepsminusone <- priorepsminusoneCalc(prioreps, K, D, maxNCat)
  epsminusone <- epsminusoneCalc(eps, K, D, maxNCat)
  epsminusprioreps <- epsminuspriorepsCalc(eps, prioreps, K, D, maxNCat)
  
  Exp1 <- sum(epsminusprioreps * ElogphiL) #E(logp(X|Z,phi))
  
  Exp2 <- sum(Tk * Elogpi) #E(logp(Z|pi))
  
  Exp3 <- sum((prioralpha - 1)*Elogpi) + Cprioralpha #E(logp(pi))
  
  Exp4 <- sum((priorepsminusone)*ElogphiL) + sum(Cprioreps) #E(logp(phi)) 
  
  batch_indices <- split(1:N, cut(1:N, breaks = B, labels = FALSE))
  
  Exp5 = foreach(k = 1:B, .combine = '+') %dopar%{
    idx <- batch_indices[[k]]
    rnk_part <- rnk[idx,]
    logrnk_part <- log(rnk_part)
    logrnk_part[logrnk_part == -Inf] <- 0
    sum(rnk_part * logrnk_part)
  }
  
  #Exp5 <- sum(unlist(allents2))
  
  #Exp5 <- sum(rnk * logrnk) #E(q(Z)) 
  
  Exp6 <- sum((alpha - 1)*Elogpi) + Cpostalpha #E(logq(pi))
  
  Exp7 <- sum((epsminusone)*ElogphiL) + sum(Cposteps) #Elogq(phi)
  
  ELBO <- Exp1 + Exp2 + Exp3 + Exp4 - Exp5 - Exp6 - Exp7
  
}


