#####
#ELBO calculation function - variable selection after M Step 
#####

ELBOCalcVarSelMStepPar <- function(X, model, prior, Kinit, B){
  N = dim(X)[1]
  D = dim(X)[2]
  K = length(model$alpha)
  maxNCat = dim(model$eps)[[2]]
  
  prior2 = list(alpha = rep(prior$alpha, K),
                eps = t(prior$eps))
  prioralpha <- prior2$alpha
  prioreps <- prior2$eps
  a <- prior$a
  
  alpha <- model$alpha
  eps <- model$eps
  rnk <- model$rnk
  c <- model$c
  nullphi <- model$nullphi
  
  truealpha <- c(alpha, rep(prior$alpha, Kinit - K))
  trueprioralpha <- rep(prior$alpha, Kinit) #Take into account all priors in cluster
  
  Elogpi <- digamma(alpha) - digamma(sum(truealpha)) 
  #Elogphi <- ElogphiCalc(eps, K, D, N, maxNCat, X)
  ElogphiL <- ElogphiLCalc(eps, K, D, maxNCat)
  
  Elogdelta <- digamma(c + a) - digamma(2*a + 1)
  Elogminusdelta <- digamma(1 - c + a) - digamma(2*a + 1)
  
  Tk <- alpha - prioralpha
  
  #(log) normalising constants of Dirichlet - STAYS THE SAME COMPARED TO NO VARIABLE SELECTION
  Cprioralpha <- lgamma(sum(trueprioralpha)) - sum(lgamma(prioralpha)) #elements of second term for zombie clusters cancel each other out
  Cpostalpha <- lgamma(sum(truealpha)) - sum(lgamma(alpha)) #elements of second term for zombie clusters cancel each other out
  Cprioreps <- CpriorepsCalc(prioreps, K, D, maxNCat)
  Cposteps <- CpostepsCalc(eps, K, D, maxNCat)
  Cpriordelta <- lgamma(a + a) - 2 * lgamma(a)
  Cpostdelta <- as.vector(CpostdeltaCalc(c, a, D))
  
  #Calculations
  
  #Matrix of epsilon parameters -1, where all 0's remain 0 (as these are unused parameters)
  priorepsminusone <- priorepsminusoneCalc(prioreps, K, D, maxNCat)
  epsminusone <- epsminusoneCalc(eps, K, D, maxNCat)
  
  batch_indices <- split(1:N, cut(1:N, breaks = B, labels = FALSE))
  
  parCalc <- foreach(k = 1:B) %dorng% {
    idx <- batch_indices[[k]]
    rnkchunk <- rnk[idx,]
    
    Elogphi <- ElogphiCalc(eps, K, D, (length(idx)), maxNCat, X[idx,])
    carray <- replicate((length(idx)), matrix(rep(c, K), ncol = D, byrow = TRUE), simplify="array") * Elogphi
    cmatrix <- cmatrixCalc(nullphi, X[idx,], c, (length(idx)), D)
    sumDElogphichunk <- sumDElogphiCalcVarSel(carray, cmatrix, K, D, (length(idx)))
    
    matExp1 <- rnkchunk * sumDElogphichunk
    
    sum(matExp1)
  }
  
  Exp1 <- Reduce(`+`, parCalc)
  
  Exp2 <- sum(Tk * Elogpi) #E(logp(Z|pi))
  
  Exp3 <- sum((prioralpha - 1)*Elogpi) + Cprioralpha #E(logp(pi)) 
  
  Exp4 <- sum((priorepsminusone)*ElogphiL) + sum(Cprioreps) #E(logp(phi)) 
  
  Exp5 <- sum((c * Elogdelta) + (1-c)*Elogminusdelta) #E(logp(gamma|delta))
  
  Exp6 <- sum((a - 1) * Elogdelta + (a - 1) * Elogminusdelta + Cpriordelta) #E(logp(delta)) 
  
  logrnk <- log(rnk)
  logrnk[logrnk == -Inf] <- 0
  Exp7 <- sum(rnk * logrnk) #E(q(Z)) 
  
  Exp8 <- sum((alpha - 1)*Elogpi) + Cpostalpha #E(logq(pi)) 
  
  Exp9 <- sum((epsminusone)*ElogphiL) + sum(Cposteps) #Elogq(phi) 
  
  matExp10 <- (c * log(c)) + ((1-c) * log(1-c))
  matExp10[is.na(matExp10)] <- 0
  
  Exp10 <- sum(matExp10) #Elogq(gamma) 
  
  Exp11 <- sum((c + a - 1) * Elogdelta + (a - c) * Elogminusdelta + Cpostdelta) #Elogq(delta) 
  
  ELBO <- Exp1 + Exp2 + Exp3 + Exp4 + Exp5 + Exp6 - Exp7 - Exp8 - Exp9 - Exp10 - Exp11
  
}
