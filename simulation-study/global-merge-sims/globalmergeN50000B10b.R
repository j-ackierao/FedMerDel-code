#Simulations for global merges - N = 50000, split into 10 equal batches, only unparallelised MerDel

library(tidyverse)
library(mclust)
library(mcclust)
library(mcclust.ext)
source("mixtureMergeDeleteTime2.R")
source("GenerateSampleData.R")
source("globalMerge.R")
source("globalMergeAlt.R")
source('mixtureParallelAlt.R')

set.seed(28)

library(foreach)
library(doParallel)
library(doRNG)
registerDoParallel(10)

globalmergeSim7_10full <- list()
load('Sim7_10data.RData')
globalmergeSim7_10full <- foreach(k = 1:10) %dorng% { #10 simulated datasets
  
  sampledata <- datasets[[k]]
  data <- sampledata[[1]]
  
  all_results_full <- data.frame(run_num = c(1:10), total_time = NA, ARI = NA, clusters = NA, model = rep("full", 10), merge_time = NA, mode_time = NA, mean_ARI = NA)
  #all_results_shuffle1 <- data.frame(run_num = c(1:10), total_time = NA, ARI = NA, clusters = NA, model = rep("shuffle1", 10), merge_time = NA, mode_time = NA, mean_ARI = NA) #1 is seq
  #all_results_shuffle2 <- data.frame(run_num = c(1:10), total_time = NA, ARI = NA, clusters = NA, model = rep("shuffle2", 10), merge_time = NA, mode_time = NA, mean_ARI = NA) #2 is random
  #all_results_par <- data.frame(run_num = c(1:10), total_time = NA, ARI = NA, clusters = NA, model = rep("par", 10), merge_time = NA, mode_time = NA, mean_ARI = NA) #2 is rando
  
  for (w in 1:10){ #5 different shuffles of the data
    
    #Normal
    mainmix <- mixturemodel_merdelTIME(data, 20, 0.01, 1000, 0.000005, 5) #Run merge delete model 5 times for good measure
    all_results_full[w, 2] <- mainmix[[1]]$time
    all_results_full[w, 3] <- adjustedRandIndex(mainmix[[1]]$model$labels, sampledata[[2]]$Cluster)
    all_results_full[w, 4] <- length(unique(mainmix[[1]]$model$labels))
    
  }

  all_results_full
  
}

save(globalmergeSim7_10full, file = 'globalmergeSim7_10full.RData')
