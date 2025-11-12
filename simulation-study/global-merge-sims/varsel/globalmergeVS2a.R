#Simulations for global merges - N = 20000, split into 4 equal batches of 5000 - second simulation

library(tidyverse)
library(mclust)
library(mcclust)
library(mcclust.ext)
source("mixtureMergeDeleteTimeVarSel2.R")
source("mixtureParallelAltVarSel.R")
source("GenerateSampleData.R")
source("globalMerge.R")

set.seed(34645)

library(foreach)
library(doParallel)
library(doRNG)
registerDoParallel(5)

globalmergeSimVS2againa <- list()
for(k in 1:3) { #10 simulated datasets
  
  sampledata <- GenerateSampleData(50000, 10, rep(0.1, 10), 75, 25)
  data <- sampledata[[1]]
  
  all_results_full <- data.frame(run_num = c(1:10), total_time = NA, ARI = NA, clusters = NA, model = rep("full", 10), merge_time = NA, mode_time = NA, mean_ARI = NA, rel = NA, irrel = NA)
  all_results_shuffle1 <- data.frame(run_num = c(1:10), total_time = NA, ARI = NA, clusters = NA, model = rep("shuffle1", 10), merge_time = NA, mode_time = NA, mean_ARI = NA, rel = NA, irrel = NA) #1 is seq
  all_results_par <- data.frame(run_num = c(1:10), total_time = NA, ARI = NA, clusters = NA, model = rep("par", 10), merge_time = NA, mode_time = NA, mean_ARI = NA, rel = NA, irrel = NA) #2 is rando
  
  for (w in 1:5){ #5 different shuffles of the data
    
    #Normal
    mainmix <- mixturemodel_merdelTIMEVarSel(data, 20, 0.01, 2, 1000, 0.000005, 5) 
    all_results_full[w, 2] <- mainmix[[1]]$time
    all_results_full[w, 3] <- adjustedRandIndex(mainmix[[1]]$model$labels, sampledata[[2]]$Cluster)
    all_results_full[w, 4] <- length(unique(mainmix[[1]]$model$labels))
    all_results_full[w, 9] <- sum(mainmix[[1]]$model$c[1:75] > 0.5)
    all_results_full[w, 10] <- sum(mainmix[[1]]$model$c[76:100] <= 0.5)
    
    #Parallel
    mainmix2 <- mixturemodel_merdelParVarSel(data, 20, 0.01, 2, 1000, 0.000005, 5, B = 5) 
    all_results_par[w, 2] <- mainmix2[[1]]$time
    all_results_par[w, 3] <- adjustedRandIndex(mainmix2[[1]]$model$labels, sampledata[[2]]$Cluster)
    all_results_par[w, 4] <- length(unique(mainmix2[[1]]$model$labels))
    all_results_par[w, 9] <- sum(mainmix2[[1]]$model$c[1:75] > 0.5)
    all_results_par[w, 10] <- sum(mainmix2[[1]]$model$c[76:100] <= 0.5)
    
    
    #Shuffle (proposed model)
    
    row_shuffle <- sample(1:nrow(data))
    label_shuffle <- sampledata[[2]]$Cluster[row_shuffle]
    data_split <-  data[row_shuffle, ]
    
    data_split <- list(data_split[1:10000,], data_split[10001:20000,], data_split[20001:30000,], data_split[30001:40000,], data_split[40001:50000,])
    
    shuffle_time <- 0
    mix_times <- c()
    indiv_ARI <- c()
    
    start.timeshuffle <- Sys.time()
    shuffled_results <- foreach(i = 1:5) %dorng% {
      mix <- mixturemodel_merdelTIMEVarSel(data_split[[i]], 25, 0.01, 2, 1000, 0.000005, 5)
      mix[[1]]
    }
    end.timeshuffle <- Sys.time()
    
    shuffled_results2 <- lapply(shuffled_results, '[[', 4)
    mix_times <- unlist(lapply(shuffled_results, '[[', 5))
    prior <- shuffled_results[[1]]$prior
    
    resultforvars <- lapply(shuffled_results2, function(x) x$c)
    psmvariables <- t(matrix(unlist(resultforvars), 100, 5))
    psmselect <- vector(mode = 'numeric', length = 100)
    psmvariables[psmvariables > 0.5] <- 1
    psmvariables[psmvariables <= 0.5] <- 0
    for (j in 1:100){
      psmselect[j] <- sum(psmvariables[,j]) / 5
    }
    
    all_results_shuffle1[w, 9] <- sum(psmselect[1:75] >= 0.8)
    all_results_shuffle1[w, 10] <- sum(psmselect[76:100] < 0.8)
    
    
    #indiv_ARI <- lapply(shuffled_results, '[[', 3)
    #for (i in 1:4){
      #indiv_ARI[[i]] <- adjustedRandIndex(indiv_ARI[[i]]$labels, label_shuffle[((i - 1) * 5000 + 1) :  (i * 5000)])
    #}
    #indiv_ARI <- unlist(indiv_ARI)
    
    shuffle_time <- shuffle_time + difftime(end.timeshuffle, start.timeshuffle, units = 'secs')
    

    all_results_shuffle1[w, 7] <- max(mix_times)
    #all_results_shuffle1[w, 8] <- mean(indiv_ARI)
    #all_results_shuffle2[w, 8] <- mean(indiv_ARI)
    
    
    start.time <- Sys.time()
    global <- globalMerge(shuffled_results2, prior, 100)
    end.time <- Sys.time()
    
    overallLabels <- unlist(global$labels)
    
    all_results_shuffle1[w, 2] <- shuffle_time + difftime(end.time, start.time, units = 'secs')
    all_results_shuffle1[w, 3] <- adjustedRandIndex(overallLabels, label_shuffle)
    all_results_shuffle1[w, 4] <- length(unique(overallLabels))
    all_results_shuffle1[w, 6] <- difftime(end.time, start.time, units = 'secs')
    
  }
  
  all_results <- rbind(all_results_shuffle1, all_results_full, all_results_par)
  
  globalmergeSimVS2againa[[k]] <- all_results
  
}

save(globalmergeSimVS2againa, file = 'globalmergeSimVS2againa.RData')
