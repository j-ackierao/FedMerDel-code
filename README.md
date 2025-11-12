# FedMerDel-code
Code to reproduce results from "Federated Variational Inference for Bayesian Mixture Models"

The folder model-code contains all R/cpp functions needed to implement MerDel and FedMerDel, and code for generating sample data as detailed in the Appendix.
In general, all code implementing model on data (simulated and real) will 'source' all R scripts needed from the 'model-code' folder in order to run the simulation.

'example_code.R' contains basic examples of how to implement MerDel and FedMerDel.

Pre-processing information for running FedMerDel for the EHR data are detailed in the paper, but note the code is not available as the data is not available publicly. 

## Dependencies

**Dependencies for Model**: Rcpp, RcppArmadillo, klaR, matrixStats, abind, tidyverse

**Additional Dependencies for R Simulations + Results Analysis**: pheatmap, doParallel, doRNG, foreach, parallel, mclust, flexmix, FactoMineR, factoextra, ggplotify

## Simulation study folder
-**freq-of-merge-delete**: 'freqmerdelsim1-x.R' refers to Simulation 1.x as described in Appendix I.3. 'freqmerdelsim-postprocess.R' demonstrates how to make plots and find confidence intervals etc. in the paper.

-**global-merge-sims**: Simulations are named with N (number of observations) and B (number of batches) for the relevant simulations. Most simulations are split into separate files (labelled a, b, ...) to reduce computational burden - often the 'full' simulation is split into a separate file for example. N=1,000,000 simulation has one part included in the folder (out of 5) - user can change seeds to add more simulated datasets. 'globalmerge-resultsanalysis.R' has code for finding median/quantiles of metrics as well as graphs plotted to compare run-times. Within this folder there are subfolders referring to the simulations for K=6 clusters, different values of P and variable selection.

-**number-of-shards**: 'globalmergeSimB.R' is the simulation for N=100000. 'globalmergeSimC1.R' and 'globalmergeSimC2.R' are two halves of the simulation for N=200000. 'noshards-analysis.R' has code for analysing results and creating plots.

-**comparing-merge-criteria**: 'comparingmergesim1a.R, comparingmergesim1b.R' are two halves of the same simulation, as are 'comparingmergesim2a.R, comparingmergesim2b.R'. Demonstrations for making plots etc. are in 'comparingmerge_plots.R'

-**categorical-sims**: No scripts for plotting are here - refer to the equivalent simulations for binary data to create the plots. 'freqmerdelsim-cat-x.R' are simulations for the frequency of merge/delete moves, 'globalmergeSimCat1.R', 'globalmergeSimCat2.R' and 'globalmergeSimCat3.R' are simulations equivalent to 'global-merge-sims'.

-**rnk-tests**: Scripts and analysis code for running the simulations detailed in Appendix H.2.1.

## MNIST folder
-Code to format MNIST data from Tensorflow into the data matrix used for analysis is in 'MNIST_preprocess1.ipynb' and 'MNIST_preprocess2.R'

-Main implementation of model: 'mnist_runs_main.R'

-Implementing model with test set: 'mnist_runs_testset.R'

-Comparator methods (for supplement): 'mnist_runs_merdelsupp.R', 'mclust_mnist_runs.R', 'kmeans_mnist_runs.R', 'flexmix_mnist_runs.R'

-Analysis of results and creating plots: 'mnist_postanalysis.R'




