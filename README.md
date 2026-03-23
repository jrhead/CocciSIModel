# README

This github repo contains the code used in "Coccidioides skin test performance and patterns of prior immunity to coccidioidomycosis among a large population of males entering California state prisons, 2015–2024: a population-based modelling study" published in *Lancet Regional Health - Americas* by Head, et al.

**Important note:** The data used in this study were obtained via a data use agreement with California Correctional Health Care Services and cannot be shared. The code is shared for the sake of transparency and reproducibility, but the code cannot run as the data as not shared.

The following two R scripts are included:

1. `ImmunityODE_HelperFunctions_pub.R`: this script contains the following helper functions:
   
- Function to define the SI model
- Function to define the priors on the 19 parameters to be fit
- Function to compute the log likelihood
- Function to solve for the posterior distributions of the 19 parameters using MCMC Metropolis Hastings Algoritm
- Functions to simulate FOIs and immunity values by redrawing from the distribution of the posteriors
  
2. `ImmunityODE_MainScript_individuals_pub.R`: this is the main script that fits the ODEs to the data and generates final figures and tables used in the MS.
