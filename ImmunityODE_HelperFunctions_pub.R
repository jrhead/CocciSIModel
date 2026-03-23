#########################################################################
##### FINAL HELPER FUNCTIONS FOR ESTIMATING IMMUNITY FROM CDCR DATA #####
##### CREATED BY: JENNIFER HEAD                                     #####
##### LAST UPDATED: March 23, 2026                                  #####
#########################################################################

#### FUNCTION 1: purpose: Main ODE MODEL

SIR_weibull = function(t, # t is age
                       x, # x is initial state conditions,
                       parms, # parms is parameters to be fit
                       regionMatrix_i # dummy matrix row of most recent counties
                       ){
  # r: rate of waning of immunity detection, constant by region
  r = parms[1]/100

  # FOI: a scaled weibull distribution
  beta0 = parms[7:19] # allowed to vary by region
  beta_r = regionMatrix_i %*% beta0
  shape=parms[4] # shape param for Weibull distr; constant by region
  scale=parms[5] # scale param for Weilbull distr; constant by region
  beta = (beta_r)*dweibull(t, shape = shape, scale = scale, log = F)
  
  # Test sensitivity: a function of age
  Se0 = parms[2]/100 # Sensitivity at Age 0
  Se1 = parms[3]/100 # Loss of sensitivity for each year of age
  Se = Se0 - Se1*(t-18)
  
  # Model states
  S=x[1]  # susceptible
  Io=x[2] # immune, observable (true positive)
  Iu=x[3] # immune, unobservable (false negative)
  
  # ODEs
  dxdt = numeric(3)
  dxdt[1] = - beta * S
  dxdt[2] = beta * Se * S - r *Io
  dxdt[3] = beta * (1-Se) * S + r * Io 
  
  # return
  list(dxdt)
}

#### FUNCTION 2: purpose: Compute posterior likelihood in MCMC model
####           : establishes priors for all the parameters ###

logPrior = function(par){ # input: parameter values
  
  # Prior on r - rate of waning
  #logPriorR <- dbeta(par[1]/100, shape1 = 3, shape2 = 50, log = TRUE)
  logPriorR <- dbeta(par[1]/100, shape1 = 1.1, shape2 = 16.67, log = TRUE)
  
  # Prior on Se0 (Sensitivity at age 0)
  #logPriorSe0 <- dbeta(par[2]/100, shape1 = 60, shape2 = 20, log = TRUE)
  logPriorSe0 <- dbeta(par[2]/100, shape1 = 1.7, shape2 = 0.66, log = TRUE) 
  
  # Prior on Se1 (rate of waning of sensitivity with age, in years)
  #logPriorSe1 <- dunif(par[3], min = 0, max = 1.5, log = TRUE)
  logPriorSe1 <- dbeta(par[3]/100, shape1 = 1, shape2 = 60, log = TRUE)
  
  # Prior on Se1 (rate of waning of sensitivity with age, in years)
  logPriorShape <- dgamma(par[4], shape = 1, rate = 1, log = TRUE)
  
  # Prior on Se1 (rate of waning of sensitivity with age, in years)
  logPriorScale <- dgamma(par[5], shape = 50, rate = 1, log = TRUE)
  
  # Prior on Specificity
  logPriorSp <- dbeta(par[6]/100, shape1 = 98, shape2 = 2, log = TRUE)
  
  # Priors on the betas: gamma distribution ensures non negative
  logPriorBetas <- rep(NA, 13)
  logPriorBetas[1] <- dgamma(par[7], shape = 1.3, rate = 4, log = TRUE) #BayArea - C
  logPriorBetas[2] <- dgamma(par[8], shape = 2.75, rate =  4, log = TRUE) #CCoast - C
  logPriorBetas[3] <- dgamma(par[9], shape = 1.3, rate =  4, log = TRUE) #EC - C
  logPriorBetas[4] <- dgamma(par[10], shape = 5.2, rate =  4, log = TRUE) #Fresno -C
  logPriorBetas[5] <- dgamma(par[11], shape = 3.3, rate =  1, log = TRUE) #Kern
  logPriorBetas[6] <- dgamma(par[12], shape = 2.3, rate =  1, log = TRUE) #Kings
  logPriorBetas[7] <- dgamma(par[13], shape = 5.2, rate =  4, log = TRUE) #Madera - c
  logPriorBetas[8] <- dgamma(par[14], shape = 1.3, rate =  4, log = TRUE) #NC - C
  logPriorBetas[9] <- dgamma(par[15], shape = 2.75, rate =  4, log = TRUE) #NSJV - C
  logPriorBetas[10] <- dgamma(par[16], shape = 1.7, rate =  4, log = TRUE) #SCoast - C
  logPriorBetas[11] <- dgamma(par[17], shape = 1.7, rate =  4, log = TRUE) #SInland - C
  logPriorBetas[12] <- dgamma(par[18], shape = 1.3, rate =  4, log = TRUE) #SSV - C
  logPriorBetas[13] <- dgamma(par[19], shape = 5.2, rate =  4, log = TRUE) #Tulare - C

  # Compute sum of the log priors for use in likelihood
  return(logPriorR + logPriorSe0 + logPriorSe1 + logPriorShape + logPriorScale + logPriorSp + 
           sum(logPriorBetas))
}

#### FUNCTION 3: purpose: Compute posterior likelihood in MCMC model
####           : establishes log likelihood from the data ###

logLik_multiCounty = function(par, # parameters to be fit
                              data, # data, in a required format
                              nCounty, # number of counties
                              regionMatrix, # dummy matrix for regions
                              model # name of ODE model to use
                              ){ 
  

  ## First part: extract model-predicted values for I_o, I_u ##

  # Loop through for all the persons
  out <- data.frame()
  for (i in 1:nCounty){

    regionMatrix_i <- regionMatrix_simple[i,]
    
    # Fit the ODE to compute I_o and I_u per age
    out_i=ode(y = c(1,0,0), # initial conditions - everyone born immune
              seq(0,64,1), # Age of the person
              func=model, # model we are using specified as the input
              parms=par, regionMatrix_i = regionMatrix_i, # other input into the model
              method='ode45')
    
    out_i <- data.frame(out_i)
    
    out_i$MostRecentCounty <- counties[i]
    
    out <- rbind(out, out_i)
  }
  
  colnames(out) <- c("Age", "S", "I_o", "I_u", "MostRecentCounty")
  
  data <- left_join(data, out, by = c("Age", "MostRecentCounty"))
    
  data$I_true <- data$I_o + data$I_u

  ## Second part: Extract observed values from the data for I_o and I_u ##
  
  n_o <- 1 # person was tested
  k_o <- data[,"TestResult"] # person tested positive (0 or 1)
  k_t <- data[,"CocciBeforeTest"] # cocci before test; true positives


  p_true <- data[,"I_true"]
  p <- data[,"I_o"] # true positives
  p_o <- data[,"I_o"] + (1-p_true)*(1-par[6]/100) # observed positives
  p_oc <- data[,"I_o"] + data[,"I_u"]*(1-par[6]/100) # observed positives among confirmed positives
  
  # true positives + false positives
  # false positives = true negative * P(test + | true -) = true neg * (1 - SP)
  
  ## Third part:
  ##    Compute negative log likelihood function 
  ##    (to minimize with optim with MCMC)
  
  c = sum( - (k_o)*log(p_o) - (n_o-k_o)*log(1-p_o) , na.rm = T) + 
    # log likelihood from main model for observed immunity
    sum(-1*as.numeric(k_t == 1)*((k_o)*log(p_oc/p_true) + (k_t-k_o)*log(1-p_oc/p_true)) , na.rm = T) +
    # log likelihood from estimated unobserved immunity 
    -1*logPrior(par) 
    # error from the priors on the parameters
  
  return(c)
}

#### FUNCTION 4: purpose: Solve for parameters using Markov Chain Monte Carlo

# This is a function that takes four parameters:
# 1. posterior: The posterior function: A function that accepts parameter
#    values as an argument and returns the logged value of the
#    posterior function at these values.
# 2. initTheta: The initial value of theta - the vector of parameter 
#    values.
# 3. proposalSD: The standard deviation of a Gaussian proposal
#    distribution for the Metropolis-Hastings algorithm to search
#    parameter space.
# 4. numIterations: The number of iterations to run the
#    Metropolis-Hastings algorithm for.
# The function returns a vector of samples of theta based on the accepted
# values from the Metropolis-Hastings algorithm.

mcmcMH <- function(posterior, initTheta, proposalSD, numIterations) {
  
  # Evaluate the function "posterior" at "initTheta", and assign to a
  # variable called posteriorThetaCurrent.
  # Making it -1 since this function maximizes values
  
  posteriorThetaCurrent <- -1*logLik_multiCounty(par = initTheta,
                                                 data = css_filter, 
                                                 model = SIR_weibull,
                                                 nCounty = nCounty,
                                                 regionMatrix = regionMatrix_simple)
  
  # Initialize variables to store the current value of theta, the
  # vector of sample values, and the number of accepted proposals.
  thetaCurrent <- initTheta
  samples <- initTheta
  accepted <- 0
  
  # Run the MCMC algorithm for numIterations interations.
  for (i in 1:numIterations) {
    
    # Draw a new theta from a Gaussian proposal distribution and
    # assign this to a variable called thetaProposed.
    thetaProposed <- rnorm(n = length(thetaCurrent),
                           mean = thetaCurrent, 
                           sd = proposalSD)
    
    # Assign names to the thetaProposed vector.
    names(thetaProposed) <- names(thetaCurrent)
    
    # Evaluate the log) posterior function at the proposed theta
    # value and assign to a variable called 
    # posteriorThetaProposed.
    posteriorThetaProposed <- -1*logLik_multiCounty(par = thetaProposed,
                                                    data = css_filter, 
                                                    model = SIR_weibull,
                                                    nCounty = nCounty,
                                                    regionMatrix = regionMatrix_simple)
    
    # Compute the Metropolis-Hastings (log) acceptance
    # probability and assign to a variable called
    # logAcceptance.
    logAcceptance <- posteriorThetaProposed - posteriorThetaCurrent
    
    # Draw a random number uniformly-distributed between 0 and 1
    # using "runif" and assign to a variable called randNum.
    randNum <- runif(n = 1, min = 0, max = 1)
    
    # Use the random number and the acceptance probability to 
    # determine if thetaProposed will be accepted.
    if (randNum < exp(logAcceptance)) {
      
      # If accepted, change the current value of theta to the
      # proposed value of theta.
      thetaCurrent <- thetaProposed
      
      # And update the current value of the posterior 
      # function.
      posteriorThetaCurrent <- posteriorThetaProposed
      
      # And update number of accepted proposals.
      accepted <- accepted + 1
    }
    
    # Add the current theta to the vector of samples.
    samples <- c(samples, thetaCurrent)
    
    # Print the current state of chain and acceptance rate.
    cat("iteration:", i, "chain:", thetaCurrent,
        "acceptance rate:", accepted / i, "\n")
  }
  return(samples)
}

#### FUNCTION 5 and 6: purpose: generate values for the parameters of biggest interest
##  Once you have the fit parameters, estimate FOI, Immunity (true + observed)

## Function 5: estimate FOI

estimateFOIs <- function(pars_fitted, # vector of fitted parameters (from MCMC or optim)
                          nCounty, # number of counties or regions
                          regionMatrix){ # matrix for regions
  
  # initialize storage vector
  FOI_weib <- c()
  
  for (i in 1:nCounty){
    
    # Formula for the FOI for ages 0-65 years
    FOI_weib_i <- as.vector(regionMatrix[i,] %*% pars_fitted[7:19]) *
      dweibull(0:65, # ages of interest
               shape = pars_fitted[4], pars_fitted[5], # solved scale and shape
               log = F)
  
    FOI_weib <- c(FOI_weib, FOI_weib_i)
    
  }
  
  return(FOI_weib)
  
}

## Function 6: Estimate I_o and I_u

estimateImmunity <- function(pars_fitted, # vector of fitted parameters (from MCMC or optim)
                             nCounty, # number of counties or regions
                             regionMatrix){ # regionMatrix
  
  x0=c(100, 0, 0) # starting conditions - 100 susceptible people (at age 0)
  times=seq(0,65,1) # Ages, 0-65 years
  
  # initialize dataframe with the results
  out_df <- 
    data.frame(cbind(as.numeric(), as.numeric(), as.numeric(), as.numeric()))
  
  # do each county at a time
  for (i in 1:nCounty){
    
    regionMatrix_i <- regionMatrix[i,]
    
    out_i <- ode(y = c(100,0,0), # initial conditions - everyone born immune
        seq(0,65,1), # Age of the person  to 65 years
        func=SIR_weibull, # model we are using specified as the input
        parms=pars_fitted, regionMatrix_i = regionMatrix_i, # other input into the model
        method='ode45')

    out_df <- rbind(out_df, out_i)
    
  }
  
  colnames(out_df) <- c("time", "S", "I_o", "I_u")
  
  return(out_df)
  
}

