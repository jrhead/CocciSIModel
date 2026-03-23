########################################################################
##### FINAL ANALYSIS SCRIPT FOR ESTIMATING IMMUNITY FROM CDCR DATA #####
##### CREATED BY: JENNIFER HEAD                                    #####
##### LAST UPDATED: May 28, 2025                                   #####
########################################################################


##### 1. SETUP #####

### 1.1 LOAD PACKAGES ####

package_list <-c("deSolve", "coda", "tidycensus", 
                 "tidyverse", "matrixStats", "tigris", "sf", "cowplot")

if (!require("pacman")) install.packages("pacman")
pacman::p_load(package_list, character.only=TRUE)

#### 1.2 LOAD DATA ###

## NOTE: Data cannot be shared
#css <- read.csv("CDCRdataset.csv")

## NOTE: Data used for analysis was set up as follows:
#   Age (numeric, 18-65)
#   TestResult (skin test result, 0 or 1)
#   MostRecentCounty (most recent region of residence; 13 regions or counties)
#   CocciBeforeTest (known, prior cocci diagnosis, 0 or 1)

nCounty <- length(unique(css$MostRecentCounty))
counties <- sort(unique(css$MostRecentCounty))

# Create an identity matrix for regions for matrix multiplication
# Used in the formula for FOI
regionMatrix_simple <- diag(nCounty)

# extract number of counties/regions and county/region names
nCounty <- length(unique(css$MostRecentCounty))
counties <- sort(unique(css$MostRecentCounty))

### 1.3 LOAD HELPER FUNCTIONS ###
source("ImmunityODE_HelperFunctions_Final_pub.R")

#### 2. SOLVE FOR PARAMETER VALUES USING MCMC ####

## NOTE: see helper functions for the ODE model, likelihood function, MCMC algorithm

### 2.1 Examine quickly using optim function ###

## initial set of parameters:
initTheta <- c(4.8,73.8,0.2,2.44,56.3,98, # r, Se0, Se1, shape, scale (constant per each region), Sp
               c(0.231, 0.463, 0.305, 0.903, 3.30, 1.85, 0.83,
                 0.238, 0.423, 0.303, 0.362, 0.221,1.57)) # beta0 - specific to region
optim_weib_multi <- initTheta

# optim function to optimize starting conditions
results_weib_multi = optim(par = initTheta, 
                           data = css, 
                           nCounty = nCounty,
                           regionMatrix = regionMatrix_simple,
                           model = SIR_weibull, 
                           fn = logLik_multiCounty)

## Extract FOI and fitted estimates, view
optim_weib_multi <- results_weib_multi$par

## Code for jittering the starting conditions by + or - 10%
set.seed(123)
dir <- sample(c(-1, 1), size = 19, replace = T)
## These will be used if want to vary the starting conditions
optim_weib_multi_iter1 <- optim_weib_multi + dir*0.1*optim_weib_multi #condition 1
optim_weib_multi_iter2 <- optim_weib_multi - dir*0.1*optim_weib_multi #condition 1


### 2.2 Solve using MCMC ###

# 2.2a. Running the MCMC algorithm
mcmcTrace <- mcmcMH(initTheta = optim_weib_multi_iter1, # initial parameter guess derived from optim
                    proposalSD = pmax(0.001,optim_weib_multi_iter/500), # standard deviations  
                    # parameters for Gaussian proposal distribution
                    numIterations = 1000000) # number of iterations

save(mcmcTrace, file = "mcmcTrace_iter.RData")

# 2.2b. Use the package "coda" to convert the trace into this format:
trace <- matrix(mcmcTrace, ncol = 19, byrow = T)
trace <- mcmc(trace)

# 2.2c. Remove the first 150,000 iterations to allow for burn-in:
traceBurn <- trace[-(1:150000),]
traceBurn <- mcmc(traceBurn)

# Diagnostics: Visualize
x11()
plot(traceBurn)
summary(traceBurn)

# Diagnostics: Check for autocorrelation:
autocorr.plot(traceBurn)

# 2.2d. Subsamping to account for autocorrelation:
subsample <- 1000
traceBurnAndThin <- c()
for (i in 1:19){
  traceBurn_i <- traceBurn[,i]
  traceBurnAndThin_i <- traceBurn_i[seq(1,length(traceBurn_i),subsample)]
  traceBurnAndThin <- cbind(traceBurnAndThin, traceBurnAndThin_i)
}

traceBurnAndThin <- mcmc(traceBurnAndThin)
colnames(traceBurnAndThin) <- c("r", "Se18", "Theta", "Alpha (Shape)", "Beta (Scale)",
                                "Sp",
                                "delta_BayArea", "delta_CentralCoast", "delta_EasternCA",
                                "delta_Fresno", "delta_Kern", "delta_Kings",
                                "delta_Madera", "delta_NorthernCA", "delta_N.SanJoaquinValley",
                                "delta_SouthernCoast", "delta_SouthernInland", "delta_SacramentoValley",
                                "delta_Tulare")
# Diagnostics: Visualize
x11()
plot(traceBurnAndThin)
summary(traceBurnAndThin) 

# Diagnostics: Check for autocorrelation:
autocorr.plot(traceBurnAndThin)

# 2.2e. Extract MCMC parameter estimates 

# mean and sd
pars_chosen_mean <- summary(traceBurnAndThin)[[1]][,1]
pars_chosen_sd <- summary(traceBurnAndThin)[[1]][,2]

# median and 95% PI
pars_chosen_50 <- summary(traceBurnAndThin)[[2]][,3]
pars_chosen_uci <- summary(traceBurnAndThin)[[2]][,5]
pars_chosen_lci <- summary(traceBurnAndThin)[[2]][,1]

#### 3. USING FITTED PARAMETERS, ESTIMATE FOI, IMMUNITY (TRUE AND OBSERVED) ####

### 3.1 SINGLE FIT FOR MEAN PARAMETERS ###

# 3.1a. Using helper functions, get the FOI by age by county
FOIs <- estimateFOIs(pars_fitted = pars_chosen_mean,
                     nCounty = nCounty,
                     regionMatrix = regionMatrix_simple)

# 3.1b. Using helper functions, get I_o and I_u by age and county
Immune <- estimateImmunity(pars_fitted = pars_chosen_mean,
                           nCounty = nCounty,
                           regionMatrix = regionMatrix_simple)

# 3.1c Put all values together into a single dataframe

# get the county names, repeat for all ages
county_vect <- rep(counties[1],length(0:65))
for (i in 2:nCounty){
  county_vect <- c(county_vect, rep(counties[i], length(0:65)))
}

# Need an aggregated df for the sake of plotting
temp_df <- css %>% 
  filter(!is.na(TestResult) & # No missing test results
           !is.na(Age) & Age >= 18 & Age <= 64) %>% # Ages 18-64
  # summarize by age and region the # of tests administered and # positive
  group_by(Age, Region) %>%
  summarise(TestResult_pos = sum(TestResult),
            n = n(),
            .groups = "drop") %>% 
  # select variables of interest
  dplyr::select(Age, n, TestResult_pos, Region) %>%
  subset(Region %in% c("Bay Area", "Central Coast", "Southern Inland",
                       "Southern Coast", "Eastern California", 
                       "Southern Sacramento Valley",
                       "Northern California", 
                       "Northern San Joaquin Valley",
                       "Kern County", "Kings County", "Tulare County", 
                       "Madera County", "Fresno County"
  )) %>%
  arrange(Region) # put in alphabetical order

# Rename Region variable 
colnames(temp_df)[4] <- "MostRecentCounty"
# Examine number of observations by County/Region - all have 47 obs
table(temp_df$MostRecentCounty) 

# expand into county and age dataframe for purposes of adding this info back in
grid2 <- expand.grid(Age = 0:65, 
                     MostRecentCounty = unique(temp_df$MostRecentCounty)) %>%
  arrange(MostRecentCounty)

# Combine to get Age and County info in there, rename variables
solved_mean <- data.frame(grid2, FOIs, Immune)
colnames(solved_mean)[3:7] <- c("FOI", "time", "S", "I_o", "I_u")
solved_mean <- solved_mean %>% mutate(I_t = I_o + I_u) # create variable for true immunity

# Combine with observed dataset
solved_mean <- left_join(solved_mean, temp_df, by = c("Age", "MostRecentCounty"))

### 3.2 LOOP THROUGH TO GET 95% CI's ON FOI, Immune predictions ###

# decide number of simulations to do
nsims <- 1000 # number of draws
nparms <- length(pars_chosen_mean) # number of parameters estimated

# Initialize storage vectors for parameters of interest
FOI <- I_o <- I_t <- c()

# Compute values for FOI and immunity for each parameter draw
for(i in 1:nsims){
  
  # sample parameters from the MCMC trace
  pars_sampled <- apply(traceBurnAndThin, 2, sample, size = 1)
  
  # call functions for estimating FOI and immunity
  FOI_i <- estimateFOIs(pars_sampled, nCounty, regionMatrix_simple)
  
  I <- estimateImmunity(pars_sampled, nCounty, regionMatrix_simple)
  
  # bind each simulation output together
  FOI <- cbind(FOI, FOI_i)
  I_o <- cbind(I_o, I$I_o)
  I_t <- cbind(I_t, I$I_o + I$I_u)
  
}

# Calculate the 95% CI's using matrixStats package

# observed immunity
I_o_50  <- rowQuantiles(I_o, probs = c(.50))
I_o_lci <- rowQuantiles(I_o, probs = c(.025))
I_o_uci <- rowQuantiles(I_o, probs = c(.975))

# true immunity
I_t_50  <- rowQuantiles(I_t, probs = c(.50))
I_t_lci <- rowQuantiles(I_t, probs = c(.025))
I_t_uci <- rowQuantiles(I_t, probs = c(.975))

# FOI
FOI_50  <- rowQuantiles(FOI, probs = c(.50))
FOI_lci <- rowQuantiles(FOI, probs = c(.025))
FOI_uci <- rowQuantiles(FOI, probs = c(.975))

# Combine into one dataframe
solved_CIs <- data.frame(grid2, # from above, age and county
                         I_o_50, I_o_lci, I_o_uci,
                         I_t_50, I_t_lci, I_t_uci,
                         FOI_50, FOI_lci, FOI_uci)

solved_mean_CIs <- left_join(solved_mean, solved_CIs, 
                             by = c("Age", "MostRecentCounty"))

# option to have an intermediate save of data
#write.csv(solved_mean_CIs, "SolvedModels__MCMC.csv")

#### 4. MAKE PLOTS TO VISUALIZE RESULTS ####

### 4.1 PLOT OF OBSERVED IMMUNITY VS. DATA

# order the counties from high to low immunity
solved_mean_CIs <- solved_mean_CIs %>%
  mutate(MostRecentCounty = fct_reorder(MostRecentCounty, I_o, .fun = "max"),
         Region = ifelse(str_detect(MostRecentCounty, "County"), "Southern SJV", MostRecentCounty))

# with CIs
ggplot(solved_mean_CIs) +
  facet_wrap(~MostRecentCounty, scales = "free_y") +
  geom_line(aes(x = Age, y = I_o_50)) +
  geom_point(aes(x = Age, y = TestResult_pos/n*100), alpha = 0.3) +
  geom_ribbon(aes(x = Age, ymin = I_o_lci, ymax = I_o_uci, group = MostRecentCounty), alpha = 0.2) +
  theme_bw() +
  ylab("Observed Immunity (%)") +
  theme(text = element_text(size = 18))

ggsave("MCMC fit to observed data.jpg",
       width = 13, height = 10, dpi = 300)

### 4.2 PLOTS OF OBSERVED AND TRUE IMMUNITY VS. DATA

# with CIs
ggplot(solved_mean_CIs) +
  geom_line(aes(x = Age, y = I_o, color = Region), linewidth = 1) +
  geom_ribbon(aes(x = Age, ymin = I_o_lci, ymax = I_o_uci, fill = Region), alpha = 0.4) +
  geom_point(aes(x = Age, y = TestResult_pos/n*100, color = Region), alpha = 0.75) +
  geom_line(aes(x = Age, y = I_o + I_u, color = Region), linetype = "dashed", linewidth = 1) + 
  geom_ribbon(aes(x = Age, ymin = I_t_lci, ymax = I_t_uci, fill = Region), alpha = 0.4) +
  theme_bw() +
  facet_wrap(~MostRecentCounty, ncol = 5) +
  ylab("Observed Immunity (%)") +
  scale_color_manual( 
    values = c("tan2", "darkcyan","seagreen", "hotpink3","lightpink3",
               "darkolivegreen3","burlywood3","salmon2","cadetblue3")) +
  scale_fill_manual( 
    values = c("tan2", "darkcyan","seagreen", "hotpink3","lightpink3",
               "darkolivegreen3","burlywood3","salmon2","cadetblue3")) +
  guides(color = FALSE, fill = FALSE) +
  theme(text = element_text(size = 20))

ggsave("MCMC fit to observed data and truth.jpg",
       width = 16, height = 12, dpi = 600)

### 4.3 PLOT OF FOI's BY AGE & COUNTY

# reorder by max FOI
solved_mean_CIs <- solved_mean_CIs %>%
  mutate(MostRecentCounty = fct_reorder(MostRecentCounty, FOI, .fun = "max"))

# with CIs
ggplot(solved_mean_CIs) +
  geom_line(aes(x = Age, y = FOI*100, 
                color = MostRecentCounty)) +
  geom_ribbon(aes(x = Age, ymin = FOI_lci*100, ymax = FOI_uci*100, 
                  fill = MostRecentCounty), alpha = 0.2) +
  theme_bw() +
  ylab("Force of Infection per 100") +
  labs(color = "Region/County", fill = "Region/County") +
  scale_color_manual(values = c("tan2", "darkcyan","seagreen", "hotpink3","lightpink3",
                                "darkolivegreen3","burlywood3","salmon","mediumpurple4",
                                "mediumpurple", "steelblue4", "steelblue2", "red4")) + 
  scale_fill_manual(values = c("tan2", "darkcyan","seagreen", "hotpink3","lightpink3",
                               "darkolivegreen3","burlywood3","salmon","mediumpurple4",
                               "mediumpurple", "steelblue4", "steelblue2", "red4")) +
  theme(text = element_text(size = 20)) +
  guides(color = guide_legend(reverse = T), fill = guide_legend(reverse = T))

ggsave("MCMC fit FOI with CIs.jpg",
       width = 12, height = 7, dpi = 600)

### 4.4 COMPUTE AND PLOT MEAN FOI BY COUNTY

## Since this is by county, and FOI varies by age, we need the age distribution by the counties.
## We will use 2020 census data to weight

# Download the data and link it to its definitions
v17 <- load_variables(2020, "acs5", cache = TRUE)
ageCal <- get_acs(geography = "county",
                  state = "CA", 
                  table = "B01001",
                  cache = T)
ageCal <- left_join(ageCal, v17, by = c("variable" = "name"))

# extract an age from the variable description
numbers <- gregexpr("[0-9]+", ageCal$label)
numbers2 <- regmatches(ageCal$label, numbers)

ageCal$result <- NA #initialize
for (i in 1:length(numbers)){
  ageCal$result[i] <- as.numeric(as.character(numbers2[[i]][1]))
}
ageCal$result[str_detect(ageCal$label, "Under 5")] <- 2

# subset to just the adult males
ageCal$Sex <- NA #initialize
ageCal$Sex[str_detect(ageCal$label, "Male")] <- "M"
ageCalAM <- ageCal %>% subset(Sex == "M" & result >= 18)

# make a region column to match that in full dataframe of results
ageCalAM$County <- gsub(", California", "", ageCalAM$NAME)
ageCalAM <- assign_regions(ageCalAM, "County")

# Merge the full dataset with the census data
ageCalMerge <- left_join(ageCalAM, solved_mean_CIs, by = c("result" = "Age", "Region" = "MostRecentCounty"))

# compute weighted means for the various values
aggregateVals.wtd <- ageCalMerge %>% group_by(Region) %>%
  summarize(FOI = weighted.mean(FOI, estimate, na.rm = T),
            FOI_lci = weighted.mean(FOI_lci, estimate, na.rm = T),
            FOI_uci = weighted.mean(FOI_uci, estimate, na.rm = T),
            I_t = weighted.mean(I_t, estimate, na.rm = T),
            I_t_lci = weighted.mean(I_t_lci, estimate, na.rm = T),
            I_t_uci = weighted.mean(I_t_uci, estimate, na.rm = T))

## Generate plot
a <- aggregateVals.wtd %>% 
  mutate(MostRecentCounty = fct_reorder(Region, FOI),
         Region = ifelse(str_detect(Region, "County"), "Southern SJV", Region)) %>%
  ggplot(aes(x = FOI*1000, y = MostRecentCounty, color = Region)) +
  geom_point(size = 2) +
  geom_errorbar(aes(xmin = FOI_lci*1000, xmax = FOI_uci*1000, color = Region), width = 0.5) +
  geom_vline(aes(xintercept = 0), linetype = "dashed") +
  xlab("Mean FOI (infections per 1000 susceptible adult males)") +
  theme_bw() +
  theme(text = element_text(size = 15)) +
  ylab("") +
  scale_color_manual( 
    values = c("tan2", "darkcyan","seagreen", "hotpink3","lightpink3",
               "darkolivegreen3","burlywood3","salmon2","cadetblue3")) +
  guides(color = FALSE) 
a

# add to it the FOI shape plot for Kern
b <- ggplot(solved_mean_CIs %>% subset(MostRecentCounty == "Kern County")) +
  geom_line(aes(x = Age, y = FOI*1000), color = "cadetblue3") +
  geom_ribbon(aes(x = Age, ymin = FOI_lci*1000, ymax = FOI_uci*1000), 
              fill = "cadetblue3", alpha = 0.2) +
  theme_bw() + theme(text = element_text(size = 15)) + 
  ylab("Force of Infection per 1000") + xlim(c(5, 65))
b

ggdraw() + 
  draw_plot(a, x = 0, y = 0, width = 0.67, height = .95) +
  draw_plot(b, x = 0.7, y = 0, width = 0.3, height = .95) +
  draw_plot_label(c("A.","B."), x = c(0,0.68), y = c(1,1))

ggsave("MCMC fit mean FOI and Kern FOI shape.jpg",
       width = 10.5, height = 4, dpi = 600)

### 4.5 COMPUTE AND PLOT PREVALENCE OF IMMUNITY BY COUNTRY

## Generate plot form the population weighted data
aggregateVals.wtd %>% 
  mutate(MostRecentCounty = fct_reorder(Region, FOI),
         Region = ifelse(str_detect(Region, "County"), "Southern SJV", Region)) %>%
  ggplot(aes(x = I_t, y = MostRecentCounty, color = Region)) +
  geom_point(size = 2) +
  geom_errorbar(aes(xmin = I_t_lci, xmax = I_t_uci, color = Region), width = 0.5) +
  geom_vline(aes(xintercept = 0), linetype = "dashed") +
  xlab("Estimated prevalence of prior infection (%) among adult males (18-65 years)") +
  theme_bw() +
  theme(text = element_text(size = 15)) +
  ylab("") +
  scale_color_manual( 
    values = c("tan2", "darkcyan","seagreen", "hotpink3","lightpink3",
               "darkolivegreen3","burlywood3","salmon2","cadetblue3")) +
  guides(color = FALSE) +
  ggtitle("Prevalence of prior infection among adult males, 18-65 years")

## Generate a map

# download CA shapefile
CA_tr <- counties(state = "CA")

# Function to assign regions
CA_tr <- assign_regions(data = CA_tr, county_var = "NAMELSAD")

CA_tr <- left_join(CA_tr, aggregateVals.wtd, by = c("Region"))

# Create Map with continuous color scale
# Dissolve by region
CA_re <- CA_tr %>%
  group_by(Region) %>%
  summarize(geometry = st_union(geometry)) %>% # Use st_union to dissolve
  st_as_sf() # Convert back to sf object

ggplot() +
  geom_sf(data = CA_tr, aes(fill = I_t), color = "white") +
  geom_sf(data = CA_re, mapping = aes(), color = "black", fill = NA) +
  theme_void() +
  scale_fill_distiller(name = "Immunity (%) \namong adult males", palette = "PuBu", direction = 1)

# Create map with color breaks
CA_tr$ImmunityCut <- cut(CA_tr$I_t, breaks = c(5,10,30,50,70))

c <- ggplot(CA_tr) +
  geom_sf(aes(fill = ImmunityCut), color = "white") +
  geom_sf(data = CA_re, mapping = aes(), color = "black", fill = NA) +
  theme_void() +
  scale_fill_manual(name = "Estimated prevalence of \nprior infection (%) \namong adult males",
                    values = c("#bdd7e7", "#64a6d7", "#08519c", "midnightblue"),
                    labels = c("5.1 - 10", "10.1 - 30", "30.1 - 50", "50.1 - 70.0")) +
  theme(text = element_text(size = 15))

ggsave("MCMC fit immunity map.jpg",
       width = 7, height = 7, dpi = 600)

## Make a plot for historical values

CA_tr$Historical <- "1"                 
CA_tr$Historical[CA_tr$Region == "Kern County"] <- "5"
CA_tr$Historical[CA_tr$Region == "Kings County"] <- "4"
CA_tr$Historical[CA_tr$Region == "Tulare County"] <- "4"
CA_tr$Historical[CA_tr$Region == "Fresno County"] <- "3"
CA_tr$Historical[CA_tr$Region == "Madera County"] <- "3"
CA_tr$Historical[CA_tr$Region %in% c("Southern Inland", "Southern Coast",
                                     "Central Coast")] <- "2"
CA_tr$Historical[CA_tr$NAME %in% c("San Benito", "Inyo", "Mono", 
                                   "Tuolumne", "Mariposa", "Amador", "Alpine",
                                   "Calaveras")] <- "2"

d <- ggplot(CA_tr) +
  geom_sf(aes(fill = Historical), color = "white") +
  geom_sf(data = CA_re, mapping = aes(), color = "black", fill = NA) +
  theme_void() +
  scale_fill_manual(name = "Historical prevalence of \nprior infection (%) \namong adults",
                    values = c("#feedde", "#fdbe85", "#fd8d3c", "#e6550d", "#a63603"),
                    labels = c("1 - 5", "5.1 - 10", "10.1 - 30", "30.1 - 50", "50.1 - 70")) +
  theme(text = element_text(size = 15))
d

ggdraw() + 
  draw_plot(c, x = 0, y = 0, width = 0.49, height = 1) +
  draw_plot(d, x = 0.51, y = 0, width = 0.49, height = 1) +
  draw_plot_label(c("A.","B."), x = c(0,0.5), y = c(.95,.95))

ggsave("MCMC fit immunity map.jpg",
       width = 7*2, height = 7, dpi = 600)


### 4.5 COMPUTE EXPECTED TEST SENSITIVITY IN THIS POPULATION

CSS_merge <- left_join(css, solved_mean_CIs, 
                       by = c(c("Age" = "Age"), c("Region" = "MostRecentCounty"))) %>%
  subset(Age >= 18 & Age < 64 & !is.na(I_t))

CSS_merge$I_t_sd <- (CSS_merge$I_t_uci - CSS_merge$I_t_lci)/(1.96*2)
CSS_merge$I_o_sd <- (CSS_merge$I_o_uci - CSS_merge$I_o_lci)/(1.96*2)

res <- rep(NA, 1000)
for (i in 1:1000){
  CSS_merge$I_t_sim <- CSS_merge$I_o_sim <- CSS_merge$I_t_draw <- CSS_merge$I_o_draw <- NA
  
  CSS_merge$I_t_draw <- rnorm(nrow(CSS_merge), mean = CSS_merge$I_t, sd = CSS_merge$I_t_sd)
  CSS_merge$I_o_draw <- rnorm(nrow(CSS_merge), mean = CSS_merge$I_o, sd = CSS_merge$I_o_sd)
  
  CSS_merge$I_t_sim <- rbinom(nrow(CSS_merge), 1, prob = CSS_merge$I_t_draw/100)
  
  CSS_merge$I_o_sim[CSS_merge$I_t_sim == 1 & !is.na(CSS_merge$I_t_sim)] <-  rbinom(sum(CSS_merge$I_t_sim == 1, na.rm = T), 1, 
                                                                                   prob = CSS_merge$I_o_draw[CSS_merge$I_t_sim == 1]/CSS_merge$I_t_draw[CSS_merge$I_t_sim == 1])
  
  res[i] <- sum(CSS_merge[CSS_merge$I_t_sim == 1,]$I_o_sim, na.rm = T) / sum(CSS_merge$I_t_sim == 1, na.rm = T)
}

mean(res, na.rm = T)
quantile(res, probs = c(0.025, 0.975), na.rm = T)

### 4.6 EXTRACT TABLE FOR EASIER MS EDITING

aggregateVals.wtd <- aggregateVals.wtd %>% 
  mutate(I_comp = paste0(round(I_t,1), " (", round(I_t_lci,1), ", ", round(I_t_uci,1), ")"),
         FOI_comp = paste0(round(FOI*1000,1), " (", round(FOI_lci*1000,1), ", ", round(FOI_uci*1000,1), ")"))

solved_mean_CIs_18 <- solved_mean_CIs %>% 
  subset(Age == 18) %>%
  mutate(I_comp = paste0(round(I_t,1), " (", round(I_t_lci,1), ", ", round(I_t_uci,1), ")"),
         FOI_comp = paste0(round(FOI*1000,1), " (", round(FOI_lci*1000,1), ", ", round(FOI_uci*1000,1), ")"))

solved_mean_CIs_43 <- solved_mean_CIs %>% 
  subset(Age == 43) %>%
  mutate(I_comp = paste0(round(I_t,1), " (", round(I_t_lci,1), ", ", round(I_t_uci,1), ")"),
         FOI_comp = paste0(round(FOI*1000,1), " (", round(FOI_lci*1000,1), ", ", round(FOI_uci*1000,1), ")"))

solved_mean_CIs_65 <- solved_mean_CIs %>% 
  subset(Age == 65) %>%
  mutate(I_comp = paste0(round(I_t,1), " (", round(I_t_lci,1), ", ", round(I_t_uci,1), ")"),
         FOI_comp = paste0(round(FOI*1000,1), " (", round(FOI_lci*1000,1), ", ", round(FOI_uci*1000,1), ")"))


