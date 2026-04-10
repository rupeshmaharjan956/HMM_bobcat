#This R code is created to cleanup loktek data collected for 10 bobcats in periphery of Highway 77. The datasets has fix rate of 30 min but one of the collar has inconsistent fix rate. 
# This code also cleans up data that were taken between sunrise and sunset(daytime)because those collars were programmed to upload GPS points within every 30 minute interval from 6PM to 6AM
##adding library
library(dplyr)
library(lubridate) # convert date and time (charcter to datetime)

##adding csv file
setwd("C:/Users/KURM2328/OneDrive - Texas A&M University - Kingsville/Kingsville/Academic/Fall2025/Special project/Submission/Ecology_and_Evolution_revised/Data")
data <- read.csv("3.loteK_bobcat_2025_dist-water-ProcessCSV.csv")

##Convert timestamps to POSIX 
data_fixDate <- data %>%
  mutate(DateTime = mdy_hm(DateTime)) %>%
  arrange(ID, DateTime)

str(data_fixDate)
#Detecting timegaps
data_fixDate_diff <- data_fixDate %>%
  group_by(ID) %>%
  mutate(dt = difftime(DateTime, lag(DateTime), units = "mins"))

###We want data between 18:00 to 6:00 beacuse all the collar data are programmed to take data within those period except for single point during day time.
##subsetting only the data between 6 PM t 6 AM
#adding new column with Night and Day information
data_daynight <- data_fixDate_diff %>%
  mutate(Night = ifelse(hour(DateTime) >=18 | hour(DateTime)<6, "Night", "Day"))

#checking if there is any NA values
any(is.na(data_daynight$DateTime))

#subsetting only nights because there is just single day point in each day in the dataset
data_night <- data_daynight %>%
  filter(Night =="Night")

count(data_night)

# #filtering the data with time difference of 60 min
# str(data_night)
# data_night_60 <- data_night %>%
#   filter(dt== 60)
# #View(data_night_60) 
# 
# ##qunatifying how rate 60 min steps are
# ##computing the proportion of 60 min steps per ID
# prop_60_by_ID <- data_night_60 %>%
#   count(ID, name = "n60") %>%
#   right_join(count(data_night), by = "ID") %>%
#   mutate(
#     n60 = ifelse(is.na(n60), 0L, n60),
#     prop60 = n60 / n
#   )
# 
# prop_60_by_ID
# # write.csv(prop_60_by_ID,
# #           file = "summary_prop60min.csv",
# #           row.names = FALSE)
# total_60 <- nrow(data_night_60)
# total_all <- nrow(data_night)
# total_60 / total_all

##importing 
##creating a brust column between 1 hour

data_brust_hr <- data_night %>%
  arrange(DateTime) %>%
  group_by(ID) %>%
  mutate(
    gap = as.numeric(dt, units = "mins"), # convert dt to minutes
    new_burst = gap > 30 | is.na(gap), #start a new burst when gap >60 min
    burst_num = cumsum(new_burst),  # cumulative burst counter
    burst = paste0(OID, "_", ID, "_", burst_num) #final burst name
  ) %>%
  ungroup()

unique(data_brust_hr$ID)

##############################moving to compute step length and step angle per burst############################
library(geosphere)

#create a data frame which arrange and group the data y ID and Burst
data_length_angle <- data_brust_hr %>%
  arrange(ID, burst, DateTime) %>%
  group_by(ID, burst)
data_length_angle

##crate a steplenght and stepangle using burst_num because it has group number for each burst and we need this 
data_group_lenAng <- data_length_angle %>%
  arrange(ID, burst_num, DateTime) %>%
  group_by(ID, burst_num) %>%
  mutate(
    step_length = sqrt((UTM_14N_X - lag(UTM_14N_X))^2 +# lag(x) = the value from the previous row in the group
                         (UTM_14N_Y - lag(UTM_14N_Y))^2),
    
    bearing = atan2(UTM_14N_Y - lag(UTM_14N_Y),
                    UTM_14N_X - lag(UTM_14N_X)),
    
    turning_angle = atan2(
      sin(bearing - lag(bearing)),
      cos(bearing - lag(bearing))
    )
  ) %>%
  ungroup()
#View(data_group_lenAng)

##############################Preparing data before fitting any model############################
library(momentuHMM)  # or moveHMM, but be consistent

###using prepData function to prepare the initial data for HMM
data_lenAng_UTM <- momentuHMM::prepData(
  data       = as.data.frame(data_group_lenAng),  # drop tibble class, just in case
  covNames = "Distance",
  type       = "UTM",
  coordNames = c("UTM_14N_X", "UTM_14N_Y")
)
plot(data_lenAng_UTM)


#data_lenAng_UTM

#unique(data_lenAng_UTM$ID)
##dataframe that would only should individual and its sex type
data_lenAng_UTM_group <- data_lenAng_UTM %>%
  group_by(ID, Sex)
summarise(data_lenAng_UTM_group )

# Addding distance to road covariate but before that distance has to be scaled to bring all continous data into similiar range with other covariates
data_lenAng_UTM$dist_road_scaled <- scale(data_lenAng_UTM$Distance)

#plot time series and distribution of step lengths
library(ggplot2)
ggplot(data_group_lenAng, aes(step_length))+
  geom_histogram(binwidth =0.5) +
  theme_bw()

ggplot(data_group_lenAng, aes(DateTime, step_length)) +
  geom_line() +
  theme_bw() +
  facet_wrap(~ID, scales = "free_x")

#########################fitting the model #####################################
#distribution for observation process
dist = list(step = "gamma", angle="wrpcauchy")
###fitting model without covariate######################################################
#####fitting two state model###########################
##determining mean for state 2 behavior
qs2 <- quantile(data_lenAng_UTM$step_length, probs = c(0.30, 0.90), na.rm = TRUE)
q50_2 <- qs2[1]
q75_2 <- qs2[2]

# Standard deviation
sd1_2 <- q50_2 / 2
sd2_2 <- (q75_2*2) / 2

# zeromass: small, not 0 or 1
z1_2 <- 0.05
z2_2 <- 0.01

##deriving step parameters for HMM model
stepPar_2State <- c(
  q50_2,       # mean2 (state 1)
  q75_2 * 2,   # mean3 (state 2)
  sd1_2,       # sd1
  sd2_2,       # sd2
  z1_2,        # zeromass1
  z2_2         # zeromass2
)

###deriving step angle parameters
anglePar_2State <- c(
  3,0,0.6,   # state 1: more tortuous
  0.9    # state 2: more directional
)

###parameter object to insert in actual model sentence
Par0_2State <- list(step = stepPar_2State, angle = anglePar_2State)
stateNames <- c("resting", "foraging")

############fit model without distance to road as covariate or null model#################
m2 <- fitHMM(data = data_lenAng_UTM, nbStates = 2, dist = dist, Par0= Par0_2State,
             estAngleMean = list(angle=TRUE),  stateNames = stateNames,
             retryFits = 5)

table(viterbi(m2)) # it takes fitted HMM and returns the most likely sequence of hidden states the animal was in at each time step, given the model and the observed movement data
states_2 <- viterbi(m2)
m2
plot(m2, plotCI = TRUE)

plotStates(m2)


#######fitting three state model without covariate or null model#######################
#3 state, gamma with zero-mass:
#preparing step_length parameters for three state model
qs <- quantile(data_lenAng_UTM$step_length, 
               probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
qs
q25 <- qs[1]
q50 <- qs[2]
q75 <- qs[3]

# Rough standard deviation (you can make them a bit smaller than means)
sd1 <- q25 / 2
sd2 <- q50 / 2
sd3 <- (q75*2) / 2

# zeromass: small, not 0 or 1
z1 <- 0.05
z2 <- 0.02
z3 <- 0.01

stepPar3 <- c(
  q25,       # mean1 (state 1)
  q50,       # mean2 (state 2)
  q75 * 2,   # mean3 (state 3)
  sd1,       # sd1
  sd2,       # sd2
  sd3,       # sd3
  z1,        # zeromass1
  z2,        # zeromass2
  z3         # zeromass3
)

# Angle parameters (wrpcauchy: rho in (0,1) per state)
anglePar3 <- c(3,0,0,
               0.3,   # state 1: somewhat tortuous
               0.6,   # state 2: intermediate
               0.9    # state 3: very directed
)

Par0_3 <- list(step = stepPar3, angle = anglePar3)
length(stepPar3)  # should be 9
length(anglePar3) # should be 3

stateNames3 <- c("resting", "foraging", "exploratory")

m3 <- fitHMM(data = data_lenAng_UTM, nbStates = 3, dist = dist, Par0= Par0_3,
             estAngleMean = list(angle=TRUE), stateNames = stateNames3,
             retryFits = 5)

m3
print(m3$mle$step)
print(m3$mle$angle)
table(viterbi(m3))
states3 <- viterbi(m3)
states3
m3$mle$beta #### it tellthe coefficient for dist_road_scaled tells you whether being farther from the highway increases (+) or decreases (–) that transition probability.
exp(m3$mle$beta)  # multiplicative effect per 1 SD increase in distance

####checking which fits is better whenever we are running retryFits = 5##################
m3$mod$minimum   # negative log-likelihood (nlm)
AIC(m3)

# derive percentage of time spent in each state 
table(states)/nrow(data_lenAng_UTM)
plot(m3, plotCI = TRUE)

#install.packages("car")
library(car)
plotPR(m3, ncores = 5)

###comparing AIC
AIC(m2, m3)
m2$mle$step
m3$mle$step


mods_states <- list(
  m2        = m2,    # 2-state, ~1
  m3        = m3          # 3-state, ~1
)

mod_comp_states <- lapply(names(mods_states), function(nm) {
  m <- mods_states[[nm]]
  k  <- length(m$mod$estimate)
  ll <- -m$mod$minimum
  n  <- nrow(m$data)
  data.frame(
    Model  = nm,
    k      = k,
    logLik = ll,
    AIC    = 2*k - 2*ll,
    BIC    = log(n)*k - 2*ll
  )
}) |> do.call(rbind, args = _) |>
  dplyr::arrange(AIC) |>
  dplyr::mutate(
    dAIC = AIC - min(AIC),
    dBIC = BIC - min(BIC)
  )

mod_comp_states
#AIC and dAIC dBIC value of m3 (three state) is less than m2 (two state) so keeping 3 states and drop 2 state model from further covariate comparisons. 
########fitting three state model with distance to road as covariate######################
###adding distance as covariate

# 3 states, same Par0_3, but with covariate:
m3_road <- fitHMM(
  data         = data_lenAng_UTM,
  nbStates     = 3,
  dist         = dist,                   # list(step="gamma", angle="wrpcauchy")
  Par0         = Par0_3,
  formula      = ~ dist_road_scaled,     # <-- distance on transition probabilities
  estAngleMean = list(angle = TRUE),
  stateNames   = stateNames3,
  retryFits    = 5
)
print(m3_road)

# or more specifically:
m3_road$mle$beta

data_lenAng_UTM$state3 <- viterbi(m3_road)
data_lenAng_UTM
table(viterbi(m3_road))
plot(m3_road, plotCI = TRUE)


#### Probability of each behavioral state vs distance to highway 
# Range of scaled distance
dist_seq <- seq(
  min(data_lenAng_UTM$dist_road_scaled, na.rm = TRUE),
  max(data_lenAng_UTM$dist_road_scaled, na.rm = TRUE),
  length.out = 100
)
newdata <- data.frame(dist_road_scaled = dist_seq)
newdata
##########fitting three state model with sex as covariate
# Make sure Sex is factor:
data_lenAng_UTM$Sex <- factor(data_lenAng_UTM$Sex)

#Par0_3_sex_road <- list(step= stepPar3, angle= anglePar3_road_sex)
m3_sex <- fitHMM(
  data         = data_lenAng_UTM,
  nbStates     = 3,
  dist         = dist,
  Par0         = Par0_3 ,
  formula      = ~ Sex,  # main effects + interaction
  estAngleMean = list(angle = TRUE),
  stateNames   = stateNames3,
  retryFits    = 5
)
print(m3_sex)

# or more specifically:
m3_sex$mle$beta

data_lenAng_UTM$state3_sex <- viterbi(m3_sex)
data_lenAng_UTM
table(viterbi(m3_sex))
plot(m3_sex, plotCI = TRUE)

###Exporting data_lengAng_UTM 
#write.csv(data_lenAng_UTM, 
#         file ="Modelled_data.csv",
#        row.names = FALSE)

#########fitting three state model with distance to road and sex as additive model
###“Do males and females differ in baseline behavior and does road distance affect transitions, but in broadly the same way for both sexes?”
#####################using sex and distance as independent factor
m3_sex_road_ind <- fitHMM(
  data         = data_lenAng_UTM,
  nbStates     = 3,
  dist         = dist,
  Par0         = Par0_3 ,
  formula      = ~ Sex + dist_road_scaled,  # main effects + interaction
  estAngleMean = list(angle = TRUE),
  stateNames   = stateNames3,
  retryFits    = 5
)
print(m3_sex_road_ind)

# or more specifically:
m3_sex_road_ind$mle$beta

data_lenAng_UTM$m3_sex_road_ind <- viterbi(m3_sex_road_ind)
data_lenAng_UTM
table(viterbi(m3_sex_road_ind))
plot(m3_sex_road_ind, plotCI = TRUE)


#####################using sex and distance as interaction model
m3_sex_road <- fitHMM(
  data         = data_lenAng_UTM,
  nbStates     = 3,
  dist         = dist,
  Par0         = Par0_3 ,
  formula      = ~ Sex * dist_road_scaled,  # main effects + interaction
  estAngleMean = list(angle = TRUE),
  stateNames   = stateNames3,
  retryFits    = 5
)
print(m3_sex_road)

# or more specifically:
beta_m3_sex_road <- m3_sex_road$mle$beta
# write.csv(beta_m3_sex_road,
#        file= "beta_transition.csv",
#      row.names = FALSE)
beta_m3_sex_road


data_lenAng_UTM$m3_sex_road<- viterbi(m3_sex_road)
data_lenAng_UTM
table(viterbi(m3_sex_road))
plotAll <- plot(m3_sex_road, plotCI = TRUE)
###checking goodness of fit############
# For your best model:
pr <- pseudoRes(m3_sex_road)
str(pr)
names(pr)

qqnorm(pr$step, main = "QQ plot of step pseudo-residuals")
qqline(pr$step, col = "red")

#plot by state
states_qq <- viterbi(m3_sex_road)
par(mfrow = c(1,3))
for (k in 1:3) {
  qqnorm(pr$step[states == k],
         main = paste("Step pseudo-residuals, state", k))
  qqline(pr$step[states == k], col = "red")
}
par(mfrow = c(1,1))

##plot by angel residuals
qqnorm(pr$angle, main = "QQ plot of angle pseudo-residuals")
qqline(pr$angle, col = "red")


# 4. Save as high-resolution PNG
# ggsave(
#   filename = "goodness_of_fit.png",
#   plot     = qqplot1,
#   width    = 7,      # e.g., 7 in wide (adjust to journal column width)
#   height   = 5,      # e.g., 5 in tall
#   units    = "in",
#   dpi      = 600,
#   bg       = "white"
# )

###generating AIC and BIC values
states3comp <- list(
  m3    = m3,    # 3-state, null
  m3_road = m3_road, #3 state with distance to road
  m3_sex  = m3_sex,          # 3-state, with sex
  m3_sex_road_ind = m3_sex_road_ind, #3-state with sex and distance to road (additive)
  m3_sex_road = m3_sex_road #3-state with sex and distance to road interaction
)

states3_comparision <- lapply(names(states3comp), function(nm) {
  m <- states3comp[[nm]]
  k  <- length(m$mod$estimate)
  ll <- -m$mod$minimum
  n  <- nrow(m$data)
  data.frame(
    Model  = nm,
    k      = k,
    logLik = ll,
    AIC    = 2*k - 2*ll,
    BIC    = log(n)*k - 2*ll
  )
}) |> do.call(rbind, args = _) |>
  dplyr::arrange(AIC) |>
  dplyr::mutate(
    dAIC = AIC - min(AIC),
    dBIC = BIC - min(BIC)
  )

states3_comparision



# write.csv(states3_comparision,
#         file= "Model_comparision.csv",
#        row.names = FALSE)
#Compare AIC: if m3_sex_road has much lower AIC than m3_road, sex modifies the road effect.
#Look at interaction coefficients (e.g., SexM:dist_road_scaled): they tell you whether males’ transitions respond more or less to road distance than females’.
####Graph transition probabilities vs distane by sex and state
######################################################################################################
library(dplyr)
library(ggplot2)

# From your fitted model
beta <- m3_sex_road$mle$beta            # 4 x 6
step_par_mat <- m3_sex_road$mle$step    # matrix with 3 states as columns

nbStates <- ncol(step_par_mat)          # should be 3

# State names from step columns, or set manually if NULL
stateNames3 <- colnames(step_par_mat)
if (is.null(stateNames3)) {
  stateNames3 <- c("resting","foraging","exploratory")
}
stateNames3

get_Gamma <- function(Sex, dist_road_scaled) {
  SexM <- ifelse(Sex == "M", 1, 0)
  # covariate vector: Intercept, SexM, dist, SexM*dist
  x <- c(1, SexM, dist_road_scaled, SexM * dist_road_scaled)
  
  eta <- as.numeric(t(x) %*% beta)      # 6 values for off-diagonals
  
  # Check length
  if (length(eta) != nbStates * (nbStates - 1)) {
    stop("eta length mismatch: got ", length(eta),
         " but expected ", nbStates * (nbStates - 1))
  }
  
  Gamma <- matrix(0, nrow = nbStates, ncol = nbStates)
  
  k <- 1
  for (i in 1:nbStates) {
    logits <- numeric(nbStates)
    for (j in 1:nbStates) {
      if (i != j) {
        logits[j] <- eta[k]
        k <- k + 1
      }
    }
    probs <- exp(logits)
    probs <- probs / sum(probs)
    Gamma[i, ] <- probs
  }
  
  Gamma   # full 3×3 matrix of P(i→j)
}

Gamma_F_mean <- get_Gamma("F", mean(data_lenAng_UTM$dist_road_scaled, na.rm = TRUE))
Gamma_M_mean <- get_Gamma("M", mean(data_lenAng_UTM$dist_road_scaled, na.rm = TRUE))

Gamma_F_mean
Gamma_M_mean
rowSums(Gamma_F_mean)  # should be ~1
rowSums(Gamma_M_mean)


# Distance sequence (scaled units)
dist_seq <- seq(
  min(data_lenAng_UTM$dist_road_scaled, na.rm = TRUE),
  max(data_lenAng_UTM$dist_road_scaled, na.rm = TRUE),
  length.out = 50
)

res_list <- list()

for (Sex in c("F","M")) {
  for (d in dist_seq) {
    Gamma <- get_Gamma(Sex, d)
    for (i in 1:nbStates) {
      for (j in 1:nbStates) {
        res_list[[length(res_list) + 1]] <- data.frame(
          Sex  = Sex,
          dist = d,
          from = stateNames3[i],
          to   = stateNames3[j],
          P    = Gamma[i, j]
        )
      }
    }
  }
}

df_trans_all <- bind_rows(res_list)
df_trans_all
# write.csv(df_trans_all,
#           file = "df_transProb_allstate.csv",
#           row.names = FALSE)


m_dist <- attr(data_lenAng_UTM$dist_road_scaled, "scaled:center")
s_dist <- attr(data_lenAng_UTM$dist_road_scaled, "scaled:scale")

df_trans_all_unscale <- df_trans_all %>%
  mutate(dist_km_unscale = (dist * s_dist + m_dist) / 1000)
df_trans_all_unscale
data_lenAng_UTM

##unscaling to original center and scale
# m_dist_unscale <- attr(data_lenAng_UTM$dist_road_scaled, "scaled:center")
# s_dist_unscale <- attr(data_lenAng_UTM$dist_road_scaled, "scaled:scale")
# 
# df_trans_all_unscale <- df_trans_all %>%
#   dplyr::mutate(
#     dist_km_unscale = (dist_km* s_dist + m_dist) / 1000
#   )
# View(df_trans_all_unscale) 

##renaming state names
state_map <- c(
  "resting"      = "State 1",
  "foraging"     = "State 2",
  "exploratory"  = "State 3"
)

df_trans_all_lab_unscale <- df_trans_all_unscale  %>%
  dplyr::mutate(
    from = state_map[from],
    to   = state_map[to],
    
  )
df_trans_all_lab_unscale



p_trans <- ggplot(df_trans_all_lab_unscale,
                  aes(x = dist_km_unscale, y = P, color = Sex)) +
  geom_line(size = 0.9) +
  facet_grid(from ~ to) +
  theme_bw() +
  labs(x = "Distance to highway (km)",
       y = "Transition probability",
       color = "Sex") +
  theme(
    strip.text = element_text(size = 9),
    axis.text  = element_text(size = 8),
    axis.title = element_text(size = 10)
  )
p_trans
# 4. Save as high-resolution PNG
# ggsave(
#   filename = "Transition_probs_all_states.png",
#   plot     = p_trans,
#   width    = 7,      # e.g., 7 in wide (adjust to journal column width)
#   height   = 5,      # e.g., 5 in tall
#   units    = "in",
#   dpi      = 600,
#   bg       = "white"
# )
#########grouping bobcat ID based on model with lowest AIC value which is sex and distance to road interaction model
library(dplyr)

data_lenAng_UTM %>%
  group_by(m3_sex_road) %>%
  summarise(
    mean_dist_road = mean(Distance, na.rm = TRUE),
    median_dist_road = median(Distance, na.rm = TRUE),
    n = n()
  )
m3_sex_road$mle$beta
expo_m3_sex_road <- exp(m3_sex_road$mle$beta) 
# write.csv(expo_m3_sex_road ,
#         file= "Expo_transition.csv",
#        row.names = FALSE)

#Decode states and summarize distance per state per individual: 
by_ID_state <- data_lenAng_UTM %>%
  group_by(ID, m3_sex_road) %>%
  summarise(
    mean_dist_road   = mean(Distance, na.rm = TRUE),
    median_dist_road = median(Distance, na.rm = TRUE),
    n_steps          = n(),
    .groups = "drop"
  )

by_ID_state
# write.csv(by_ID_state,
#         file= "Summary_Ind_eachState.csv",
#        row.names = FALSE)

#########objective 2 difference in behavioral state due to sex difference####################
# Proportion of time in each state by Sex
prop_state_by_sex <- data_lenAng_UTM %>%
  group_by(Sex, m3_sex_road) %>%
  summarise(
    n_steps = n(),
    .groups = "drop_last"
  ) %>%
  group_by(Sex) %>%
  mutate(prop = n_steps / sum(n_steps)) %>%
  ungroup()

prop_state_by_sex
# write.csv(prop_state_by_sex,
#         file= "Proportional_sex.csv",
#        row.names = FALSE)
########visualization#################
ggplot(prop_state_by_sex, aes(x = Sex, y = prop, fill = factor(m3_sex_road))) +
  geom_col(position = "fill") +
  theme_bw() +
  labs(y = "Proportion of time", fill = "State")

#########sex difference in placement(distance to road) per state
dist_by_sex_state <- data_lenAng_UTM %>%
  group_by(Sex, m3_sex_road) %>%
  summarise(
    mean_dist_road   = mean(Distance, na.rm = TRUE),
    median_dist_road = median(Distance, na.rm = TRUE),
    sd_dist_road     = sd(Distance, na.rm = TRUE),
    n_steps          = n(),
    .groups = "drop"
  )

dist_by_sex_state
# write.csv(dist_by_sex_state,
#         file= "DistanceBySexState.csv",
#        row.names = FALSE)
######plot
ggplot(data_lenAng_UTM, aes(x = factor(m3_sex_road), y = Distance, color = Sex)) +
  geom_boxplot(outlier.size = 0.5) +
  theme_bw() +
  labs(x = "Behavioral state", y = "Distance to highway (m)")


ggplot(data_lenAng_UTM,
       aes(x = factor(m3_sex_road),
           y = Distance,
           fill = Sex)) +
  geom_boxplot(
    color = "black",
    width = 0.6,
    outlier.size = 0.6,
    outlier.alpha = 0.7
  ) +
  scale_fill_manual(values = c("grey30", "grey75")) +
  theme_bw() +
  labs(
    x = "Behavioral state",
    y = "Distance to highway (m)"
  ) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    axis.text.x = element_text(size = 10)
  )
# ggsave(
#   filename = "Distance_to_highway_by_state_sex.png",
#   width = 7,
#   height = 5,
#   units = "in",
#   dpi = 600
# )

###################################################################################
#############sex difference in home range size
library(adehabitatHR)
library(sp)
# Drop the momentuHMMData class; just use its underlying data.frame
df <- as.data.frame(data_lenAng_UTM)
# Make sure coord column names are right:
names(df)   # check for 'x' and 'y' or 'UTM_14N_X','UTM_14N_Y'

# If your coords are in columns 'x' and 'y' (prepData default):
coords <- df[, c("x", "y")]
# Build spatial points

sp_pts <- SpatialPoints(coords, proj4string = CRS("+proj=utm +zone=14 +datum=WGS84")) # adjust CRS
spdat  <- SpatialPointsDataFrame(sp_pts, data = df)

# MCP per ID
mcp_list <- mcp(spdat[,"ID"], percent = 95)

# Inspect structure 
str(mcp_list@data)
mcp_list@data ######area of home range for each individual

# Extract areas and join with sex
mcp_df <- data.frame(
  ID = mcp_list@data$id,
  area_ha = mcp_list@data$area
)
mcp_df

# attach Sex
id_sex <- data_lenAng_UTM %>%
  group_by(ID) %>%
  summarise(Sex = first(Sex), .groups = "drop")
id_sex


mcp_df <- mcp_df %>%
  left_join(id_sex, by = "ID")

mcp_df

# write.csv(mcp_df,
#         file= "ID_area_sex.csv",
#        row.names = FALSE)


###comparing home range
ggplot(mcp_df, aes(x = Sex, y = area_ha)) +
  geom_boxplot() +
  theme_bw() +
  labs(y = "95% MCP area (ha)")

###comparing home range
p <- ggplot(mcp_df, aes(x = Sex, y = area_ha, fill = Sex)) +
  geom_boxplot(
    color = "black",
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.4
  ) +
  scale_fill_manual(values = c("grey25", "grey75")) +
  theme_bw(base_size = 12) +
  labs(
    x = NULL,
    y = "95% MCP home range area (ha)"
  ) + theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.y = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.position = "none"
  )

p

# ggsave(
#   filename = "MCP_home_range_by_sex.png",
#   plot = p,
#   width = 3.5,      # single-column figure
#   height = 4,
#   units = "in",
#   dpi = 600,
#   bg = "white"
# )
##home range for individual$####################################### 
#install.packages(c("sp","adehabitatHR","adehabitatLT","rgeos"))
library(sp)
library(adehabitatHR)
#install.packages("rgeos")
# Use all night data (no need to recompute steps for home range)
df_hr <- data_group_lenAng %>%
  filter(!is.na(UTM_14N_X), !is.na(UTM_14N_Y), !is.na(ID), !is.na(DateTime)) %>%
  arrange(ID, DateTime)

df_hr
coords <- df_hr[, c("UTM_14N_X", "UTM_14N_Y")]
sp_pts <- SpatialPoints(coords, proj4string = CRS("+proj=utm +zone=14 +datum=WGS84")) # adjust zone if needed
spdat  <- SpatialPointsDataFrame(sp_pts, data = df_hr)
spdat
#2. MCP: 95% and 50%
library(adehabitatHR)

# 95% and 50% MCPs per ID
mcp_95 <- mcp(spdat[,"ID"], percent = 95)
mcp_50 <- mcp(spdat[,"ID"], percent = 50)

mcp_df <- data.frame(
  ID        = mcp_95@data$id,
  MCP_95_ha = mcp_95@data$area,
  MCP_50_ha = mcp_50@data$area[match(mcp_95@data$id, mcp_50@data$id)]
)
mcp_df

# Add area attributes are in ha already
mcp_95@data$area_ha <- mcp_95@data$area
mcp_50@data$area_ha <- mcp_50@data$area

##installing package sf
library(sf)
mcp_95_sf <- st_as_sf(mcp_95)
mcp_50_sf <- st_as_sf(mcp_50)


st_write(mcp_95_sf, "MCP_95.shp", delete_layer = TRUE)
st_write(mcp_50_sf, "MCP_50.shp", delete_layer = TRUE)

#3. KDE (href): 95% and 50%
# Kernel UD with href bandwidth
kud <- kernelUD(spdat[,"ID"], h = "href")

# 95% and 50% UD contours
kud_95 <- getverticeshr(kud, percent = 95)
kud_50 <- getverticeshr(kud, percent = 50)

# Add area (ha)
kud_95@data$area_ha <- kud_95@data$area
kud_50@data$area_ha <- kud_50@data$area

kde_95_sf <- st_as_sf(kud_95)
kde_50_sf <- st_as_sf(kud_50)

st_write(kde_95_sf, "KDE_95.shp", delete_layer = TRUE)
st_write(kde_50_sf, "KDE_50.shp", delete_layer = TRUE)

kde_df <- data.frame(
  ID          = kud_95@data$id,
  KDE_95_ha   = kud_95@data$area,
  KDE_50_ha   = kud_50@data$area[match(kud_95@data$id, kud_50@data$id)]
)
kde_df

# Combine
hr_compare <- mcp_df %>%
  dplyr::full_join(kde_df, by = "ID")

hr_compare

####comparing MCP vs KDE quantitatively
# Extract areas (ha) to data frames
mcp_df1 <- data.frame(
  ID        = mcp_95@data$id,
  MCP_95_ha = mcp_95@data$area,
  MCP_50_ha = mcp_50@data$area[match(mcp_95@data$id, mcp_50@data$id)]
)

kde_df1 <- data.frame(
  ID         = kud_95@data$id,
  KDE_95_ha  = kud_95@data$area,
  KDE_50_ha  = kud_50@data$area[match(kud_95@data$id, kud_50@data$id)]
)

# Convert to km² if you prefer
mcp_df1 <- mcp_df1 %>%
  mutate(MCP_95_km2 = MCP_95_ha * 0.01,
         MCP_50_km2 = MCP_50_ha * 0.01)

kde_df1 <- kde_df1 %>%
  mutate(KDE_95_km2 = KDE_95_ha * 0.01,
         KDE_50_km2 = KDE_50_ha * 0.01)

hr_compare1 <- mcp_df1 %>%
  full_join(kde_df1, by = "ID")

hr_compare1

#write.csv(hr_compare, "home_range_MCP_KDE_allIDs.csv", row.names = FALSE)

##checking the comparision
# Correlation between MCP and KDE areas
cor(hr_compare1$MCP_95_km2, hr_compare1$KDE_95_km2, use = "complete.obs")
cor(hr_compare1$MCP_50_km2, hr_compare1$KDE_50_km2, use = "complete.obs")

# Scatterplots

ggplot(hr_compare1, aes(MCP_95_km2, KDE_95_km2)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  theme_bw() +
  labs(x = "MCP 95% (km²)", y = "KDE 95% (km²)")

ggplot(hr_compare1, aes(MCP_50_km2, KDE_50_km2)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  theme_bw() +
  labs(x = "MCP 50% (km²)", y = "KDE 50% (km²)")


##################################################################################################
#?momentuHMM::stateProbs
sp_datam3_road <- stateProbs(m3_sex_road)
colnames(sp_datam3_road ) <- c("p_state1", "p_state2", "p_state3")
df_sp <- cbind(data_lenAng_UTM, sp_datam3_road)

df_sp <- df_sp %>%
  mutate(dist_bin = cut(dist_road_scaled, breaks = 4))  # 5 bins along distance
#View(df_sp)

df_summary <- df_sp %>%
  group_by(Sex, dist_bin) %>%
  summarise(
    p1 = mean(p_state1, na.rm = TRUE),
    p2 = mean(p_state2, na.rm = TRUE),
    p3 = mean(p_state3, na.rm = TRUE),
    n  = n(),
    .groups = "drop"
  )

df_summary

######unscaling the distance to road
# Extract scaling parameters used by scale()
m <- attr(data_lenAng_UTM$dist_road_scaled, "scaled:center")
s <- attr(data_lenAng_UTM$dist_road_scaled, "scaled:scale")

# Get unique bin labels
(bins <- levels(df_summary$dist_bin))
# Extract lower/upper bounds (in scaled units) from the bin labels
bounds <- data.frame(
  dist_bin = bins,
  lower_scaled = as.numeric(sub("\\((.*),.*", "\\1", bins)),
  upper_scaled = as.numeric(sub(".*,([^]]+)\\]", "\\1", bins))
)

# Convert bin bounds to original Distance units (meters)
bounds <- bounds %>%
  mutate(
    lower_m = lower_scaled * s + m,
    upper_m = upper_scaled * s + m,
    # Create a pretty label, e.g. "0–1000 m"
    dist_bin_m_label = paste0(round(lower_m/1000, 1), "–", round(upper_m/1000, 1), " km")
  )

bounds
# write.csv(bounds,
#         file= "BoundsLowUPScale.csv",
#        row.names = FALSE)



df_summary
#########joining back to df_summary and use the un-scale labels in the plot
df_summary_unscale <- df_summary %>%
  right_join(bounds[, c("dist_bin", "dist_bin_m_label")], by = "dist_bin")
str(df_summary_unscale)

# Then melt and plot using dist_bin_m_label instead of dist_bin
library(reshape2)
df_long <- melt(df_summary_unscale,
                id.vars = c("Sex", "dist_bin", "dist_bin_m_label", "n"),
                measure.vars = c("p1","p2","p3"),
                variable.name = "State",
                value.name = "prob")

state_labels <- c(p1 = "resting", p2 = "foraging", p3 = "exploratory")
df_long$State <- state_labels[df_long$State]
df_long
#library(ggplot2)
ggplot(df_long, aes(x = dist_bin_m_label, y = prob, fill = State)) +
  geom_col(position = "dodge") +
  facet_wrap(~ Sex) +
  theme_bw() +
  labs(x = "Distance to highway (km, binned)",
       y = "Average state probability",
       fill = "State") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#############making CI in the graph

sp_datam3_road <- stateProbs(m3_sex_road)
colnames(sp_datam3_road) <- c("p_state1", "p_state2", "p_state3")

df_sp <- cbind(data_lenAng_UTM, sp_datam3_road) %>%
  mutate(dist_bin = cut(dist_road_scaled, breaks = 4))  # bins in scaled distance
df_sp
# 2. Compute mean and approximate SE per bin and sex
library(dplyr)

df_summary <- df_sp %>%
  group_by(Sex, dist_bin) %>%
  summarise(
    n   = n(),
    p1  = mean(p_state1, na.rm = TRUE),
    p2  = mean(p_state2, na.rm = TRUE),
    p3  = mean(p_state3, na.rm = TRUE),
    se1 = sqrt(p1 * (1 - p1) / n),
    se2 = sqrt(p2 * (1 - p2) / n),
    se3 = sqrt(p3 * (1 - p3) / n),
    .groups = "drop"
  ) %>%
  mutate( p1_low = p1 - 1.96 * se1,
          p1_high = p1 + 1.96 * se1,
          p2_low = p2 - 1.96 * se2,
          p2_high = p2 + 1.96 * se2,
          p3_low = p3 - 1.96 * se3,
          p3_high = p3 + 1.96 * se3
  )

df_summary
#str(df_summary_unscale)
df_summary_unscale
#Rename to explicit state names and melt
df_summary_named <- df_summary_unscale %>%
  rename(
    resting       = p1,
    resting_low   = p1_low,
    resting_high  = p1_high,
    foraging      = p2,
    foraging_low  = p2_low,
    foraging_high = p2_high,
    exploratory       = p3,
    exploratory_low   = p3_low,
    exploratory_high  = p3_high
  )
df_summary_named
# 
# write.csv(df_summary_named,
#           file = "summary_sex_probabilityState.csv",
#           row.names = FALSE)
library(reshape2)

df_long <- df_summary_named %>%
  select(Sex, dist_bin_m_label, n,
         resting, resting_low, resting_high,
         foraging, foraging_low, foraging_high,
         exploratory, exploratory_low, exploratory_high) %>%
  melt(id.vars = c("Sex","dist_bin_m_label","n"),
       variable.name = "var", value.name = "val") %>%
  mutate(
    State = sub("(_low|_high)$", "", var),     # e.g. resting, foraging, exploratory
    bound = ifelse(grepl("_low$", var), "low",
                   ifelse(grepl("_high$", var), "high", "est"))
  )

df_long

table(df_long$State, df_long$bound)
df_est <- df_long %>%
  filter(bound == "est") %>%
  select(Sex, dist_bin_m_label, State, prob = val)
df_est
df_low <- df_long %>%
  filter(bound == "low") %>%
  select(Sex, dist_bin_m_label, State, low = val)

df_high <- df_long %>%
  filter(bound == "high") %>%
  select(Sex, dist_bin_m_label, State, high = val)

df_plot <- df_est %>%
  left_join(df_low,  by = c("Sex","dist_bin_m_label","State")) %>%
  left_join(df_high, by = c("Sex","dist_bin_m_label","State"))
df_plot

nrow(df_plot)
table(df_plot$Sex, df_plot$State)

#library(ggplot2)

ggplot(df_plot, aes(x = dist_bin_m_label, y = prob, color = State, group = State)) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +
  geom_errorbar(aes(ymin = low, ymax = high),
                width = 0.2,
                position = position_dodge(width = 0.5)) +
  facet_wrap(~ Sex) +
  theme_bw() +
  labs(x = "Distance to highway (km, binned)",
       y = "Average state probability (±95% CI)",
       color = "Behavioral state") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

barPlot_binnedUnscale <- ggplot(df_plot,
                                aes(x = dist_bin_m_label, y = prob, fill = State)) +
  # bars
  geom_col(position = position_dodge(width = 0.8),
           width = 0.7,
           color = "black") +
  # error bars
  geom_errorbar(aes(ymin = low, ymax = high),
                position = position_dodge(width = 0.8),
                width = 0.2,
                color = "black") +
  facet_wrap(~ Sex) +
  scale_fill_manual(
    values = c("grey20","grey40","grey85")
  )+
  theme_bw() +
  labs(x = "Distance to highway (km, binned)",
       y = "Average state probability (±95% CI)",
       fill = "Behavioral state") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
barPlot_binnedUnscale
# ggsave(
#   filename = "BarPlot_binned_dist.png",
#   plot = barPlot_binnedUnscale,
#   width = 7,      # single-column figure
#   height = 5,
#   units = "in",
#   dpi = 600,
#   bg = "white"
# )
####generating table that shows state dependent movement parameters such as step mean, step sd, angel concentration 
##extracting state dependent movement parameters
# State names you used
library(dplyr)
library(circular)

# Assume your main data frame is data_lenAng_UTM and has:
#   Sex (factor), step, angle, state3 (1,2,3)
df_table <- data_lenAng_UTM

# Optional: give states clear names
stateNames3_table <- c("resting","foraging","exploratory")
df_table$State_table <- factor(df_table$m3_sex_road,
                               levels = 1:3,
                               labels = stateNames3)

#Step length mean and sd by Sex × State
step_stats <- df_table %>%
  filter(!is.na(step), !is.na(State_table), !is.na(Sex)) %>%
  group_by(Sex, State_table) %>%
  summarise(
    step_mean = mean(step, na.rm = TRUE),
    step_sd   = sd(step, na.rm = TRUE),
    n_steps   = n(),
    .groups = "drop"
  )

step_stats

## Angle mean and concentration by Sex × State
angle_stats <- df_table %>%
  filter(!is.na(angle), !is.na(State_table), !is.na(Sex)) %>%
  group_by(Sex, State_table) %>%
  summarise(
    angle_mean = as.numeric(mean(circular(angle, units = "radians"))),
    R          = as.numeric(rho.circular(circular(angle, units = "radians"))),
    .groups = "drop"
  ) %>%
  rename(angle_conc = R)  # analogous to concentration(k), but for wrapped Cauchy

angle_stats

#Activity budget (state proportions) by Sex
act_stats <- df_table %>%
  filter(!is.na(State_table), !is.na(Sex)) %>%
  group_by(Sex, State_table) %>%
  summarise(
    n = n(),
    .groups = "drop_last"
  ) %>%
  group_by(Sex) %>%
  mutate(
    prop = n / sum(n),
    se   = sqrt(prop * (1 - prop) / sum(n)),   # approximate SE
    low  = prop - 1.96 * se,
    high = prop + 1.96 * se
  ) %>%
  ungroup()

act_stats

#Combine into a single summary table
stats_combined <- step_stats %>%
  left_join(angle_stats, by = c("Sex","State_table")) %>%
  left_join(act_stats %>% select(Sex, State_table, prop, low, high),
            by = c("Sex","State_table"))

stats_combined

#format prop and CI into strings like 0.156 (0.144–0.171) for your table:
stats_table <- stats_combined %>%
  mutate(
    activity_budget = sprintf("%.3f (%.3f–%.3f)", prop, pmax(low,0), pmin(high,1))
  ) %>%
  select(Sex, State_table,
         step_mean, step_sd,
         angle_mean, angle_conc,
         activity_budget)

stats_table
# write.csv(stats_table,
#           file = "statTable_meansdagnel.csv",
#           row.names = FALSE)

#Getting standard error
act_stats <- df_table %>%
  filter(!is.na(State_table), !is.na(Sex)) %>%
  group_by(Sex, State_table) %>%
  summarise(
    n = n(),
    .groups = "drop_last"
  ) %>%
  group_by(Sex) %>%
  mutate(
    prop = n / sum(n),
    se   = sqrt(prop * (1 - prop) / sum(n)),   # approximate SE
    low  = prop - 1.96 * se,
    high = prop + 1.96 * se
  ) %>%
  ungroup()

act_stats <- act_stats %>%
  mutate(
    prop_fmt = sprintf(
      "%.3f (%.3f–%.3f ± %.3f)",
      prop,
      pmax(low, 0),         # truncate at 0 for display if needed
      pmin(high, 1),        # truncate at 1 if needed
      se
    )
  )

act_stats

###########################################
# Line plots of HMM state occupancy (m3_sex_road = 1/2/3) by hour of night,
# comparing males vs females.
# Assumes your data.frame is named df and has columns: DateTime, Sex, m3_sex_road

library(dplyr)
library(tidyr)
library(ggplot2)
library(lubridate)

# --- 1) Parse time and create a "night hour" variable (6PM–6AM) ---
View(df)
tmp <- df %>%
  mutate(DateTime_chr = as.character(DateTime),
         dt_try = ymd_hms(DateTime_chr, tz = "UTC", quiet = TRUE))
tmp
# how many failed
sum(is.na(tmp$dt_try))

# show some that failed to parse
tmp %>%
  filter(is.na(dt_try)) %>%
  distinct(DateTime_chr) %>%
  slice_head(n = 20)

df
df_fixed <- df %>%
  mutate(
    DateTime_chr = trimws(as.character(DateTime)),
    DateTime_chr = if_else(
      grepl("^\\d{4}-\\d{2}-\\d{2}$", DateTime_chr),
      paste0(DateTime_chr, " 00:00:00"),
      DateTime_chr
    ),
    DateTime1 = ymd_hms(DateTime_chr, tz = "UTC", quiet = TRUE),
    hour = hour(DateTime1) + minute(DateTime1)/60,
    night_hour = if_else(hour < 6, hour + 24, hour)
  )
df_fixed
# check that those previously-failing rows now parse
df_fixed %>%
  filter(is.na(DateTime1)) %>%
  count(DateTime_chr)


# 1) Fix/parse DateTime (handles rows like "2025-01-18" -> midnight)
df_fixed1 <- df %>%
  mutate(
    DateTime_chr = trimws(as.character(DateTime)),
    DateTime_chr = if_else(
      grepl("^\\d{4}-\\d{2}-\\d{2}$", DateTime_chr),
      paste0(DateTime_chr, " 00:00:00"),
      DateTime_chr
    ),
    DateTime1 = ymd_hms(DateTime_chr, tz = "UTC", quiet = TRUE),
    hour = hour(DateTime1) + minute(DateTime1)/60,
    night_hour = if_else(hour < 6, hour + 24, hour)
  ) %>%
  filter(!is.na(DateTime1)) %>%
  filter(night_hour >= 18, night_hour <= 30) %>%
  mutate(
    Sex = factor(Sex, levels = c("F","M")),
    state = factor(m3_sex_road, levels = c(1,2,3),
                   labels = c("State 1","State 2","State 3"))
  )

df_fixed1


# 2) Compute state probability per time bin (30-min bins)
bin_width <- 0.5

summ <- df_fixed1 %>%
  mutate(time_bin = floor(night_hour / bin_width) * bin_width) %>%
  count(Sex, time_bin, state, name = "n") %>%
  group_by(Sex, time_bin) %>%
  mutate(prob = n / sum(n)) %>%
  ungroup()

# 3) Plot (separate panel per sex; 3 state lines)
linePlot <- ggplot(summ, aes(x = time_bin, y = prob, color = state)) +
  geom_line(linewidth = 1) +
  facet_wrap(~ Sex, ncol = 1) +
  scale_y_continuous(limits = c(0, 1), name = "Probability of being in state") +
  scale_x_continuous(
    name = "Time of night",
    breaks = c(18, 20, 22, 24, 26, 28, 30),
    labels = c("6 PM","8 PM","10 PM","12 AM","2 AM","4 AM","6 AM")
  ) +
  theme_bw() +
  theme(legend.title = element_blank())
linePlot
# ggsave(
#   filename = "linePlott.png",
#   plot = linePlot ,
#   width = 7,      # single-column figure
#   height = 5,
#   units = "in",
#   dpi = 600,
#   bg = "white"
# )

ggplot(summ, aes(x = time_bin, y = prob, fill = state)) +
  geom_area(position = "stack", alpha = 0.9) +
  facet_wrap(~ Sex, ncol = 1) +
  scale_y_continuous(limits = c(0, 1), name = "Probability of being in state") +
  scale_x_continuous(
    name = "Time of night",
    breaks = c(18, 20, 22, 24, 26, 28, 30),
    labels = c("6 PM","8 PM","10 PM","12 AM","2 AM","4 AM","6 AM")
  ) +
  theme_bw() +
  theme(legend.title = element_blank())

ggplot(summ, aes(x = time_bin, y = state, fill = prob)) +
  geom_tile() +
  facet_wrap(~ Sex, ncol = 1) +
  scale_fill_viridis_c(name = "Prob", limits = c(0, 1)) +
  scale_x_continuous(
    name = "Time of night",
    breaks = c(18, 20, 22, 24, 26, 28, 30),
    labels = c("6 PM","8 PM","10 PM","12 AM","2 AM","4 AM","6 AM")
  ) +
  ylab("HMM state") +
  theme_bw()

ggplot(summ, aes(x = time_bin, y = prob, fill = state)) +
  geom_col(width = 0.48) +
  facet_wrap(~ Sex, ncol = 1) +
  scale_y_continuous(limits = c(0, 1), name = "Probability of being in state") +
  scale_x_continuous(
    name = "Time of night",
    breaks = c(18, 20, 22, 24, 26, 28, 30),
    labels = c("6 PM","8 PM","10 PM","12 AM","2 AM","4 AM","6 AM")
  ) +
  theme_bw() +
  theme(legend.title = element_blank())

##creating spatialpoint dataframe
