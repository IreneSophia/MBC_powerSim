library(tidyverse)

# Start with one simulation -----------------------------------------------

set.seed(2468) 

# setup
n = 40
beta_0 = 170  # Intercept 
beta_1 =  10  # Sport type effect
sigma  =  50  # Residual 

# create the design matrix - everything but the actual values
df.design = data.frame(
  Sport = rep(c("Basketball", "Rugby"), each = n / 2) |> factor(),
  subID = sprintf("subID-%02d", 1:n))

# set the contrasts again
contrasts(df.design$Sport) = contr.sum(2)
contrasts(df.design$Sport)

# simulate some data
df.sim = df.design |> 
  mutate(
    # map groups to means
    mu = if_else(Sport == "Basketball", beta_0 + beta_1, beta_0 - beta_1),
    # add error term
    simBH = mu + rnorm(n(), mean = 0, sd = sigma)
  )

# run model
m.sim = lm(simBH ~ Sport, data = df.sim)
summary(m.sim)

# Do that 100 times -------------------------------------------------------

# create a function
simSportLM = function(n, beta_0, beta_1, sigma) {
  # create the design matrix - everything but the actual values
  df.design = data.frame(
    Sport = rep(c("Basketball", "Rugby"), each = n / 2) |> factor(),
    subID = sprintf("subID-%02d", 1:n))
  
  # set the contrasts again
  contrasts(df.design$Sport) = contr.sum(2)
  contrasts(df.design$Sport)
  
  # simulate some data
  df.sim = df.design |> 
    mutate(
      # map groups to means
      mu = if_else(Sport == "Basketball", beta_0 + beta_1, beta_0 - beta_1),
      # add error term
      simBH = mu + rnorm(n(), mean = 0, sd = sigma)
    )
  
  # run model
  m.sim = lm(simBH ~ Sport, data = df.sim)
  return(m.sim)
}

# set the number of simulations
nsim = 200

# initialise a dataframe
df.out = data.frame()

# loop through the simulations
for (i in 1:nsim) {
  
  # run model
  m.sim = simSportLM(n, beta_0, beta_1, sigma)
  
  # add the results to the dataframe
  df.out = rbind(df.out, 
                 broom::tidy(m.sim) |> mutate(simID = i))
  
}

# calculate the power
df.out |>
  filter(term == "Sport1") |>
  summarise(
    power = sum(p.value < 0.05) / n()
  )

# Adjust number of subjects -----------------------------------------------

# initialise a dataframe
df.out = data.frame()
set.seed(1027)

# loop through the number of subjects
for (n in seq(50, 300, 50)) {
  
  # loop through the simulations
  for (i in 1:nsim) {
    
    # run model
    m.sim = simSportLM(n, beta_0, beta_1, sigma)
    
    # add the results to the dataframe
    df.out = rbind(df.out, 
                   broom::tidy(m.sim) |> mutate(simID = i, nos = n,
                                                beta = beta_1))
    
  }
}

# calculate power
df.agg = df.out |>
  filter(term == "Sport1") |>
  group_by(nos, beta) |>
  summarise(
    power = sum(p.value < 0.05) / n(),
    .groups = "drop"
  ) |>
  mutate(
    # smooth the power estimate using Agresti-Coull adjustment
    tmp = (power*nsim + 2)/(nsim + 4),
    # calculate the adjusted Wald confidence interval
    CI.lower = tmp-(1.96*sqrt((tmp*(1-tmp))/(nsim+4))),
    CI.upper = tmp+(1.96*sqrt((tmp*(1-tmp))/(nsim+4))),
    # ensure it stays within 0 and 1 for plotting
    CI.upper = if_else(CI.upper > 1, 1, CI.upper),
    CI.lower = if_else(CI.lower < 0, 0, CI.lower),
    # convert beta into factor
    beta = factor(beta)
  )

# plot a power curve
df.agg |>
  ggplot(aes(x = nos, y = power, ymin = CI.lower, ymax = CI.upper, 
             fill = beta, colour = beta)) +
  geom_ribbon(alpha = 0.25) + 
  geom_line(alpha = 0.75, linewidth = 2) +
  labs(title = paste0("Simulation-based power estimation"), 
       x = "number of subjects", 
       y = "estimated power") +
  geom_hline(yintercept = 0.9) +
  theme_bw() + 
  scale_y_continuous(breaks = seq( 0,   1, by = 0.1), limits = c(0, 1)) + 
  theme(legend.position = "bottom")

# Adjust effect size ------------------------------------------------------

# initialise a dataframe
set.seed(0192)

# loop through the betas
for (beta_1 in seq(0, 40, 10)) {

  # loop through the number of subjects
  for (n in seq(50, 300, 50)) {
    
    # ignore the beta = 10
    if (beta_1 == 10) next
    
    # loop through the simulations
    for (i in 1:nsim) {
      
      # run model
      m.sim = simSportLM(n, beta_0, beta_1, sigma)
      
      # add the results to the dataframe
      df.out = rbind(df.out, 
                     broom::tidy(m.sim) |> mutate(simID = i, nos = n,
                                                  beta = beta_1))
      
    }
  }
}

# calculate power
df.agg = df.out |>
  filter(term == "Sport1") |>
  group_by(nos, beta) |>
  summarise(
    power = sum(p.value < 0.05) / n(),
    .groups = "drop"
  ) |>
  mutate(
    # smooth the power estimate using Agresti-Coull adjustment
    tmp = (power*nsim + 2)/(nsim + 4),
    # calculate the adjusted Wald confidence interval
    CI.lower = tmp-(1.96*sqrt((tmp*(1-tmp))/(nsim+4))),
    CI.upper = tmp+(1.96*sqrt((tmp*(1-tmp))/(nsim+4))),
    # ensure it stays within 0 and 1 for plotting
    CI.upper = if_else(CI.upper > 1, 1, CI.upper),
    CI.lower = if_else(CI.lower < 0, 0, CI.lower),
    # convert beta into factor
    beta = factor(beta)
  )

# plot a power curve
df.agg |>
  ggplot(aes(x = nos, y = power, ymin = CI.lower, ymax = CI.upper, 
             fill = beta, colour = beta)) +
  geom_ribbon(alpha = 0.25) + 
  geom_line(alpha = 0.75, linewidth = 2) +
  labs(title = paste0("Simulation-based power estimation"), 
       x = "number of subjects", 
       y = "estimated power") +
  geom_hline(yintercept = 0.9) +
  theme_bw() + 
  scale_y_continuous(breaks = seq( 0,   1, by = 0.1), limits = c(0, 1)) + 
  theme(legend.position = "bottom")


# Adjust the error --------------------------------------------------------

# initialise
set.seed(0192)
df.sigma = data.frame()
beta_1 = 15

# loop through the error term
for (sigma in seq(40, 100, 20)) {
  print(sigma)
    
  # loop through the number of subjects
  for (n in seq(50, 300, 50)) {
    
    # loop through the simulations
    for (i in 1:nsim) {
      
      # run model
      m.sim = simSportLM(n, beta_0, beta_1, sigma)
      
      # add the results to the dataframe
      df.sigma = rbind(df.sigma, 
                       broom::tidy(m.sim) |> 
                         mutate(simID = i, nos = n,
                                beta = beta_1, sigma = sigma))
      
    }
  }
}

# calculate power
df.agg = df.sigma |>
  filter(term == "Sport1") |>
  group_by(nos, beta, sigma) |>
  summarise(
    power = sum(p.value < 0.05) / n(),
    .groups = "drop"
  ) |>
  mutate(
    # smooth the power estimate using Agresti-Coull adjustment
    tmp = (power*nsim + 2)/(nsim + 4),
    # calculate the adjusted Wald confidence interval
    CI.lower = tmp-(1.96*sqrt((tmp*(1-tmp))/(nsim+4))),
    CI.upper = tmp+(1.96*sqrt((tmp*(1-tmp))/(nsim+4))),
    # ensure it stays within 0 and 1 for plotting
    CI.upper = if_else(CI.upper > 1, 1, CI.upper),
    CI.lower = if_else(CI.lower < 0, 0, CI.lower),
    # convert beta into factor
    beta = factor(beta),
    sigma = factor(sigma)
  )

# plot a power curve
df.agg |>
  ggplot(aes(x = nos, y = power, ymin = CI.lower, ymax = CI.upper, 
             fill = sigma, colour = sigma)) +
  geom_ribbon(alpha = 0.25) + 
  geom_line(alpha = 0.75, linewidth = 2) +
  labs(title = paste0("Simulation-based power estimation"), 
       x = "number of subjects", 
       y = "estimated power") +
  geom_hline(yintercept = 0.9) +
  theme_bw() + 
  scale_y_continuous(breaks = seq( 0,   1, by = 0.1), limits = c(0, 1)) + 
  theme(legend.position = "bottom")

