library(tidyverse)
library(lmerTest)
library(simr)

dir_out = "_output"

# Linear mixed model with simr --------------------------------------------

# setup
nos = 50

# create the design matrix
df.design = expand_grid(
  subID = sprintf("sub-%02d", 1:nos),
  Condition = c("easy", "hard")) |>
  mutate(
    Group     = rep(c("A", "B"), each = nos)
  ) |> mutate_if(is.character, as.factor)

# set the contrasts
contrasts(df.design$Condition) = contr.sum(2)
contrasts(df.design$Group)     = contr.sum(2)

# create a model - alternatively you can also plug in an existing model here
model = makeLmer(y ~ Group * Condition + (1 | subID), 
                 fixef   = c(0, 0.3, 0.2, 0), # Intercept, main Group, main Condition, interaction
                 VarCorr = 0.2, # random intercept
                 sigma   = 0.5, # residual variance
                 data    = df.design)

# use internal function to compute power for the specified number of subjects
powerSim(model, nsim = 100, test = fixed("Group", "anova"), seed = 7092)

# compute power for different numbers of subject
powerCurve(model, test = fixed("Group", "anova"), along = "subID", 
           breaks = seq(30, 50, 10), seed = 9782)

# Trials and subjects -----------------------------------------------------

# number of subjects and trials
nos = 50
not = 40  # 20 per Condition

# create the design matrix
df.design = expand_grid(
  subID = sprintf("sub-%02d", 1:nos),
  Trial = 1:not,
  Condition = c("easy", "hard")) |>
  mutate(
    Group     = rep(c("A", "B"), each = nos*not)
  ) |> mutate_if(is.character, as.factor)

# set the contrasts
contrasts(df.design$Condition) = contr.sum(2)
contrasts(df.design$Group)     = contr.sum(2)

# now, we want to have intercepts and slopes - no correlations
VarSub = diag(c(0.5, 0.3)) # Intercept, Condition

VarTrl = diag(c(0.3, 0.1, 0.1, 0.05)) # Intercept, Group, Condition, Interaction

# create a model
model = makeLmer(y ~ Group * Condition + (Condition | subID) + (Group * Condition | Trial), 
                 fixef   = c(0, 0.4, 0.2, 0), # Intercept, main Group, main Condition, interaction
                 VarCorr = list(VarSub, VarTrl),
                 sigma   = 0.5, # residual variance
                 data    = df.design)

# using the function now takes a few minutes...
lmm.power = powerSim(model, nsim = 1, test = fixed("Group", method = "anova"), seed = 1937) 
# saveRDS(lmm.power, file.path(dir_out, "lmmPowerSim.rds")) # saved with 500 sim

# ... so we load the simulation that I already ran before this workshop
lmm.power = readRDS(file.path(dir_out, "lmmPowerSim.rds"))
lmm.power

# Aggregation across trials -----------------------------------------------

# initialise an output frame
df.out = data.frame()
# nsim = 500 - would take too long
nsim = 1

# loop through null, mediam, and large effect
for (beta in c(0, 0.2, 0.4)) {
  
  # create a model
  model = makeLmer(y ~ Group * Condition + (Condition | subID) + (Group * Condition | Trial), 
                   fixef   = c(0, beta, 0.2, 0), 
                   VarCorr = list(VarSub, VarTrl),
                   sigma   = 0.5, # residual variance
                   data    = df.design)
  
  # loop through the simulations
  for (i in 1:nsim) {
    print(i)
  
    # simulate the data
    df.design$y = doSim(model, seed = 382+i)
    
    # run the full model
    m.full = lmer(y ~ Group * Condition + (Condition | subID) + (Group * Condition | Trial), 
                  data = df.design)
    
    if (isSingular(m.full)) next
    
    # add the results to the dataframe
    df.out = rbind(df.out, 
                   broom.mixed::tidy(m.full) |> 
                     filter(term == "Group1") |> 
                     select(term, estimate, std.error, statistic, df, p.value) |>
                     mutate(simID = i, Type = "full", betaGroup = beta))
    
    # run the model on the aggregated data
    df.agg = df.design |>
      group_by(subID, Group, Condition) |>
      summarise(y.avg = mean(y), .groups = "drop")
    
    m.agg = lmer(y.avg ~ Group * Condition + (1 | subID), 
                 data = df.agg)
    
    # add the results to the dataframe
    df.out = rbind(df.out, 
                   broom.mixed::tidy(m.agg) |> 
                     filter(term == "Group1") |> 
                     select(term, estimate, std.error, statistic, df, p.value) |>
                     mutate(simID = i, Type = "agg", betaGroup = beta))
    
  }
}

# again, I ran this already with nsim = 500 and load the full results here
# saveRDS(df.out, file.path(dir_out, "compFullAgg.rds"))
df.out = readRDS(file.path(dir_out, "compFullAgg.rds"))

df.out |> group_by(betaGroup, Type) |> 
  summarise(power = sum(p.value < 0.05)/n(),
            estimate = mean(estimate),
            .groups = "drop")
