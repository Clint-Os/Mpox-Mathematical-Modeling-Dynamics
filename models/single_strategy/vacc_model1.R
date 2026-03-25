#===========================================================================
  # Model 1: Vaccination and Treatment Interventions (Ref [13])
  # Two-population SEIR-SEIR model (humans + animals)
  # Vaccination confers permanent immunity (Vh class)
  # Source: Usman et al. (2017), J. Appl. Math. Phys.
  # =============================================================================

library(deSolve)
library(ggplot2)
library(tidyr)
library(dplyr)

# -----------------------------------------------------------------------------
# 1. PARAMETERS
# -----------------------------------------------------------------------------
params_model1 <- c(
  Lambda_h = 0.00005,   # Human recruitment rate
  Lambda_a = 0.0002,    # Animal recruitment rate
  mu_h     = 0.0000457, # Human natural death rate (1/60yr in days)
  mu_a     = 0.000274,  # Animal natural death rate (1/10yr in days)
  delta_h  = 0.001,     # Disease-induced death rate, humans
  delta_a  = 0.002,     # Disease-induced death rate, animals
  beta1    = 0.09,      # Animal-to-human transmission rate
  beta2    = 0.15,      # Human-to-human transmission rate
  beta3    = 0.20,      # Animal-to-animal transmission rate
  p        = 0.50,      # Proportion successfully vaccinated
  alpha1   = 0.071,     # Exposed -> Infected rate, humans (1/14 days)
  alpha2   = 0.083,     # Exposed -> Infected rate, animals (1/12 days)
  gamma_h  = 0.05,      # Human recovery rate (1/20 days)
  gamma_a  = 0.067      # Animal recovery rate (1/15 days)
)

# -----------------------------------------------------------------------------
# 2. INITIAL CONDITIONS
# -----------------------------------------------------------------------------
# Total populations: Nh = 10000, Na = 5000
# Seed with small number of infectious individuals
initial_state <- c(
  Sh = 9000,  # Susceptible humans
  Vh = 500,   # Vaccinated humans
  Eh = 200,   # Exposed humans
  Ih = 100,   # Infected humans
  Rh = 200,   # Recovered humans
  Sa = 4800,  # Susceptible animals
  Ea = 100,   # Exposed animals
  Ia = 80,    # Infected animals
  Ra = 20     # Recovered animals
)

# 3. ODE SYSTEM
# -----------------------------------------------------------------------------
# Equations (2.1) from review paper:
#
# dSh/dt = Lambda_h - (beta1*Ia/Na + beta2*Ih/Nh)*Sh - (mu_h + p)*Sh
# dVh/dt = p*Sh - mu_h*Vh
# dEh/dt = (beta1*Ia/Na + beta2*Ih/Nh)*Sh - (mu_h + alpha1)*Eh
# dIh/dt = alpha1*Eh - (mu_h + gamma_h + delta_h)*Ih
# dRh/dt = gamma_h*Ih - mu_h*Rh
# dSa/dt = Lambda_a - beta3*Sa*Ia/Na - mu_a*Sa
# dEa/dt = beta3*Sa*Ia/Na - (mu_a + alpha2)*Ea
# dIa/dt = alpha2*Ea - (mu_a + delta_a + gamma_a)*Ia
# dRa/dt = gamma_a*Ia - mu_a*Ra

vacc_model1_odes <- function(t, state, params) {
  with(as.list(c(state, params)), {
    
    Nh <- Sh + Vh +Eh + Ih + Rh
    Na <- Sa + Ea +Ia + Ra  #total ppltn of humans and animals
    
    #forces of infection
     lambda_h <- (beta1 * Ia/Na) + (beta2 * Ih /Nh)
     lambda_a <- beta3 * Ia/Na
     
     #Human ODEs
     dSh <- Lambda_h - lambda_h * Sh - (mu_h + p) * Sh
     dVh <- p * Sh - mu_h *Vh
     dEh <- lambda_h * Sh - (mu_h + alpha1) * Eh
     dIh <- alpha1 * Eh - (mu_h + gamma_h + delta_h) * Ih
     dRh = gamma_h * Ih - mu_h * Rh 
     
     #Animal ODEs
     dSa <- Lambda_a - lambda_a * Sa - mu_a * Sa
     dEa <- lambda_a * Sa - (mu_a + alpha2) * Ea
     dIa <- alpha2 * Ea - (mu_a + delta_a + gamma_a) * Ia
     dRa <- gamma_a * Ia - mu_a * Ra
     
     list (c(dSh, dVh, dEh, dIh, dRh, dSa, dEa, dIa, dRa))
  })
}

# 4. BASIC REPRODUCTION NUMBERS
# -----------------------------------------------------------------------------
# From the paper we have:
# R0h = alpha1 * beta2 * mu_h /
#       [(mu_h + gamma_h + delta_h)(mu_h + alpha1)(p + mu_h)]
#
# R0a = alpha2 * beta3 /
#       [(mu_a + delta_a + gamma_a)(mu_a + alpha2)]

compute_R0 <- function(params) {
  with(as.list(params), {
    R0h <- (alpha1 * beta2 * mu_h) /
      ((mu_h + gamma_h + delta_h) * (mu_h + alpha1) * (p + mu_h))
    
    R0a <- (alpha2 * beta3) /
      ((mu_a + delta_a + gamma_a) * (mu_a + alpha2))
    
    cat("=== Basic Reproduction Numbers (Model 1) ===\n")
    cat(sprintf("  R0 (humans):  %.4f\n", R0h))
    cat(sprintf("  R0 (animals): %.4f\n", R0a))
    cat(sprintf("  Interpretation: %s\n",
                ifelse(max(R0h, R0a) < 1,
                       "Disease will die out (R0 < 1)",
                       "Disease will persist (R0 > 1)")))
    
    return(list(R0h = R0h, R0a = R0a))
  })
}

# 5. SOLVER
# -----------------------------------------------------------------------------
run_model1 <- function(params = params_model1,
                       initial = initial_state,
                       t_end   = 365,
                       t_step  = 1) {
  
  times <- seq(0, t_end, by = t_step)
  
  out <- ode(
    y     = initial,
    times = times,
    func  = vacc_model1_odes,
    parms = params,
    method = "lsoda"   # stiff-safe solver
  )
  
  as.data.frame(out)
}

# 6. PLOT
# -----------------------------------------------------------------------------
plot_model1 <- function(sim, population = "human") {
  
  if (population == "human") {
    df <- sim |>
      select(time, Sh, Vh, Eh, Ih, Rh) |>
      pivot_longer(-time, names_to = "Compartment", values_to = "Count")
    
    title <- "Model 1 — Human population dynamics (vaccination)"
    
  } else {
    df <- sim |>
      select(time, Sa, Ea, Ia, Ra) |>
      pivot_longer(-time, names_to = "Compartment", values_to = "Count")
    
    title <- "Model 1 — Animal population dynamics"
  }
  
  ggplot(df, aes(x = time, y = Count, color = Compartment)) +
    geom_line(linewidth = 0.9) +
    labs(
      title   = title,
      x       = "Time (days)",
      y       = "Number of individuals",
      color   = "Compartment"
    ) +
    theme_minimal(base_size = 13) +
    theme(legend.position = "bottom")
}

# 7. RUN EVERYTHING
# -----------------------------------------------------------------------------
R0_values <- compute_R0(params_model1)
sim1      <- run_model1()

plot_model1(sim1, population = "human")
plot_model1(sim1, population = "animal") 

