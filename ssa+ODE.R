###############################################
# Quercetin-SPION Gene Expression & PK Models
###############################################

# ------------------------------
# Section 1: ODE Gene Expression Simulation
# ------------------------------

library(deSolve)
library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)

# Function to simulate gene expression dynamics
simulate_gene_expression <- function(dose = 25, max_time = 72) {
  parameters <- c(
    k_deg_q = 0.1,     # Quercetin degradation rate
    k_q_mal = 0.3,     # Effect of quercetin on MALAT1
    k_deg_mal = 0.05,  # MALAT1 degradation rate
    k_prod_bax = 0.5,  # Bax production
    k_deg_bax = 0.2,   # Bax degradation
    k_prod_casp = 0.6, # Caspase-3 production
    k_deg_casp = 0.2,  # Caspase-3 degradation
    k_prod_bcl2 = 1.2, # Bcl2 production
    k_deg_bcl2 = 0.1   # Bcl2 degradation
  )
  
  state <- c(Quercetin = 0, MALAT1 = 1, Bax = 0.2, Casp3 = 0.2, Bcl2 = 1)
  
  gene_model <- function(time, state, parameters) {
    with(as.list(c(state, parameters)), {
      Quercetin_input <- dose / (1 + exp(-0.1 * (time - 2)))
      dQuercetin <- Quercetin_input - k_deg_q * Quercetin
      dMALAT1 <- -k_q_mal * Quercetin * MALAT1 - k_deg_mal * MALAT1
      dBax <- k_prod_bax * MALAT1 - k_deg_bax * Bax
      dCasp3 <- k_prod_casp * MALAT1 - k_deg_casp * Casp3
      dBcl2 <- k_prod_bcl2 * (1 - MALAT1) - k_deg_bcl2 * Bcl2
      return(list(c(dQuercetin, dMALAT1, dBax, dCasp3, dBcl2)))
    })
  }
  
  times <- seq(0, max_time, by = 1)
  out <- ode(y = state, times = times, func = gene_model, parms = parameters)
  df <- as.data.frame(out) %>%
    mutate(Bax_Bcl2_ratio = Bax / Bcl2, Dose = paste0(dose, " mg/kg"))
  return(df)
}

# Run simulation for multiple doses
doses <- c(0, 10, 25, 50)
results <- lapply(doses, simulate_gene_expression)
df_all <- bind_rows(results)

# Plotting function
plot_theme <- function() {
  theme_minimal(base_size = 15) +
    theme(panel.grid = element_blank(),
          axis.line = element_line(linewidth = 1),
          legend.position = "top",
          plot.title = element_text(size = 15, face = "bold"),
          axis.text = element_text(size = 14, face = "bold", color = "black"),
          legend.text = element_text(size = 14, face = "bold", color = "black"),
          legend.title = element_text(size = 15, face = "bold", color = "black"))
}

# Create gene expression plots
plot_ratio <- ggplot(df_all, aes(time, Bax_Bcl2_ratio, color = Dose)) +
  geom_line(linewidth = 1.5) +
  labs(title = "Bax/Bcl2 Ratio vs. Quercetin Dose", x = "Time (h)", y = "Bax/Bcl2 Ratio") +
  plot_theme()

plot_bax <- ggplot(df_all, aes(time, Bax, color = Dose)) +
  geom_line(linewidth = 1.5) +
  labs(title = "Bax Expression Over Time", x = "Time (h)", y = "Bax Level") +
  plot_theme()

plot_bcl2 <- ggplot(df_all, aes(time, Bcl2, color = Dose)) +
  geom_line(linewidth = 1.5) +
  labs(title = "Bcl2 Expression Over Time", x = "Time (h)", y = "Bcl2 Level") +
  plot_theme()

plot_mal <- ggplot(df_all, aes(time, MALAT1, color = Dose)) +
  geom_line(linewidth = 1.5) +
  labs(title = "MALAT1 Level Over Time", x = "Time (h)", y = "MALAT1 Level") +
  plot_theme()

plot_casp3 <- ggplot(df_all, aes(time, Casp3, color = Dose)) +
  geom_line(linewidth = 1.5) +
  labs(title = "Caspase-3 Expression Over Time", x = "Time (h)", y = "Caspase-3 Level") +
  plot_theme()

final_plot <- ((plot_ratio / plot_bax) | (plot_bcl2 / plot_casp3)) / plot_mal +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

ggsave("gene_expression_dose_comparison.png", plot = final_plot, width = 12, height = 10, dpi = 300)

# ------------------------------
# Section 2: Daily Gene Expression Simulation
# ------------------------------

library(deSolve)
library(tidyverse)

daily_gene_model <- function(time, state, parameters) {
  with(as.list(c(state, parameters)), {
    dose_effect <- Dose / (1 + exp(-0.3 * (time - 5)))
    dMALAT1 <- -k1 * MALAT1 * dose_effect + 0.01 * (1 - MALAT1)
    dBAX <- -k2 * BAX * dose_effect + 0.01 * (1 - BAX)
    dCASP3 <- -k3 * CASP3 * dose_effect + 0.01 * (1 - CASP3)
    dBCL2 <- k4 * dose_effect * (1 - BCL2) + 0.01 * (1 - BCL2)
    return(list(c(dMALAT1, dBAX, dBCL2, dCASP3)))
  })
}

parameters <- c(k1 = 0.12, k2 = 0.08, k3 = 0.10, k4 = 0.07, Dose = 25)
state <- c(MALAT1 = 1.2, BAX = 1.1, BCL2 = 0.3, CASP3 = 1.0)
times <- seq(0, 35, by = 0.5)

out <- ode(y = state, times = times, func = daily_gene_model, parms = parameters)
out_df <- as.data.frame(out) %>%
  pivot_longer(cols = -time, names_to = "Gene", values_to = "Expression")

p <- ggplot(out_df, aes(x = time, y = Expression, color = Gene)) +
  geom_line(linewidth = 2) +
  theme_minimal(base_size = 19) +
  theme(panel.grid = element_blank(),
        axis.line = element_line(linewidth = 1.2, color = "black"),
        axis.text = element_text(size = 14, face = "bold", color = "black"),
        axis.title = element_text(size = 16, face = "bold", color = "black"),
        legend.position = "top") +
  labs(title = "Predicted Gene Expression During 35-Day Quercetin Treatment",
       x = "Time (Days)", y = "Normalized Gene Expression")

ggsave("gene_expression_daily.png", p, width = 10, height = 6, dpi = 300)

# ------------------------------
# Section 3: SSA Pharmacokinetic Simulation
# ------------------------------

library(GillespieSSA)
library(ggplot2)
library(reshape2)

params <- c(KA = 1, CL = 0.5, V2 = 2, Q = 0.3, V3 = 1.5)
x0 <- c(GUT = 25, CENT = 0, PERI = 0)

nu <- matrix(c(-1,1,0,
               0,-1,1,
               0,1,-1,
               0,-1,0),
             nrow = 3, byrow = FALSE)

a <- c("KA * GUT",
       "Q / V2 * CENT",
       "Q / V3 * PERI",
       "CL / V2 * CENT")

ssa_out <- ssa(x0 = x0, a = a, nu = nu, parms = params, tf = 24, method = "D")

df <- as.data.frame(ssa_out$data)
df$time <- df[,1]
df_melt <- melt(df, id.vars = "time")

p <- ggplot(df_melt, aes(x = time, y = value, color = variable)) +
  geom_line(linewidth = 2) +
  theme_minimal(base_size = 15) +
  labs(title = "SSA Simulation Results", x = "Time (hours)", y = "Molecule Count", color = "Species") +
  theme(legend.position = "bottom",
        panel.grid = element_blank(),
        axis.line = element_line(linewidth = 2, color = "black"),
        axis.text = element_text(size = 14, face = "bold", color = "black"),
        axis.title = element_text(size = 16, face = "bold", color = "black"),
        plot.title = element_text(size = 18, face = "bold", color = "black", hjust = 0.5),
        legend.title = element_text(size = 20, face = "bold", color = "black"),
        legend.text = element_text(size = 16, face = "bold", color = "black"))

ggsave("ssa_simulation.png", p, width = 10, height =
         
         