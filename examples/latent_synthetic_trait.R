# Deterministic latent architecture, one observed synthetic response.
library(AlphaSimR)
library(BreedingProgramSimulator)
set.seed(42)
h <- quickHaplo(200, 2, 100)
SP <- SimParam$new(h)
SP$addTraitA(20, mean = c(0, 0), var = c(1, 1))
pop <- newPop(h, simParam = SP)
observed <- bp_synthetic_trait(
  "Observed", traits = 1:2,
  fun = function(x) x[, 1]^2 + x[, 2],
  observation_model = "latent_gv"
)
state <- bp_register_synthetic_traits(bp_init_state(SP = SP, dt = 1), observed)

# Fix measurement variance from the reference population. H2 is broad-sense,
# for a single plot here. Do not recalibrate separately on selected cohorts.
G <- bp_synthetic_values(pop, observed, use = "gv")
H2 <- 0.5
synthetic_varE <- var(G) * (1 - H2) / H2
# If H2 instead describes a stage mean across r reps and L locations, multiply
# this variance by r * L before passing it to the trial.
state <- run_phenotype_trial(
  state, pop = pop, output_stage = "PYT", duration_years = 0,
  traits = 1:2, varE = c(0, 0),
  synthetic_traits = "Observed", synthetic_varE = synthetic_varE,
  n_loc = 2, reps = 2
)
# The last cohort is the evaluated population. Its native slots still contain
# latent traits; observed scores are held in BPS synthetic storage.
trial <- state$pops[[tail(state$cohorts$cohort_id, 1)]]
selected <- bp_select_synthetic(trial, 20, observed, use = "pheno", simParam = SP)

# For genomic selection, use the existing BPS genotyping/model workflow:
# cfg$response <- "synthetic_pheno"
# cfg$synthetic_trait <- "Observed"
# state <- run_train_gp_model(state, cfg)
# Predict using that model, then select with bp_select_synthetic(...,
#   use = "ebv", prediction = "direct"). Do not transform latent EBVs.
# Reporting: bp_report_stage_metrics(state, stage = "PYT",
#   metrics = c("meanG", "varG"), synthetic_trait = "Observed")
# Progeny tests accept the same synthetic arguments. They average transformed
# offspring GVs, then add family-plot error with variance synthetic_varE/reps.
