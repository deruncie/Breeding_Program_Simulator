# Breeding Program Simulator

BreedingProgramSimulator (BPS) provides a readable, event-driven framework for
simulating overlapping breeding pipelines with AlphaSimR populations.

## Architecture

- State container: `state` (list) with `time`, `cohorts`, `pops`, logs, and models
- Continuous-time ticks: `state$time$tick`, `state$time$dt`, `state$time$t`
- Cohort snapshots: one POP per cohort with `created_tick` and `available_tick`
- External logs: phenotype, genotype, cost, and variety outputs

## Core API

- `bp_init_state()`
- `select_latest_available()`, `get_ready_pop()`, `put_stage_pop()`
- `run_phenotype_trial()`
- `run_genotyping()`
- `run_train_gp_model()`
- `run_predict_ebv()`
- `bp_advance_time()` and `bp_advance_time_years()`

Stage-producing functions preserve cohort provenance and append event, cost,
phenotype, and genotype records to the state.

## Monitoring API

- `bp_monitor_cohorts()`
- `bp_extract_cohort_metrics()`
- `bp_summarize_metric_by_year()`
- `bp_plot_metric_by_year()`
- `bp_report_stage_metrics()`
- `bp_event_timeline_df()` and `bp_print_event_timeline()`

## Multi-Trait and Synthetic Traits

BPS keeps AlphaSimR biological traits in their standard population slots and
stores derived synthetic traits separately in `pop@misc`. Define and register a
synthetic trait with `bp_synthetic_trait()` and
`bp_register_synthetic_traits()`. Trials, genomic prediction, selection,
baseline scaling, and stage reporting can then use the registered definition
without changing AlphaSimR's biological trait numbering.

```r
index <- bp_synthetic_trait(
  name = "Index",
  traits = 1:2,
  fun = AlphaSimR::selIndex,
  args = list(b = c(0.5, 0.5)),
  linear = TRUE
)

state <- bp_register_synthetic_traits(state, index)
```

Use `bp_select_synthetic()` for selection and
`bp_report_stage_metrics()` for consistently named one-row result fields.

## Codex Skills

BPS includes skills for drafting breeding schemes and designing experiments.
Install them for your Codex user account with:

```r
BreedingProgramSimulator::bp_install_codex_skills()
```

The installer prints the directory and installed skill names. When it
finishes, restart Codex (or reload the IDE extension) and open a new thread.
Threads that were already open when the skills were installed may retain their
original skill list. In the new thread, invoke a skill explicitly with
`$breeding-scheme-drafter` or `$breeding-experiment-designer`.

The standard workflow is:

1. Use `$breeding-scheme-drafter` to draft or refactor one or more sourceable
   scheme scripts from descriptions and diagrams, collect their cfg
   requirements, and run small validation cases.
2. Once the schemes are working, use `$breeding-experiment-designer` to build
   `Create_sim_bps.R`, `run_experiments.R`, the burn-in and experiment cfg
   files, calibration steps, and a minimal end-to-end test around those
   schemes.

To make the skills available only inside one project, run:

```r
BreedingProgramSimulator::bp_install_codex_skills(
  scope = "project",
  project = "/path/to/project"
)
```

After upgrading BPS, pass `overwrite = TRUE` to install the skill versions
bundled with the new package version, then restart Codex and open a new thread.

## Deterministic latent traits

BPS 0.2.1 can define one observed response as a function of multiple native
latent genetic traits, with measurement error added after transformation:

```r
response <- bp_synthetic_trait(
  "Fitness", traits = 1:10,
  fun = function(x) exp(-rowSums(x^2) / 20),
  observation_model = "latent_gv"
)
g <- bp_synthetic_values(reference_pop, response, use = "gv")
H2 <- 0.2
synthetic_varE <- var(g) * (1 - H2) / H2
state <- run_phenotype_trial(
  state, pop = candidates, output_stage = "PYT", traits = 1:10,
  varE = rep(0, 10), synthetic_traits = response,
  synthetic_varE = synthetic_varE, reps = 1, n_loc = 1
)
```

`synthetic_varE` is a synthetic-scale plot variance. Trial means divide it by
`reps * n_loc`. For entry-mean H2 calibration, multiply the variance formula
above by that reference trial's replication and location counts. Freeze the
calibrated value across subsequent cohorts and schemes. Latent-mode genetic
values are evaluated exactly, without Monte Carlo or component-scale noise.
Progeny tests transform individual offspring before averaging and then add
family-plot measurement error. The default `observation_model = "component"`
retains existing behavior. See `examples/latent_synthetic_trait.R`.
