latent_fixture <- function(n = 60L) {
  set.seed(812)
  h <- AlphaSimR::quickHaplo(n, 2, 40)
  SP <- AlphaSimR::SimParam$new(h)
  SP$addTraitA(10, mean = c(0, 0), var = c(1, 1))
  pop <- AlphaSimR::newPop(h, simParam = SP)
  def <- bp_synthetic_trait("Observed", 1:2,
    function(x) x[, 1]^2 + x[, 2], observation_model = "latent_gv")
  list(SP = SP, pop = pop, def = def, state = bp_init_state(SP = SP, dt = 1))
}

test_that("latent synthetic GV is exact and independent of observation error", {
  skip_if_not_installed("AlphaSimR")
  x <- latent_fixture()
  expected <- x$pop@gv[, 1]^2 + x$pop@gv[, 2]
  set.seed(9)
  before <- .Random.seed
  actual <- bp_get_synthetic_gv(x$pop, x$def, x$state, varE = 100,
                              n_trials = 0, seed = 11)
  expect_equal(actual, expected)
  expect_identical(.Random.seed, before)
  expect_equal(bp_get_synthetic_gv(x$pop, x$def, x$state, varE = 0), expected)
})

test_that("latent trials add synthetic error and preserve per-environment averages", {
  skip_if_not_installed("AlphaSimR")
  x <- latent_fixture(6000)
  g <- bp_synthetic_values(x$pop, x$def, "gv")
  variance <- bp_make_varE(h2 = 0.4, varG = var(g), corE = matrix(1, 1, 1))[1, 1]
  # A single plot has the calibrated broad-sense heritability.
  a <- run_phenotype_trial(x$state, pop = x$pop, output_stage = "Trial",
    traits = 1:2, varE = c(100, 100), synthetic_traits = x$def,
    synthetic_varE = variance, n_loc = 1, reps = 1)
  p <- a$pops[[bp_last_cohort_id(a)]]
  y <- bp_get_stored_synthetic_values(p, "Observed", "pheno")
  expect_equal(var(y - g), variance, tolerance = 0.08)
  expect_equal(var(g) / (var(g) + var(y - g)), 0.4, tolerance = 0.025)
  # Large component noise must not change the latent definition.
  b <- run_phenotype_trial(x$state, pop = x$pop, output_stage = "Trial",
    traits = 1L, varE = 100, synthetic_traits = x$def,
    synthetic_varE = c(Observed = variance), n_loc = 3, reps = 2,
    use_env_control = TRUE, env_means = c(0, 0, 0))
  q <- b$pops[[bp_last_cohort_id(b)]]
  z <- bp_get_stored_synthetic_values(q, "Observed", "pheno")
  expect_equal(var(z - g), variance / 6, tolerance = 0.08)
  # Trial logs and cached values share the same observations.
  logs <- b$phenotype_log
  syn <- logs[as.character(logs$trait) == "synthetic:Observed", ]
  aggregate <- syn[syn$environment == "0", ]
  expect_equal(aggregate$phenotype_value, z)
  per_environment <- syn[syn$environment != "0", ]
  means <- tapply(per_environment$phenotype_value, per_environment$individual_id, mean)
  expect_equal(as.numeric(means[as.character(q@id)]), z)
  c <- run_phenotype_trial(x$state, pop = x$pop, output_stage = "Exact",
    traits = 1L, varE = 100, synthetic_traits = x$def, synthetic_varE = 0)
  expect_equal(bp_get_stored_synthetic_values(c$pops[[bp_last_cohort_id(c)]],
    "Observed", "pheno"), g)
})

test_that("latent synthetic residuals require valid explicit variances", {
  skip_if_not_installed("AlphaSimR")
  x <- latent_fixture()
  score <- function(v) bp_score_synthetic_trial(x$pop, x$def, 1:2,
                                               synthetic_varE = v)
  expect_error(score(NULL), "synthetic_varE is required")
  expect_error(score(-1), "non-negative")
  expect_error(score(NA_real_), "non-negative")
  expect_error(score(c(Other = 1)), "missing 'Observed'")
  expect_error(score(c(1, 2)), "scalar")
})

test_that("legacy cfg trials support latent synthetic observations", {
  skip_if_not_installed("AlphaSimR")
  x <- latent_fixture()
  state <- bp_add_cohort(x$state, x$pop, stage = "Input", duration_years = 0)
  out <- run_phenotype_trial(state, cfg = list(input_stage = "Input",
    output_stage = "Output", traits = 1:2, varE = c(0, 0),
    synthetic_traits = x$def, synthetic_varE = 0, n_loc = 2, reps = 3))
  p <- out$pops[[bp_last_cohort_id(out)]]
  expect_equal(bp_get_stored_synthetic_values(p, "Observed", "pheno"),
               bp_synthetic_values(x$pop, x$def, "gv"))
})

test_that("latent progeny tests transform offspring before averaging", {
  skip_if_not_installed("AlphaSimR")
  x <- latent_fixture(12)
  set.seed(41)
  out <- run_progeny_test(x$state, pop = x$pop, output_stage = "Family",
    n_progeny = 8, traits = 1:2, n_loc = 2, reps = 3,
    varE = c(0, 0), synthetic_traits = x$def, synthetic_varE = 0)
  set.seed(41)
  invisible(runif(2))
  offspring <- AlphaSimR::self(x$pop, nProgeny = 8, keepParents = FALSE, simParam = x$SP)
  family <- rep(seq_len(x$pop@nInd), each = 8)
  expected <- as.numeric(rowsum(matrix(bp_synthetic_values(offspring, x$def, "gv"),
                                      ncol = 1), family)) / 8
  component_means <- rowsum(offspring@gv, family) / 8
  wrong <- component_means[, 1]^2 + component_means[, 2]
  expect_gt(max(abs(expected - wrong)), 0.01)
  p <- out$pops[[bp_last_cohort_id(out)]]
  expect_equal(bp_get_stored_synthetic_values(p, "Observed", "pheno"), expected)
})
