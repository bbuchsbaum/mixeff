# verify_convergence(): bounded engine-side verification of a fitted optimum
# (restart from the optimum, jittered restarts, opt-in optimizer consensus).
# The verdict and per-run deltas are engine-owned; these tests lock the R
# binding's shape, argument validation, and print rendering.

mk_verify_fit <- function() {
  set.seed(42)
  df <- data.frame(
    t = rep(seq_len(6), 12),
    s = factor(rep(seq_len(12), each = 6))
  )
  df$y <- 2 + 0.5 * df$t + rnorm(12)[as.integer(df$s)] * 2 + rnorm(72)
  lmm(y ~ t + (1 | s), df, control = mm_control(verbose = -1))
}

test_that("verify_convergence() returns the engine verification payload", {
  fit <- mk_verify_fit()
  v <- verify_convergence(fit)

  expect_s3_class(v, "mm_convergence_verification")
  expect_true(v$status %in% c("not_run", "restart_agrees",
                              "optimizer_consensus", "fragile", "unstable"))
  expect_false(identical(v$status, "not_run"))
  expect_true(nzchar(v$message))

  expect_s3_class(v$table, "data.frame")
  expect_named(v$table,
               c("label", "optimizer", "return_code", "objective_value",
                 "objective_delta", "theta_delta", "beta_delta", "agrees",
                 "diagnostics"))
  # default options: restart from optimum + one jittered start
  expect_gte(nrow(v$table), 2L)
  expect_true(all(nzchar(v$table$label)))
  expect_true(is.logical(v$table$agrees))

  expect_true(is.numeric(v$reference$theta))
  expect_length(v$reference$theta, length(fit$theta))
  expect_equal(v$tolerances$objective, 1e-5)
})

test_that("verify_convergence() run count follows restart/jitter options", {
  fit <- mk_verify_fit()
  v <- verify_convergence(fit, jitter_starts = 0L)
  expect_identical(nrow(v$table), 1L)
  expect_true(all(!grepl("consensus", v$table$label, ignore.case = TRUE)))
})

test_that("a well-behaved fit verifies as agreeing on restart", {
  fit <- mk_verify_fit()
  v <- verify_convergence(fit, jitter_starts = 0L)
  expect_identical(v$status, "restart_agrees")
  expect_true(all(v$table$agrees))
})

test_that("LMM verification scales its default on a large objective", {
  n <- 4000L
  set.seed(62)
  g <- factor(rep(seq_len(100L), each = n / 100L))
  data <- data.frame(g, y = 100 * (rnorm(100L)[g] + rnorm(n)))
  fit <- lmm(y ~ 1 + (1 | g), data, control = mm_control(verbose = -1))
  verification <- verify_convergence(fit, jitter_starts = 0L)
  expect_gt(verification$reference$objective, 1e4)
  expect_equal(verification$tolerances$objective,
               1e-9 * verification$reference$objective)
  strict <- verify_convergence(fit, jitter_starts = 0L,
                               objective_tolerance = 1e-6)
  expect_equal(strict$tolerances$objective, 1e-6)
  expect_equal(strict$reference$objective, verification$reference$objective)
})

test_that("verify_convergence() validates its arguments", {
  fit <- mk_verify_fit()
  expect_error(verify_convergence(fit, jitter_starts = -1),
               class = "mm_arg_error")
  expect_error(verify_convergence(fit, jitter_scale = 0),
               class = "mm_arg_error")
  expect_error(verify_convergence(fit, max_feval = 0),
               class = "mm_arg_error")
  expect_error(verify_convergence(fit, objective_tolerance = -1),
               class = "mm_arg_error")
  expect_error(verify_convergence(fit, restart = NA),
               class = "mm_arg_error")
})

test_that("verify_convergence() refuses non-mixed-model input with a typed error", {
  expect_error(verify_convergence(list()), class = "mm_schema_error")
  expect_error(verify_convergence(lm(mpg ~ wt, mtcars)),
               class = "mm_schema_error")
})

mk_verify_glmm <- function(method = "pirls_profiled", max_feval = NULL) {
  set.seed(7)
  g <- factor(rep(1:12, each = 10))
  x <- rnorm(120)
  eta <- -0.2 + 0.7 * x + rep(rnorm(12, sd = 0.5), each = 10)
  d <- data.frame(y = rbinom(120, 1, plogis(eta)), x = x, g = g)
  glmm(y ~ x + (1 | g), d, family = binomial(), method = method,
       control = mm_control(verbose = -1, max_feval = max_feval))
}

test_that("verify_convergence() runs on a profiled GLMM fit", {
  fit <- mk_verify_glmm()
  v <- verify_convergence(fit)
  expect_s3_class(v, "mm_convergence_verification")
  expect_true(is.character(v$status) && nzchar(v$status))
  expect_true(nrow(v$table) >= 1L)
  # GLMM defaults (engine glmm_defaults): objective 1e-4, beta 1e-3.
  expect_equal(v$tolerances$objective, 1e-4)
  expect_equal(v$tolerances$beta, 1e-3)
})

test_that("verify_convergence() runs on a joint-Laplace GLMM fit", {
  fit <- mk_verify_glmm(method = "joint_laplace", max_feval = 20000L)
  expect_identical(mm_glmm_effective_method(fit), "joint_laplace")
  v <- verify_convergence(fit, jitter_starts = 1L)
  expect_s3_class(v, "mm_convergence_verification")
  expect_true(nrow(v$table) >= 1L)
  expect_identical(v$max_feval, 20000L)

  restored <- unserialize(serialize(fit, NULL))
  expect_equal(verify_convergence(restored, jitter_starts = 1L), v)
  bounded <- verify_convergence(fit, jitter_starts = 0L, max_feval = 1L)
  expect_identical(bounded$max_feval, 1L)
  # RC7 restarts at the recorded joint optimum. A one-evaluation cap
  # should stop the search even when that first point already agrees.
  expect_identical(bounded$table$label, "restart_from_optimum")
  expect_match(bounded$table$return_code, "MAXEVAL_REACHED", fixed = TRUE)
  expect_equal(bounded$table$objective_delta, 0, tolerance = 1e-10)
  expect_true(bounded$table$agrees)

  # A saved fit may lack the engine metadata but still have its fit control.
  restored$artifact$glmm_fit_metadata$optimizer_max_feval <- NULL
  expect_identical(verify_convergence(restored, restart = FALSE,
                                     jitter_starts = 0L)$max_feval, 20000L)
})

test_that("verify_convergence() GLMM argument validation is typed", {
  fit <- mk_verify_glmm()
  expect_error(verify_convergence(fit, consensus = TRUE),
               class = "mm_arg_error")
  expect_error(verify_convergence(fit, jitter_starts = -1),
               class = "mm_arg_error")
  expect_error(verify_convergence(fit, objective_tolerance = -1),
               class = "mm_arg_error")
})

test_that("print.mm_convergence_verification renders status, runs, tolerances", {
  fit <- mk_verify_fit()
  v <- verify_convergence(fit)
  printed <- paste(capture.output(print(v)), collapse = "\n")
  expect_match(printed, "Convergence verification (status:", fixed = TRUE)
  expect_match(printed, "Runs:", fixed = TRUE)
  expect_match(printed, "Tolerances:", fixed = TRUE)
})
