test_that("fit threads are a validated, overridable session default", {
  old <- options(mixeff.threads = NULL)
  on.exit(options(old), add = TRUE)
  expect_identical(mm_control()$threads, 1L)
  options(mixeff.threads = 2L)
  expect_identical(mm_control()$threads, 2L)
  expect_identical(mm_control(threads = NULL)$threads, 2L)
  expect_identical(mm_control(threads = 1)$threads, 1L)
  expect_identical(mixeff:::mm_validate_control(list(threads = 1))$threads, 1L)
  expect_identical(bootstrap_control()$threads, 1L)
  for (bad in list(0, -1, 1.5, Inf, NA_real_, TRUE, "2", integer(),
                   c(1, 2), .Machine$integer.max + 1)) {
    expect_error(mm_control(threads = bad), class = "mm_arg_error")
  }
  options(mixeff.threads = 0)
  expect_error(mm_control(), class = "mm_arg_error")
  expect_identical(mm_control(threads = 1)$threads, 1L)
})

test_that("LMM budgets change in one process and survive native errors", {
  old <- options(mixeff.threads = 2L)
  on.exit(options(old), add = TRUE)
  env <- c("MIXEFF_NUM_THREADS", "RAYON_NUM_THREADS")
  before <- Sys.getenv(env, unset = NA_character_)
  set.seed(818)
  # Both grouping factors exceed the dense kernel threshold.
  d <- data.frame(g = factor(rep(1:268, each = 6)),
                  h = factor(sample(rep(1:268, each = 6))), x = rnorm(1608))
  d$y <- 0.4 * d$x + rnorm(268)[d$g] + rnorm(268)[d$h] + rnorm(nrow(d))
  fit <- function(n = NULL) lmm(y ~ x + (1 | g) + (1 | h), d,
                                 control = mm_control(verbose = -1, threads = n))
  single <- fit(1)
  multi <- fit()
  expect_identical(multi$control$threads, 2L)
  expect_equal(fixef(multi), fixef(single), tolerance = 1e-6)
  expect_equal(as.numeric(logLik(multi)), as.numeric(logLik(single)), tolerance = 1e-7)
  # Valid R integer, outside Rayon's pool limit. This also checks the bridge
  # actually reads the setting instead of just echoing the R control.
  expect_error(fit(.Machine$integer.max), "threads", class = "mm_arg_error")
  again <- fit(1)
  expect_identical(again$control$threads, 1L)
  expect_identical(fixef(again), fixef(single))
  expect_identical(Sys.getenv(env, unset = NA_character_), before)
})

test_that("GLMM progress and saved controls work with a private pool", {
  set.seed(23013)
  d <- data.frame(g = factor(rep(1:12, each = 12)), x = rnorm(144))
  d$y <- rpois(144, exp(0.4 + 0.2 * d$x + rep(rnorm(12, sd = 0.4), each = 12)))
  fit <- function(n, v) suppressMessages(glmm(
    y ~ x + (1 | g), d, family = poisson(),
    control = mm_control(threads = n, verbose = v, initializer_max_feval = 8)))
  out <- capture.output(multi <- fit(2, 1))
  expect_true(any(grepl("joint GLMM optimizer, evaluation", out, fixed = TRUE)))
  single <- fit(1, -1)
  expect_identical(multi$control$threads, 2L)
  expect_equal(fixef(multi), fixef(single), tolerance = 1e-7)
  expect_equal(vcov(multi), vcov(single), tolerance = 1e-7)
  restored <- unserialize(serialize(multi, NULL))
  capture.output(refit <- suppressMessages(update(restored)))
  expect_identical(refit$control$threads, 2L)
  expect_equal(fixef(refit), fixef(multi), tolerance = 1e-7)
})

test_that("bootstrap replicate workers have an independent budget", {
  skip_on_cran()
  old <- options(mixeff.threads = 2L)
  on.exit(options(old), add = TRUE)
  set.seed(7)
  d <- data.frame(g = factor(rep(1:10, each = 8)), x = rnorm(80))
  d$y <- rpois(80, exp(0.3 + 0.4 * d$x + rnorm(10, sd = 0.5)[d$g]))
  fit <- glmm(y ~ x + (1 | g), d, family = poisson(),
              method = "pirls_profiled", control = mm_control(verbose = -1))
  ci <- function(n) confint(fit, method = "bootstrap", nsim = 20, seed = 2, threads = n)
  expect_identical(unclass(ci(1))[, 1:2], unclass(ci(2))[, 1:2])
})
