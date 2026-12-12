# In-the-wild GLMM parity against a *published* lme4::glmer analysis:
# OSF node 538bc Study 3 (statcheck x Open-Practice badges). The committed
# fixture inst/extdata/osf-statcheck-t2.csv is the Period-2 slice (5279 rows,
# 426 groups, 380 Error events); provenance + reconstruction in
# data-raw/osf-statcheck/. Tracked by mote bd-01KT3ZB649HHX4ZYMKTQ5A18XX.
#
# This guards three things at once:
#   (1) joint_laplace tracks glmer on well-conditioned (centered) real-data
#       models  -> assertions below;
#   (2) certified joint-laplace active-Hessian Wald rows match glmer SE/z/p on
#       the same well-conditioned models;
#   (3) the ill-scaled raw-Year fit either agrees with the centered
#       model after certification or clearly reports why it cannot.

osf_statcheck_data <- function() {
  f <- system.file("extdata", "osf-statcheck-t2.csv", package = "mixeff")
  skip_if(!nzchar(f), "osf-statcheck-t2.csv fixture not installed")
  d <- utils::read.csv(f)
  d$Source       <- factor(d$gid)
  d$OpenPractice <- d$OpenData == 1 | d$OpenMaterials == 1 | d$Preregistration == 1
  d$cYear        <- d$Year - 2015L
  d
}

mm_jl <- function() mm_control(verbose = -1, max_feval = 50000L)
ix <- function(b) as.numeric(b[grep(":", names(b))])

test_that("fixture is faithful to the published result (glmer nAGQ=0)", {
  skip_if_not_installed("lme4")
  d <- osf_statcheck_data()
  # raw (uncentered) Year is deliberately ill-scaled here -> lme4 emits a
  # "predictor variables are on very different scales" warning; expected.
  g0 <- suppressWarnings(
    lme4::glmer(Error ~ OpenPractice * Year + (1 | Source), data = d,
                family = binomial("logit"), nAGQ = 0))
  b <- summary(g0)$coefficients["OpenPracticeTRUE:Year", ]
  # paper reported b = 0.7958, Z = 1.825, p = .0679. Loose tolerance by
  # design: nAGQ = 0 on deliberately ill-scaled data is the most
  # optimizer-sensitive glmer path there is, and this line only anchors
  # that we reproduce the published model, not mixeff behavior.
  expect_equal(unname(b["Estimate"]), 0.7958, tolerance = 1e-2)
  expect_equal(unname(b["z value"]), 1.825,  tolerance = 1e-2)
})

test_that("joint_laplace tracks glmer on well-conditioned OSF models", {
  skip_if_not_installed("lme4")
  d <- osf_statcheck_data()
  forms <- list(
    Error ~ OpenPractice + (1 | Source),
    Error ~ OpenPractice * cYear + (1 | Source)
  )
  for (fo in forms) {
    g <- lme4::glmer(fo, data = d, family = binomial("logit"))
    m <- glmm(fo, data = d, family = binomial("logit"),
              method = "joint_laplace", control = mm_jl())
    expect_identical(m$method, "joint_laplace")
    expect_identical(fit_status(m), "converged_interior")
    expect_null(optimizer_certificate(m)$raw$estimator_substitution)
    bg <- unname(lme4::fixef(g))
    bm <- unname(fixef(m))
    expect_equal(length(bm), length(bg))
    expect_lt(max(abs(bm - bg)), 5e-3)                                  # estimates
    expect_lt(abs(as.numeric(logLik(m)) - as.numeric(logLik(g))), 5e-2) # logLik
  }
})

test_that("GLMM Wald standard errors match glmer on OSF statcheck", {
  skip_if_not_installed("lme4")
  d <- osf_statcheck_data()
  fo <- Error ~ OpenPractice + (1 | Source)
  g <- lme4::glmer(fo, data = d, family = binomial("logit"))
  m <- glmm(fo, data = d,
            family = binomial("logit"), method = "joint_laplace",
            control = mm_jl())
  ct <- summary(m, tests = "coefficients")$coef_table
  gt <- summary(g)$coefficients
  p_col <- intersect(c("Pr(>|z|)", "p.value"), names(ct))[1L]

  expect_true(all(ct$method == "asymptotic_wald_z"))
  expect_true(all(is.finite(ct[["Std. Error"]]) & ct[["Std. Error"]] > 0))
  expect_true(all(is.finite(ct[["z value"]])))
  expect_false(is.na(p_col))
  expect_true(all(is.finite(ct[[p_col]]) & ct[[p_col]] >= 0 & ct[[p_col]] <= 1))
  expect_equal(unname(ct[["Std. Error"]]), unname(gt[, "Std. Error"]), tolerance = 5e-3)
  expect_equal(unname(ct[["z value"]]), unname(gt[, "z value"]), tolerance = 5e-2)
  expect_lt(max(abs(unname(ct[[p_col]]) - unname(gt[, "Pr(>|z|)"]))), 5e-3)
})

test_that("raw-Year joint fits report failure or agree with the centered fit", {
  skip_on_cran() # minute-class real-data fits
  d <- osf_statcheck_data()
  mr <- glmm(Error ~ OpenPractice * Year + (1 | Source), data = d,
             family = binomial("logit"), method = "joint_laplace", control = mm_jl())
  expect_true(is.finite(as.numeric(logLik(mr))))

  cert <- optimizer_certificate(mr)$raw
  sub <- cert$estimator_substitution
  out <- capture.output(print(summary(mr)))
  if (!is.null(sub)) {
    expect_identical(sub$requested_method, "joint_laplace")
    expect_identical(sub$effective_method, "fast_pirls_profiled")
    expect_true(nzchar(sub$requested_fit_status %||% ""))
    expect_true(any(grepl("estimator substitution", out, fixed = TRUE)))
  } else if (identical(fit_status(mr), "not_assessed")) {
    # The raw year can make the finite differences too noisy to assess.
    # Require the engine's specific diagnosis, including a valid stop.
    expect_identical(mr$method, "joint_laplace")
    expect_identical(cert$status, "not_assessed")
    expect_true(cert$evidence$optimizer_stop$acceptable_stop)
    expect_true(any(vapply(cert$diagnostics, function(x) {
      identical(x$code, "optimizer_not_assessed") &&
        identical(x$payload$stationarity_check, "free_gradient_kkt_noise_dominated")
    }, logical(1))))
    expect_true(any(grepl("Fit status: not_assessed", out, fixed = TRUE)))
  } else if (identical(fit_status(mr), "not_optimized")) {
    # RC7 retains the joint candidate. Absence of substitution alone
    # does not certify stationarity on the uncentered design.
    expect_identical(mr$method, "joint_laplace")
    expect_true(any(vapply(cert$diagnostics, function(x) {
      identical(x$code, "optimizer_nonconvergence") &&
        identical(x$payload$certification_gap, "stationarity_uncertified")
    }, logical(1))))
    expect_true(any(grepl("Fit status: not_optimized", out, fixed = TRUE)))
  } else {
    expect_identical(fit_status(mr), "converged_interior")
    mc <- glmm(Error ~ OpenPractice * cYear + (1 | Source), data = d,
               family = binomial("logit"), method = "joint_laplace", control = mm_jl())
    expect_identical(fit_status(mc), "converged_interior")
    expect_equal(ix(fixef(mr)), ix(fixef(mc)), tolerance = 5e-3)
  }
})
