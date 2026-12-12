# Inference

``` r

library(mixeff)
```

Mixed-model tests depend on how uncertainty is estimated and which
reference distribution is used. `mixeff` reports the method beside each
p-value, together with its availability and reliability grade. If a
method is unavailable for a fit, the result includes a reason code. The
[inference-method
glossary](https://bbuchsbaum.github.io/mixeff/articles/inference-method-glossary.html)
defines these fields and explains what the grades mean.

This vignette begins with coefficient tests, contrasts, term tests, and
model comparisons for an interior LMM fit. It then covers inference at a
covariance boundary, GLMM methods, and marginal means and comparisons.
The final examples distinguish predictions at particular covariate
values from averages over a reference grid.

## Example model

``` r

fit <- lmm(
  score ~ week + treatment + (1 | clinic),
  clinic_visits,
  control = mm_control(verbose = -1)
)
```

The model estimates differences by week and treatment, while allowing
clinic baselines to vary.

## Coefficient p-values

Start with the ordinary coefficient table.

``` r

coef_table <- summary(fit, tests = "coefficients", method = "auto")$coef_table
knitr::kable(coef_table, digits = 4)
```

|  | Estimate | Std. Error | df | t value | Pr(\>\|t\|) | method |
|:---|---:|---:|---:|---:|---:|:---|
| (Intercept) | 7.6829 | 0.1965 | 12.5655 | 39.1065 | 0.0000 | satterthwaite |
| week | -0.2784 | 0.0260 | 59.0002 | -10.7280 | 0.0000 | satterthwaite |
| treatmentcoached | -0.8995 | 0.2623 | 9.9997 | -3.4298 | 0.0064 | satterthwaite |

The last column tells you the method used for each available p-value.
Here `"auto"` resolved to Satterthwaite, because the fit is interior and
the finite-sample route is feasible.

[`inference_table()`](https://bbuchsbaum.github.io/mixeff/reference/inference_table.md)
returns the rows cached by the engine at fit time. For this fit, they
use asymptotic Wald *z* tests, whose p-values are smaller than the
Satterthwaite values above and whose reliability is marked `low`. Use
this table to inspect the stored results. For reporting,
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`reporting_table()`](https://bbuchsbaum.github.io/mixeff/reference/model_report.md)
apply the method selected by `"auto"` and agree row for row.

``` r

inference_table(fit)
#> Inference table:
#>              term            label        kind   estimate  std_error df
#>       (Intercept)      (Intercept) coefficient  7.6828778 0.19646018 NA
#>              week             week coefficient -0.2783994 0.02595083 NA
#>  treatmentcoached treatmentcoached coefficient -0.8994747 0.26225014 NA
#>  numerator_df denominator_df  statistic statistic_name      p_value
#>            NA             NA  39.106539              z 0.000000e+00
#>            NA             NA -10.727955              z 7.524248e-27
#>            NA             NA  -3.429835              z 6.039485e-04
#>             method    status reliability         reliability_reason
#>  asymptotic_wald_z available         low asymptotic_wald_z_fallback
#>  asymptotic_wald_z available         low asymptotic_wald_z_fallback
#>  asymptotic_wald_z available         low asymptotic_wald_z_fallback
#>  boundary_policy conditioning_applied fixed_components fixed_theta_indices
#>          default                FALSE                                     
#>          default                FALSE                                     
#>          default                FALSE                                     
#>  reason reason_code reason_detail estimability details        notes
#>    <NA>        <NA>          <NA> fixed_co....         asymptot....
#>    <NA>        <NA>          <NA> fixed_co....         asymptot....
#>    <NA>        <NA>          <NA> fixed_co....         asymptot....
```

## Contrasts

[`contrast()`](https://bbuchsbaum.github.io/mixeff/reference/contrast.md)
is the direct route when you know the fixed-effect comparison you want.
This contrast asks whether the coached program differs from usual care.

``` r

L <- c(0, 0, 1)
names(L) <- names(fixef(fit))

contrast(fit, L, method = "satterthwaite")
#> Fixed-effect contrasts:
#>  contrast   estimate rhs std_error       df statistic statistic_name
#>        c1 -0.8994747   0 0.2622501 9.999671 -3.429835              t
#>      p_value        method requested_method    status reliability
#>  0.006440574 satterthwaite    satterthwaite available    moderate
#>                             reliability_reason estimability reason reason_code
#>  satterthwaite_finite_difference_approximation fixed_co....   <NA>        <NA>
#>  reason_detail boundary_policy conditioning_applied fixed_components
#>           <NA>         default                FALSE                 
#>  fixed_theta_indices      details        notes
#>                      list(fam.... Satterth....
```

## Term tests

Use
[`test_effect()`](https://bbuchsbaum.github.io/mixeff/reference/test_effect.md)
for a named fixed-effect term.

``` r

test_effect(fit, "treatment", method = "kenward_roger")
#> Effect tests:
#>       term den_df statistic statistic_name     p_value        method    status
#>  treatment     10 -3.429835              t 0.006440269 kenward_roger available
#> Full audit columns available in `x$table` (13 hidden).
```

Single-model [`anova()`](https://rdrr.io/r/stats/anova.html) gives the
same kind of term-level table.

``` r

anova(fit, type = "III", method = "kenward_roger")
#> Type III Analysis of Variance Table with Kenward-Roger's method
#>            Sum Sq Mean Sq NumDF DenDF F value    Pr(>F)    
#> week      16.2763 16.2763     1    59 115.089 1.776e-15 ***
#> treatment  1.6637  1.6637     1    10  11.764   0.00644 ** 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

`type` selects the term hypothesis. `"III"` (the default) is marginal
Type III: a term’s own contrast columns plus the equally-weighted
average over the levels of every term that contains it. That
construction makes the test invariant to which factor level is the
reference. This is the marginal hypothesis used here for Type III tests.
`"II"` respects marginality; `"I"` is sequential in
[`terms()`](https://rdrr.io/r/stats/terms.html) order.

There is a fourth value, `"block"`, for the raw coefficient block of
each term. Under treatment coding that is the *simple effect at the
other factors’ reference levels* — a legitimate quantity, but not Type
III. On an unbalanced design the two can disagree sharply: on the
package’s test fixture the same fit gives F = 0.29 for a main effect
under `"block"` and F = 49.95 under `"III"`. Use `"block"` for the
coefficient-block hypothesis and `"III"` for the marginal hypothesis.

## Model comparisons

For nested fixed-effect comparisons, fit the reduced model and compare
it with the full model.

``` r

reduced <- lmm(
  score ~ week + (1 | clinic),
  clinic_visits,
  control = mm_control(verbose = -1)
)

compare(reduced, fit)
#> Model comparison:
#>  model                                     formula nobs df    logLik deviance
#>     m1             score ~ 1 + week + (1 | clinic)   72  4 -47.83234 95.66467
#>     m2 score ~ 1 + week + treatment + (1 | clinic)   72  5 -43.16629 86.33259
#>        AIC      BIC delta_aic delta_bic  REML refit         fit_status delta_df
#>  103.66467 112.7713  7.332086   5.05542 FALSE  TRUE converged_interior       NA
#>   96.33259 107.7159  0.000000   0.00000 FALSE  TRUE converged_interior        1
#>       LRT     p_value         method          status reason reason_code
#>        NA          NA asymptotic_lrt reference_model               <NA>
#>  9.332086 0.002251758 asymptotic_lrt       available               <NA>
#>      comparison_class lrt_available information_criteria_available
#>                  <NA>         FALSE                           TRUE
#>  nested_fixed_effects          TRUE                           TRUE
#>  requires_ml_refit loglik_within_optimizer_tol rust_method rust_refit_policy
#>              FALSE                       FALSE        auto             never
#>              FALSE                       FALSE        auto             never
```

By default,
[`compare()`](https://bbuchsbaum.github.io/mixeff/reference/compare.md)
reports an asymptotic likelihood-ratio test. When fixed-effect models
fitted by REML are compared, it refits them by ML and records that
change; it does not apply Satterthwaite degrees of freedom. For a
simulation-based comparison, request the bootstrap. The bootstrap
p-value is `(b + 1) / (successful + 1)`, where `b` counts replicates at
or above the observed statistic and `successful` counts the refits that
completed with a finite statistic — equal to `nsim` only when every
replicate succeeds, as it does in these seeded runs. At `nsim = 10`, the
smallest reportable value is therefore 1/11. Increase `nsim` for an
analysis, and inspect the Monte Carlo standard error.

``` r

compare(reduced, fit, method = "bootstrap", nsim = 10, seed = 7)
#> Model comparison:
#>  model                                     formula nobs df    logLik deviance
#>     m1             score ~ 1 + week + (1 | clinic)   72  4 -47.83234 95.66467
#>     m2 score ~ 1 + week + treatment + (1 | clinic)   72  5 -43.16629 86.33259
#>        AIC      BIC delta_aic delta_bic  REML refit         fit_status delta_df
#>  103.66467 112.7713  7.332086   5.05542 FALSE  TRUE converged_interior       NA
#>   96.33259 107.7159  0.000000   0.00000 FALSE  TRUE converged_interior        1
#>       LRT    p_value                   method          status
#>        NA         NA           asymptotic_lrt reference_model
#>  9.332086 0.09090909 parametric_bootstrap_lrt       available
#>                                                     reason reason_code
#>                                                                   <NA>
#>  parametric bootstrap LRT (10/10 replicates, MCSE=0.09091)        <NA>
#>      comparison_class lrt_available information_criteria_available
#>                  <NA>         FALSE                           TRUE
#>  nested_fixed_effects          TRUE                           TRUE
#>  requires_ml_refit loglik_within_optimizer_tol rust_method rust_refit_policy
#>              FALSE                       FALSE        auto             never
#>              FALSE                       FALSE        auto             never
```

## When standard p-values are not well justified

Convergence alone does not establish that a test’s reference
distribution is appropriate. In particular, variance components
estimated at zero or perfect correlations among random effects can
produce a singular covariance estimate. These boundary solutions affect
the assumptions behind some tests.

[`vignette("convergence")`](https://bbuchsbaum.github.io/mixeff/articles/convergence.md)
explains boundary and singular fits and how to identify them. Here we
examine the consequences for inference.

Self and Liang (1987) showed that likelihood-ratio statistics do not
necessarily follow their usual chi-square reference distributions when a
parameter lies on the boundary of its parameter space. Stram and Lee
(1994) specialized this issue to variance components in linear mixed
models. Kenward and Roger (1997) derived their fixed-effect adjustment
from a Taylor expansion of the variance estimator; that derivation
assumes a regular interior solution for the variance parameters, and at
a boundary those derivatives may not exist or may not behave regularly.
Parametric bootstrap methods have a long history as the better-supported
route in this setting; Halekoh and Højsgaard (2014) implemented them in
`pbkrtest` for small-sample and boundary cases.

`mixeff` records these limitations in the inference results. Asymptotic
rows include reasons such as `asymptotic_wald_z_fallback`, unavailable
methods have specific reason codes, and bootstrap results identify their
simulation method.

This small repeated-measures example has subject-specific intercepts and
slopes that are nearly collinear by construction — enough to produce a
reduced-rank random-effect covariance estimate.

``` r

sfit <- lmm(
  rt ~ days + (1 + days | subj),
  sleep_like,
  control = mm_control(verbose = -1)
)

fit_status(sfit)
#> [1] "converged_reduced_rank"
is_singular(sfit)
#> [1] TRUE
```

## Checking method availability

Before testing a term, use
[`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md)
to check which methods are available, why others are unavailable, and
their approximate computational cost. The function describes the options
without ranking them.

The printed table explains each method’s status. Scripts can use the
corresponding codes in `routes$table`; the [inference-method
glossary](https://bbuchsbaum.github.io/mixeff/articles/inference-method-glossary.html)
defines their values.

``` r

routes <- inference_options(sfit, "days", nsim = 200)
routes
#> Inference options (fit_status: converged_reduced_rank, REML: TRUE):
#>             method boundary_policy                          display_status
#>  asymptotic_wald_z         default                                runs now
#>      satterthwaite         default                     refused on this fit
#>      kenward_roger         default                     refused on this fit
#>          bootstrap         default                                runs now
#>      bootstrap_lrt         default                     refused on this fit
#>  cluster_bootstrap         default                     refused on this fit
#>         profile_ci         default                     refused on this fit
#>      satterthwaite      active_set explicit opt-in; engine checks required
#>      kenward_roger      active_set explicit opt-in; engine checks required
#>                                                                 display_reason
#>                                                     asymptotic wald z fallback
#>                            variance-parameter derivative undefined at boundary
#>                            variance-parameter derivative undefined at boundary
#>                                       calibrated by nsim and Monte Carlo error
#>                                    requires an ML fit; refit with REML = FALSE
#>  cluster resampling reports estimator distributions, not fixed-effect p-values
#>                            profile intervals are not certified at the boundary
#>         conditional on selected zero variances; low reliability if conditioned
#>         conditional on selected zero variances; low reliability if conditioned
#>                                                                                                                          what_to_do_next
#>                                                                                                                             summary(fit)
#>                                  Use asymptotic_wald_z or bootstrap; simplify the random-effects structure if the boundary is unintended
#>                                  Use asymptotic_wald_z or bootstrap; simplify the random-effects structure if the boundary is unintended
#>                                                  test_effect(fit, term, method = 'bootstrap', bootstrap = bootstrap_control(nsim = 200))
#>  Refit with lmm(..., REML = FALSE), then run test_effect(fit, term, method = 'bootstrap_lrt', bootstrap = bootstrap_control(nsim = 200))
#>                                                                                 Use bootstrap or bootstrap_lrt for fixed-effect p-values
#>                                  Use asymptotic_wald_z or bootstrap; simplify the random-effects structure if the boundary is unintended
#>                                                         test_effect(fit, term, method = 'satterthwaite', boundary_policy = 'active_set')
#>                                                         test_effect(fit, term, method = 'kenward_roger', boundary_policy = 'active_set')
#>                    approx_cost current
#>                      immediate    TRUE
#>                      immediate   FALSE
#>                      immediate   FALSE
#>  200 model refits (nsim = 200)   FALSE
#>  400 model refits (nsim = 200)   FALSE
#>                              -   FALSE
#>            slow profile refits   FALSE
#>               numerical checks   FALSE
#>               numerical checks   FALSE
#> 
#> Use `<obj>$table` for raw enum columns (`expected_status`, `expected_reliability_reason`) and notes.
```

For this fit, the Wald test is available as a low-reliability asymptotic
fallback. `mixeff` withholds Satterthwaite and Kenward–Roger tests
because the variance parameters are on a boundary, outside the interior
setting assumed by these approximations. The reason codes are
`satterthwaite_unavailable_at_boundary` and
`kenward_roger_unavailable_at_boundary`.

This restriction reflects the package’s validated-support policy. Other
packages, including `lmerTest`, compute degrees of freedom for this
example; the restriction alone does not establish that their results are
wrong.

The parametric bootstrap route can run and is the documented
fixed-effect testing route for this fit. The bootstrap LRT route is
refused here because this model was fit by REML, while that route
requires an ML fit (`bootstrap_lrt_requires_ml`). The cluster bootstrap
route is refused for fixed-effect p-values because its current target is
an estimator distribution, not a null hypothesis test. Profile
confidence intervals are not certified for this boundary fit
(`profile_ci_unavailable_at_boundary`).

``` r

inference_table(sfit)$table[, c("term", "method", "status",
                                "reliability", "reliability_reason")]
#>          term            method    status reliability
#> 1 (Intercept) asymptotic_wald_z available         low
#> 2        days asymptotic_wald_z available         low
#>           reliability_reason
#> 1 asymptotic_wald_z_fallback
#> 2 asymptotic_wald_z_fallback
```

`asymptotic_wald_z_fallback` on these rows is the engine’s reason: a *t*
reference distribution was the target, the degrees of freedom could not
be computed at this boundary fit, and a standard normal was substituted
— the row is therefore graded `low`. The *z* test drops the
finite-sample correction, so its p-values can be too small in finite
samples.

Availability and reliability are separate fields. A method may return a
result with low reliability; an unavailable method returns a reason
code. Check both fields when assembling a report.

### Explicit conditional inference for independent zero variances

`boundary_policy = "active_set"` requests Satterthwaite or Kenward–Roger
inference conditional on the variance components that the engine
certifies as zero. It supports unweighted REML LMMs with estimated
residual sigma and independent scalar or diagonal random effects, such
as `(1 + x || subject)`. The correlated singular model above is outside
this support. ML and weighted boundary fits are also refused. The engine
checks the optimizer stop, covariance scores, and restricted curvature
before reporting a p-value.

Here every group has the same centered response pattern, so the fitted
random-intercept variance is zero. Conditional inference agrees with the
intercept-only linear model, whose residual degrees of freedom are 39.

``` r

zero_data <- data.frame(
  y = rep(c(-2, -1, 1, 2), 10),
  group = factor(rep(seq_len(10), each = 4))
)
zero_fit <- lmm(y ~ 1 + (1 | group), zero_data,
                control = mm_control(verbose = -1))
conditional <- inference_table(zero_fit, method = "satterthwaite",
                                boundary_policy = "active_set")
conditional$table[, c("term", "df", "p_value", "boundary_policy",
                       "conditioning_applied", "fixed_components", "reliability")]
#>          term df p_value boundary_policy conditioning_applied fixed_components
#> 1 (Intercept) 39       1      active_set                 TRUE     0:group[....
#>   reliability
#> 1         low
summary(zero_fit, method = "kenward_roger", boundary_policy = "active_set")
#> Linear mixed model fit by REML
#> Formula: y ~ 1 + (1 | group)
#> Fit status: converged_reduced_rank
#> 
#>  Groups   Name        Std.Dev.           
#>  group    (Intercept) 0.0000   [boundary]
#>  Residual             1.6013             
#> [boundary]: variance component is at the boundary of the parameter space.
#> 
#> Fixed effects:
#>             Estimate Std. Error df t value Pr(>|t|)        method
#> (Intercept)        0  0.2531848 39       0        1 kenward_roger
#> 
#> Boundary policy: active_set; conditioning applied: yes
#> Selected zero components: 0:group[(Intercept)]
#> Conditional on the selected covariance structure; selection uncertainty is not included. Reliability: low.
#> 
#> Inference status:
#>         term        method    status reliability          reliability_reason
#>  (Intercept) kenward_roger available         low kenward_roger_approximation
#> 
#> Notes:
#>   Kenward-Roger adjusted covariance and denominator df computed from response-space Sigma/G components
#>   boundary_active_set; conditional on selected covariance structure; selection uncertainty not included
```

The same option applies to
`contrast(fit, L, method = "satterthwaite", boundary_policy = "active_set")`
and
`test_effect(fit, "term", method = "kenward_roger", boundary_policy = "active_set")`,
including joint tests of multi-coefficient terms. The fitted model is
unchanged. On an interior fit, the ordinary requested method runs and
`conditioning_applied` is `FALSE`.

These results treat the selected zero variances as known. They exclude
uncertainty from selecting that structure using the same data and are
graded `low`. Agreement with a reduced model checks the calculation; it
does not establish unconditional Type I error control. Inspect
`conditioning_applied`, `fixed_components`, `status`, `reason`, and
`notes` when reporting results. `fixed_theta_indices` retains the
engine’s zero-based parameter indices. The complete engine result is
available in each row’s `details$boundary`.

The default policy and `method = "auto"` keep their existing behavior.
Active-set inference requires an explicit finite-sample method;
combining it with `"auto"`, `"asymptotic"`, or a bootstrap method is an
error. Unsupported model structures and failed numerical checks return a
refusal with no p-value, even if ordinary inference would have been
available.
[`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md)
lists these opt-in routes as requiring engine checks.

## Parametric bootstrap tests

For the fixed-effect term `days`, request the parametric bootstrap route
explicitly. Here the bootstrap target is a fixed-effect null model.
`mixeff` simulates data under the null hypothesis for the tested term,
refits the model to each simulated data set, and compares the observed
test statistic with the bootstrap reference distribution.

The small `nsim` value keeps this example quick, but the result receives
a `low` reliability grade because it uses few replicates. Under the
package’s grading convention, a certified bootstrap receives `moderate`
reliability with at least 999 successful replicates and a finite Monte
Carlo standard error. The glossary gives the full rubric.

This bootstrap estimates a null distribution by simulation, avoiding the
interior-parameter assumptions of the degrees-of-freedom approximations
withheld for this fit.

``` r

term_boot <- test_effect(
  sfit,
  "days",
  method = "bootstrap",
  bootstrap = bootstrap_control(nsim = 50, seed = 1)
)

term_boot$table[, c("term", "statistic_name", "p_value", "method",
                    "status", "reliability", "reliability_reason")]
#>   term statistic_name    p_value    method    status reliability
#> 1 days              t 0.01960784 bootstrap available         low
#>                 reliability_reason
#> 1 parametric_bootstrap_monte_carlo
```

The result row includes the p-value and method label.

The result also carries a bootstrap payload in `details`, including the
requested number of replicates, the number of successful refits, the
boundary rate among bootstrap refits, and the Monte Carlo standard
error.

``` r

run <- term_boot$table$details[[1]]$bootstrap
data.frame(
  requested_replicates = run$requested_replicates,
  successful_replicates = run$successful_replicates,
  boundary_rate = round(run$boundary_rate, 3),
  mcse = round(run$mcse, 4)
)
#>   requested_replicates successful_replicates boundary_rate   mcse
#> 1                   50                    50          0.64 0.0196
```

The boundary rate reports how often bootstrap refits ended on a
covariance boundary. These refits may have succeeded; the rate should be
read separately from the failure count.

With `nsim = 50`, the bootstrap p-value is also necessarily coarse. For
example, a p-value of about 0.0196 corresponds to the smallest non-zero
value possible under a common plus-one bootstrap adjustment,
`1 / (successful + 1)` — here all 50 replicates succeeded, as the
accounting above shows, so 1/51. Use more replicates when the p-value
itself will be reported or compared with a decision threshold.

## Bootstrap confidence intervals

For fixed-effect confidence intervals, use
`confint(method = "bootstrap")`. This bootstrap has a different target
from the fixed-effect test above. It simulates from the full fitted
model and summarizes the resulting estimator distribution. That target
is appropriate for percentile-style confidence intervals and
diagnostics, but it is not the same as a null distribution for a
fixed-effect p-value.

``` r

ci <- confint(
  sfit,
  parm = "days",
  method = "bootstrap",
  bootstrap = bootstrap_control(nsim = 50, seed = 2)
)

ci
#> Confidence intervals:
#>         2.5 %   97.5 %
#> days 7.589001 10.68777
#> method: bootstrap_full_model_distribution
#> interval: percentile
#> status: available
#> 
#> Bootstrap run:
#>  parameter requested successful failed_refits boundary_rate seed
#>       days        50         50             0           0.7    2
#> notes:
#>   - full-model bootstrap distributions do not certify fixed-effect
#>         hypothesis-test p-values
#>   - 35 successful bootstrap refit(s) ended on a covariance boundary
#> Full bootstrap payload available in `attr(x, "bootstrap")`.
```

The attached bootstrap payload records what was simulated and why the
interval should not be reinterpreted as a fixed-effect hypothesis test.

``` r

payload <- attr(ci, "bootstrap")[[1]]
payload$metadata$target$kind
#> [1] "full_model_distribution"
payload$metadata$notes
#> [[1]]
#> [1] "full-model bootstrap distributions do not certify fixed-effect hypothesis-test p-values"
#> 
#> [[2]]
#> [1] "35 successful bootstrap refit(s) ended on a covariance boundary"
```

`test_effect(..., method = "bootstrap")` simulates under a fixed-effect
null hypothesis to obtain a p-value.
`confint(..., method = "bootstrap")` simulates under the full fitted
model to obtain an interval. The two procedures use different reference
distributions, so one result cannot be reconstructed from the other.

## Cluster bootstrap

Cluster resampling is available as an estimator-distribution target. It
resamples grouping levels and summarizes how estimates vary across those
resamples.

The current implementation does not use cluster resampling to test
fixed-effect null hypotheses. A request for a cluster-bootstrap p-value
therefore returns an unavailable result with a reason code.

``` r

cluster_row <- test_effect(
  sfit,
  "days",
  method = "cluster_bootstrap",
  group = "subj"
)

cluster_row$table[, c("term", "method", "status", "p_value", "reason_code")]
#>   term            method       status p_value
#> 1 days cluster_bootstrap not_assessed      NA
#>                                      reason_code
#> 1 bootstrap_cluster_resample_p_value_unavailable
```

## Variance-component boundary tests

The boundary likelihood-ratio route is for random-effect variance
components, not ordinary fixed effects.

This is a different testing problem. For a variance component, the null
hypothesis can put the parameter exactly on the boundary of the
parameter space, because variances cannot be negative. In the simplest
one-component case, the *asymptotic* reference distribution is the
Self-Liang 50:50 mixture, `0.5 * chi-square(0) + 0.5 * chi-square(1)`.
In finite samples the true null distribution puts more mass at zero than
the mixture, so the test runs conservative (Crainiceanu and Ruppert
2004); with 18 subjects here, read a marginal mixture p-value with that
in mind. A comparison that adds only correlation parameters — `(x || g)`
against `(x | g)` — has no boundary (a zero correlation is interior), so
it is referred to the ordinary chi-square, as
[`anova()`](https://rdrr.io/r/stats/anova.html) does.

Fit a simpler random-intercept model by ML:

``` r

ri_fit <- lmm(
  rt ~ days + (1 | subj),
  sleep_like,
  REML = FALSE,
  control = mm_control(verbose = -1)
)

re_lrt <- test_random_effect(ri_fit, "subj", method = "boundary_lrt")
re_lrt
#> Random-effect variance-component test:
#>        term group statistic statistic_name p_value
#>  (1 | subj)  subj  178.8188 chi_bar_square       0
#>                     reference_distribution    status reason_code
#>  0.5 * chi-square(0) + 0.5 * chi-square(1) available        <NA>
```

``` r

reporting_table(re_lrt)$table[, c("term", "statistic", "p_value",
                                  "reference_distribution", "status")]
#>         term statistic p_value                    reference_distribution
#> 1 (1 | subj)  178.8188       0 0.5 * chi-square(0) + 0.5 * chi-square(1)
#>      status
#> 1 available
```

The reporting table keeps the reference distribution attached to the
result.

Asking for the same method on a fixed effect returns a typed refusal.

``` r

fixed_boundary <- test_effect(ri_fit, "days", method = "boundary_lrt")
fixed_boundary$table[, c("term", "method", "status", "reason_code")]
#>   term         method      status                                  reason_code
#> 1 days not_applicable unsupported boundary_lrt_not_applicable_to_fixed_effects
```

The mixture reference distribution applies when the null hypothesis
places a variance component on a boundary. Testing an ordinary
fixed-effect coefficient does not impose that restriction, so this
method is unavailable for fixed-effect tests.

## Profile confidence intervals

`confint(fit, method = "profile")` returns lme4’s rows: `.sig01`, …
(random-effect standard deviations and correlations, numbered in lme4’s
term order), `.sigma`, then the fixed effects. As in lme4, the profile
is of the ML deviance, so a REML fit’s intervals are those of its ML
refit, fixed effects included. The engine’s relative-Cholesky `theta`
rows (profiled on the fit’s own criterion) stay in the attached table.
Large models can pass `threads =`; the intervals are identical for every
thread count.

``` r

prof <- confint(fit, method = "profile")
prof
#> Confidence intervals:
#>                       2.5 %     97.5 %
#> .sig01            0.2469336  0.6399050
#> .sigma            0.3149774  0.4510658
#> (Intercept)       7.3039685  8.0617870
#> week             -0.3296535 -0.2271452
#> treatmentcoached -1.4088634 -0.3900860
#> method: profile_likelihood
#> status: available
attr(prof, "mm_profile")$table[
  ,
  c("parameter", "parameter_kind", "lower", "upper", "profiled_criterion")
]
#>          parameter parameter_kind      lower      upper profiled_criterion
#> 1           .sig01             sd  0.2469336  0.6399050                 ML
#> 2           .sigma          sigma  0.3149774  0.4510658                 ML
#> 3      (Intercept)           beta  7.3039685  8.0617870                 ML
#> 4             week           beta -0.3296535 -0.2271452                 ML
#> 5 treatmentcoached           beta -1.4088634 -0.3900860                 ML
#> 6           theta1          theta  0.6712410  2.0292158               REML
```

On boundary fits, profile intervals are refused outright
(`profile_ci_unavailable_at_boundary`), as the route map above showed.

## GLMM inference

For generalized linear mixed models, the available inference depends on
the estimator and the fitted covariance. The default,
`method = "joint_laplace"`, uses glmer’s joint Laplace objective and
supports Wald inference when the covariance passes the engine’s checks.
The opt-in `method = "pirls_profiled"` (lme4’s `nAGQ = 0` analogue; also
used, with a notice, for negative-binomial families and `nAGQ > 1`) is a
fast profiled PIRLS fitter: it returns point estimates, fitted values,
and variance components, but **withholds Wald standard errors, z
statistics, p-values, and confidence intervals unless the
working-Hessian approximation is explicitly requested**. Its covariance
payload is a working Hessian the engine does not certify, and the
engine’s own documentation warns that the profiled path is a different
statistical approximation than `glmer()`’s joint Laplace fit — it can be
less accurate for overdispersed models and models with observation-level
random effects.

The following options differ in their assumptions and computational
cost. Use
[`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md)
to check their availability for a particular fit:

1.  **Certified joint Wald.** The default `method = "joint_laplace"`;
    standard errors, z tests, and Wald intervals come from a covariance
    the engine certifies. See
    [`vignette("glmm")`](https://bbuchsbaum.github.io/mixeff/articles/glmm.md)
    for a worked example and a comparison with `glmer()`.
2.  **Parametric bootstrap.** `confint(fit, method = "bootstrap")`
    restores the fitted template, simulates responses and refits the
    same effective estimator. Both profiled and joint-Laplace fits are
    supported. A joint replicate that cannot retain its estimator is
    counted as failed. The route works for every supported family,
    including negative binomial, and costs `nsim` refits. Inspect the
    successful/failed counts and Monte Carlo error attached to the
    result; a finite interval alone does not establish calibration.
3.  **Working-Hessian approximation, explicit opt-in.** For exploration
    and screening only. Each result row is labeled
    `wald_z_working_hessian` with status `available_noninferential` and
    grade `moderate`; `inference_options(fit)` states the caveat and the
    invocation, and the aphantasia reproduction article
    (<https://bbuchsbaum.github.io/mixeff/articles/reproducing-aphantasia.html>)
    is the worked example of why this route is opt-in.

For reporting, use joint-Laplace Wald inference when available, or the
parametric bootstrap. The working-Hessian approximation remains
exploratory.

For this simulated binomial GLMM fitted by the profiled estimator,
[`summary()`](https://rdrr.io/r/base/summary.html) prints the estimates
and withholds the inference columns:

``` r

gfit <- glmm(
  y ~ x + (1 | g),
  trials,
  family = binomial(),
  method = "pirls_profiled",
  control = mm_control(verbose = -1)
)

gtab <- summary(gfit, tests = "coefficients")$coef_table
gtab
#>               Estimate Std. Error statistic p.value       method
#> (Intercept) -0.3993006         NA        NA      NA not_computed
#> x            0.6448091         NA        NA      NA not_computed
```

A Wald [`confint()`](https://rdrr.io/r/stats/confint.html) call on the
same fit raises a typed condition with the reason for withholding the
intervals:

``` r

err <- tryCatch(confint(gfit), error = identity)
class(err)[[1L]]
#> [1] "mm_inference_unavailable"
writeLines(strwrap(conditionMessage(err), width = 72))
#> confint() Wald intervals are withheld for this GLMM estimator: the
#> engine does not certify the profiled working-Hessian covariance for
#> Wald inference. Use confint(fit, method = "bootstrap") for
#> parametric-bootstrap intervals (all supported families), or refit with
#> method = "joint_laplace" for certified Wald inference (not available
#> for negative binomial). inference_options(fit) lists every route.
```

The bootstrap route works on the same fit, and the interval carries its
accounting: requested, successful, and failed replicate counts,
replicate-SD standard errors, the Monte Carlo SE, and a reliability
grade. The replicate floor for a `moderate` grade is the rubric’s
999-successful-replicates convention (see the glossary linked above);
the small, seeded run below stays `low` by that rubric.

``` r

gci <- confint(gfit, method = "bootstrap", nsim = 30, seed = 42)
gci
#>                  2.5 %    97.5 %
#> (Intercept) -0.9733695 0.3359715
#> x            0.1702030 1.2433526
#> attr(,"mm_method")
#> [1] "glmm_parametric_bootstrap_percentile"
#> attr(,"mm_estimator")
#> [1] "pirls_profiled"
#> attr(,"mm_bootstrap")
#> attr(,"mm_bootstrap")$requested
#> [1] 30
#> 
#> attr(,"mm_bootstrap")$successful
#> [1] 30
#> 
#> attr(,"mm_bootstrap")$failed
#> [1] 0
#> 
#> attr(,"mm_bootstrap")$seed
#> [1] 42
#> 
#> attr(,"mm_bootstrap")$threads
#> [1] 1
#> 
#> attr(,"mm_bootstrap")$template
#> attr(,"mm_bootstrap")$template$effective_method
#> [1] "fast_pirls_profiled"
#> 
#> attr(,"mm_bootstrap")$template$estimation_method
#> [1] "fast_pirls_profiled"
#> 
#> attr(,"mm_bootstrap")$template$n_agq
#> [1] 1
#> 
#> attr(,"mm_bootstrap")$template$objective_definition
#> [1] "profiled_glmm_deviance"
#> 
#> attr(,"mm_bootstrap")$template$optimizer
#> [1] "cobyla"
#> 
#> attr(,"mm_bootstrap")$template$optimizer_backend
#> [1] "native"
#> 
#> attr(,"mm_bootstrap")$template$optimizer_convergence_status
#> [1] "converged"
#> 
#> attr(,"mm_bootstrap")$template$optimizer_feval
#> [1] 20
#> 
#> attr(,"mm_bootstrap")$template$optimizer_fit_log_len
#> [1] 20
#> 
#> attr(,"mm_bootstrap")$template$optimizer_status
#> [1] "FTOL_REACHED"
#> 
#> attr(,"mm_bootstrap")$template$requested_method
#> [1] "fast_pirls_profiled"
#> 
#> attr(,"mm_bootstrap")$template$response_constants
#> [1] "dropped"
#> 
#> 
#> attr(,"mm_bootstrap")$template_objective
#> [1] 179.4842
#> 
#> attr(,"mm_bootstrap")$replicate_estimator_policy
#> [1] "preserve_effective_or_fail"
#> 
#> attr(,"mm_bootstrap")$std_errors
#> (Intercept)           x 
#>   0.3686496   0.2926142 
#> 
#> attr(,"mm_bootstrap")$mcse
#> [1] 0.0673059
#> 
#> attr(,"mm_bootstrap")$reliability
#> attr(,"mm_bootstrap")$reliability$reliability
#> [1] "low"
#> 
#> attr(,"mm_bootstrap")$reliability$reason
#> [1] "bootstrap_insufficient_replicates"

acct <- attr(gci, "mm_bootstrap")
data.frame(
  requested = acct$requested,
  successful = acct$successful,
  failed = acct$failed,
  mcse = round(acct$mcse, 4),
  reliability = acct$reliability$reliability
)
#>   requested successful failed   mcse reliability
#> 1        30         30      0 0.0673         low
attr(gci, "mm_method")
#> [1] "glmm_parametric_bootstrap_percentile"
```

The estimator mechanics — how the two estimators differ, the `nAGQ`
sensitivity check, and the joint-Laplace parity with `glmer()` — are
covered in
[`vignette("glmm")`](https://bbuchsbaum.github.io/mixeff/articles/glmm.md).
If a `joint_laplace` request does not certify and the engine returns a
labelled fallback fit, that substitution is a typed record with its own
notices; see
[`vignette("convergence")`](https://bbuchsbaum.github.io/mixeff/articles/convergence.md).

## Estimands: what are you averaging?

A treatment coefficient need not summarize treatment differences across
all covariate values. With treatment coding and interactions,
`fixef(fit)["trtactive"]` gives the treatment difference at the
reference levels of interacting factors and at zero for interacting
numeric predictors. To calculate a broader summary, first specify the
quantity you want to estimate. Four common choices are:

1.  **A prediction at a covariate cell** — the model’s fixed-effect
    prediction at one row of the reference grid. This is what
    [`mm_predictions()`](https://bbuchsbaum.github.io/mixeff/reference/mm_grid.md)
    returns.
2.  **An equal-weight reference-grid average** — the average of cell
    predictions over the grid, weighting every cell equally regardless
    of how many observations fall in it. This is what
    [`mm_means()`](https://bbuchsbaum.github.io/mixeff/reference/mm_grid.md)
    returns, and what
    [`mm_comparisons()`](https://bbuchsbaum.github.io/mixeff/reference/mm_grid.md)
    differences.
3.  **An empirical-distribution average** — the average of predictions
    over observed covariate rows. For a fixed-effect average comparable
    to the grid summaries, average `predict(fit, re.form = NA)`; supply
    weights explicitly if rows should not contribute equally. Default
    predictions include fitted random effects and target a different
    summary.
4.  **A causal average treatment effect** — the expected difference in
    potential outcomes under treatment versus control. Only this one is
    a causal quantity, and no mixed-model contrast supplies it by
    itself: it requires identification assumptions (randomization, or
    conditional ignorability given the model’s covariates) that are
    properties of the study design, not of the fit.

The first three are model-based summaries with different choices of
covariate values and weights. The functions below compute (1) and (2)
with standard errors from the fixed-effect covariance. Whether any of
them deserves a causal reading is a question about the design, and the
fitted model does not certify it.

`mixeff` computes these with four functions —
[`mm_grid()`](https://bbuchsbaum.github.io/mixeff/reference/mm_grid.md),
[`mm_predictions()`](https://bbuchsbaum.github.io/mixeff/reference/mm_grid.md),
[`mm_means()`](https://bbuchsbaum.github.io/mixeff/reference/mm_grid.md),
[`mm_comparisons()`](https://bbuchsbaum.github.io/mixeff/reference/mm_grid.md)
— that route all inference through the same machinery as
[`contrast()`](https://bbuchsbaum.github.io/mixeff/reference/contrast.md).
Each row in the returned table carries `method`, `status`,
`reliability`, and `reason` columns identifying the calculation and its
qualifications (defined in the glossary linked above).

### The study

A rehabilitation trial assigns patients to coached or usual-care
treatment. Each patient is assessed before and after the intervention.
Patients are grouped within clinics.

``` r

head(rehab)
#>   subj clinic     trt time    score
#> 1   S1     C1 control  pre 50.83695
#> 2   S1     C1 control post 46.17501
#> 3   S2     C1 control  pre 50.35095
#> 4   S2     C1 control post 46.31640
#> 5   S3     C1 control  pre 51.03367
#> 6   S3     C1 control post 47.24603
```

Clinics are not balanced between treatment arms: clinic C1 has five
control patients and one active, clinic C3 the reverse. So raw group
means also reflect clinic effects: each arm’s mean gives more weight to
the clinics that contribute more of its observations. Thus a raw
`tapply(rehab$score, rehab$trt, mean)` will not answer the treatment
question.

``` r

rfit <- lmm(
  score ~ trt * time + (1 | clinic) + (1 | subj),
  rehab,
  control = mm_control(verbose = -1)
)
summary(rfit, tests = "coefficients")
#> Linear mixed model fit by REML
#> Formula: score ~ trt * time + (1 | clinic) + (1 | subj)
#> Fit status: converged_interior
#> 
#>  Groups   Name        Std.Dev.
#>  subj     (Intercept) 0.57340 
#>  clinic   (Intercept) 1.12591 
#>  Residual             0.39989 
#> 
#> Fixed effects:
#>                     Estimate Std. Error        df    t value  Pr(>|t|)
#> (Intercept)        51.871482  0.6018245  3.423972  86.190373 7.785e-07
#> trtactive          -1.971661  0.3156837 25.430248  -6.245686 1.445e-06
#> timepost           -3.962867  0.1632536 22.000010 -24.274304   < 1e-16
#> trtactive:timepost -2.818065  0.2308754 22.000010 -12.206000 2.865e-11
#>                           method
#> (Intercept)        satterthwaite
#> trtactive          satterthwaite
#> timepost           satterthwaite
#> trtactive:timepost satterthwaite
#> 
#> Inference status:
#>                term        method    status reliability
#>         (Intercept) satterthwaite available    moderate
#>           trtactive satterthwaite available    moderate
#>            timepost satterthwaite available    moderate
#>  trtactive:timepost satterthwaite available    moderate
#>                             reliability_reason
#>  satterthwaite_finite_difference_approximation
#>  satterthwaite_finite_difference_approximation
#>  satterthwaite_finite_difference_approximation
#>  satterthwaite_finite_difference_approximation
#> 
#> Notes:
#>   Satterthwaite denominator df computed from analytic vcov_beta Jacobian and finite-difference deviance Hessian over varpar
```

The interaction coefficient `trtactive:timepost` tells you the
*additional* post-treatment change for the active arm relative to
control. Use the functions below to calculate cell means and averages
over cells.

### Reference grids with `mm_grid()`

[`mm_grid()`](https://bbuchsbaum.github.io/mixeff/reference/mm_grid.md)
constructs the cross-product of all fixed-predictor levels. By default,
factor predictors expand to all their levels; numeric predictors
collapse to their mean.

``` r

grd <- mm_grid(rfit, specs = ~ trt * time)
grd
#> Marginal grid:
#>      trt time
#>  control  pre
#>   active  pre
#>  control post
#>   active post
```

The grid has four rows — one for each treatment × timepoint cell — and
retains the model matrix needed for inference.

### Cell predictions with `mm_predictions()`

[`mm_predictions()`](https://bbuchsbaum.github.io/mixeff/reference/mm_grid.md)
evaluates the fixed-effect prediction at each grid row, with a
confidence interval from the certified covariance. These are estimand
(1): the four population-level cell means.

``` r

preds <- mm_predictions(rfit, specs = ~ trt * time)
preds$table[, c("label", "estimate", "conf_low", "conf_high", "method")]
#>                    label estimate conf_low conf_high        method
#> 1  trt=control, time=pre 51.87148 50.08363  53.65934 satterthwaite
#> 2   trt=active, time=pre 49.89982 48.11197  51.68768 satterthwaite
#> 3 trt=control, time=post 47.90862 46.12076  49.69647 satterthwaite
#> 4  trt=active, time=post 43.11889 41.33103  44.90674 satterthwaite
```

The `method` column identifies the inference used for each row.

### Marginal means with `mm_means()`

Marginal means average the reference grid over dimensions you want to
collapse — estimand (2), the equal-weight reference-grid average. Here:
average over timepoints to get a treatment-level summary.

``` r

mt <- mm_means(rfit, specs = ~ trt)
mt$table[, c("label", "estimate", "conf_low", "conf_high", "method")]
#>         label estimate conf_low conf_high        method
#> 1 trt=control 49.89005 48.08624  51.69385 satterthwaite
#> 2  trt=active 46.50935 44.70555  48.31316 satterthwaite
```

Compare these to the raw means:

``` r

raw_means <- tapply(rehab$score, rehab$trt, mean)
raw_means
#>  control   active 
#> 49.45125 46.94815

marg_means <- setNames(mt$table$estimate, mt$table$label)
imbalance_pull <- max(abs(
  raw_means[c("control", "active")] -
    marg_means[c("trt=control", "trt=active")]
))
round(imbalance_pull, 2)
#> [1] 0.44
```

The largest absolute discrepancy between a raw treatment mean and its
model-adjusted mean is 0.44 points. The adjusted means average
fixed-effect predictions over the reference grid, rather than over each
arm’s observed clinic composition. This changes the weighting and uses
the model’s assumptions about clinic effects; it does not guarantee
removal of bias from imbalance or model misspecification.

### Pairwise comparisons with `mm_comparisons()`

[`mm_comparisons()`](https://bbuchsbaum.github.io/mixeff/reference/mm_grid.md)
takes all pairwise differences among the marginal means and applies the
same inference method.

``` r

ctr <- mm_comparisons(rfit, specs = ~ trt)
ctr$table[, c("label", "estimate", "conf_low", "conf_high", "p_value", "method")]
#>                      label  estimate  conf_low conf_high      p_value
#> 1 trt=active - trt=control -3.380694 -3.994629 -2.766759 3.888465e-10
#>          method
#> 1 satterthwaite
```

The `active - control` row is the equal-weight reference-grid contrast —
estimand (2) in the list above, averaged over both timepoints — tested
with a Satterthwaite *t* and graded `moderate` reliability in the same
row. Because it averages pre- and post-treatment outcomes, it is neither
the post-treatment contrast nor the treatment-by-time contrast. Choose
that time-specific estimand explicitly when it is the scientific target.
A causal interpretation also requires assumptions about treatment
assignment and outcome measurement that the fitted model cannot certify.

### Conditional comparisons with `by =`

The `by` argument splits comparisons within levels of another variable —
the analogue of simple effects in a factorial design.

``` r

ctr_by <- mm_comparisons(rfit, specs = ~ trt | time)
ctr_by$table[, c("label", "estimate", "conf_low", "conf_high", "p_value", "method")]
#>                                            label  estimate  conf_low conf_high
#> 1 trt=active, time=post - trt=control, time=post -4.789727 -5.439332 -4.140121
#> 2   trt=active, time=pre - trt=control, time=pre -1.971661 -2.621267 -1.322056
#>        p_value        method
#> 1 2.975398e-14 satterthwaite
#> 2 1.444943e-06 satterthwaite
```

Two rows: the treatment difference *at pre-intervention* and the
treatment difference *at post-intervention*. The post-intervention gap
is larger because the interaction drives additional improvement in the
active arm.

### Constraining the grid with `at =`

`at` pins predictors to chosen values instead of expanding or averaging
them: a factor to a subset of its levels, a numeric predictor to
specific points rather than its mean.

``` r

mt_time <- mm_means(rfit, specs = ~ time, at = list(trt = "active"))
mt_time$table[, c("label", "estimate", "conf_low", "conf_high")]
#>       label estimate conf_low conf_high
#> 1  time=pre 49.89982 48.11197  51.68768
#> 2 time=post 43.11889 41.33103  44.90674
```

This gives the pre/post means *within the active arm* only, holding
`trt` constant at `"active"`.

### Custom contrasts with `mm_lincomb()`

For hypotheses that are not pairwise differences of marginal means,
build the contrast weights directly with
[`mm_lincomb()`](https://bbuchsbaum.github.io/mixeff/reference/mm_lincomb.md).
The interaction effect expressed as a contrast: (active post − active
pre) − (control post − control pre).

``` r

beta <- fixef(rfit)
names(beta)
#> [1] "(Intercept)"        "trtactive"          "timepost"          
#> [4] "trtactive:timepost"

# Interaction row: coefficient named "trtactive:timepost" (lme4-identical)
w <- setNames(numeric(length(beta)), names(beta))
w["trtactive:timepost"] <- 1

lc <- mm_lincomb(rfit, weights = w)
lc[, c("estimate", "lower", "upper", "p_value", "method")]
#>    estimate     lower     upper      p_value        method
#> 1 -2.818065 -3.296872 -2.339259 2.865075e-11 satterthwaite
```

[`mm_lincomb()`](https://bbuchsbaum.github.io/mixeff/reference/mm_lincomb.md)
uses the same inference methods as
[`contrast()`](https://bbuchsbaum.github.io/mixeff/reference/contrast.md),
so the method and status fields are populated identically. A row whose
status is anything other than `"available"` contains `NA` where the
refused numbers would go, with a stable `reason` code saying why; the
code vocabulary is in the glossary linked above. For the `emmeans`
bridge — and the audit columns omitted from `emmeans` output — see
[`vignette("lme4-migration")`](https://bbuchsbaum.github.io/mixeff/articles/lme4-migration.md).

## Fixed-effect covariance

These calculations depend on the fixed-effect covariance returned by
[`vcov()`](https://rdrr.io/r/stats/vcov.html). For a full-rank LMM, this
is the model-based covariance from the engine’s
`fixed_effect_covariance_matrix` payload, with method and status
attributes attached:

``` r

V <- vcov(fit)
V
#>                   (Intercept)          week treatmentcoached
#> (Intercept)       0.038596604 -1.683614e-03    -3.438757e-02
#> week             -0.001683614  6.734457e-04    -4.654064e-18
#> treatmentcoached -0.034387568 -4.654064e-18     6.877514e-02
#> attr(,"mm_method")
#> [1] "model_based"
#> attr(,"mm_status")
#> [1] "available"
#> attr(,"mm_reliability")
#> [1] "high"
#> attr(,"mm_reason")
#> [1] NA
#> attr(,"mm_details")
#> attr(,"mm_details")$rank
#> [1] 3
#> 
#> attr(,"mm_details")$expected_rank
#> [1] 3
#> 
#> attr(,"mm_details")$aliased
#> list()
#> 
#> attr(,"mm_details")$matrix_rows
#> [1] 3
#> 
#> attr(,"mm_details")$matrix_cols
#> [1] 3
#> 
#> attr(,"mm_details")$finite
#> [1] TRUE
#> 
#> attr(,"mm_details")$symmetric
#> [1] TRUE
#> 
#> attr(,"mm_notes")
#> [1] "model-based fixed-effect covariance geometry; inference claims remain on fixed_effect_inference_table rows"
#> attr(,"mm_schema_name")
#> [1] "mixedmodels.fixed_effect_covariance_matrix"
#> attr(,"mm_schema_version")
#> [1] "1.1.0"
attr(V, "mm_method")
#> [1] "model_based"
attr(V, "mm_status")
#> [1] "available"
```

For a rank-deficient design,
[`vcov()`](https://rdrr.io/r/stats/vcov.html) covers the estimable
coefficients only, as lme4’s does (the dropped coefficient is omitted
from
[`fixef()`](https://bbuchsbaum.github.io/mixeff/reference/mm_lmm-methods.md)
too). For otherwise uncertified fits,
[`vcov()`](https://rdrr.io/r/stats/vcov.html) returns an `NA` matrix
carrying an `mm_unavailable_reason` attribute explaining why the
covariance is unavailable. Prediction standard errors and intervals
(population versus conditional, and why the conditional SE can be
*smaller*) are documented in
[`vignette("lmm")`](https://bbuchsbaum.github.io/mixeff/articles/lmm.md).

## Summary

On an interior LMM fit,
[`summary()`](https://rdrr.io/r/base/summary.html),
[`contrast()`](https://bbuchsbaum.github.io/mixeff/reference/contrast.md),
[`test_effect()`](https://bbuchsbaum.github.io/mixeff/reference/test_effect.md),
and single-model [`anova()`](https://rdrr.io/r/stats/anova.html) return
labeled finite-sample inference, with `"auto"` resolving to
Satterthwaite.
[`compare()`](https://bbuchsbaum.github.io/mixeff/reference/compare.md)
defaults to an asymptotic likelihood-ratio test and can refit REML
models by ML.

On the boundary fit in this vignette:

- the model converges, but the random-effect covariance is reduced rank
  ([`vignette("convergence")`](https://bbuchsbaum.github.io/mixeff/articles/convergence.md)
  for what that label establishes);
- Wald inference is available but labeled as low reliability;
- Satterthwaite and Kenward–Roger routes are refused by mixeff’s
  validated-support policy: their degrees-of-freedom approximations
  assume interior variance parameters, which this fit does not have;
- parametric bootstrap testing is available for the fixed effect;
- bootstrap confidence intervals are available, but they use a
  full-model estimator-distribution target, not a fixed-effect null
  target;
- cluster bootstrap currently reports estimator distributions, not
  fixed-effect p-values;
- boundary LRTs are available for variance-component tests, not
  fixed-effect tests.

For GLMM reporting, use certified joint Wald
(`method = "joint_laplace"`) or the parametric bootstrap of the
effective estimator. The labeled working-Hessian opt-in is for
exploration and screening; its `moderate` grade does not make it
certified inference.

## References

- Crainiceanu, C. M., and Ruppert, D. (2004). Likelihood ratio tests in
  linear mixed models with one variance component. *Journal of the Royal
  Statistical Society: Series B*, 66(1), 165–185.
  <https://doi.org/10.1111/j.1467-9868.2004.00438.x>
- Halekoh, U., and Højsgaard, S. (2014). A Kenward-Roger approximation
  and parametric bootstrap methods for tests in linear mixed models —
  the `R` package `pbkrtest`. *Journal of Statistical Software*, 59(9),
  1–32. <https://doi.org/10.18637/jss.v059.i09>
- Kenward, M. G., and Roger, J. H. (1997). Small sample inference for
  fixed effects from restricted maximum likelihood. *Biometrics*, 53(3),
  983–997. <https://doi.org/10.2307/2533558>
- Self, S. G., and Liang, K.-Y. (1987). Asymptotic properties of maximum
  likelihood estimators and likelihood ratio tests under nonstandard
  conditions. *Journal of the American Statistical Association*,
  82(398), 605–610. <https://doi.org/10.1080/01621459.1987.10478472>
- Stram, D. O., and Lee, J. W. (1994). Variance components testing in
  the longitudinal mixed effects model. *Biometrics*, 50(4), 1171–1177.
  <https://doi.org/10.2307/2533455>
