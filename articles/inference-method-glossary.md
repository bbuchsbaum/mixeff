# Inference Method Glossary

This page defines the status, method, and reason codes used by
[`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md)
and the inference tables returned by
[`summary()`](https://rdrr.io/r/base/summary.html),
[`inference_table()`](https://bbuchsbaum.github.io/mixeff/reference/inference_table.md),
[`contrast()`](https://bbuchsbaum.github.io/mixeff/reference/contrast.md),
[`test_effect()`](https://bbuchsbaum.github.io/mixeff/reference/test_effect.md),
[`anova()`](https://rdrr.io/r/stats/anova.html),
[`compare()`](https://bbuchsbaum.github.io/mixeff/reference/compare.md),
and [`confint()`](https://rdrr.io/r/stats/confint.html).

Printed output may use reader-facing display columns such as
`display_status`, `display_reason`, and `what_to_do_next`. Use the codes
below in tests, reports, and other software that reads inference
results.

## `expected_status`

`expected_status` is used by
[`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md)
to say whether a route is expected to be usable on the current fit. This
describes availability before the call; check the returned result’s
`status` to see whether it succeeded.

| Value | Definition |
|----|----|
| `available` | The method can run on this fit and produce the requested quantity. |
| `not_assessed` | The method is known but refused for this fit, with the reason named in `expected_reliability_reason` or `reason_code`. |
| `opt_in` | A supported but uncertified approximation requires an explicit request; it is not enabled by default. |
| `requires_check` | An explicit route is listed, but engine checks must establish whether it can run. Active-set rows use this status; the menu does not run the conditional test. |
| `not_yet_wired` | The method is part of the inference contract but is not exposed through the current R bridge. |

## Actual result `status`

Read this separately from the route map and from `reliability`:

| Value | Meaning |
|----|----|
| `available` | The requested quantity was computed under the named method’s contract. It is not a guarantee of calibration for your data. |
| `available_noninferential` | Numeric output is present but is not certified for inference. The working-Hessian opt-in retains this status even when it supplies Wald columns. |
| `not_assessed`, `unavailable`, `unsupported` | The quantity was not supplied; inspect the row’s reason. The exact enum depends on the payload type. |

## Boundary policy and conditioning

`boundary_policy = "default"` preserves the ordinary route.
`"active_set"` requires an explicit Satterthwaite or Kenward–Roger
request through
[`contrast()`](https://bbuchsbaum.github.io/mixeff/reference/contrast.md),
[`test_effect()`](https://bbuchsbaum.github.io/mixeff/reference/test_effect.md),
[`inference_table()`](https://bbuchsbaum.github.io/mixeff/reference/inference_table.md),
or LMM [`summary()`](https://rdrr.io/r/base/summary.html). At supported
boundaries it conditions on certified zero variances in unweighted REML
LMMs with independent scalar or diagonal covariance components and
estimated residual sigma. Interior fits use ordinary inference.

`conditioning_applied` reports whether conditioning actually occurred;
`fixed_components` names the selected zero components and
`fixed_theta_indices` gives their zero-based engine parameter indices.
Successful conditional results are graded `low`: covariance-structure
selection uncertainty is excluded. The method’s ordinary
`reliability_reason` still identifies the numerical approximation; the
boundary fields and engine notes supply its conditional interpretation.

`boundary_active_set_requires_checks` is the menu’s prediction code.
`boundary_active_set_unavailable` identifies a refused active-set
result; `reason` and `reason_detail` retain the engine’s explanation. No
p-value or alternative inference method is silently substituted. Invalid
method-policy combinations raise
`boundary_policy_requires_explicit_method`; GLMM requests raise
`boundary_policy_requires_lmm`.

## `expected_reliability_reason` and `reliability_reason`

`expected_reliability_reason` is the reason
[`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md)
attaches to a route on its map. `reliability_reason` is the reason the
engine attaches to an actual inference row when a function runs. The
vocabularies overlap but are not identical, and where the engine has
recorded an observed reason for a route,
[`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md)
reports the observed value in preference to its own prediction — so on a
fitted LMM the Wald route usually shows the engine’s
`asymptotic_wald_z_fallback` rather than the two route-map entries
marked *(route map)* below.

| Value | Definition | Example |
|----|----|----|
| `not_available` | No additional reliability reason is attached to the row; inspect `status` and `reason_code` for the decision. | A refused cluster-bootstrap p-value row uses a specific `reason_code` while reliability itself is not available. |
| `asymptotic_wald_z_fallback` | A t reference distribution was the target, degrees of freedom could not be computed, and a standard normal was substituted; the row is graded `low`. | [`inference_table()`](https://bbuchsbaum.github.io/mixeff/reference/inference_table.md) and [`summary()`](https://rdrr.io/r/base/summary.html) on a boundary fit report their Wald rows with this reason. This is the reason code most users meet first. |
| `asymptotic_wald_z_at_boundary` *(route map)* | Wald z can run, but boundary or reduced-rank fits can make asymptotic uncertainty too optimistic. | Defined for the [`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md) route map; in practice the engine’s observed `asymptotic_wald_z_fallback` takes precedence. |
| `interior_converged` *(route map)* | The fit is interior and the fast Wald route has no boundary caveat from the route map. An interior optimum says nothing about model specification, so the value deliberately does not claim it (the pre-0.2.0 spelling `interior_converged_well_specified` overclaimed and is retired). | Defined for the route map; superseded by the observed reason in current output. |
| `satterthwaite_unavailable_at_boundary` | Satterthwaite degrees of freedom are not certified when variance parameters are on the boundary. | `test_effect(fit, term, method = "satterthwaite")` refuses on a singular fit. |
| `kenward_roger_unavailable_at_boundary` | Kenward-Roger degrees of freedom and covariance adjustment are not certified when variance parameters are on the boundary. | `test_effect(fit, term, method = "kenward_roger")` refuses on a singular fit. |
| `satterthwaite_finite_difference_approximation` | The route uses a finite-difference Satterthwaite degrees-of-freedom approximation. | The standard reason on Satterthwaite rows for interior fits. |
| `kenward_roger_approximation` | The route uses Kenward-Roger finite-sample degrees of freedom with covariance adjustment. | The standard reason on Kenward-Roger rows for interior fits. |
| `parametric_bootstrap_monte_carlo` | The p-value comes from parametric-bootstrap replicates; reliability is governed by replicate count and Monte-Carlo standard error. | `contrast(fit, L, method = "bootstrap")` rows carry this reason. |
| `glmm_joint_laplace_active_hessian_wald` | GLMM Wald inference from the joint-Laplace fit’s certified Hessian. | The `summary()$inference` rows of a `method = "joint_laplace"` GLMM fit (the printed coefficient block shows the statistics, not the reason). |
| `bootstrap_monte_carlo_replicates` *(route map)* | Reliability is governed by replicate count and Monte-Carlo standard error. | The [`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md) prediction for bootstrap routes; the observed row value is `parametric_bootstrap_monte_carlo`. |
| `bootstrap_insufficient_replicates` | The bootstrap route ran, but the requested replicate count is too small for a moderate reliability grade. | A demonstration call with `nsim = 10` uses this reason. |
| `bootstrap_not_certified` | A bootstrap payload was returned without a certified p-value. | A bootstrap LRT row with no engine-certified p-value uses this reason. |
| `inference_unavailable_by_policy` | The method is refused by an explicit policy for this fit and requested target. | A bootstrap LRT on a REML fit returns this reliability reason with a more specific `reason_code`. |
| `bootstrap_lrt_requires_ml` | A bootstrap likelihood-ratio test requires ML-fitted models, not REML-fitted models. | `test_effect(fit, term, method = "bootstrap_lrt")` refuses on a REML fit. |
| `bootstrap_cluster_resample_p_value_unavailable` | Cluster resampling describes estimator distributions and does not certify fixed-effect p-values in the current schema. | `test_effect(fit, term, method = "cluster_bootstrap", group = "subj")` refuses with this reason. |
| `profile_likelihood_ci` | Profile-likelihood confidence intervals are available for this requested parameter set. | [`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md) marks `profile_ci` available on an ML fit away from the boundary. |
| `profile_beta_unavailable_under_reml` | Fixed-effect beta profile intervals require an ML fit and are not certified from REML profile payloads. | This code describes raw REML profile payloads. `confint(fit, method = "profile")` obtains fixed-effect intervals from an ML profile, including for REML fits. |
| `profile_ci_unavailable_at_boundary` | Profile intervals are not certified for boundary or reduced-rank fits. | [`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md) refuses `profile_ci` on a singular fit. |

The `method` value `not_computed` appears when standard errors and
p-values are withheld, for example on a `pirls_profiled` GLMM without
the working-Hessian opt-in. The default GLMM estimator is
`joint_laplace`; see
[`vignette("glmm")`](https://bbuchsbaum.github.io/mixeff/articles/glmm.md).

## Reliability grades

`reliability` is a closed four-value scale: `"high"`, `"moderate"`,
`"low"`, or `"not_available"`. This section is the rubric (rubric
version 1, mixeff 0.2.0): the exact mapping the code implements from
observable facts to a grade. The grade summarizes the method and its
numerical approximation. It does not assess model specification or
statistical calibration.

| Grade | Earned by | Where you see it |
|----|----|----|
| `high` | A model-based covariance route with no approximation beyond the model itself (the LMM `model_based` fixed-effect covariance). | LMM Wald/Satterthwaite covariance status. |
| `moderate` | A rubric label for a named approximation, including both certified and uncertified routes: finite-difference Satterthwaite df; the joint-Laplace active-Hessian GLMM covariance; the working-Hessian approximation under its explicit opt-in; a certified bootstrap with at least 999 successful replicates and a finite Monte Carlo SE. | Certified inference rows and opted-in, noninferential working-Hessian rows; inspect `status` and `method` to distinguish them. |
| `low` | The route ran but with a known weakening: a t target that fell back to standard-normal z (degenerate df), or a bootstrap below the 999-replicate floor. | Boundary-fit Wald rows; small-`nsim` bootstrap results. |
| `not_available` | No graded quantity: the row is a refusal, or reliability is not defined for the target. | Withheld GLMM rows; refusal rows. |

The threshold of 999 successful bootstrap replicates is a grading
convention: at `B = 999` bootstrap p-values resolve on an exact 1/(B+1)
= 0.001 grid, and the Monte Carlo SE of a rate near 0.05 is about
0.0069. There is little numerical difference between `B = 998` and
`B = 999`. Inspect the successful replicate count and Monte Carlo SE
alongside the grade when assessing precision.

A grade does not establish that the model is correctly specified, that
the estimate is unbiased, or that a p-value is exactly calibrated. Those
are properties of the model and the data; mixeff’s measured calibration
evidence for its routes lives in the benchmarking article’s simulation
study, with Wilson intervals and replicate accounting.

## What “certified” means

In `mixeff`, *certified* means:

> The engine’s inference contract marks this estimator/target
> combination available: the required numerical invariants passed, the
> value was produced by the named method, and that method is inside the
> package’s validated support envelope.

“Certified” does **not** mean statistically guaranteed correct, and it
does not mean the model is well specified. When the required certificate
is missing, inference is withheld. Uncertified approximations require an
explicit request and have distinct labels (for example
`wald_z_working_hessian` rows under the `inference = "working_hessian"`
opt-in).

## `reason_code`

`reason_code` is attached to actual unavailable or not-assessed rows and
to typed errors from inference functions. It may match
`expected_reliability_reason`, but the two fields answer different
questions: `expected_reliability_reason` predicts or grades a route,
while `reason_code` names the concrete refusal that actually occurred.

| Value | Definition | Example |
|----|----|----|
| `satterthwaite_unavailable_at_boundary` | Satterthwaite inference is refused because the fit is boundary or reduced-rank. | `contrast(fit, L, method = "satterthwaite")` on a singular fit returns a not-assessed row. |
| `kenward_roger_unavailable_at_boundary` | Kenward-Roger inference is refused because the fit is boundary or reduced-rank. | `test_effect(fit, term, method = "kenward_roger")` on a singular fit returns a not-assessed row. |
| `bootstrap_lrt_requires_ml` | Bootstrap likelihood-ratio testing is refused because at least one fit was REML-fitted. | `compare(reduced, full, method = "bootstrap")` refuses unless the models are ML fits. |
| `bootstrap_lrt_reduced_formula_failed` | The reduced formula for a term bootstrap LRT could not be constructed. | A term name that cannot be dropped from the model formula produces this code. |
| `bootstrap_lrt_engine_refused` | R validation passed, but the Rust bootstrap-LRT bridge refused the payload. | A malformed or unsupported engine-side bootstrap LRT request is returned with this code. |
| `bootstrap_lrt_requires_nested_models` | Compared models are not ordered as a nested reduced and larger alternative pair. | A bootstrap LRT comparison with no degrees-of-freedom increase in the alternative fit refuses. |
| `bootstrap_lrt_requires_nested_model_frames` | The reduced model uses variables that are absent from the alternative model frame. | A comparison where the reduced formula references a variable not carried by the full fit refuses. |
| `bootstrap_lrt_requires_same_observations` | The compared fits do not share identical model-frame values for shared columns. | A bootstrap LRT comparison after different row filtering refuses. |
| `bootstrap_lrt_requires_same_weights` | The compared fits use different case weights. | A weighted reduced fit compared to an unweighted full fit refuses. |
| `bootstrap_cluster_resample_p_value_unavailable` | Cluster bootstrap is available as an estimator-distribution target but not as a fixed-effect p-value certificate. | `test_effect(..., method = "cluster_bootstrap", group = "subj")` returns a not-assessed p-value row. |
| `cluster_bootstrap_multifactor_ambiguous` | A cluster-bootstrap term test needs an explicit grouping factor when the model has multiple random-effect groups. | `test_effect(..., method = "cluster_bootstrap")` on a crossed-random-effect model refuses until `group` is supplied. |
| `profile_beta_unavailable_under_reml` | Raw REML profile payloads do not include fixed-effect beta intervals. | Raw REML profile payloads omit beta intervals. The public `confint(fit, method = "profile")` method uses an ML profile for these intervals. |
| `fixed_effect_inference_table_unavailable_legacy_object` | A legacy or revived object lacks the Rust fixed-effect inference artifact. | [`inference_table()`](https://bbuchsbaum.github.io/mixeff/reference/inference_table.md) on an older saved fit returns not-assessed rows with this code. |
