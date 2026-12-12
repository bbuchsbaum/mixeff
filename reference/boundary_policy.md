# Conditional inference at a variance boundary

`boundary_policy = "active_set"` is an explicit option for
[`contrast()`](https://bbuchsbaum.github.io/mixeff/reference/contrast.md),
[`test_effect()`](https://bbuchsbaum.github.io/mixeff/reference/test_effect.md),
[`inference_table()`](https://bbuchsbaum.github.io/mixeff/reference/inference_table.md),
and [`summary()`](https://rdrr.io/r/base/summary.html) on LMMs. It
requires `method = "satterthwaite"` or `"kenward_roger"`; it never
changes `"auto"`. `boundary_policy = "default"` preserves existing
behavior.

## Details

At a covariance boundary the engine can condition on certified zero
variance components in unweighted REML LMMs with estimated residual
sigma and independent scalar or diagonal random effects, such as
`(1 | subject) + (0 + x | subject)` or `(1 + x || subject)`. Interior
fits use ordinary inference without conditioning. Correlated singular
blocks, weighted or ML boundary fits, and failed numerical checks are
refused with a reason and no p-value. GLMMs do not support this policy.

Conditional results hold the selected zero components fixed while
retaining the remaining covariance parameters and residual sigma. They
do not account for uncertainty from selecting the covariance structure
using the same data. Successful conditional results therefore have
`reliability = "low"`. Agreement with a reduced model validates the
calculation, not unconditional Type I error control. The fitted model is
unchanged.

Result tables retain `boundary_policy`, `conditioning_applied`,
`fixed_components`, and `fixed_theta_indices` (zero-based engine
indices), together with method, status, reliability, reasons, and notes.
The complete engine result is retained in each row's `details$boundary`.

## See also

[`inference_options()`](https://bbuchsbaum.github.io/mixeff/reference/inference_options.md)
