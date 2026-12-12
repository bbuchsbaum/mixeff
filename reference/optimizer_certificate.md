# Inspect the optimizer certificate

Inspect the optimizer certificate

## Usage

``` r
optimizer_certificate(object, ...)

# S3 method for class 'mm_compiled'
optimizer_certificate(object, ...)
```

## Arguments

- object:

  A compiled `mm_spec` or fitted `mm_fit`.

- ...:

  Reserved for future methods.

## Value

An `mm_optimizer_certificate` object containing the raw certificate and
a compact table view.

## Details

The fit status records acceptance under the engine's convergence rules;
it does not imply global optimality or completion of every derivative
check. The table includes the optimizer Hessian evidence and overall
derivative certification quality, with reasons; `raw` preserves the
engine record.

For joint-Laplace GLMMs, optimizer certification and fixed-effect
covariance are separate stages. The fit-time optimizer certificate does
not include a full Hessian assessment over the joint fixed-effect (beta)
and covariance (theta) parameters, even if optimization computed a
Hessian for polishing. The later inference stage attempts a central
finite-difference Hessian of minus twice the log likelihood over beta
and interior theta coordinates. Theta coordinates too near their bounds
for central differences are omitted. The fixed-effect covariance is
twice the beta block of the inverse Hessian. Read
`attr(vcov(fit), "mm_method")`, `"mm_status"`, `"mm_reliability"`, and
`"mm_notes"` for that stage's result and any fallback. A successful
inference Hessian does not retroactively complete the optimizer
certificate.

Gradient evidence has three distinct scales:

- `raw$free_gradient_norm` is the largest absolute gradient component
  over parameters away from their bounds, in the optimizer's
  coordinates. The raw KKT check compares it with the tolerance recorded
  in `raw$checks`. Exceeding that tolerance qualifies derivative
  certification as approximate (or unavailable if Hessian evidence is
  missing); it does not by itself measure the error in a coefficient or
  its standard error.

- `raw$evidence$gradient$scaled_gradient_norm` divides the raw gradient
  norm by `max(1, abs(objective))`. This is objective scaling, not
  Hessian scaling. The engine also uses objective-relative KKT
  violations when deciding whether a fitted point materially fails
  stationarity.

- `raw$stationarity_decrement`, when available, records a separate
  curvature-scaled check, including its method, scope, and tolerance. A
  small value does not erase a failed raw-gradient check.

Thus an approximate certificate can coexist with close agreement in
coefficients and likelihood after a tighter restart. Assess that
agreement explicitly with
[`verify_convergence()`](https://bbuchsbaum.github.io/mixeff/reference/verify_convergence.md)
or a refit; neither gradient scale alone establishes inferential
reliability. Inspect the inference method's own status and reliability
as well.
