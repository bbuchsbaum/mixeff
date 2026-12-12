# Contrast fixed effects

For a mixeff fit, `contrast()` validates the contrast matrix and asks
Rust to evaluate the hypothesis. Calls on `emmGrid` and `emm_list`
objects are forwarded to
[`emmeans::contrast()`](https://rvlenth.github.io/emmeans/reference/contrast.html),
with the supplied arguments.

## Usage

``` r
# S3 method for class 'mm_glmm'
contrast(
  fit,
  L,
  rhs = 0,
  method = c("asymptotic", "wald"),
  ...,
  boundary_policy = "default"
)

contrast(fit, ...)

# S3 method for class 'mm_lmm'
contrast(
  fit,
  L,
  rhs = 0,
  method = c("auto", "satterthwaite", "kenward_roger", "bootstrap", "asymptotic",
    "boundary_lrt", "none"),
  bootstrap = NULL,
  boundary_policy = "default",
  ...
)
```

## Arguments

- fit:

  A fitted `mm_lmm` or `mm_glmm`, or an emmeans grid or list.

- L:

  A numeric contrast vector or matrix with one column per fixed effect.

- rhs:

  Numeric right-hand side, recycled to the number of contrasts.

- method:

  Requested inference method.

- ...:

  Arguments passed to the selected method.

- boundary_policy:

  `"default"` preserves existing inference. `"active_set"` explicitly
  requests conditional inference with `method = "satterthwaite"` or
  `"kenward_roger"`. See
  [boundary_policy](https://bbuchsbaum.github.io/mixeff/reference/boundary_policy.md)
  for support and interpretation.

- bootstrap:

  Optional
  [`bootstrap_control()`](https://bbuchsbaum.github.io/mixeff/reference/bootstrap_control.md)
  object for `method = "bootstrap"`.

## Value

An `mm_contrast` object with a data-frame `table`. The `estimate` column
is the tested difference, `L beta_hat - rhs`. For emmeans objects,
returns the result of
[`emmeans::contrast()`](https://rvlenth.github.io/emmeans/reference/contrast.html).

## Details

For `mm_glmm` fits, contrasts use an asymptotic Wald z-test built from
the stored fixed-effect covariance (the GLMM contract does not provide
finite-sample df), so `method` accepts only `"asymptotic"` (alias
`"wald"`).
