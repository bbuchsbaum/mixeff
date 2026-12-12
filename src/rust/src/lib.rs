use extendr_api::prelude::*;
use mixeff_rs::compiler::{
    compile_formula_ir, CompiledModelArtifact, ContrastMatrix, ContrastRhs, FixedEffectHypothesis,
    FixedEffectInferenceRowKind, FixedEffectInferenceTable, FixedEffectTermTestType,
    FixedEffectTestMethod, FIXED_EFFECT_INFERENCE_TABLE_SCHEMA,
    FIXED_EFFECT_INFERENCE_TABLE_SCHEMA_VERSION,
};
use mixeff_rs::error::MixedModelError;
use mixeff_rs::formula::parse_formula;
use mixeff_rs::model::linear::{
    parametricbootstrap_with_options, BootstrapExecutionOptions, BoundaryInferencePolicy,
    ConvergenceVerificationOptions,
};
use mixeff_rs::model::{
    BootstrapFailedRefitPolicy, BootstrapRefitOptions, BootstrapReplicate, BootstrapSeedRecord,
    BootstrapTarget, CompiledModelSpec, Family, FitOptions, FitToleranceOverrides,
    FixedEffectBootstrapOptions, GeneralizedLinearMixedModel, GeneralizedLinearMixedModelBuilder,
    GlmmDispersionMethod, GlmmFitOptions, GlmmPredictionScale, LinearMixedModel, LinkFunction,
    MixedModelBootstrap, MixedModelFit, NewReLevels, OptimizerControl,
};
use mixeff_rs::model::{FitProgressCallback, FitProgressPhase};
use mixeff_rs::stats::profile::{profile_confint_payload_with_options, ProfileOptions};
use mixeff_rs::stats::{
    BoundaryLikelihoodRatioTest, FitSummaryPayload, LinearModelFit, ModelComparisonMethod,
    ModelComparisonOptions, ModelComparisonRefitPolicy, ModelComparisonTable, BOUNDARY_LRT_SCHEMA,
    BOUNDARY_LRT_SCHEMA_VERSION, FIT_SUMMARY_SCHEMA, FIT_SUMMARY_SCHEMA_VERSION,
    PROFILE_LIKELIHOOD_CI_SCHEMA, PROFILE_LIKELIHOOD_CI_SCHEMA_VERSION,
};
use mixeff_rs::types::Optimizer;
use nalgebra::{DMatrix, DVector};
use rand::rngs::StdRng;
use rand::SeedableRng;
use serde_json::{json, Value};
use std::borrow::Cow;
use std::cell::RefCell;
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};

// ---- caller optimizer controls (mm_control optimizer/tolerance/start) -------
//
// mixeff-rs 368a3fa added a narrow, audit-recorded escape hatch over the
// "driver chooses the optimizer" default (OptimizerControl on FitOptions /
// GlmmFitOptions). These helpers translate the optional mm_control() fields
// from the control JSON into that engine surface. Absent fields keep the
// driver's automatic selection; the chosen optimizer/source is recorded in the
// optimizer certificate by the engine.

// Keep R objects and callbacks on the entering thread, including while
// computing deferred covariance. The engine sends only dense kernels to
// the pool. The R build leaves unscoped work (bootstrap refits) serial.
fn with_fit_threads<T>(
    control_json: &str,
    fit: impl FnOnce(&Value) -> std::result::Result<T, String>,
) -> std::result::Result<T, String> {
    let control: Value = serde_json::from_str(control_json)
        .map_err(|e| format!("mm_fit_error: invalid control JSON: {e}"))?;
    let threads = bridge_threads(&control)?;
    mixeff_rs::with_dense_threads(threads, || fit(&control))
        .map_err(|e| format!("mm_arg_error: {e}"))?
}

/// Map a caller optimizer name (mm_control(optimizer=)) to the engine enum.
/// Error type for every fallible `#[extendr]` entry point.
///
/// extendr 0.9 raises a Rust error by passing its text to `Rf_error()` as the
/// *format string*, so a `%` in a message (from a user's column name, a
/// formula such as `a %in% b`, ...) was interpreted as a printf directive:
/// garbled text at best, an out-of-bounds read for `%s`/`%n`. Displaying the
/// message with every `%` doubled makes it a literal format string.
#[derive(Debug)]
pub struct MmBridgeError(String);

impl std::fmt::Display for MmBridgeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0.replace('%', "%%"))
    }
}

fn parse_optimizer_name(name: &str) -> std::result::Result<Optimizer, String> {
    match name.trim().to_ascii_lowercase().as_str() {
        "bobyqa" | "nlopt_bobyqa" => Ok(Optimizer::NloptBobyqa),
        "newuoa" | "nlopt_newuoa" => Ok(Optimizer::NloptNewuoa),
        "cobyla" => Ok(Optimizer::Cobyla),
        "pattern_search" => Ok(Optimizer::PatternSearch),
        "trust_bq" => Ok(Optimizer::TrustBq),
        "prima_bobyqa" => Ok(Optimizer::PrimaBobyqa),
        "prima_cobyla" => Ok(Optimizer::PrimaCobyla),
        "prima_lincoa" => Ok(Optimizer::PrimaLincoa),
        "prima_newuoa" => Ok(Optimizer::PrimaNewuoa),
        other => Err(format!(
            "mm_arg_error: unknown optimizer '{}'; supported: auto, bobyqa, newuoa, cobyla, \
             pattern_search, trust_bq, prima_bobyqa, prima_cobyla, prima_lincoa, prima_newuoa",
            other
        )),
    }
}

/// Coerce a JSON value to a Vec<f64>, rejecting non-numeric entries. Accepts a
/// bare number too, since jsonlite(auto_unbox = TRUE) collapses a length-1 R
/// vector (e.g. a single-theta warm start) to a JSON scalar.
fn control_f64_vec(value: &Value) -> std::result::Result<Vec<f64>, String> {
    if let Some(scalar) = value.as_f64() {
        return Ok(vec![scalar]);
    }
    value
        .as_array()
        .ok_or_else(|| "mm_arg_error: expected a numeric array in control".to_string())?
        .iter()
        .map(|v| {
            v.as_f64()
                .ok_or_else(|| "mm_arg_error: control vector entries must be numeric".to_string())
        })
        .collect()
}

/// Apply lme4 2.1-0's `glmerControl()` dispersion controls from the
/// mm_control() JSON (`disp_method`, `disp_dof_correction`, `max_phi_iter`)
/// to a GLMM before it is fitted. Absent fields keep the engine defaults
/// (moment method, dof correction on, 100 phi iterations, as lme4 2.1-0).
/// The engine ignores them for families without a free dispersion. The R
/// side validates the values; malformed ones are refused here too.
fn apply_glmm_dispersion_control(
    model: &mut GeneralizedLinearMixedModel,
    control: &Value,
) -> std::result::Result<(), String> {
    let present = |key: &str| control.get(key).filter(|v| !v.is_null());
    if let Some(v) = present("disp_method") {
        let method = match v.as_str() {
            Some("moment") => GlmmDispersionMethod::Moment,
            Some("old/buggy") => GlmmDispersionMethod::Legacy,
            _ => {
                return Err(format!(
                    "mm_arg_error: disp_method must be \"moment\" or \"old/buggy\", got {}",
                    v
                ))
            }
        };
        model.set_dispersion_method(method);
    }
    if let Some(v) = present("disp_dof_correction") {
        let correct = v.as_bool().ok_or_else(|| {
            format!(
                "mm_arg_error: disp_dof_correction must be TRUE or FALSE, got {}",
                v
            )
        })?;
        model.set_dispersion_dof_correction(correct);
    }
    if let Some(v) = present("max_phi_iter") {
        let n = v
            .as_u64()
            .filter(|n| *n >= 1)
            .and_then(|n| usize::try_from(n).ok())
            .ok_or_else(|| {
                format!(
                    "mm_arg_error: max_phi_iter must be a positive integer, got {}",
                    v
                )
            })?;
        model
            .set_max_phi_iter(n)
            .map_err(|e| format!("mm_arg_error: {}", e))?;
    }
    Ok(())
}

/// Build an engine `OptimizerControl` from the mm_control() JSON. Every field is
/// optional; when none are set this is `OptimizerControl::default()` (the
/// driver's automatic behaviour, unchanged).
fn parse_optimizer_control(control: &Value) -> std::result::Result<OptimizerControl, String> {
    let present = |key: &str| control.get(key).filter(|v| !v.is_null());
    let mut oc = OptimizerControl::default();
    if let Some(opt) = present("optimizer").and_then(Value::as_str) {
        if !opt.eq_ignore_ascii_case("auto") {
            oc = oc.with_optimizer(parse_optimizer_name(opt)?);
        }
    }
    let mut tol = FitToleranceOverrides::default();
    let mut tol_set = false;
    if let Some(v) = present("ftol_rel").and_then(Value::as_f64) {
        tol = tol.with_ftol_rel(v);
        tol_set = true;
    }
    if let Some(v) = present("ftol_abs").and_then(Value::as_f64) {
        tol = tol.with_ftol_abs(v);
        tol_set = true;
    }
    if let Some(v) = present("xtol_rel").and_then(Value::as_f64) {
        tol = tol.with_xtol_rel(v);
        tol_set = true;
    }
    if let Some(v) = present("xtol_abs") {
        tol = tol.with_xtol_abs(control_f64_vec(v)?);
        tol_set = true;
    }
    if let Some(v) = present("initial_step") {
        tol = tol.with_initial_step(control_f64_vec(v)?);
        tol_set = true;
    }
    if tol_set {
        oc = oc.with_tolerances(tol);
    }
    if let Some(v) = present("start") {
        oc = oc.with_start_theta(control_f64_vec(v)?);
    }
    if let Some(mf) = present("max_feval").and_then(Value::as_i64) {
        if mf > 0 {
            oc = oc.with_max_feval(mf as usize);
        }
    }
    Ok(oc)
}

/// Shared by initial fitting and bridge reconstruction so controls survive refits.
fn glmm_fit_options(
    fast: bool,
    n_agq: usize,
    control: &Value,
) -> std::result::Result<GlmmFitOptions, String> {
    let mut options = if fast {
        GlmmFitOptions::fast_laplace()
    } else {
        GlmmFitOptions::joint_laplace()
    }
    .with_n_agq(n_agq)
    .with_optimizer_control(parse_optimizer_control(control)?)
    .with_progress_callback(r_fit_callback(
        control.get("verbose").and_then(Value::as_i64).unwrap_or(0) > 0,
    ));
    if let Some(value) = control
        .get("initializer_max_feval")
        .filter(|v| !v.is_null())
    {
        let budget = value
            .as_u64()
            .filter(|v| *v > 0 && *v <= i32::MAX as u64)
            .ok_or_else(|| {
                "mm_arg_error: initializer_max_feval must be a positive integer".to_string()
            })?;
        if fast {
            return Err("mm_arg_error: initializer_max_feval requires a joint GLMM".into());
        }
        options = options.with_initializer_max_feval(budget as usize);
    }
    Ok(options)
}

mod data;

// ---------------------------------------------------------------------------
// Native handles (pre-CRAN checklist §5.2(c), §5.9)
//
// Two process-local caches cross the bridge as R external pointers:
//
// * `CompiledSpecSlot` -- the compiled, audited model spec `lmm()`/`glmm()`
//   build once before fitting. The fit entry point `take()`s it and builds
//   the model with `from_compiled`, so the formula is compiled and the design
//   audited once per fit (the R side also translates the data once).
// * `FittedLmmHandle` / `FittedGlmmHandle` -- the fitted engine model, kept
//   on the R fit object as `fit$rust_handle`. Follow-on computations
//   (contrasts, term tables, predictions, profiles, bootstraps, comparisons)
//   run on it instead of refitting the model cold from the stored data. The
//   read-only ones borrow it; the mutating ones (profile, convergence
//   verification) work on a clone, so the cached model never changes.
//
// External pointers do not survive serialization (they come back as NULL
// pointers) and the R side only passes a handle it has checked with
// `mm_handle_alive()`; every entry point falls back to the cold refit when
// the handle is absent, so a dead handle only costs time, never results.
// Every handle is created, read, and dropped on the R main thread. The
// fitted model keeps the R interrupt callback it was fitted with (which is a
// no-op off the R main thread), so follow-ons on the handle -- and on its
// clones -- stay interruptible exactly like the cold refits.

/// The compiled spec `lmm()`/`glmm()` hand from the compile step to the fit.
/// `None` after the fit consumed it.
pub struct CompiledSpecSlot(RefCell<Option<CompiledModelSpec<'static>>>);

/// A fitted LMM cached for follow-on computations.
pub struct FittedLmmHandle(LinearMixedModel);

/// A fitted GLMM cached for follow-on computations.
pub struct FittedGlmmHandle(GeneralizedLinearMixedModel);

/// Number of follow-on computations served from a live handle (no refit).
/// Test/diagnostic counter, read through `mm_handle_hits()`.
static HANDLE_HITS: AtomicUsize = AtomicUsize::new(0);

/// Borrow the `T` behind `handle` when it is a live (non-NULL) external
/// pointer created by this bridge for `T`. The type tag is checked before
/// the address is dereferenced, so a foreign or NULL external pointer is
/// rejected without touching its address.
fn handle_ref<T: 'static>(handle: &Robj) -> Option<&T> {
    if !handle.is_external_pointer() {
        return None;
    }
    // SAFETY: `handle` is an EXTPTRSXP; reading its tag is always valid.
    let tag = unsafe { handle.external_ptr_tag() };
    if tag.as_str() != Some(std::any::type_name::<T>()) {
        return None;
    }
    let ptr = <&ExternalPtr<T>>::try_from(handle).ok()?;
    ptr.try_addr().ok()
}

fn live_lmm(handle: &Robj) -> Option<&LinearMixedModel> {
    handle_ref::<FittedLmmHandle>(handle).map(|h| &h.0)
}

fn live_glmm(handle: &Robj) -> Option<&GeneralizedLinearMixedModel> {
    handle_ref::<FittedGlmmHandle>(handle).map(|h| &h.0)
}

/// The live LMM behind `handle`, or a cold refit when the handle is absent
/// or dead.
fn lmm_or_refit<'a>(
    handle: &'a Robj,
    refit: impl FnOnce() -> std::result::Result<LinearMixedModel, String>,
) -> std::result::Result<Cow<'a, LinearMixedModel>, String> {
    match live_lmm(handle) {
        Some(model) => {
            HANDLE_HITS.fetch_add(1, AtomicOrdering::Relaxed);
            Ok(Cow::Borrowed(model))
        }
        None => refit().map(Cow::Owned),
    }
}

/// GLMM counterpart of [`lmm_or_refit`].
fn glmm_or_refit<'a>(
    handle: &'a Robj,
    refit: impl FnOnce() -> std::result::Result<GeneralizedLinearMixedModel, String>,
) -> std::result::Result<Cow<'a, GeneralizedLinearMixedModel>, String> {
    match live_glmm(handle) {
        Some(model) => {
            HANDLE_HITS.fetch_add(1, AtomicOrdering::Relaxed);
            Ok(Cow::Borrowed(model))
        }
        None => refit().map(Cow::Owned),
    }
}

/// Take the compiled spec out of a spec handle (once). `None` when the
/// handle is absent, foreign, or already consumed.
fn take_compiled_spec(handle: &Robj) -> Option<CompiledModelSpec<'static>> {
    handle_ref::<CompiledSpecSlot>(handle).and_then(|slot| slot.0.borrow_mut().take())
}

/// The `handle` element of a bridge payload list (NULL when absent).
fn payload_handle(payload: &Robj) -> Robj {
    List::try_from(payload)
        .ok()
        .and_then(|list| {
            list.iter()
                .find(|(name, _)| *name == "handle")
                .map(|(_, value)| value)
        })
        .unwrap_or_else(|| ().into())
}

/// `TRUE` when `ptr` is a live fitted-model handle created by this bridge
/// (an LMM or GLMM). `FALSE` for NULL, for an external pointer restored by
/// `readRDS()` (its address is NULL), and for foreign external pointers.
///
/// @noRd
#[extendr]
fn mm_handle_alive(ptr: Robj) -> bool {
    live_lmm(&ptr).is_some() || live_glmm(&ptr).is_some()
}

/// Restore a fitted model snapshot into a live bridge handle.
///
/// @noRd
#[extendr]
fn mm_restore_fit_handle(
    fitted_state: &str,
    kind: &str,
) -> std::result::Result<Robj, MmBridgeError> {
    (|| -> std::result::Result<Robj, String> {
        match kind {
            "lmm" => LinearMixedModel::restore_json(fitted_state).map(|mut model| {
                model.set_progress_callback(Some(r_interrupt_callback()));
                ExternalPtr::new(FittedLmmHandle(model)).into()
            }),
            "glmm" => GeneralizedLinearMixedModel::restore_json(fitted_state).map(|mut model| {
                model.set_progress_callback(Some(r_interrupt_callback()));
                ExternalPtr::new(FittedGlmmHandle(model)).into()
            }),
            _ => {
                return Err(format!(
                    "mm_inference_unavailable: unknown fitted-state kind `{kind}`"
                ))
            }
        }
        .map_err(|e| format!("mm_inference_unavailable: fitted-state restoration unavailable: {e}"))
    })()
    .map_err(MmBridgeError)
}

/// Number of follow-on bridge computations served from a live fitted-model
/// handle since the package was loaded (diagnostic; used by the tests).
///
/// @noRd
#[extendr]
fn mm_handle_hits() -> f64 {
    HANDLE_HITS.load(AtomicOrdering::Relaxed) as f64
}

// ---------------------------------------------------------------------------
// Schema versions
//
// Per PRD §5.2 item 3, every artifact type that crosses the wire should
// expose a `pub const SCHEMA_VERSION` upstream so `mm_json_negotiate()` can
// fail fast on mismatch. Upstream now exposes these as `pub const`s in
// `mixeff_rs::compiler` (e.g. `COMPILED_ARTIFACT_SCHEMA_VERSION` is `1`).
// The wrapper-side schema-negotiator stores versions as strings, so each
// upstream `u32` is mirrored here as the matching string literal. Drift
// is caught by `mm_compile_audit_smoke` in the test suite, which reads the
// constant via the FFI manifest.
//
// Schema names are stable identifiers. Bumping a version is a breaking
// change negotiated by `mm_json_negotiate()` — never silently.

const SCHEMA_VERSION_FORMULA: &str = "v0";
const SCHEMA_VERSION_COMPILED_ARTIFACT: &str = "1";
const SCHEMA_VERSION_MODEL_AUDIT_REPORT: &str = "2";
const SCHEMA_VERSION_RANDOM_TERM_CARD: &str = "1";
const SCHEMA_VERSION_FIXED_EFFECT_INFERENCE_TABLE: &str =
    FIXED_EFFECT_INFERENCE_TABLE_SCHEMA_VERSION;
const SCHEMA_NAME_MARGINAL_QUANTITY_TABLE: &str = "mixedmodels.marginal_quantity_table";
const SCHEMA_VERSION_MARGINAL_QUANTITY_TABLE: &str = "1.0.0";
const SCHEMA_NAME_MODEL_COMPARISON_TABLE: &str = "mixedmodels.model_comparison_table";
const SCHEMA_VERSION_MODEL_COMPARISON_TABLE: &str = "1.0.0";

// Closed list of (schema_name, schema_version) the wrapper currently
// knows how to consume. Future phases extend this when artifacts gain
// schemas (compiled-model artifact, audit, theta_map, certificate,
// inference, reproducibility, prediction).
const KNOWN_SCHEMAS: &[(&str, &str)] = &[
    ("formula", SCHEMA_VERSION_FORMULA),
    (
        "mixedmodels.compiled_model_artifact",
        SCHEMA_VERSION_COMPILED_ARTIFACT,
    ),
    (
        "mixedmodels.model_audit_report",
        SCHEMA_VERSION_MODEL_AUDIT_REPORT,
    ),
    (
        "mixedmodels.random_term_card",
        SCHEMA_VERSION_RANDOM_TERM_CARD,
    ),
    (
        FIXED_EFFECT_INFERENCE_TABLE_SCHEMA,
        SCHEMA_VERSION_FIXED_EFFECT_INFERENCE_TABLE,
    ),
    (
        SCHEMA_NAME_MARGINAL_QUANTITY_TABLE,
        SCHEMA_VERSION_MARGINAL_QUANTITY_TABLE,
    ),
    (
        SCHEMA_NAME_MODEL_COMPARISON_TABLE,
        SCHEMA_VERSION_MODEL_COMPARISON_TABLE,
    ),
    (BOUNDARY_LRT_SCHEMA, BOUNDARY_LRT_SCHEMA_VERSION),
    (FIT_SUMMARY_SCHEMA, FIT_SUMMARY_SCHEMA_VERSION),
    (
        PROFILE_LIKELIHOOD_CI_SCHEMA,
        PROFILE_LIKELIHOOD_CI_SCHEMA_VERSION,
    ),
];

// ---------------------------------------------------------------------------
// Interrupt bridge
//
// R_CheckUserInterrupt() longjmps to R's top level when an interrupt is
// pending. Calling it directly from Rust would unwind through Rust frames
// without running destructors (undefined behaviour for Rust, and it leaks
// the engine state). Instead it is called inside R_ToplevelExec(), which
// catches the jump and reports it as FALSE: the Rust side only ever sees a
// boolean, and the engine's progress-callback hook turns it into
// MixedModelError::Interrupted, which returns through normal `Result`
// propagation. The R layer re-raises it as a typed `mm_interrupted`
// condition.

extern "C" {
    fn R_CheckUserInterrupt();
    fn Rprintf(format: *const std::os::raw::c_char, ...);
    fn R_ToplevelExec(
        fun: Option<unsafe extern "C" fn(*mut std::os::raw::c_void)>,
        data: *mut std::os::raw::c_void,
    ) -> std::os::raw::c_int;
}

unsafe extern "C" fn check_interrupt_trampoline(_data: *mut std::os::raw::c_void) {
    R_CheckUserInterrupt();
}

/// `true` when the user has requested an interrupt (Ctrl-C / Esc). Never
/// longjmps. Must be called from the R main thread (the engine runs the fit
/// loops on the calling thread).
#[inline]
fn r_interrupt_pending() -> bool {
    // SAFETY: R_ToplevelExec runs the trampoline in a fresh top-level
    // context and returns FALSE (0) if it was exited by a longjmp (the
    // pending interrupt); no Rust frames are inside that context.
    unsafe { R_ToplevelExec(Some(check_interrupt_trampoline), std::ptr::null_mut()) == 0 }
}

const INTERRUPT_MESSAGE: &str = "user interrupt (Ctrl-C)";

/// Engine progress callback that stops the active loop when R has a pending
/// interrupt. Attached to every fit the bridge starts; refits (bootstrap,
/// profile, comparison) inherit it.
///
/// The callback captures the thread that created it (the R main thread: every
/// bridge entry point runs there) and is a no-op on any other thread, so an
/// engine worker thread that inherits it through a model clone can never call
/// into R. The engine's threaded bootstrap/profile drivers already keep the
/// callback on the calling thread; this guard makes that a hard invariant.
fn r_interrupt_callback() -> FitProgressCallback {
    r_fit_callback(false)
}

unsafe extern "C" fn progress_print_trampoline(data: *mut std::os::raw::c_void) {
    Rprintf(c"%s\n".as_ptr(), data as *const std::os::raw::c_char);
}

fn r_fit_callback(verbose: bool) -> FitProgressCallback {
    let r_thread = std::thread::current().id();
    let last = std::sync::Mutex::new((None, 0usize, std::time::Instant::now()));
    FitProgressCallback::new(move |progress| {
        if std::thread::current().id() != r_thread {
            return Ok(());
        }
        if r_interrupt_pending() {
            return Err(MixedModelError::Interrupted(INTERRUPT_MESSAGE.to_string()));
        }
        let label = match progress.phase {
            FitProgressPhase::GlmmInitializer => "joint-Laplace initializer",
            FitProgressPhase::ProfiledGlmmOptimizer => "profiled-PIRLS optimizer",
            FitProgressPhase::JointGlmmOptimizer => "joint GLMM optimizer",
            _ => return Ok(()), // Inner PIRLS callbacks still poll for interrupts.
        };
        if verbose {
            let mut last = last.lock().expect("progress state poisoned");
            if last.0 != Some(progress.phase)
                || progress.current <= 1
                || progress.current.saturating_sub(last.1) >= 25
                || last.2.elapsed().as_secs() >= 5
                || progress
                    .total
                    .is_some_and(|total| progress.current >= total)
            {
                let budget = progress
                    .total
                    .map(|n| format!(" / {n}"))
                    .unwrap_or_default();
                let text = std::ffi::CString::new(format!(
                    "mixeff: {label}, evaluation {}{budget}",
                    progress.current
                ))
                .expect("progress text has no NUL");
                // Keep any R longjmp inside R_ToplevelExec, including one during console output.
                let printed = unsafe {
                    R_ToplevelExec(
                        Some(progress_print_trampoline),
                        text.as_ptr() as *mut std::os::raw::c_void,
                    )
                };
                if printed == 0 {
                    return Err(MixedModelError::Interrupted(INTERRUPT_MESSAGE.into()));
                }
                *last = (
                    Some(progress.phase),
                    progress.current,
                    std::time::Instant::now(),
                );
            }
        }
        Ok(())
    })
}

/// Error text for a bridge-side interrupt check outside an engine loop.
fn interrupted_error() -> String {
    format!("mm_interrupted: Operation interrupted: {INTERRUPT_MESSAGE}")
}

// ---------------------------------------------------------------------------
// Bridge functions exposed to R
// ---------------------------------------------------------------------------

/// Parse an lme4-style formula string and return its canonical form.
///
/// On success, returns the formula's `Display` rendering as a single
/// character string. On parse failure, throws an extendr error whose message
/// is prefixed with `mm_formula_error:` so the R wrapper can convert it to a
/// typed `mm_formula_error` condition.
///
/// @noRd
#[extendr]
fn mm_parse_formula(formula: &str) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        parse_formula(formula)
            .map(|f| format!("{}", f))
            .map_err(|e| format!("mm_formula_error: {}", e))
    })()
    .map_err(MmBridgeError)
}

/// Return the package's formula manifest.
///
/// A small, versioned record of what the wrapper supports today. R callers
/// use this to gate behavior on capabilities rather than hard-coding
/// assumptions, and to record provenance on `mm_fit` artifacts.
///
/// @noRd
#[extendr]
fn mm_formula_manifest() -> List {
    let artifact = mixeff_rs::compiler::SchemaMetadata::compiled_model_artifact();
    let operators: Robj = vec!["+", "-", "*", ":", "/", "&", "|", "||"].into();
    let intercept_forms: Robj = vec!["1", "0", "-1"].into();
    let random_term_forms: Robj = vec![
        "(1 | g)",
        "(0 + x | g)",
        "(1 + x | g)",
        "(1 + x || g)",
        "(1 | g) + (0 + x | g)",
        "(1 | a/b)",
        "(1 | g:h)",
        "(1 | g) + (1 | h)",
    ]
    .into();
    let transformations: Robj = vec![
        "implicit_intercept",
        "nested_grouping_expansion",
        "interaction_grouping",
    ]
    .into();

    let formula_features = list!(
        operators = operators,
        intercept_forms = intercept_forms,
        random_term_forms = random_term_forms,
        transformations = transformations,
    );

    // Manifest keys mirror the negotiator's `KNOWN_SCHEMAS` entries
    // exactly; the agreement test in `test-schema-versioning.R` checks
    // every manifest key resolves to the same string in
    // `mm_json_known_schemas()`. The compiled-artifact schema name
    // contains a dot (`mixedmodels.compiled_model_artifact`) which
    // extendr's `list!` macro cannot accept as an identifier-style key,
    // so we build this inner list via `List::from_pairs`.
    let schema_versions = List::from_pairs([
        ("formula", Robj::from(SCHEMA_VERSION_FORMULA)),
        (
            "mixedmodels.compiled_model_artifact",
            Robj::from(SCHEMA_VERSION_COMPILED_ARTIFACT),
        ),
        (
            "mixedmodels.model_audit_report",
            Robj::from(SCHEMA_VERSION_MODEL_AUDIT_REPORT),
        ),
        (
            "mixedmodels.random_term_card",
            Robj::from(SCHEMA_VERSION_RANDOM_TERM_CARD),
        ),
        (
            FIXED_EFFECT_INFERENCE_TABLE_SCHEMA,
            Robj::from(SCHEMA_VERSION_FIXED_EFFECT_INFERENCE_TABLE),
        ),
        (
            SCHEMA_NAME_MARGINAL_QUANTITY_TABLE,
            Robj::from(SCHEMA_VERSION_MARGINAL_QUANTITY_TABLE),
        ),
        (
            SCHEMA_NAME_MODEL_COMPARISON_TABLE,
            Robj::from(SCHEMA_VERSION_MODEL_COMPARISON_TABLE),
        ),
        (FIT_SUMMARY_SCHEMA, Robj::from(FIT_SUMMARY_SCHEMA_VERSION)),
        (
            PROFILE_LIKELIHOOD_CI_SCHEMA,
            Robj::from(PROFILE_LIKELIHOOD_CI_SCHEMA_VERSION),
        ),
    ]);

    let capabilities = list!(
        parse_formula = TRUE,
        compile_model = TRUE,
        audit_design = TRUE,
        explain_model = TRUE,
        random_options = TRUE,
        compare_covariance = TRUE,
        fit_lmm = TRUE,
        audit = TRUE,
        changes = TRUE,
        diagnostics = TRUE,
        fit_status = TRUE,
        parameterization = TRUE,
        roles = TRUE,
        as_json = TRUE,
        fit_glmm = TRUE,
        simulate = TRUE,
        inference = TRUE,
        fixed_effect_inference_table = TRUE,
        satterthwaite = TRUE,
        kenward_roger_explicit = TRUE,
        bootstrap_fixed_effect_payload = TRUE,
        model_comparison_table = TRUE,
        fit_summary_payload = TRUE,
        marginal_quantity_table = TRUE,
        marginal_quantities = TRUE,
        verify_convergence = TRUE,
    );

    list!(
        mixeff_rust_version = env!("CARGO_PKG_VERSION"),
        crate_version = artifact.crate_version.unwrap_or_default(),
        schema_versions = schema_versions,
        formula_features = formula_features,
        capabilities = capabilities,
    )
}

/// Negotiate a single schema declaration against the wrapper's known set.
///
/// Returns `TRUE` on a clean match. On mismatch or unknown schema, throws
/// an extendr error prefixed with `mm_schema_error:` for routing to the
/// typed condition on the R side. The full negotiation logic (multi-schema
/// headers, version-range comparisons) lives in R; this function is a
/// pin-point primitive over the closed `KNOWN_SCHEMAS` table.
///
/// @noRd
#[extendr]
fn mm_json_negotiate_one(name: &str, version: &str) -> std::result::Result<bool, MmBridgeError> {
    (|| -> std::result::Result<bool, String> {
        for (n, v) in KNOWN_SCHEMAS {
            if *n == name {
                if *v == version {
                    return Ok(true);
                }
                return Err(format!(
                    "mm_schema_error: schema '{}' version mismatch (wrapper expects '{}', got '{}')",
                    name, v, version
                ));
            }
        }
        Err(format!("mm_schema_error: unknown schema '{}'", name))
    })()
    .map_err(MmBridgeError)
}

/// Return the closed list of (schema_name, schema_version) the wrapper
/// currently knows how to consume.
///
/// @noRd
#[extendr]
fn mm_json_known_schemas() -> List {
    let names: Robj = KNOWN_SCHEMAS
        .iter()
        .map(|(n, _)| *n)
        .collect::<Vec<_>>()
        .into();
    let versions: Robj = KNOWN_SCHEMAS
        .iter()
        .map(|(_, v)| *v)
        .collect::<Vec<_>>()
        .into();
    list!(name = names, version = versions)
}

/// Compile a formula against a data manifest and return the artifact JSON.
///
/// Runs the upstream `parse_formula` -> `compile_formula_ir` ->
/// `CompiledModelArtifact::new` -> `attach_design_audit` pipeline and
/// returns the serialized `CompiledModelArtifact` (schema
/// `mixedmodels.compiled_model_artifact` v1). No fit happens here — that
/// lands in Phase 1.E.
///
/// Inputs follow the wire format described in `data.rs`. The R wrapper
/// (`compile_model()`) is the only supported caller; it validates the
/// shape before invoking this primitive, so most error paths surface as
/// `mm_data_error:` / `mm_formula_error:` / `mm_schema_error:` tagged
/// strings the R side routes to typed conditions.
///
/// @noRd
#[extendr]
fn mm_compile_model_json(
    formula: &str,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let parsed = parse_formula(formula).map_err(|e| format!("mm_formula_error: {}", e))?;
        let semantic = compile_formula_ir(&parsed);
        let df = data::build_dataframe(
            &numeric_columns,
            &categorical_values,
            &categorical_levels,
            &categorical_ordered,
            &column_order,
        )?;

        let mut artifact = CompiledModelArtifact::new(parsed.to_string(), semantic);
        artifact.attach_design_audit(&df);

        serde_json::to_string(&artifact)
            .map_err(|e| format!("mm_schema_error: failed to serialize artifact: {}", e))
    })()
    .map_err(MmBridgeError)
}

/// Compile a model for an immediately following fit (`lmm()` / `glmm()`).
///
/// Compiles and audits the formula against the data once through the
/// engine's `CompiledModelSpec` and returns the pre-fit artifact JSON plus an
/// external pointer to the owned spec (`list(json = , handle = )`). The fit
/// entry point consumes the spec, so the model is built without a second
/// compile/audit or a second data translation. The artifact is the one the
/// fitted model starts from.
///
/// When the engine refuses to compile (e.g. no random-effect term, an
/// in-formula transform that cannot be evaluated) this falls back to the
/// `mm_compile_model_json` artifact with `handle = NULL`, so the fit takes the
/// one-step path and raises the same typed error it always did.
///
/// @noRd
#[extendr]
fn mm_compile_model_spec(
    formula: &str,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
) -> std::result::Result<Robj, MmBridgeError> {
    (|| -> std::result::Result<Robj, String> {
        let parsed = parse_formula(formula).map_err(|e| format!("mm_formula_error: {}", e))?;
        let df = data::build_dataframe(
            &numeric_columns,
            &categorical_values,
            &categorical_levels,
            &categorical_ordered,
            &column_order,
        )?;
        match CompiledModelSpec::compile(parsed.clone(), &df) {
            Ok(spec) => {
                let json = serde_json::to_string(spec.artifact())
                    .map_err(|e| format!("mm_schema_error: failed to serialize artifact: {}", e))?;
                let handle =
                    ExternalPtr::new(CompiledSpecSlot(RefCell::new(Some(spec.into_owned()))));
                Ok(list!(json = json, handle = handle).into())
            }
            Err(_) => {
                let semantic = compile_formula_ir(&parsed);
                let mut artifact = CompiledModelArtifact::new(parsed.to_string(), semantic);
                artifact.attach_design_audit(&df);
                let json = serde_json::to_string(&artifact)
                    .map_err(|e| format!("mm_schema_error: failed to serialize artifact: {}", e))?;
                Ok(list!(json = json, handle = ()).into())
            }
        }
    })()
    .map_err(MmBridgeError)
}

/// Fit a linear mixed-effects model and return the fit payload JSON.
///
/// This is the Phase 1.E fit primitive: parse formula, build the upstream
/// `DataFrame`, construct `LinearMixedModel`, run `.fit(reml)`, then return
/// the post-fit `CompiledModelArtifact` plus flat extractor-friendly numeric
/// duplicates. R owns the user-facing S3 surface; Rust owns the numerical fit
/// and the compiler/audit artifact.
///
/// @noRd
#[extendr]
fn mm_fit_lmm_json(
    formula: &str,
    reml: bool,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    #[extendr(default = "NULL")] spec_handle: Robj,
    #[extendr(default = "FALSE")] keep_handle: bool,
) -> std::result::Result<Robj, MmBridgeError> {
    with_fit_threads(control_json, |control| {
        // Build from the spec `lmm()` compiled (no second compile/audit, no
        // data on the wire); without one, compile from the data here.
        let mut model = match take_compiled_spec(&spec_handle) {
            Some(spec) => {
                let weights = optional_case_weights(&weights, spec.nrow())?;
                LinearMixedModel::from_compiled(spec, weights.as_deref())
            }
            None => {
                let parsed =
                    parse_formula(formula).map_err(|e| format!("mm_formula_error: {}", e))?;
                let df = data::build_dataframe(
                    &numeric_columns,
                    &categorical_values,
                    &categorical_levels,
                    &categorical_ordered,
                    &column_order,
                )?;
                let weights = optional_case_weights(&weights, df.nrow())?;
                LinearMixedModel::new(parsed, &df, weights.as_deref())
            }
        }
        .map_err(|e| format!("mm_fit_error: failed to construct LMM: {}", e))?;
        // Caller optimizer controls (mm_control optimizer/tolerance/start/max_feval);
        // default keeps the driver's automatic selection. Applied here and in the
        // recompute helper so refits (predict/inference) reproduce the same fit.
        let optimizer_control = parse_optimizer_control(control)?;
        let fit_options = if reml {
            FitOptions::reml()
        } else {
            FitOptions::ml()
        }
        .with_optimizer_control(optimizer_control)
        .with_progress_callback(r_interrupt_callback());
        model
            .fit_with_options(fit_options)
            .map_err(|e| format!("mm_fit_error: failed to fit LMM: {}", e))?;

        let artifact_json = serde_json::to_string(model.compiler_artifact()).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize post-fit artifact: {}",
                e
            )
        })?;
        let artifact_value: Value = serde_json::from_str(&artifact_json).map_err(|e| {
            format!(
                "mm_schema_error: failed to inspect post-fit artifact JSON: {}",
                e
            )
        })?;
        let fit_status = artifact_value
            .get("optimizer_certificate")
            .and_then(|x| x.get("status"))
            .and_then(Value::as_str)
            .unwrap_or("not_assessed");

        let beta = model.coef();
        let beta_names = model.coef_names();
        let std_errors = model.stderror();
        let fixed_fitted = model.fixed_effect_fitted();
        let log_likelihood = model.loglikelihood();
        let dof = model.dof();
        let nobs = model.nobs();
        let df_residual = nobs.saturating_sub(dof);

        let opt = model.opt_summary();
        let fit_summary = serde_json::to_value(FitSummaryPayload::from_linear_model(&model))
            .map_err(|e| {
                format!(
                    "mm_schema_error: failed to serialize fit-summary payload: {}",
                    e
                )
            })?;
        let (fitted_state, restoration_error) = match model.snapshot_json() {
            Ok(snapshot) => (Some(snapshot), None),
            Err(error) => (None, Some(error.to_string())),
        };
        let payload = json!({
            "schema": {
                "schema_name": "mixeff.lmm_fit_result",
                "schema_version": 1
            },
            "artifact_json": artifact_json,
            "fitted_state": fitted_state,
            "restoration_error": restoration_error,
            "formula": model.formula().to_string(),
            "reml": reml,
            "beta": beta.iter().copied().collect::<Vec<_>>(),
            "beta_names": beta_names,
            // Columns pivoted out for rank deficiency (R's rule: the earlier of two
            // collinear columns is kept); `beta` carries 0 for them.
            "dropped_coef_names": model.dropped_coef_names(),
            "theta": model.theta(),
            "sigma": model.sigma(),
            "log_likelihood": log_likelihood,
            "deviance": -2.0 * log_likelihood,
            "aic": model.aic(),
            "bic": model.bic(),
            "nobs": nobs,
            "dof": dof,
            "df_residual": df_residual,
            "fit_status": fit_status,
            "std_errors": std_errors.iter().copied().collect::<Vec<_>>(),
            "ranef": random_effects_json(&model),
            "varcorr": varcorr_json(&model),
            "fit_summary": fit_summary,
            "optimizer": {
                "backend": opt.backend_name(),
                "algorithm": opt.optimizer_name(),
                "return_value": opt.return_value.as_str(),
                "function_evaluations": opt.feval,
                "objective": opt.fmin,
                "reml": opt.reml
            }
        });

        let json = serde_json::to_string(&payload)
            .map_err(|e| format!("mm_schema_error: failed to serialize fit result: {}", e))?;
        // The n-length vectors cross as R doubles, not JSON text: formatting and
        // re-parsing them dominated the bridge cost on large data.
        let fixed_fitted = Doubles::from_values(fixed_fitted.iter().copied());
        let fitted = Doubles::from_values(model.fitted().iter().copied());
        let residuals = Doubles::from_values(model.residuals().iter().copied());
        let handle: Robj = if keep_handle {
            ExternalPtr::new(FittedLmmHandle(model)).into()
        } else {
            ().into()
        };
        Ok(list!(
            json = json,
            fixed_fitted = fixed_fitted,
            fitted = fitted,
            residuals = residuals,
            handle = handle
        )
        .into())
    })
    .map_err(MmBridgeError)
}

/// Fit a generalized linear mixed-effects model and return the fit payload JSON.
///
/// This is the Stage B.1 GLMM fit primitive. The R layer owns formula/data
/// validation and user-facing S3 shape; Rust owns construction of the upstream
/// `GeneralizedLinearMixedModel`, the PIRLS fit, and the compiler artifact.
/// `method = "pirls_profiled"` maps to upstream `fast = true`. `method =
/// "joint_laplace"` maps to the labelled upstream `fast = false, n_agq = 1`
/// joint route.
///
/// @noRd
#[extendr]
fn mm_fit_glmm_json(
    formula: &str,
    family: &str,
    link: &str,
    method: &str,
    n_agq: i32,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    offset: Doubles,
    control_json: &str,
    #[extendr(default = "NULL")] spec_handle: Robj,
    #[extendr(default = "FALSE")] keep_handle: bool,
) -> std::result::Result<Robj, MmBridgeError> {
    with_fit_threads(control_json, |control| {
        // Build from the spec `glmm()` compiled when there is one (no second
        // compile/audit, no data on the wire); otherwise from the data.
        let compiled = take_compiled_spec(&spec_handle);
        let df = match compiled {
            Some(_) => None,
            None => Some(data::build_dataframe(
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &column_order,
            )?),
        };
        let source = match (compiled, df.as_ref()) {
            (Some(spec), _) => GlmmSource::Compiled(spec),
            (None, Some(df)) => GlmmSource::Raw(
                parse_formula(formula).map_err(|e| format!("mm_formula_error: {}", e))?,
                df,
            ),
            (None, None) => unreachable!("a data frame is built whenever no spec is supplied"),
        };
        let nrow = source.nrow();
        let family_spec = glmm_family(family)?;
        let family = family_spec.0;
        let link = glmm_link(link)?;
        let (fast, method_label) = glmm_method(method, n_agq)?;
        let n_agq = usize::try_from(n_agq)
            .map_err(|_| "mm_arg_error: nAGQ must be a positive integer".to_string())?;

        // Prior weights (e.g. binomial trial counts) and a fixed linear-predictor
        // offset are both supported by the engine (empty Doubles => None); the
        // builder also carries the negative-binomial theta modes.
        let weights = optional_case_weights(&weights, nrow)?;
        let offset = optional_offset(&offset, nrow)?;
        let mut model = build_glmm_model(source, family_spec, link, weights, offset)?;
        apply_glmm_dispersion_control(&mut model, control)?;

        // Caller optimizer controls (mm_control optimizer/tolerance/start/max_feval)
        // route through the GLMM optimizer-control surface; absent fields keep the
        // driver's automatic selection. max_feval still caps the joint path's
        // otherwise engine-chosen budget, now via OptimizerControl rather than a
        // direct optsum poke.
        let glmm_options = glmm_fit_options(fast, n_agq, control)?;
        model
            .fit_with_glmm_options(glmm_options)
            .map_err(|e| format!("mm_fit_error: failed to fit GLMM: {}", e))?;

        let artifact_json = serde_json::to_string(model.compiler_artifact()).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize GLMM post-fit artifact: {}",
                e
            )
        })?;
        let artifact_value: Value = serde_json::from_str(&artifact_json).map_err(|e| {
            format!(
                "mm_schema_error: failed to inspect GLMM post-fit artifact JSON: {}",
                e
            )
        })?;
        let fit_status = artifact_value
            .get("optimizer_certificate")
            .and_then(|x| x.get("status"))
            .and_then(Value::as_str)
            .unwrap_or("not_assessed");

        let beta = model.coef();
        let beta_names = model.coef_names();
        let std_errors = model.stderror();
        let log_likelihood = model.loglikelihood();
        let dof = model.dof();
        let nobs = model.nobs();
        let df_residual = nobs.saturating_sub(dof);
        let opt = model.opt_summary();
        let fit_summary = serde_json::to_value(FitSummaryPayload::from_generalized_model(&model))
            .map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize GLMM fit-summary payload: {}",
                e
            )
        })?;

        let (fitted_state, restoration_error) = match model.snapshot_json() {
            Ok(snapshot) => (Some(snapshot), None),
            Err(error) => (None, Some(error.to_string())),
        };
        let payload = json!({
            "schema": {
                "schema_name": "mixeff.glmm_fit_result",
                "schema_version": 1
            },
            "artifact_json": artifact_json,
            "fitted_state": fitted_state,
            "restoration_error": restoration_error,
            "formula": model.formula_label().unwrap_or_else(|| formula.to_string()),
            "family": glmm_family_label(family),
            "link": glmm_link_label(link),
            "method": method_label,
            "n_agq": n_agq,
            // NB2 size parameter: the fitted (or fixed) theta and whether it was
            // estimated glmer.nb-style. Null for non-negative-binomial families.
            "nb_theta": model.negative_binomial_theta(),
            "nb_theta_estimated": model.negative_binomial_theta_estimated(),
            "beta": beta.iter().copied().collect::<Vec<_>>(),
            "beta_names": beta_names,
            // Columns pivoted out for rank deficiency (R's rule: the earlier of two
            // collinear columns is kept); `beta` carries 0 for them.
            "dropped_coef_names": model.dropped_coef_names(),
            "theta": model.theta(),
            "dispersion": model.dispersion(false),
            "log_likelihood": log_likelihood,
            "deviance": -2.0 * log_likelihood,
            "aic": model.aic(),
            "bic": model.bic(),
            "nobs": nobs,
            "dof": dof,
            "df_residual": df_residual,
            "fit_status": fit_status,
            "std_errors": std_errors.iter().copied().collect::<Vec<_>>(),
            "ranef": random_effects_json_glmm(&model),
            "varcorr": varcorr_json_glmm(&model),
            "fit_summary": fit_summary,
            "optimizer": {
                "backend": opt.backend_name(),
                "algorithm": opt.optimizer_name(),
                "return_value": opt.return_value.as_str(),
                "function_evaluations": opt.feval,
                "initializer": opt.initializer_feval.map(|count| serde_json::json!({
                    "function_evaluations": count,
                    "max_function_evaluations": opt.initializer_max_feval.unwrap_or_else(|| {
                        control.get("max_feval").and_then(Value::as_u64).map(|v| v as usize).unwrap_or(500)
                    }),
                    "return_value": opt.initializer_return_value,
                })),
                "objective": opt.fmin,
                "reml": opt.reml
            }
        });

        let json = serde_json::to_string(&payload).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize GLMM fit result: {}",
                e
            )
        })?;
        let fitted = Doubles::from_values(model.fitted().iter().copied());
        let residuals = Doubles::from_values(model.residuals().iter().copied());
        let handle: Robj = if keep_handle {
            ExternalPtr::new(FittedGlmmHandle(model)).into()
        } else {
            ().into()
        };
        Ok(list!(
            json = json,
            fitted = fitted,
            residuals = residuals,
            handle = handle
        )
        .into())
    })
    .map_err(MmBridgeError)
}

// The engine exposes BoundaryFixedEffectTest, but its table helpers still use
// the default policy. Adapt the public result without recomputing statistics.
// Keep the complete engine result alongside the flattened display row.
fn boundary_inference_table_json(
    model: &LinearMixedModel,
    hypotheses: Vec<FixedEffectHypothesis>,
    method: FixedEffectTestMethod,
    kind: FixedEffectInferenceRowKind,
) -> std::result::Result<String, String> {
    use mixeff_rs::compiler::{InferenceMethod, InferenceStatus, ReliabilityGrade};
    let rows: Vec<Value> = hypotheses
        .into_iter()
        .map(|hypothesis| {
            let result = model.test_contrast_with_boundary_policy(
                hypothesis,
                method,
                BoundaryInferencePolicy::ActiveSet,
            );
            let test = &result.test;
            let (method_label, warrant) = match test.method {
                InferenceMethod::Satterthwaite => (
                    "satterthwaite",
                    Some("satterthwaite_finite_difference_approximation"),
                ),
                InferenceMethod::KenwardRoger => {
                    ("kenward_roger", Some("kenward_roger_approximation"))
                }
                InferenceMethod::AsymptoticWaldZ => {
                    ("asymptotic_wald_z", Some("asymptotic_wald_z_fallback"))
                }
                InferenceMethod::ParametricBootstrap => {
                    ("bootstrap", Some("parametric_bootstrap_monte_carlo"))
                }
                InferenceMethod::NotComputed { .. } => ("not_computed", None),
            };
            let status = match test.status {
                InferenceStatus::Available => "available",
                InferenceStatus::PValueUnavailable { .. } => "p_value_unavailable",
                InferenceStatus::NotEstimable { .. } => "not_estimable",
                InferenceStatus::NotAssessed { .. } => "not_assessed",
                InferenceStatus::Unsupported { .. } => "unsupported",
            };
            let statistic_name = match test.method {
                InferenceMethod::NotComputed { .. } => None,
                InferenceMethod::AsymptoticWaldZ => Some("z"),
                _ if test.hypothesis.n_contrasts() > 1 => Some("f"),
                _ => Some("t"),
            };
            let numerator_df = if statistic_name == Some("f") {
                test.numerator_df
            } else {
                None
            };
            let reason = test.p_value_unavailable_reason();
            let reliability_reason = if test.reliability == ReliabilityGrade::NotAvailable {
                None
            } else {
                warrant
            };
            let mut details = json!({
                "contrast_family": {
                    "family_id": test.hypothesis.label,
                    "family_label": test.hypothesis.label,
                    "restriction_rows": test.hypothesis.n_contrasts(),
                    "coefficient_count": test.hypothesis.n_coefficients(),
                    "requested_rank": test.estimability.requested_rank,
                    "effective_rank": test.estimability.rank,
                    "numerator_df": numerator_df,
                },
                "boundary": result,
            });
            if let Some(scaling) = test.kenward_roger_f_scaling {
                details["kenward_roger"] = json!({
                    "restriction_rank": test.estimability.rank,
                    "f_scaling": scaling.f_scaling,
                    "statistic_scale": "kenward_roger_scaled",
                    "unscaled_statistic": scaling.unscaled_statistic,
                    "unscaled_p_value": scaling.unscaled_p_value,
                });
            }
            json!({
                "label": test.hypothesis.label,
                "kind": kind,
                "estimate": test.estimates.first(),
                "std_error": test.standard_errors.first().copied().flatten(),
                "numerator_df": numerator_df,
                "denominator_df": test.denominator_df,
                "statistic": test.statistics.first().copied().flatten(),
                "statistic_name": statistic_name,
                "p_value": test.p_values.first().copied().flatten(),
                "method": method_label,
                "covariance_method": test.covariance_method,
                "status": status,
                "reliability": test.reliability,
                "reliability_reason": reliability_reason,
                "estimability": mixeff_rs::compiler::EstimabilityAssessment::FixedContrast(
                    test.estimability.clone()
                ),
                "reason": reason,
                "reason_code": reason.map(|_| "boundary_active_set_unavailable"),
                "reason_detail": reason,
                "boundary_policy": result.policy,
                "conditioning_applied": result.conditioning_applied,
                "fixed_theta_indices": result.fixed_theta_indices,
                "fixed_components": result.fixed_components,
                "details": details,
                "notes": test.notes,
            })
        })
        .collect();
    let mut table = serde_json::to_value(FixedEffectInferenceTable::new(Vec::new()))
        .map_err(|e| format!("mm_schema_error: failed to serialize boundary table: {e}"))?;
    table["rows"] = json!(rows);
    serde_json::to_string(&table)
        .map_err(|e| format!("mm_schema_error: failed to serialize boundary table: {e}"))
}

fn boundary_inference_policy(policy: &str) -> std::result::Result<BoundaryInferencePolicy, String> {
    match policy {
        "default" => Ok(BoundaryInferencePolicy::Default),
        "active_set" => Ok(BoundaryInferencePolicy::ActiveSet),
        _ => Err(format!("mm_arg_error: unknown boundary policy '{policy}'")),
    }
}

/// Evaluate fixed-effect contrast rows through the Rust inference contract.
///
/// @noRd
#[extendr]
fn mm_fixed_effect_contrast_json(
    formula: &str,
    reml: bool,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    l_values: Doubles,
    nrow: i32,
    ncol: i32,
    labels: Strings,
    rhs: Doubles,
    method: &str,
    #[extendr(default = "NULL")] handle: Robj,
    #[extendr(default = "\"default\"")] boundary_policy: &str,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let model = lmm_or_refit(&handle, || {
            fit_lmm_from_bridge_data(
                formula,
                reml,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?;
        let hypotheses = fixed_effect_hypotheses(l_values, nrow, ncol, labels, rhs)?;
        let method = fixed_effect_test_method(method)?;
        let policy = boundary_inference_policy(boundary_policy)?;

        if policy == BoundaryInferencePolicy::ActiveSet {
            return boundary_inference_table_json(
                &model,
                hypotheses,
                method,
                FixedEffectInferenceRowKind::Contrast,
            );
        }

        serde_json::to_string(&model.fixed_effect_contrast_inference_table(hypotheses, method))
            .map_err(|e| format!("mm_schema_error: failed to serialize contrast table: {}", e))
    })()
    .map_err(MmBridgeError)
}

/// Evaluate ONE joint fixed-effect hypothesis `L beta = rhs` (all rows of
/// `L` together, an F test for Satterthwaite / Kenward-Roger) through the
/// Rust inference contract. Used for KRmodcomp-style nested model
/// comparison. Returns a fixed-effect inference table with a single term row.
///
/// @noRd
#[extendr]
fn mm_fixed_effect_joint_test_json(
    formula: &str,
    reml: bool,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    l_values: Doubles,
    nrow: i32,
    ncol: i32,
    label: &str,
    rhs: Doubles,
    method: &str,
    #[extendr(default = "NULL")] handle: Robj,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let model = lmm_or_refit(&handle, || {
            fit_lmm_from_bridge_data(
                formula,
                reml,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?;
        let nrow = usize::try_from(nrow)
            .map_err(|_| "mm_inference_unavailable: contrast row count must be non-negative")?;
        let ncol = usize::try_from(ncol)
            .map_err(|_| "mm_inference_unavailable: contrast column count must be non-negative")?;
        let l_values = l_values.iter().map(|value| value.0).collect::<Vec<_>>();
        let rhs = rhs.iter().map(|value| value.0).collect::<Vec<_>>();
        if nrow == 0 || l_values.len() != nrow * ncol || rhs.len() != nrow {
            return Err(format!(
                "mm_inference_unavailable: joint contrast has {} value(s) and {} rhs value(s), expected {} and {nrow}",
                l_values.len(),
                rhs.len(),
                nrow * ncol
            ));
        }
        let l = ContrastMatrix::new(DMatrix::from_row_slice(nrow, ncol, &l_values))
            .map_err(|e| format!("mm_inference_unavailable: {e}"))?;
        let rhs = ContrastRhs::new(DVector::from_row_slice(&rhs))
            .map_err(|e| format!("mm_inference_unavailable: {e}"))?;
        let hypothesis = FixedEffectHypothesis::new(label.to_string(), l, rhs)
            .map_err(|e| format!("mm_inference_unavailable: {e}"))?;
        let method = fixed_effect_test_method(method)?;
        let row = model.fixed_effect_contrast_inference_row(
            FixedEffectInferenceRowKind::Term,
            hypothesis,
            method,
        );
        serde_json::to_string(&FixedEffectInferenceTable::new(vec![row])).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize joint test table: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// Evaluate fixed-effect-null bootstrap contrast rows through Rust.
///
/// @noRd
#[extendr]
fn mm_fixed_effect_bootstrap_contrast_json(
    formula: &str,
    reml: bool,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    l_values: Doubles,
    nrow: i32,
    ncol: i32,
    labels: Strings,
    rhs: Doubles,
    bootstrap_options_json: &str,
    #[extendr(default = "NULL")] handle: Robj,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let model = lmm_or_refit(&handle, || {
            fit_lmm_from_bridge_data(
                formula,
                reml,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?;
        let hypotheses = fixed_effect_hypotheses(l_values, nrow, ncol, labels, rhs)?;
        let options = fixed_effect_bootstrap_options(bootstrap_options_json)?;

        serde_json::to_string(
            &model.fixed_effect_null_bootstrap_inference_table(hypotheses, options),
        )
        .map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize bootstrap contrast table: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// Evaluate a full-model bootstrap contrast payload for fixed-effect
/// confidence intervals. This target simulates from the fitted model and
/// returns interval summaries plus replicate accounting; it does not certify
/// fixed-effect hypothesis-test p-values.
///
/// @noRd
#[extendr]
fn mm_full_model_bootstrap_contrast_json(
    formula: &str,
    reml: bool,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    l_values: Doubles,
    nrow: i32,
    ncol: i32,
    labels: Strings,
    rhs: Doubles,
    bootstrap_options_json: &str,
    levels: Doubles,
    #[extendr(default = "NULL")] handle: Robj,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let model = lmm_or_refit(&handle, || {
            fit_lmm_from_bridge_data(
                formula,
                reml,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?;
        let mut hypotheses = fixed_effect_hypotheses(l_values, nrow, ncol, labels, rhs)?;
        if hypotheses.len() != 1 {
            return Err(
                "mm_inference_unavailable: full-model bootstrap intervals are currently certified only for scalar contrasts"
                    .to_string(),
            );
        }
        let hypothesis = hypotheses.remove(0);
        let options = fixed_effect_bootstrap_options(bootstrap_options_json)?;
        let level_values: Vec<f64> = levels.iter().map(|v| v.0).collect();

        // Single-row contrast: extract L row and observed contrast estimate (L * beta).
        let l_row: Vec<f64> = hypothesis.l.values.row(0).iter().copied().collect();
        let contrast_label = hypothesis.label.clone();
        let beta_observed = model.beta();
        let observed_estimate: f64 = l_row
            .iter()
            .zip(beta_observed.iter())
            .map(|(l, b)| l * b)
            .sum();

        let (mut rng, seed_record) = make_bootstrap_rng(options.seed);
        let bsamp = parametricbootstrap_with_options(
            &mut rng,
            options.requested_replicates,
            &model,
            &BootstrapExecutionOptions {
                threads: options.threads,
            },
        )
        .map_err(|e| engine_run_error("parametric bootstrap", e))?;

        // Contrast statistic per replicate: L * beta_b.
        let replicate_stats: Vec<f64> = bsamp
            .fits
            .iter()
            .map(|fit| {
                if fit.beta.iter().any(|x| !x.is_finite()) {
                    f64::NAN
                } else {
                    l_row.iter().zip(fit.beta.iter()).map(|(l, b)| l * b).sum()
                }
            })
            .collect();
        let mut finite_stats: Vec<f64> = replicate_stats
            .iter()
            .copied()
            .filter(|v| v.is_finite())
            .collect();
        if finite_stats.is_empty() {
            return Err(
                "mm_inference_unavailable: bootstrap produced no finite contrast statistics"
                    .to_string(),
            );
        }
        finite_stats.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let n_finite = finite_stats.len();

        let mut intervals = Vec::with_capacity(level_values.len() * 2);
        for &level in &level_values {
            if !(0.0 < level && level < 1.0) {
                return Err(format!(
                    "mm_inference_unavailable: bootstrap level must be in (0, 1); got {level}"
                ));
            }
            let alpha = (1.0 - level) / 2.0;
            let lower_q = quantile_sorted(&finite_stats, alpha);
            let upper_q = quantile_sorted(&finite_stats, 1.0 - alpha);
            intervals.push(json!({
                "method": "percentile",
                "level": level,
                "lower": lower_q,
                "upper": upper_q,
                "n": n_finite,
            }));
            intervals.push(json!({
                "method": "basic",
                "level": level,
                "lower": 2.0 * observed_estimate - upper_q,
                "upper": 2.0 * observed_estimate - lower_q,
                "n": n_finite,
            }));
        }

        let refit_options = BootstrapRefitOptions::from_model(&model);
        let metadata = bsamp.run_metadata_for_model(
            &model,
            BootstrapTarget::full_model_distribution(format!("contrast: {}", contrast_label)),
            options.requested_replicates,
            options.failed_refit_policy,
            seed_record,
            refit_options,
            Some(format!("contrast: {}", contrast_label)),
            Some(&replicate_stats),
            None,
        );

        let payload = json!({
            "intervals": intervals,
            "metadata": metadata,
            "replicate_statistics": replicate_stats,
            "observed_estimate": observed_estimate,
            "contrast_label": contrast_label,
        });

        serde_json::to_string(&payload).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize full-model bootstrap contrast payload: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// Evaluate a fixed-effect-null bootstrap *term* row (joint Wald/F over an
/// arbitrary L matrix) through Rust. Single-df hypotheses produce a t-form
/// row; multi-df hypotheses produce an F-form row with `numerator_df` set
/// to the effective restriction rank. Wraps
/// `LinearMixedModel::fixed_effect_null_bootstrap_inference_row` with
/// `kind = Term`.
///
/// @noRd
#[extendr]
fn mm_fixed_effect_bootstrap_term_json(
    formula: &str,
    reml: bool,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    l_values: Doubles,
    nrow: i32,
    ncol: i32,
    label: &str,
    rhs: Doubles,
    bootstrap_options_json: &str,
    #[extendr(default = "NULL")] handle: Robj,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let model = lmm_or_refit(&handle, || {
            fit_lmm_from_bridge_data(
                formula,
                reml,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?;
        let nrow_us = usize::try_from(nrow)
            .map_err(|_| "mm_inference_unavailable: contrast row count must be non-negative")?;
        let ncol_us = usize::try_from(ncol)
            .map_err(|_| "mm_inference_unavailable: contrast column count must be non-negative")?;
        let l_vec = l_values.iter().map(|v| v.0).collect::<Vec<_>>();
        let rhs_vec = rhs.iter().map(|v| v.0).collect::<Vec<_>>();
        if l_vec.len() != nrow_us * ncol_us {
            return Err(format!(
                "mm_inference_unavailable: term contrast has {} value(s), expected {}",
                l_vec.len(),
                nrow_us * ncol_us
            ));
        }
        if rhs_vec.len() != nrow_us {
            return Err(format!(
                "mm_inference_unavailable: term contrast rhs has length {}, expected {}",
                rhs_vec.len(),
                nrow_us
            ));
        }
        let l_matrix = DMatrix::from_row_slice(nrow_us, ncol_us, &l_vec);
        let contrast = ContrastMatrix::new(l_matrix)
            .map_err(|e| format!("mm_inference_unavailable: invalid contrast matrix: {}", e))?;
        let rhs_struct = ContrastRhs::new(DVector::from_vec(rhs_vec))
            .map_err(|e| format!("mm_inference_unavailable: invalid rhs: {}", e))?;
        let hypothesis = FixedEffectHypothesis::new(label.to_string(), contrast, rhs_struct)
            .map_err(|e| {
                format!(
                    "mm_inference_unavailable: invalid term hypothesis '{}': {}",
                    label, e
                )
            })?;
        let options = fixed_effect_bootstrap_options(bootstrap_options_json)?;

        let row = model.fixed_effect_null_bootstrap_inference_row(
            FixedEffectInferenceRowKind::Term,
            hypothesis,
            &options,
        );
        let table = FixedEffectInferenceTable::new(vec![row]);
        serde_json::to_string(&table).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize bootstrap term table: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// Evaluate fixed-effect term rows through Rust-owned term hypotheses.
///
/// @noRd
#[extendr]
fn mm_fixed_effect_term_json(
    formula: &str,
    reml: bool,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    method: &str,
    term_test_type: &str,
    #[extendr(default = "NULL")] handle: Robj,
    #[extendr(default = "\"default\"")] boundary_policy: &str,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let model = lmm_or_refit(&handle, || {
            fit_lmm_from_bridge_data(
                formula,
                reml,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?;
        let method = fixed_effect_test_method(method)?;
        let policy = boundary_inference_policy(boundary_policy)?;
        let term_test_type = fixed_effect_term_test_type(term_test_type)?;

        if policy == BoundaryInferencePolicy::ActiveSet {
            return boundary_inference_table_json(
                &model,
                model.fixed_effect_term_hypotheses_for_type(term_test_type),
                method,
                FixedEffectInferenceRowKind::Term,
            );
        }

        serde_json::to_string(
            &model.fixed_effect_term_inference_table_for_type(method, term_test_type),
        )
        .map_err(|e| format!("mm_schema_error: failed to serialize term table: {}", e))
    })()
    .map_err(MmBridgeError)
}

/// Run a parametric bootstrap likelihood-ratio test between two LMMs fitted
/// to the same data. Both models must be ML (the upstream engine refuses
/// REML). Returns a serialised `BootstrapLikelihoodRatioTest`.
///
/// @noRd
#[extendr]
fn mm_bootstrap_lrt_json(
    reduced_formula: &str,
    alternative_formula: &str,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    bootstrap_options_json: &str,
    #[extendr(default = "NULL")] alternative_handle: Robj,
    #[extendr(default = "NULL")] reduced_handle: Robj,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let reduced = lmm_or_refit(&reduced_handle, || {
            fit_lmm_from_bridge_data(
                reduced_formula,
                false,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?;
        // The alternative is the caller's ML fit: reuse its live model when
        // the handle is alive (the R side only passes it for an ML fit).
        let alternative = lmm_or_refit(&alternative_handle, || {
            fit_lmm_from_bridge_data(
                alternative_formula,
                false,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?;
        let options = fixed_effect_bootstrap_options(bootstrap_options_json)?;

        let observed_logl_red = reduced.loglikelihood();
        let observed_logl_alt = alternative.loglikelihood();
        let observed_lrt = 2.0 * (observed_logl_alt - observed_logl_red);
        if !observed_lrt.is_finite() {
            return Err(
                "mm_inference_unavailable: observed LRT statistic is not finite".to_string(),
            );
        }

        let (mut rng, seed_record) = make_bootstrap_rng(options.seed);

        // Custom bootstrap loop: simulate from the reduced (null) model, refit
        // both reduced and alternative on the simulated response, record the LRT.
        // We still build a MixedModelBootstrap recording the *reduced* refit
        // history so the existing run_metadata_for_model() telemetry path stays
        // intact (boundary counts, failed-refits, mcse).
        // Responses are simulated serially on this thread in the serial RNG
        // order (refits never draw from `rng`), then each replicate refits
        // fresh clones of both templates -- independently, so the replicates
        // are identical for every `threads` value.
        let n_rep = options.requested_replicates;
        let mut y_sims: Vec<DVector<f64>> = Vec::with_capacity(n_rep);
        for _ in 0..n_rep {
            y_sims.push(reduced.simulate(&mut rng));
        }
        let one_replicate = |y_sim: &DVector<f64>| -> (f64, BootstrapReplicate) {
            let mut work_red = LinearMixedModel::clone(&reduced);
            let mut work_alt = LinearMixedModel::clone(&alternative);
            let refit_red = work_red.refit(y_sim.as_slice());
            let refit_alt = work_alt.refit(y_sim.as_slice());

            let stat = match (&refit_red, &refit_alt) {
                (Ok(()), Ok(())) => {
                    let s = 2.0 * (work_alt.loglikelihood() - work_red.loglikelihood());
                    if s.is_finite() {
                        s
                    } else {
                        f64::NAN
                    }
                }
                _ => f64::NAN,
            };

            let beta = work_red.beta();
            let replicate = if refit_red.is_ok() {
                BootstrapReplicate {
                    objective: work_red.objective(),
                    sigma: work_red.sigma(),
                    beta,
                    se: work_red.stderror(),
                    theta: work_red.theta(),
                }
            } else {
                let n_beta = beta.len();
                BootstrapReplicate {
                    objective: f64::NAN,
                    sigma: f64::NAN,
                    se: DVector::from_element(n_beta, f64::NAN),
                    beta,
                    theta: work_red.theta(),
                }
            };
            (stat, replicate)
        };
        let results = run_replicates_polled(&y_sims, options.threads, &one_replicate)?;
        let mut fits: Vec<BootstrapReplicate> = Vec::with_capacity(n_rep);
        let mut replicate_stats: Vec<f64> = Vec::with_capacity(n_rep);
        for (stat, replicate) in results {
            replicate_stats.push(stat);
            fits.push(replicate);
        }

        let bsamp = MixedModelBootstrap { fits };
        let successful: usize = replicate_stats.iter().filter(|v| v.is_finite()).count();
        let p_value = if successful > 0 {
            let count_ge = replicate_stats
                .iter()
                .filter(|v| v.is_finite() && **v >= observed_lrt)
                .count();
            // (b + 1) / (n + 1): the standard Monte-Carlo p-value (Davison &
            // Hinkley), matching upstream stats::parametric_bootstrap_lrt and the
            // contrast() bootstrap route. Never returns an exact 0 from a finite
            // replicate count.
            Some(((count_ge + 1) as f64) / ((successful + 1) as f64))
        } else {
            None
        };
        let mcse = p_value.map(|p| (p * (1.0 - p) / successful as f64).sqrt());

        let refit_options = BootstrapRefitOptions::from_model(&reduced);
        let metadata = bsamp.run_metadata_for_model(
            &reduced,
            BootstrapTarget::fixed_effect_null(
                "bootstrap likelihood-ratio test",
                "alternative vs. reduced",
            ),
            options.requested_replicates,
            options.failed_refit_policy,
            seed_record,
            refit_options,
            Some("lrt_chi_square".to_string()),
            Some(&replicate_stats),
            p_value,
        );

        let payload = json!({
            "observed_statistic": observed_lrt,
            "p_value": p_value,
            "mcse": mcse,
            "notes": metadata.notes,
            "payload": {
                "metadata": metadata,
                "replicate_statistics": replicate_stats,
            },
        });

        serde_json::to_string(&payload)
            .map_err(|e| format!("mm_schema_error: failed to serialize bootstrap LRT: {}", e))
    })()
    .map_err(MmBridgeError)
}

/// Build an upstream model-comparison table for fitted LMM payloads.
///
/// Each list element is the R-side bridge payload for one fitted model
/// (`formula_string`, `REML`, `spec_data`, `weights`, and `control_json`).
/// Returning the upstream `ModelComparisonTable` keeps nestedness, ML-refit,
/// information-criteria, and reason-code rules owned by the Rust contract.
///
/// @noRd
#[extendr]
fn mm_compare_models_json(
    model_payloads: List,
    method: &str,
    refit_policy: &str,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        if model_payloads.len() < 2 {
            return Err(
                "mm_arg_error: model comparison requires at least two fitted models".to_string(),
            );
        }

        let method = model_comparison_method(method)?;
        let refit_policy = model_comparison_refit_policy(refit_policy)?;
        let payloads: Vec<Robj> = model_payloads.values().collect();
        let handles: Vec<Robj> = payloads.iter().map(payload_handle).collect();
        let mut models: Vec<Cow<'_, LinearMixedModel>> = Vec::with_capacity(payloads.len());
        for (idx, (payload, handle)) in payloads.iter().zip(handles.iter()).enumerate() {
            models.push(lmm_or_refit(handle, || {
                fit_lmm_from_bridge_payload_robj(payload, idx + 1)
            })?);
        }
        let model_refs = models
            .iter()
            .map(|model| model.as_ref() as &dyn MixedModelFit)
            .collect::<Vec<_>>();

        let table = ModelComparisonTable::compare_with_options(
            &model_refs,
            ModelComparisonOptions {
                method,
                refit_policy,
            },
        )
        .map_err(|e| format!("mm_inference_unavailable: model comparison failed: {}", e))?;

        let payload = json!({
            "schema": {
                "schema_name": SCHEMA_NAME_MODEL_COMPARISON_TABLE,
                "schema_version": SCHEMA_VERSION_MODEL_COMPARISON_TABLE,
            },
            "payload": table,
        });
        serde_json::to_string(&payload).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize model comparison: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// Boundary-aware variance-component likelihood-ratio test.
///
/// `reduced_payload` may be NULL when the tested random term is the only
/// random-effect term. In that case the reduced model is the fixed-effect
/// linear model built from the full model's response and fixed-effect design.
/// Otherwise it is the bridge payload for the reduced LMM.
///
/// @noRd
#[extendr]
fn mm_boundary_lrt_json(
    reduced_payload: Robj,
    full_payload: Robj,
    reduced_formula: &str,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let full_handle = payload_handle(&full_payload);
        let full = lmm_or_refit(&full_handle, || {
            fit_lmm_from_bridge_payload_robj(&full_payload, 2)
        })?;
        let full: &LinearMixedModel = &full;
        let result = if reduced_payload.is_null() {
            // Fitted with the full model's case weights, so both likelihoods
            // are on the same (weighted) scale.
            let reduced =
                LinearModelFit::fixed_effects_reference(full, Some(reduced_formula.to_string()))
                    .map_err(|e| {
                        format!("mm_inference_unavailable: boundary LRT reduced LM failed: {e}")
                    })?;
            BoundaryLikelihoodRatioTest::variance_component(&reduced, full)
        } else {
            let reduced_handle = payload_handle(&reduced_payload);
            let reduced = lmm_or_refit(&reduced_handle, || {
                fit_lmm_from_bridge_payload_robj(&reduced_payload, 1)
            })?;
            BoundaryLikelihoodRatioTest::variance_component(&*reduced, full)
        };

        serde_json::to_string(&result)
            .map_err(|e| format!("mm_schema_error: failed to serialize boundary LRT: {e}"))
    })()
    .map_err(MmBridgeError)
}

/// Bounded convergence verification for a fitted LMM.
///
/// Rebuilds and refits the model from the R-side bridge payload (the same
/// payload `mm_compare_models_json` / `mm_boundary_lrt_json` use), then runs
/// the engine's verification workflow: restart from the optimum, jittered
/// restarts, and (optionally) an alternate-optimizer consensus pass. The
/// verifier re-runs its own fits internally, so no optimizer state has to
/// cross the boundary. `options_json` carries R-side overrides; absent
/// fields keep the engine defaults.
///
/// @noRd
#[extendr]
fn mm_verify_convergence_json(
    fit_payload: Robj,
    options_json: &str,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let overrides: Value = serde_json::from_str(options_json)
            .map_err(|e| format!("mm_arg_error: invalid verification options JSON: {}", e))?;

        let mut options = ConvergenceVerificationOptions::default();
        if let Some(v) = overrides
            .get("restart_from_optimum")
            .and_then(Value::as_bool)
        {
            options.restart_from_optimum = v;
        }
        if let Some(v) = overrides.get("jitter_starts").and_then(Value::as_u64) {
            options.jitter_starts = v as usize;
        }
        if let Some(v) = overrides.get("jitter_scale").and_then(Value::as_f64) {
            options.jitter_scale = v;
        }
        if let Some(v) = overrides
            .get("run_optimizer_consensus")
            .and_then(Value::as_bool)
        {
            options.run_optimizer_consensus = v;
        }
        if let Some(v) = overrides
            .get("max_function_evaluations")
            .and_then(Value::as_u64)
        {
            options.max_function_evaluations = v as usize;
        }
        if let Some(v) = overrides.get("theta_tolerance").and_then(Value::as_f64) {
            options.theta_tolerance = v;
        }
        if let Some(v) = overrides.get("beta_tolerance").and_then(Value::as_f64) {
            options.beta_tolerance = v;
        }

        // Verification refits from the optimum and jittered starts, mutating
        // the model: run it on a clone of the live model, never on the cache.
        let handle = payload_handle(&fit_payload);
        let mut model = lmm_or_refit(&handle, || {
            fit_lmm_from_bridge_payload_robj(&fit_payload, 1)
        })?
        .into_owned();
        if let Some(v) = overrides.get("objective_tolerance").and_then(Value::as_f64) {
            options.objective_tolerance = v;
        } else {
            let objective = model.opt_summary().fmin;
            if objective.is_finite() {
                options.objective_tolerance =
                    options.objective_tolerance.max(1e-9 * objective.abs());
            }
        }
        let verification = model
            .verify_convergence_with_options(options)
            .map_err(|e| {
                format!(
                    "mm_inference_unavailable: convergence verification failed: {}",
                    e
                )
            })?;

        serde_json::to_string(&verification).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize convergence verification: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// GLMM convergence verification through
/// `GeneralizedLinearMixedModel::verify_convergence_with_options`.
///
/// Refits the model from the bridge payload with the requested estimator and
/// runs the engine-owned verification (restart from optimum plus jittered
/// refits). When the refit of a substituted (fallback) fit falls back the
/// same way, every run verifies the profiled objective the fitted numbers
/// came from, with ordinary objective deltas; the engine reports a
/// substitution run (no delta) only when the reference refit certifies the
/// joint route but an individual run falls back.
/// Options start from `ConvergenceVerificationOptions::glmm_defaults()`
/// (no consensus pass; objective tolerance sized to the inner-PIRLS noise
/// floor; beta tolerance sized to the joint path's derivative-free search);
/// `options_json` carries R-side overrides.
///
/// @noRd
#[extendr]
fn mm_verify_convergence_glmm_json(
    fit_payload: Robj,
    options_json: &str,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let overrides: Value = serde_json::from_str(options_json)
            .map_err(|e| format!("mm_arg_error: invalid verification options JSON: {}", e))?;

        let mut options = ConvergenceVerificationOptions::glmm_defaults();
        if let Some(v) = overrides
            .get("restart_from_optimum")
            .and_then(Value::as_bool)
        {
            options.restart_from_optimum = v;
        }
        if let Some(v) = overrides.get("jitter_starts").and_then(Value::as_u64) {
            options.jitter_starts = v as usize;
        }
        if let Some(v) = overrides.get("jitter_scale").and_then(Value::as_f64) {
            options.jitter_scale = v;
        }
        if let Some(v) = overrides
            .get("run_optimizer_consensus")
            .and_then(Value::as_bool)
        {
            options.run_optimizer_consensus = v;
        }
        if let Some(v) = overrides
            .get("max_function_evaluations")
            .and_then(Value::as_u64)
        {
            options.max_function_evaluations = v as usize;
        }
        if let Some(v) = overrides.get("objective_tolerance").and_then(Value::as_f64) {
            options.objective_tolerance = v;
        }
        if let Some(v) = overrides.get("theta_tolerance").and_then(Value::as_f64) {
            options.theta_tolerance = v;
        }
        if let Some(v) = overrides.get("beta_tolerance").and_then(Value::as_f64) {
            options.beta_tolerance = v;
        }

        let handle = payload_handle(&fit_payload);
        let mut model = glmm_or_refit(&handle, || {
            fit_glmm_from_bridge_payload_robj(&fit_payload, 1)
        })?
        .into_owned();
        let verification = model
            .verify_convergence_with_options(options)
            .map_err(|e| {
                format!(
                    "mm_inference_unavailable: convergence verification failed: {}",
                    e
                )
            })?;

        serde_json::to_string(&verification).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize convergence verification: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// GLMM parametric bootstrap through
/// `mixeff_rs::stats::bootstrap::parametricbootstrap_glmm`.
///
/// Refits the template model from the bridge payload, then for each
/// replicate simulates a response under fresh random-effect draws and
/// refits a clone, recording objective, dispersion, beta, descriptive
/// replicate SEs, and theta. Failed refits are recorded as NaN replicates
/// (the caller filters on objective finiteness -- no silent removal).
/// Supported families: Bernoulli, Binomial, Poisson, NegativeBinomial
/// (fixed-theta templates condition replicates on that theta;
/// estimated-theta templates re-estimate theta per replicate), and Gamma. Deterministic under the caller-supplied `seed`.
///
/// @noRd
#[extendr]
fn mm_glmm_parametric_bootstrap_json(
    fit_payload: Robj,
    options_json: &str,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let opts: Value = serde_json::from_str(options_json)
            .map_err(|e| format!("mm_arg_error: invalid bootstrap options JSON: {}", e))?;
        let nsim = opts
            .get("nsim")
            .and_then(Value::as_u64)
            .filter(|v| *v >= 1)
            .ok_or_else(|| "mm_arg_error: bootstrap nsim must be a positive integer".to_string())?
            as usize;
        let seed = opts.get("seed").and_then(Value::as_u64).ok_or_else(|| {
            "mm_arg_error: bootstrap seed must be a non-negative integer".to_string()
        })?;

        let threads = bridge_threads(&opts)?;
        let handle = payload_handle(&fit_payload);
        let model = glmm_or_refit(&handle, || {
            fit_glmm_from_bridge_payload_robj(&fit_payload, 1)
        })?;
        let model: &GeneralizedLinearMixedModel = &model;
        let beta_names = model.coef_names();
        let mut rng = StdRng::seed_from_u64(seed);
        let boot = mixeff_rs::stats::bootstrap::parametricbootstrap_glmm_with_options(
            &mut rng,
            nsim,
            model,
            &BootstrapExecutionOptions { threads },
        )
        .map_err(|e| engine_run_error("GLMM parametric bootstrap", e))?;

        let boot_json = serde_json::to_value(&boot).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize GLMM bootstrap replicates: {}",
                e
            )
        })?;
        serde_json::to_string(&serde_json::json!({
            "beta_names": beta_names,
            "requested": nsim,
            "seed": seed,
            "threads": threads,
            "bootstrap": boot_json,
            "template": model.compiler_artifact().glmm_fit_metadata,
            "template_objective": model.objective(),
            "replicate_estimator_policy": "preserve_effective_or_fail",
        }))
        .map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize GLMM bootstrap payload: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

fn fit_glmm_from_bridge_payload_robj(
    payload: &Robj,
    index: usize,
) -> std::result::Result<GeneralizedLinearMixedModel, String> {
    let payload_list = List::try_from(payload).map_err(|e| {
        format!("mm_schema_error: GLMM bridge payload {index} must be a list: {e:?}")
    })?;
    let payload_map = list_to_map(&payload_list, &format!("GLMM bridge payload {index}"))?;
    let spec_data = required_list(&payload_map, "spec_data", index)?;
    let spec_map = list_to_map(
        &spec_data,
        &format!("GLMM bridge payload {index} spec_data"),
    )?;

    let formula = required_string(&payload_map, "formula_string", index)?;
    let family = required_string(&payload_map, "family", index)?;
    let link = required_string(&payload_map, "link", index)?;
    let method = required_string(&payload_map, "method", index)?;
    let n_agq_values = required_doubles(&payload_map, "n_agq", index)?;
    let n_agq = n_agq_values
        .iter()
        .next()
        .map(|v| v.0)
        .filter(|v| v.is_finite() && *v >= 1.0)
        .ok_or_else(|| {
            format!("mm_schema_error: GLMM bridge payload {index} n_agq must be a positive number")
        })? as i32;
    let column_order = required_strings(&spec_map, "column_order", index)?;
    let numeric_columns = required_list(&spec_map, "numeric_columns", index)?;
    let categorical_values = required_list(&spec_map, "categorical_values", index)?;
    let categorical_levels = required_list(&spec_map, "categorical_levels", index)?;
    let categorical_ordered = required_strings(&spec_map, "categorical_ordered", index)?;
    let weights = required_doubles(&payload_map, "weights", index)?;
    let offset = required_doubles(&payload_map, "offset", index)?;
    let control_json = required_string(&payload_map, "control_json", index)?;

    fit_glmm_from_bridge_data(
        &formula,
        &family,
        &link,
        &method,
        n_agq,
        &column_order,
        &numeric_columns,
        &categorical_values,
        &categorical_levels,
        &categorical_ordered,
        &weights,
        &offset,
        &control_json,
    )
}

fn fit_lmm_from_bridge_data(
    formula: &str,
    reml: bool,
    column_order: &Strings,
    numeric_columns: &List,
    categorical_values: &List,
    categorical_levels: &List,
    categorical_ordered: &Strings,
    weights: &Doubles,
    control_json: &str,
) -> std::result::Result<LinearMixedModel, String> {
    with_fit_threads(control_json, |control| {
        let parsed = parse_formula(formula).map_err(|e| format!("mm_formula_error: {}", e))?;
        let df = data::build_dataframe(
            numeric_columns,
            categorical_values,
            categorical_levels,
            categorical_ordered,
            column_order,
        )?;
        let weights = optional_case_weights(weights, df.nrow())?;
        let mut model = LinearMixedModel::new(parsed, &df, weights.as_deref())
            .map_err(|e| format!("mm_fit_error: failed to construct LMM: {}", e))?;
        // Caller optimizer controls (mm_control optimizer/tolerance/start/max_feval);
        // default keeps the driver's automatic selection. Applied here and in the
        // recompute helper so refits (predict/inference) reproduce the same fit.
        let optimizer_control = parse_optimizer_control(control)?;
        let fit_options = if reml {
            FitOptions::reml()
        } else {
            FitOptions::ml()
        }
        .with_optimizer_control(optimizer_control)
        .with_progress_callback(r_interrupt_callback());
        model
            .fit_with_options(fit_options)
            .map_err(|e| format!("mm_fit_error: failed to fit LMM: {}", e))?;
        Ok(model)
    })
}

fn fit_lmm_from_bridge_payload_robj(
    payload: &Robj,
    index: usize,
) -> std::result::Result<LinearMixedModel, String> {
    let payload_list = List::try_from(payload).map_err(|e| {
        format!("mm_schema_error: comparison payload {index} must be a list: {e:?}")
    })?;
    let payload_map = list_to_map(&payload_list, &format!("comparison payload {index}"))?;
    let spec_data = required_list(&payload_map, "spec_data", index)?;
    let spec_map = list_to_map(&spec_data, &format!("comparison payload {index} spec_data"))?;

    let formula = required_string(&payload_map, "formula_string", index)?;
    let reml = required_bool(&payload_map, "REML", index)?;
    let column_order = required_strings(&spec_map, "column_order", index)?;
    let numeric_columns = required_list(&spec_map, "numeric_columns", index)?;
    let categorical_values = required_list(&spec_map, "categorical_values", index)?;
    let categorical_levels = required_list(&spec_map, "categorical_levels", index)?;
    let categorical_ordered = required_strings(&spec_map, "categorical_ordered", index)?;
    let weights = required_doubles(&payload_map, "weights", index)?;
    let control_json = required_string(&payload_map, "control_json", index)?;

    fit_lmm_from_bridge_data(
        &formula,
        reml,
        &column_order,
        &numeric_columns,
        &categorical_values,
        &categorical_levels,
        &categorical_ordered,
        &weights,
        &control_json,
    )
}

/// Parsed family spec: (family, NB theta, NB theta is estimated).
///
/// The negative-binomial modes ride the family string so no wrapper
/// signature changes: `"negative_binomial"` = glmer.nb-style estimated
/// theta (engine derives a method-of-moments start);
/// `"negative_binomial:theta=<value>"` = MASS::negative.binomial-style fit
/// conditional on a fixed theta.
type GlmmFamilySpec = (Family, Option<f64>, bool);

fn glmm_family(family: &str) -> std::result::Result<GlmmFamilySpec, String> {
    if let Some(rest) = family.strip_prefix("negative_binomial") {
        if rest.is_empty() {
            return Ok((Family::NegativeBinomial, None, true));
        }
        let spec = rest.strip_prefix(":theta=").ok_or_else(|| {
            format!("mm_fit_error: malformed negative_binomial family spec `{family}`")
        })?;
        let theta: f64 = spec
            .parse()
            .map_err(|_| format!("mm_fit_error: invalid negative_binomial theta `{spec}`"))?;
        if !theta.is_finite() || theta <= 0.0 {
            return Err(format!(
                "mm_fit_error: negative_binomial theta must be positive and finite, got `{spec}`"
            ));
        }
        return Ok((Family::NegativeBinomial, Some(theta), false));
    }
    let fam = match family {
        "bernoulli" => Family::Bernoulli,
        // Grouped binomial (proportion response + trial-count weights). The R
        // layer sends "bernoulli" for ungrouped 0/1 responses and "binomial"
        // only when trial weights are supplied.
        "binomial" => Family::Binomial,
        "poisson" => Family::Poisson,
        "gamma" => Family::Gamma,
        "inverse_gaussian" => Family::InverseGaussian,
        // Non-identity Gaussian links only: the engine refuses
        // gaussian/identity (that model is an LMM; use lmm()).
        "gaussian" => Family::Normal,
        other => return Err(format!("mm_fit_error: unsupported GLMM family `{other}`")),
    };
    Ok((fam, None, false))
}

/// What a GLMM is built from: a formula + data (compiled by the builder) or
/// a spec `glmm()` already compiled.
enum GlmmSource<'a> {
    Raw(mixeff_rs::formula::Formula, &'a mixeff_rs::model::DataFrame),
    Compiled(CompiledModelSpec<'a>),
}

impl GlmmSource<'_> {
    fn nrow(&self) -> usize {
        match self {
            GlmmSource::Raw(_, df) => df.nrow(),
            GlmmSource::Compiled(spec) => spec.nrow(),
        }
    }
}

/// Construct an (unfitted) GLMM through the builder so every option —
/// weights, offset, and the NB theta modes — routes through one path.
fn build_glmm_model(
    source: GlmmSource<'_>,
    spec: GlmmFamilySpec,
    link: LinkFunction,
    weights: Option<Vec<f64>>,
    offset: Option<Vec<f64>>,
) -> std::result::Result<GeneralizedLinearMixedModel, String> {
    let (family, nb_theta, nb_estimate) = spec;
    let builder = match source {
        GlmmSource::Raw(parsed, df) => GeneralizedLinearMixedModelBuilder::new(parsed, df, family),
        GlmmSource::Compiled(compiled) => {
            GeneralizedLinearMixedModelBuilder::from_compiled(compiled, family)
        }
    };
    let mut builder = builder.link(link);
    if nb_estimate {
        builder = builder.estimate_negative_binomial_theta(nb_theta);
    } else if let Some(theta) = nb_theta {
        builder = builder.negative_binomial_theta(theta);
    }
    if let Some(w) = weights {
        builder = builder.weights(w);
    }
    if let Some(o) = offset {
        builder = builder.offset(o);
    }
    builder
        .build()
        .map_err(|e| format!("mm_fit_error: failed to construct GLMM: {}", e))
}

fn glmm_link(link: &str) -> std::result::Result<LinkFunction, String> {
    match link {
        "identity" => Ok(LinkFunction::Identity),
        "log" => Ok(LinkFunction::Log),
        "logit" => Ok(LinkFunction::Logit),
        "probit" => Ok(LinkFunction::Probit),
        "cloglog" => Ok(LinkFunction::Cloglog),
        "inverse" => Ok(LinkFunction::Inverse),
        "sqrt" => Ok(LinkFunction::Sqrt),
        other => Err(format!("mm_fit_error: unsupported GLMM link `{other}`")),
    }
}

fn glmm_method(method: &str, n_agq: i32) -> std::result::Result<(bool, &'static str), String> {
    if n_agq < 1 {
        return Err("mm_arg_error: nAGQ must be a positive integer".to_string());
    }
    match method {
        "pirls_profiled" => Ok((true, "pirls_profiled")),
        "joint_laplace" => {
            if n_agq > 1 {
                return Err(
                    "mm_arg_error: method='joint_laplace' currently requires nAGQ <= 1".to_string(),
                );
            }
            Ok((false, "joint_laplace"))
        }
        other => Err(format!("mm_arg_error: unsupported GLMM method `{other}`")),
    }
}

fn glmm_family_label(family: Family) -> &'static str {
    match family {
        Family::Normal => "normal",
        Family::Bernoulli => "bernoulli",
        Family::Binomial => "binomial",
        Family::Poisson => "poisson",
        Family::Gamma => "gamma",
        Family::InverseGaussian => "inverse_gaussian",
        Family::NegativeBinomial => "negative_binomial",
        _ => "unknown",
    }
}

fn glmm_link_label(link: LinkFunction) -> &'static str {
    match link {
        LinkFunction::Identity => "identity",
        LinkFunction::Log => "log",
        LinkFunction::Logit => "logit",
        LinkFunction::Probit => "probit",
        LinkFunction::Cloglog => "cloglog",
        LinkFunction::Inverse => "inverse",
        LinkFunction::Sqrt => "sqrt",
        _ => "unknown",
    }
}

fn list_to_map(list: &List, context: &str) -> std::result::Result<HashMap<String, Robj>, String> {
    list.try_into()
        .map_err(|e| format!("mm_schema_error: failed to read {context}: {e:?}"))
}

fn required_robj(
    map: &HashMap<String, Robj>,
    field: &str,
    index: usize,
) -> std::result::Result<Robj, String> {
    map.get(field)
        .cloned()
        .ok_or_else(|| format!("mm_schema_error: comparison payload {index} is missing `{field}`"))
}

fn required_string(
    map: &HashMap<String, Robj>,
    field: &str,
    index: usize,
) -> std::result::Result<String, String> {
    let robj = required_robj(map, field, index)?;
    String::try_from(&robj).map_err(|e| {
        format!(
            "mm_schema_error: comparison payload {index} field `{field}` must be a string: {e:?}"
        )
    })
}

fn required_bool(
    map: &HashMap<String, Robj>,
    field: &str,
    index: usize,
) -> std::result::Result<bool, String> {
    let robj = required_robj(map, field, index)?;
    bool::try_from(&robj).map_err(|e| {
        format!(
            "mm_schema_error: comparison payload {index} field `{field}` must be TRUE/FALSE: {e:?}"
        )
    })
}

fn required_list(
    map: &HashMap<String, Robj>,
    field: &str,
    index: usize,
) -> std::result::Result<List, String> {
    let robj = required_robj(map, field, index)?;
    List::try_from(&robj).map_err(|e| {
        format!("mm_schema_error: comparison payload {index} field `{field}` must be a list: {e:?}")
    })
}

fn required_strings(
    map: &HashMap<String, Robj>,
    field: &str,
    index: usize,
) -> std::result::Result<Strings, String> {
    let robj = required_robj(map, field, index)?;
    Strings::try_from(&robj).map_err(|e| {
        format!("mm_schema_error: comparison payload {index} field `{field}` must be a character vector: {e:?}")
    })
}

fn required_doubles(
    map: &HashMap<String, Robj>,
    field: &str,
    index: usize,
) -> std::result::Result<Doubles, String> {
    let robj = required_robj(map, field, index)?;
    Doubles::try_from(&robj).map_err(|e| {
        format!("mm_schema_error: comparison payload {index} field `{field}` must be a numeric vector: {e:?}")
    })
}

fn model_comparison_method(method: &str) -> std::result::Result<ModelComparisonMethod, String> {
    match method {
        "auto" => Ok(ModelComparisonMethod::Auto),
        "lrt" | "likelihood_ratio" => Ok(ModelComparisonMethod::LikelihoodRatio),
        "bootstrap" => Ok(ModelComparisonMethod::Auto),
        "aic" | "information_criteria" => Ok(ModelComparisonMethod::InformationCriteria),
        other => Err(format!(
            "mm_arg_error: unsupported model-comparison method `{other}`"
        )),
    }
}

fn model_comparison_refit_policy(
    refit_policy: &str,
) -> std::result::Result<ModelComparisonRefitPolicy, String> {
    match refit_policy {
        "error" => Ok(ModelComparisonRefitPolicy::Error),
        "auto" | "ml" => Ok(ModelComparisonRefitPolicy::Ml),
        "never" => Ok(ModelComparisonRefitPolicy::Never),
        other => Err(format!(
            "mm_arg_error: unsupported model-comparison refit policy `{other}`"
        )),
    }
}

fn optional_case_weights(
    weights: &Doubles,
    n_obs: usize,
) -> std::result::Result<Option<Vec<f64>>, String> {
    let values = weights.iter().map(|v| v.0).collect::<Vec<_>>();
    if values.is_empty() {
        return Ok(None);
    }
    if values.len() != n_obs {
        return Err(format!(
            "mm_data_error: weights length ({}) does not match number of observations ({n_obs})",
            values.len()
        ));
    }
    for (i, w) in values.iter().enumerate() {
        if !w.is_finite() || *w <= 0.0 {
            return Err(format!(
                "mm_data_error: weight at index {i} must be finite and positive (got {w})"
            ));
        }
    }
    Ok(Some(values))
}

fn optional_offset(
    offset: &Doubles,
    n_obs: usize,
) -> std::result::Result<Option<Vec<f64>>, String> {
    let values = offset.iter().map(|v| v.0).collect::<Vec<_>>();
    if values.is_empty() {
        return Ok(None);
    }
    if values.len() != n_obs {
        return Err(format!(
            "mm_data_error: offset length ({}) does not match number of observations ({n_obs})",
            values.len()
        ));
    }
    for (i, o) in values.iter().enumerate() {
        if !o.is_finite() {
            return Err(format!(
                "mm_data_error: offset at index {i} must be finite (got {o})"
            ));
        }
    }
    Ok(Some(values))
}

fn fixed_effect_hypotheses(
    l_values: Doubles,
    nrow: i32,
    ncol: i32,
    labels: Strings,
    rhs: Doubles,
) -> std::result::Result<Vec<FixedEffectHypothesis>, String> {
    let nrow = usize::try_from(nrow)
        .map_err(|_| "mm_inference_unavailable: contrast row count must be non-negative")?;
    let ncol = usize::try_from(ncol)
        .map_err(|_| "mm_inference_unavailable: contrast column count must be non-negative")?;
    let l_values = l_values.iter().map(|value| value.0).collect::<Vec<_>>();
    let rhs = rhs.iter().map(|value| value.0).collect::<Vec<_>>();
    let labels = labels
        .iter()
        .map(|label| {
            let s: &str = label.as_ref();
            s.to_string()
        })
        .collect::<Vec<_>>();

    if l_values.len() != nrow * ncol {
        return Err(format!(
            "mm_inference_unavailable: contrast matrix has {} value(s), expected {}",
            l_values.len(),
            nrow * ncol
        ));
    }
    if rhs.len() != nrow {
        return Err(format!(
            "mm_inference_unavailable: contrast rhs has length {}, expected {nrow}",
            rhs.len()
        ));
    }
    if labels.len() != nrow {
        return Err(format!(
            "mm_inference_unavailable: contrast labels have length {}, expected {nrow}",
            labels.len()
        ));
    }

    (0..nrow)
        .map(|i| {
            let start = i * ncol;
            let l = ContrastMatrix::new(DMatrix::from_row_slice(
                1,
                ncol,
                &l_values[start..start + ncol],
            ))
            .map_err(|e| format!("mm_inference_unavailable: {e}"))?;
            let rhs = ContrastRhs::new(DVector::from_row_slice(&[rhs[i]]))
                .map_err(|e| format!("mm_inference_unavailable: {e}"))?;
            FixedEffectHypothesis::new(labels[i].clone(), l, rhs)
                .map_err(|e| format!("mm_inference_unavailable: {e}"))
        })
        .collect()
}

fn fixed_effect_test_method(method: &str) -> std::result::Result<FixedEffectTestMethod, String> {
    match method {
        "auto" => Ok(FixedEffectTestMethod::Auto),
        "asymptotic" | "asymptotic_wald_z" => Ok(FixedEffectTestMethod::AsymptoticWaldZ),
        "satterthwaite" => Ok(FixedEffectTestMethod::Satterthwaite),
        "kenward_roger" => Ok(FixedEffectTestMethod::KenwardRoger),
        "bootstrap" => Ok(FixedEffectTestMethod::ParametricBootstrap),
        other => Err(format!(
            "mm_inference_unavailable: unsupported fixed-effect inference method `{other}`"
        )),
    }
}

fn fixed_effect_term_test_type(
    term_test_type: &str,
) -> std::result::Result<FixedEffectTermTestType, String> {
    match term_test_type {
        "I" | "1" | "type_i" | "type_1" => Ok(FixedEffectTermTestType::TypeI),
        "II" | "2" | "type_ii" | "type_2" => Ok(FixedEffectTermTestType::TypeII),
        "III" | "3" | "type_iii" | "type_3" => Ok(FixedEffectTermTestType::TypeIII),
        // Simple effects at reference levels under treatment coding: the
        // hypothesis mixeff labelled "III" before engine 1f3f689, kept
        // available under its honest name.
        "block" | "coefficient_block" => Ok(FixedEffectTermTestType::CoefficientBlock),
        other => Err(format!(
            "mm_inference_unavailable: unsupported fixed-effect term test type `{other}`"
        )),
    }
}

fn fixed_effect_bootstrap_options(
    options_json: &str,
) -> std::result::Result<FixedEffectBootstrapOptions, String> {
    let value: Value = serde_json::from_str(options_json).map_err(|e| {
        format!(
            "mm_inference_unavailable: invalid bootstrap options JSON: {}",
            e
        )
    })?;
    let requested_replicates = value
        .get("requested_replicates")
        .or_else(|| value.get("nsim"))
        .and_then(Value::as_u64)
        .unwrap_or(999) as usize;
    let seed = value.get("seed").and_then(Value::as_u64);
    let failed_refit_policy = match value
        .get("failed_refit_policy")
        .or_else(|| value.get("failed_refit"))
        .and_then(Value::as_str)
        .unwrap_or("exclude")
    {
        "exclude" => BootstrapFailedRefitPolicy::Exclude,
        "count_extreme" => BootstrapFailedRefitPolicy::CountExtreme,
        "abort" => BootstrapFailedRefitPolicy::Abort,
        other => {
            return Err(format!(
                "mm_inference_unavailable: unsupported bootstrap failed-refit policy `{other}`"
            ))
        }
    };
    Ok(FixedEffectBootstrapOptions {
        requested_replicates,
        failed_refit_policy,
        seed,
        threads: bridge_threads(&value)?,
    })
}

/// Shared fit and replicate thread budget. Re-check the R integer on the wire.
fn bridge_threads(value: &Value) -> std::result::Result<usize, String> {
    match value.get("threads") {
        None | Some(Value::Null) => Ok(1),
        Some(v) => v
            .as_u64()
            .filter(|t| (1..=i32::MAX as u64).contains(t))
            .map(|t| t as usize)
            .ok_or_else(|| format!("mm_arg_error: `threads` must be a positive integer; got {v}")),
    }
}

/// Map an engine error from a threaded bootstrap/profile driver to the bridge
/// error text (interrupts keep their typed `mm_interrupted` prefix).
fn engine_run_error(context: &str, e: MixedModelError) -> String {
    match e {
        MixedModelError::Interrupted(_) => interrupted_error(),
        other => format!("mm_inference_unavailable: {context} failed: {other}"),
    }
}

fn random_effects_json(model: &LinearMixedModel) -> Value {
    let effects = model.ranef_b();
    let terms = model
        .reterms()
        .iter()
        .zip(effects.iter())
        .map(|(rt, b)| {
            let values = (0..rt.levels.len())
                .map(|level_idx| {
                    (0..rt.vsize)
                        .map(|coef_idx| b[(coef_idx, level_idx)])
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            json!({
                "group": rt.grouping_name.as_str(),
                "levels": rt.levels.clone(),
                "names": rt.cnames.clone(),
                "values": values
            })
        })
        .collect::<Vec<_>>();
    json!(terms)
}

fn random_effects_json_glmm(model: &GeneralizedLinearMixedModel) -> Value {
    let effects = model.ranef();
    let terms = model
        .lmm()
        .reterms()
        .iter()
        .zip(effects.iter())
        .map(|(rt, b)| {
            let values = (0..rt.levels.len())
                .map(|level_idx| {
                    (0..rt.vsize)
                        .map(|coef_idx| b[(coef_idx, level_idx)])
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            json!({
                "group": rt.grouping_name.as_str(),
                "levels": rt.levels.clone(),
                "names": rt.cnames.clone(),
                "values": values
            })
        })
        .collect::<Vec<_>>();
    json!(terms)
}

fn varcorr_json(model: &LinearMixedModel) -> Value {
    let vc = model.varcorr();
    varcorr_value(&vc)
}

fn varcorr_json_glmm(model: &GeneralizedLinearMixedModel) -> Value {
    let vc = model.varcorr();
    varcorr_value(&vc)
}

fn varcorr_value(vc: &mixeff_rs::stats::VarCorr) -> Value {
    let components = vc
        .components
        .iter()
        .map(|component| {
            json!({
                "group": component.group.as_str(),
                "names": component.names.clone(),
                "std_dev": component.std_dev.clone(),
                "correlations": component.correlations.clone()
            })
        })
        .collect::<Vec<_>>();
    json!({
        "components": components,
        "residual_sd": vc.residual_sd
    })
}

/// Render an `audit_design()` artifact as text.
///
/// Takes the JSON produced by `mm_compile_model_json` and returns the
/// upstream `ModelAuditReport::Display` rendering — the source of truth
/// for audit wording. R's `print.mm_audit()` calls this and emits the
/// result with `cat()`. Routing all English wording through this entry
/// point keeps the R9 "no advice creep" contract enforceable: reviewers
/// see drift in one place (the Rust crate), not scattered across R
/// formatters.
///
/// @noRd
#[extendr]
fn mm_audit_report_text(artifact_json: &str) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let artifact: CompiledModelArtifact = serde_json::from_str(artifact_json)
            .map_err(|e| format!("mm_schema_error: failed to deserialize artifact: {}", e))?;
        Ok(artifact.audit_report().to_text())
    })()
    .map_err(MmBridgeError)
}

/// Render the compact `audit_design()` summary as text.
///
/// The compact counterpart to `mm_audit_report_text`: it returns the
/// upstream `ModelAuditReport::render_summary` rendering (Audit Summary
/// plus the Requested Model section). R's default `print.mm_audit()`
/// emits this, so the compact view stays fully upstream-authored — the
/// R9 "no advice creep" contract holds without R slicing rendered text.
///
/// @noRd
#[extendr]
fn mm_audit_report_summary_text(artifact_json: &str) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let artifact: CompiledModelArtifact = serde_json::from_str(artifact_json)
            .map_err(|e| format!("mm_schema_error: failed to deserialize artifact: {}", e))?;
        Ok(artifact.audit_report().render_summary())
    })()
    .map_err(MmBridgeError)
}

/// Serialize the structured `ModelAuditReport` for an `audit_design()` artifact.
///
/// This is the structured counterpart to `mm_audit_report_text`: Rust still
/// authors the report and random-term-card wording, while R receives the
/// already-authored fields for later formatters such as `explain_model()`.
///
/// @noRd
#[extendr]
fn mm_audit_report_json(artifact_json: &str) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let artifact: CompiledModelArtifact = serde_json::from_str(artifact_json)
            .map_err(|e| format!("mm_schema_error: failed to deserialize artifact: {}", e))?;
        serde_json::to_string(&artifact.audit_report())
            .map_err(|e| format!("mm_schema_error: failed to serialize audit report: {}", e))
    })()
    .map_err(MmBridgeError)
}

/// Demo of the interrupt bridge — a no-op loop that checks for a pending
/// R interrupt between iterations (safely, via R_ToplevelExec) and returns
/// an `mm_interrupted` error when one is seen. Returns `iters` on clean
/// completion. A smoke test for the check the fit loops use.
///
/// @noRd
#[extendr]
fn mm_interrupt_demo(iters: i32) -> std::result::Result<i32, MmBridgeError> {
    (|| -> std::result::Result<i32, String> {
        let n = iters.max(0);
        for _ in 0..n {
            if r_interrupt_pending() {
                return Err(interrupted_error());
            }
        }
        Ok(n)
    })()
    .map_err(MmBridgeError)
}

/// Conditional variance matrices of the random effects, serialized for R.
///
/// Mirrors `lme4::condVar` / `ranef(condVar = TRUE)`. Each RE term yields a
/// `p × p × n` PSD array (one `p × p` block per grouping level), flattened
/// column-major so `array(payload$postvar, dim = payload$dim)` reconstructs the
/// 3-D array R expects. `names` indexes the leading two dimensions (slope
/// names per term) and `levels` indexes the trailing dimension.
///
/// @noRd
#[extendr]
fn mm_lmm_cond_var_json(
    formula: &str,
    reml: bool,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    #[extendr(default = "NULL")] handle: Robj,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let model = lmm_or_refit(&handle, || {
            fit_lmm_from_bridge_data(
                formula,
                reml,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?;
        let condvar = model.cond_var();
        let terms: Vec<Value> = model
            .reterms()
            .iter()
            .zip(condvar.iter())
            .map(|(rt, blocks)| {
                let p = rt.vsize;
                let n = blocks.len();
                // Column-major flatten: R's array(x, dim = c(p,p,n)) reads
                // the slice row-by-row within each column, columns within each
                // slice. That maps to mat[(row, col)] in DMatrix iteration.
                let mut postvar: Vec<f64> = Vec::with_capacity(p * p * n);
                for level_idx in 0..n {
                    let mat = &blocks[level_idx];
                    for col in 0..p {
                        for row in 0..p {
                            postvar.push(mat[(row, col)]);
                        }
                    }
                }
                json!({
                    "group": rt.grouping_name.as_str(),
                    "names": rt.cnames.clone(),
                    "levels": rt.levels.clone(),
                    "postvar": postvar,
                    "dim": [p, p, n],
                })
            })
            .collect();
        let payload = json!({
            "schema": {
                "schema_name": "mixeff.lmm_cond_var",
                "schema_version": 1,
            },
            "terms": terms,
        });
        serde_json::to_string(&payload).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize cond_var payload: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// New-data predictions through `LinearMixedModel::predict_new`.
///
/// `allow_new_levels_policy` is the string-form of `NewReLevels`:
///   "error"       -> NewReLevels::Error
///   "population"  -> NewReLevels::Population
///   "missing"     -> NewReLevels::Missing
///
/// Returns a JSON payload carrying one prediction per `newdata` row.
/// Predictions whose upstream value is `None` (unseen grouping level under
/// the "missing" policy) are encoded as JSON `null`, which the R side
/// translates to `NA_real_`.
///
/// @noRd
#[extendr]
#[allow(clippy::too_many_arguments)]
fn mm_lmm_predict_new_json(
    formula: &str,
    reml: bool,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    new_column_order: Strings,
    new_numeric_columns: List,
    new_categorical_values: List,
    new_categorical_levels: List,
    new_categorical_ordered: Strings,
    allow_new_levels_policy: &str,
    #[extendr(default = "NULL")] handle: Robj,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let model = lmm_or_refit(&handle, || {
            fit_lmm_from_bridge_data(
                formula,
                reml,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?;
        let newdf = data::build_dataframe(
            &new_numeric_columns,
            &new_categorical_values,
            &new_categorical_levels,
            &new_categorical_ordered,
            &new_column_order,
        )?;
        let policy = match allow_new_levels_policy {
            "error" => NewReLevels::Error,
            "population" => NewReLevels::Population,
            "missing" => NewReLevels::Missing,
            other => {
                return Err(format!(
                    "mm_arg_error: unsupported allow_new_levels policy `{}`; expected one of error|population|missing",
                    other
                ));
            }
        };
        let predictions = model
            .predict_new(&newdf, policy)
            .map_err(|e| format!("mm_inference_unavailable: predict_new failed: {}", e))?;
        let pred_array: Vec<Value> = predictions
            .iter()
            .map(|o| match o {
                Some(v) => json!(*v),
                None => Value::Null,
            })
            .collect();
        let payload = json!({
            "schema": {
                "schema_name": "mixeff.lmm_predict_new",
                "schema_version": 1,
            },
            "predictions": pred_array,
            "policy": allow_new_levels_policy,
            "n_new": predictions.len(),
        });
        serde_json::to_string(&payload).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize predict_new payload: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// New-data prediction VARIANCE / intervals through
/// `LinearMixedModel::predict_new_variance_with_level`.
///
/// Returns the engine `PredictionVariancePayload` JSON (serde): one row per
/// `newdata` row carrying `se_fit`, the fixed / random / covariance variance
/// components, `confidence_*` / `prediction_*` bounds at `level`, and a
/// row-level `status` / `reason` (unavailable for new grouping levels). The R
/// side maps unavailable rows to `NA` with the reason, preserving the
/// no-fake-certainty contract.
///
/// `allow_new_levels_policy` is the string form of `NewReLevels`
/// ("error" | "population" | "missing").
///
/// @noRd
#[extendr]
#[allow(clippy::too_many_arguments)]
fn mm_lmm_predict_new_variance_json(
    formula: &str,
    reml: bool,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    new_column_order: Strings,
    new_numeric_columns: List,
    new_categorical_values: List,
    new_categorical_levels: List,
    new_categorical_ordered: Strings,
    allow_new_levels_policy: &str,
    level: f64,
    #[extendr(default = "NULL")] handle: Robj,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let model = lmm_or_refit(&handle, || {
            fit_lmm_from_bridge_data(
                formula,
                reml,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?;
        let newdf = data::build_dataframe(
            &new_numeric_columns,
            &new_categorical_values,
            &new_categorical_levels,
            &new_categorical_ordered,
            &new_column_order,
        )?;
        let policy = match allow_new_levels_policy {
            "error" => NewReLevels::Error,
            "population" => NewReLevels::Population,
            "missing" => NewReLevels::Missing,
            other => {
                return Err(format!(
                    "mm_arg_error: unsupported allow_new_levels policy `{}`; expected one of error|population|missing",
                    other
                ));
            }
        };
        let payload = model
            .predict_new_variance_with_level(&newdf, policy, level)
            .map_err(|e| {
                format!(
                    "mm_inference_unavailable: predict_new_variance failed: {}",
                    e
                )
            })?;
        serde_json::to_string(&payload).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize predict_new_variance payload: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// Reconstruct and fit a `GeneralizedLinearMixedModel` from R-side bridge data.
/// Mirrors the construction/fit in `mm_fit_glmm_json` so post-fit queries
/// (e.g. prediction variance) reproduce the same fit. Kept separate from the
/// fit-result bridge so the latter's serialization path is left untouched.
#[allow(clippy::too_many_arguments)]
fn fit_glmm_from_bridge_data(
    formula: &str,
    family: &str,
    link: &str,
    method: &str,
    n_agq: i32,
    column_order: &Strings,
    numeric_columns: &List,
    categorical_values: &List,
    categorical_levels: &List,
    categorical_ordered: &Strings,
    weights: &Doubles,
    offset: &Doubles,
    control_json: &str,
) -> std::result::Result<GeneralizedLinearMixedModel, String> {
    with_fit_threads(control_json, |control| {
        let parsed = parse_formula(formula).map_err(|e| format!("mm_formula_error: {}", e))?;
        let df = data::build_dataframe(
            numeric_columns,
            categorical_values,
            categorical_levels,
            categorical_ordered,
            column_order,
        )?;
        let family_spec = glmm_family(family)?;
        let link = glmm_link(link)?;
        let (fast, _method_label) = glmm_method(method, n_agq)?;
        let n_agq = usize::try_from(n_agq)
            .map_err(|_| "mm_arg_error: nAGQ must be a positive integer".to_string())?;
        let weights = optional_case_weights(weights, df.nrow())?;
        let offset = optional_offset(offset, df.nrow())?;
        let mut model = build_glmm_model(
            GlmmSource::Raw(parsed, &df),
            family_spec,
            link,
            weights,
            offset,
        )?;
        apply_glmm_dispersion_control(&mut model, control)?;
        let glmm_options = glmm_fit_options(fast, n_agq, control)?;
        model
            .fit_with_glmm_options(glmm_options)
            .map_err(|e| format!("mm_fit_error: failed to fit GLMM: {}", e))?;
        Ok(model)
    })
}

/// New-data prediction VARIANCE / intervals for a GLMM through
/// `GeneralizedLinearMixedModel::predict_new_variance_with_level`.
///
/// `scale` is the string form of `GlmmPredictionScale` ("link" | "response");
/// `allow_new_levels_policy` is the string form of `NewReLevels`. Returns the
/// engine `PredictionVariancePayload` JSON. Certified (joint-Laplace) fits
/// return available conditional rows; fast-PIRLS / new-level rows are marked
/// degraded / unavailable with a row-level reason.
///
/// @noRd
#[extendr]
#[allow(clippy::too_many_arguments)]
fn mm_glmm_predict_new_variance_json(
    formula: &str,
    family: &str,
    link: &str,
    method: &str,
    n_agq: i32,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    offset: Doubles,
    control_json: &str,
    new_column_order: Strings,
    new_numeric_columns: List,
    new_categorical_values: List,
    new_categorical_levels: List,
    new_categorical_ordered: Strings,
    scale: &str,
    allow_new_levels_policy: &str,
    level: f64,
    #[extendr(default = "NULL")] handle: Robj,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        let model = glmm_or_refit(&handle, || {
            fit_glmm_from_bridge_data(
                formula,
                family,
                link,
                method,
                n_agq,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                &offset,
                control_json,
            )
        })?;
        let newdf = data::build_dataframe(
            &new_numeric_columns,
            &new_categorical_values,
            &new_categorical_levels,
            &new_categorical_ordered,
            &new_column_order,
        )?;
        let scale = match scale {
            "link" => GlmmPredictionScale::Link,
            "response" => GlmmPredictionScale::Response,
            other => {
                return Err(format!(
                    "mm_arg_error: unsupported prediction scale `{}`; expected one of link|response",
                    other
                ));
            }
        };
        let policy = match allow_new_levels_policy {
            "error" => NewReLevels::Error,
            "population" => NewReLevels::Population,
            "missing" => NewReLevels::Missing,
            other => {
                return Err(format!(
                    "mm_arg_error: unsupported allow_new_levels policy `{}`; expected one of error|population|missing",
                    other
                ));
            }
        };
        let payload = model
            .predict_new_variance_with_level(&newdf, scale, policy, level)
            .map_err(|e| {
                format!(
                    "mm_inference_unavailable: GLMM predict_new_variance failed: {}",
                    e
                )
            })?;
        serde_json::to_string(&payload).map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize GLMM predict_new_variance payload: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// Profile-likelihood confidence intervals through
/// `mixeff_rs::stats::profile_confint_payload`.
///
/// `level` is the confidence level in `(0, 1)`. The upstream payload carries
/// both the computed intervals and the raw profile rows. Under REML the
/// upstream contract omits beta from the profiled parameters; the R-side
/// wrapper turns this absence into a typed `profile_beta_unavailable_under_reml`
/// reason rather than fabricating beta CIs.
///
/// @noRd
#[extendr]
fn mm_lmm_profile_confint_json(
    formula: &str,
    reml: bool,
    column_order: Strings,
    numeric_columns: List,
    categorical_values: List,
    categorical_levels: List,
    categorical_ordered: Strings,
    weights: Doubles,
    control_json: &str,
    level: f64,
    threads: i32,
    #[extendr(default = "NULL")] handle: Robj,
) -> std::result::Result<String, MmBridgeError> {
    (|| -> std::result::Result<String, String> {
        if !(level > 0.0 && level < 1.0) {
            return Err(format!(
                "mm_arg_error: profile confint level must be in (0, 1); got {}",
                level
            ));
        }
        let mut model = lmm_or_refit(&handle, || {
            fit_lmm_from_bridge_data(
                formula,
                reml,
                &column_order,
                &numeric_columns,
                &categorical_values,
                &categorical_levels,
                &categorical_ordered,
                &weights,
                control_json,
            )
        })?
        .into_owned();
        if threads < 1 {
            return Err(format!(
                "mm_arg_error: `threads` must be a positive integer; got {threads}"
            ));
        }
        // Workers never touch R: the engine polls the host interrupt callback
        // on this (the R main) thread while the per-parameter profiles run.
        let payload = profile_confint_payload_with_options(
            &mut model,
            level,
            &ProfileOptions {
                threads: threads as usize,
            },
        )
        .map_err(|e| engine_run_error("profile_confint_payload", e))?;
        payload.to_json().map_err(|e| {
            format!(
                "mm_schema_error: failed to serialize profile CI payload: {}",
                e
            )
        })
    })()
    .map_err(MmBridgeError)
}

/// Run `f` over `inputs`, in order, on `threads` workers (1 = serially on
/// this thread). The R interrupt is polled only on the calling (R main)
/// thread: per replicate when serial, every 20 ms while workers run. Workers
/// never call into R (the bridge interrupt callback is a no-op off the main
/// thread). Results are returned in input order, so the output is identical
/// for every thread count.
fn run_replicates_polled<I, T, F>(
    inputs: &[I],
    threads: usize,
    f: &F,
) -> std::result::Result<Vec<T>, String>
where
    I: Sync,
    T: Send,
    F: Fn(&I) -> T + Sync,
{
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    use std::sync::{mpsc, Mutex};

    if threads <= 1 || inputs.len() <= 1 {
        let mut out = Vec::with_capacity(inputs.len());
        for input in inputs {
            if r_interrupt_pending() {
                return Err(interrupted_error());
            }
            out.push(f(input));
        }
        return Ok(out);
    }

    let n = inputs.len();
    let next = AtomicUsize::new(0);
    let stop = AtomicBool::new(false);
    let slots: Mutex<Vec<Option<T>>> = Mutex::new((0..n).map(|_| None).collect());
    let (done_tx, done_rx) = mpsc::channel::<()>();
    let mut interrupted = false;
    std::thread::scope(|scope| {
        for _ in 0..threads.min(n) {
            let done_tx = done_tx.clone();
            let (next, stop, slots) = (&next, &stop, &slots);
            scope.spawn(move || {
                loop {
                    if stop.load(Ordering::Relaxed) {
                        break;
                    }
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    let value = f(&inputs[i]);
                    slots.lock().unwrap_or_else(|p| p.into_inner())[i] = Some(value);
                }
                let _ = done_tx.send(());
            });
        }
        drop(done_tx);
        let mut finished = 0usize;
        let workers = threads.min(n);
        while finished < workers {
            match done_rx.recv_timeout(std::time::Duration::from_millis(20)) {
                Ok(()) => finished += 1,
                Err(mpsc::RecvTimeoutError::Timeout) => {
                    if !interrupted && r_interrupt_pending() {
                        interrupted = true;
                        stop.store(true, Ordering::Relaxed);
                    }
                }
                Err(mpsc::RecvTimeoutError::Disconnected) => break,
            }
        }
    });
    if interrupted {
        return Err(interrupted_error());
    }
    let slots = slots.into_inner().unwrap_or_else(|p| p.into_inner());
    slots
        .into_iter()
        .map(|v| {
            v.ok_or_else(|| {
                "mm_inference_unavailable: a bootstrap worker did not return a replicate"
                    .to_string()
            })
        })
        .collect()
}

fn make_bootstrap_rng(seed: Option<u64>) -> (StdRng, BootstrapSeedRecord) {
    match seed {
        Some(s) => (StdRng::seed_from_u64(s), BootstrapSeedRecord::std_rng(s)),
        None => (StdRng::from_entropy(), BootstrapSeedRecord::unspecified()),
    }
}

// Linear-interpolation quantile on a pre-sorted slice. Mirrors the upstream
// `quantile_sorted` helper (which is not pub). p must be in [0, 1].
fn quantile_sorted(sorted: &[f64], p: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    let n = sorted.len();
    if n == 1 {
        return sorted[0];
    }
    let pos = p.clamp(0.0, 1.0) * (n as f64 - 1.0);
    let lo = pos.floor() as usize;
    let hi = (lo + 1).min(n - 1);
    let frac = pos - pos.floor();
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

extendr_module! {
    mod mixeff;
    fn mm_parse_formula;
    fn mm_formula_manifest;
    fn mm_json_negotiate_one;
    fn mm_json_known_schemas;
    fn mm_compile_model_json;
    fn mm_compile_model_spec;
    fn mm_handle_alive;
    fn mm_restore_fit_handle;
    fn mm_handle_hits;
    fn mm_fit_lmm_json;
    fn mm_fit_glmm_json;
    fn mm_fixed_effect_contrast_json;
    fn mm_fixed_effect_joint_test_json;
    fn mm_fixed_effect_bootstrap_contrast_json;
    fn mm_full_model_bootstrap_contrast_json;
    fn mm_fixed_effect_bootstrap_term_json;
    fn mm_fixed_effect_term_json;
    fn mm_bootstrap_lrt_json;
    fn mm_compare_models_json;
    fn mm_boundary_lrt_json;
    fn mm_verify_convergence_json;
    fn mm_verify_convergence_glmm_json;
    fn mm_glmm_parametric_bootstrap_json;
    fn mm_audit_report_text;
    fn mm_audit_report_summary_text;
    fn mm_audit_report_json;
    fn mm_lmm_cond_var_json;
    fn mm_lmm_predict_new_json;
    fn mm_lmm_predict_new_variance_json;
    fn mm_glmm_predict_new_variance_json;
    fn mm_lmm_profile_confint_json;
    fn mm_interrupt_demo;
}
