# Known vignette-render failure patterns

These are bugs that have shipped repeatedly because the per-paper
render gate (Phase 5 step 2) was skipped, fabricated, or run with
events too simple to exercise the failure. The runner-merge-claude-
branches consolidation runs every vignette in parallel as a HARD
gate, so anything you ship broken at the paper level will be caught
at merge time and will block the consolidation PR. The cost of
fixing it then is much higher (you're un-stacking from a 130-branch
merge, not from your local one-paper worktree).

Each pattern below shows the error you'll see, the root cause, and
the canonical fix. Whenever you write a model or vignette, scan
this list and double-check you're not stepping into one.

## 1. `chol(): decomposition failed` during `rxSolve`

**Cause.** The model's OMEGA (IIV covariance) matrix has a
non-positive eigenvalue — usually a multi-eta block where the
published paper reports "perfect positive (or negative) correlation"
between several etas. Encoding that literally as a 3x3 matrix with
off-diagonals = `sqrt(var_i * var_j)` gives a rank-1 matrix
(determinant 0). rxode2's Cholesky-based sampler cannot decompose
a singular matrix. Tiny rounding noise in the off-diagonals can also
flip the matrix to mildly indefinite.

**Wrong** (singular OMEGA — `chol()` fails):
```r
ini({
  # ...
  etalvc + etalq2 + etalvp2 ~ c(
    0.014297,
    0.044990, 0.141562,   # sqrt(0.014297 * 0.141562) — perfect +1 correlation
    0.029444, 0.092639, 0.060625
  )
})
```
Every pair has correlation exactly 1, so the block is rank-1: its determinant is 0 (and rounding can tip it mildly negative), and the Cholesky sampler cannot decompose it.

**Right** — keep the IIV in `ini()` and nudge the matrix positive definite. Scale the **off-diagonals** by 0.99 (correlation 1.00 -> 0.99); the diagonal variances — the published CVs — are kept exactly, so this is the smallest change that makes OMEGA positive definite. **Do not move the IIV into `model()`.**
```r
ini({
  # ...
  # Paper reports "perfect (+1) correlation" across the V2/Q4/V4 block, which
  # is exactly singular. Nudge each correlation to 0.99 by scaling the
  # off-diagonals by 0.99; variances (the published CVs) are unchanged.
  # (If chol() still fails on a given matrix, drop the factor a little more,
  # e.g. 0.95.)
  etalvc + etalq2 + etalvp2 ~ c(
    0.014297,
    0.99 * 0.044990, 0.141562,
    0.99 * 0.029444, 0.99 * 0.092639, 0.060625
  )
})
model({
  # model() is UNCHANGED — structure only, no eta bookkeeping:
  vc  <- exp(lvc  + etalvc)  * allom_v  * cov_factor
  q2  <- exp(lq2  + etalq2)  * allom_cl * cov_factor
  vp2 <- exp(lvp2 + etalvp2) * allom_v  * cov_factor
})
```
Inline arithmetic in the `c(...)` is valid — rxode2 evaluates it, so the `0.99 *` nudge stays visible in the source trace. The nudge perturbs only the idealized "perfect" correlation, never the reported variances, and leaves `model()` for ODE structure and algebra.

**Do not** instead introduce a shared standardized eta (`eta_v2q4v4 ~ 1.0`) and scale it per parameter inside `model()` (`etalvc <- 0.119571 * eta_v2q4v4`, ...). That is mathematically equivalent but pushes covariance bookkeeping into the model body, which is reserved for structure. `inst/modeldb/specificDrugs/Fanta_2007_ciclosporin.R` currently uses that older `model()`-scaling form and is a candidate to migrate to the `ini()`-nudge above.

## 2. `'cmt' on observation record ... undefined compartment` OR `The following parameter(s) are required for solving: <state>`

**Cause.** The model declares ODE states (`d/dt(central) <- ...`)
plus algebraic observables (`Cc <- central / vc`). The VIGNETTE
event table writes observations with `cmt = "Cc"` (the observable
name, not the ODE state name). When rxode2 / rxUi processes this,
it auto-injects `cmt(Cc)` AFTER the ODE state slots, renumbering
the slot indices. References to ODE states past the inserted slot
(e.g. `peripheral1`, `csf`, `fetus`, `central_mhd`) become
unresolvable and rxode2 reports them as "required parameters"
because their slot is gone.

The error usually surfaces as one of these:
- `'cmt' on observation record or on a undefined compartment`
- `The following parameter(s) are required for solving: <name>`
- `tad(depot)` returning NA on every observation row (downstream:
  PKNCA gets a zero-row filter)

**Wrong (the symptom — bug is in the event table):**
```r
# In the vignette:
obs <- subj |>
  tidyr::crossing(time = seq(0, 24, by = 1)) |>
  mutate(amt = NA_real_, evid = 0,
         cmt = "Cc",                  # <-- bug: observable name, not a compartment
         ...)
```

**Wrong (the "fix" that pollutes the model body — REJECTED):**
```r
# In the model file — DO NOT DO THIS:
model({
  cmt(depot)
  cmt(central)
  cmt(peripheral1)
  cmt(Cc)        # <-- pollutes model body to silence the symptom
  d/dt(depot) <- -ka * depot
  ...
})
```

**Right (fix the event table to use the actual ODE state name):**
```r
# In the vignette:
obs <- subj |>
  tidyr::crossing(time = seq(0, 24, by = 1)) |>
  mutate(amt = NA_real_, evid = 0,
         cmt = "central",             # <-- the ODE state, not the observable
         ...)
```

rxode2 always returns every algebraic observable (like `Cc`) as a
column in the output dataframe regardless of which compartment the
observation row pointed at. The `cmt` on an observation row tells
rxode2 *when* (which compartment's slot to align the timing on),
not *what* to report. The observable lookup is automatic.

For multi-output models where you have several observables backed
by different ODE states (e.g. `Cc <- central/vc`, `Ccsf <- csf/vcsf`),
use the corresponding ODE state name per observation row, or use
`dvid()` in the model body to declare a DV id mapping — `dvid()` is
semantic (declares the endpoint structure) and is fine in `model()`;
`cmt()` declarations are not.

**Process discipline.** When you write the vignette event table, the
`cmt` values for observation rows must be one of the model's declared
ODE state names (i.e. names appearing in a `d/dt(<name>) <- ...`
line). Search the model file for `d/dt(` and use one of those names.
Never use the name of an algebraic intermediate (anything that's just
`X <- ...` in `model({})`, including the observation symbol like
`Cc`). This is the single most common consolidation-blocker.

## 3. `summarise: unique(x) returned >1 value` in dplyr

**Cause.** A typical-value summary inherits per-id variability
from a preceding non-typical simulation, so a column that you
expected to have one value per group actually varies.

**Wrong:**
```r
sim_typical <- sim |> filter(...)
summary <- sim_typical |>
  group_by(cohort, AGE, CRCL) |>
  summarise(CL_model = unique(cl))   # blows up if cl varies within (cohort, AGE, CRCL)
```

**Right** — either tighten the grouping to include the covariate
that varies, or aggregate explicitly:
```r
summary <- sim_typical |>
  group_by(cohort, AGE, CRCL) |>
  summarise(CL_model = mean(cl))     # averages within group
# or:
summary <- sim_typical |>
  group_by(id, cohort, AGE, CRCL) |>  # finer grouping
  summarise(CL_model = first(cl))
```

## 4. `PKNCAconc: data must have at least one row`

**Cause.** A `filter()` chain upstream dropped every row. Usually
caused by referencing an observable that ended up NA at every
observation (often a follow-on from pattern #2: `tad(depot)` is NA,
so `Cc` is NA, so a `filter(Cc > 0)` drops everything).

**Fix.** Trace the filter chain back to the first stage where
`nrow(df)` becomes 0. Often the upstream fix is pattern #2. A
`stopifnot(!anyNA(sim$Cc))` right after the solve (as in the template)
stops the render at the solve instead of three chunks later.

## 5. `callr timed out` (parallel build only)

**Cause.** The vignette runs fine in isolation (e.g. 4 min) but
exceeds the per-vignette ceiling (default 900s) when 32 callr
workers contend for CPU. Symptoms: passes in your local single-
vignette render, fails in the consolidation merge's parallel
validator.

**Fix.** Reduce simulation cohort sizes (`n_per_group` from 100
to 50, etc.). A vignette should comfortably complete in under
~5 minutes single-threaded; if it doesn't, the cohort is too
large for the validation use case (which is illustrative
demonstration, not production VPC).

## 5b. `'dvid'->'cmt' on observation record` or `required parameter: <ode_state>` AFTER you've already used named compartments and dvid

If you've already followed pattern 2 (named ODE-state `cmt =` in event tables + `dvid = 1L` on observation rows for multi-output models) and rxSolve STILL errors with the dvid mapping complaint or a "required parameter" for one of the ODE states, you've hit the second rxode2 bug catalogued in `reports/rxode2-tad-state-arg-bug-issue.md`: `rxSolve.rxUi`'s default `useLinCmt = TRUE` performs an automatic ODE→linCmt conversion that corrupts the dvid→cmt mapping for many multi-output / multi-state models.

**Since the rxode2 build of 2026-09-24 the default is already `useLinCmt = FALSE`** (rxode2 issue 1389), so on a current build this cannot occur unless something set `options(rxode2.useLinCmt = TRUE)`; the explicit argument below stays harmless and documents the intent.

**Workaround (older builds).** Pass `useLinCmt = FALSE` to every `rxode2::rxSolve()` call in the vignette:

```r
sim <- rxode2::rxSolve(
  mod, events = events,
  keep = c("WT", "treatment"),
  useLinCmt = FALSE   # rxode2's ODE->linCmt auto-conversion breaks dvid mapping for this model
) |> as.data.frame()
```

Affects models like Germovsek 2018 meropenem (Cc + Ccsf on [central, csf]), Jelliffe 2014 digoxin (Cc on [depot, central, peripheral1]), Ngamprasertwong 2016 propofol sheep (Cc + Cfetus on [central, peripheral1, fetus]), Rodrigues 2017 oxcarbazepine (Cc + Cc_mhd on [depot, central, peripheral1, central_mhd]), Themans 2019 meropenem (Cc + Celf on [central, peripheral1, peripheral2]). The model body itself is fine — only the simulation call needs the flag.

## 6. `something went wrong in compilation`

**Cause.** rxode2's C compiler failed on the model. Usually a
syntax error in the `model({})` block, an undefined variable, or
a state reference that doesn't match a declared `cmt()` /
`d/dt()`.

**Fix.** Load the model directly with verbose compilation and
read the actual compiler error:

```r
m <- readModelDb("YourModel")
m_built <- rxode2::rxode(m)  # this is where compilation happens
```

The error message at this level is much more specific than the
one in the vignette render.

`readModelDb("YourModel")()` also works and is the idiom used
throughout the existing vignettes — but only because each vignette
calls `library(rxode2)`. Calling the model function relies on
`ini()`/`model()` being **attached**; in a script that merely does
`devtools::load_all()` or `library(nlmixr2lib)` it fails with
`could not find function "ini"`. `rxode2::rxode()` has no such
dependency, so prefer it in helper scripts and diagnostics.

## 7. `object of type 'closure' is not subsettable`, or an empty/NULL result with no error

**Cause.** `readModelDb()` returns the model **function**, not an
`rxUi`. Calling it (`f()`) yields the ui, but treating the function
itself as the ui does not:

```r
# WRONG — errors:
mod <- readModelDb("Some_2024_model")
mod$iniDf          # closure is not subsettable
mod$theta          # closure is not subsettable

# WRONG — SILENT, returns NULL and renders an empty table:
attr(readModelDb(nm), "population")
environment(readModelDb(nm))$population

# RIGHT — either of these:
readModelDb(nm)()$population              # needs library(rxode2) attached
rxode2::rxode(readModelDb(nm))$population # works anywhere
```

**Fix.** Resolve to the ui exactly once, then use it:

```r
ui <- rxode2::rxode(readModelDb("Some_2024_model"))
ui$iniDf; ui$theta; ui$population; ui$reference; ui$description
```

When a vignette holds several models in a list, convert at load
time (`lapply(nms, \(n) rxode2::rxode(readModelDb(n)))`) so every
downstream accessor works.

The silent variants matter more than the erroring ones: `attr()`
returns `NULL` without failing, so `str(pop)` prints ` NULL` and a
table renders empty while the vignette reports success.

## 8. `Column 'id' doesn't exist`, or an all-`NA` prediction from a solve that clearly worked

**Cause.** `rxSolve()` **omits the `id` column entirely** when the
event table holds a single subject. Code that indexes on it then
breaks, or worse, silently yields `NA`:

```r
out <- rxode2::rxSolve(model, ev, returnType = "data.frame")
out$viability[match(seq_along(dox), out$id)]  # match(1L, NULL) -> NA
```

**Fix.** Handle the single-subject case explicitly, and check
rather than assume:

```r
if (is.null(out$id)) {
  stopifnot(nrow(out) == length(dox))
  return(out$viability)
}
idx <- match(seq_along(dox), out$id)
stopifnot(!anyNA(idx))
out$viability[idx]
```

If downstream code (PKNCA grouping, `distinct(id, ...)`) needs the
column, restore it right after the solve:
`if (is.null(sim$id)) sim$id <- 1L`.

## 9. `rep(0, dim(.omega)[1]) : invalid 'times' argument`

**Cause.** `omega = NA` was passed to a model that declares **no**
`eta` terms. rxode2 evaluates `dim(NA)[1]`, which is `NA`, and
calls `rep(0, NA)`.

**Fix.** `omega = NA` suppresses IIV, so it is only meaningful when
there is IIV to suppress. Pass it conditionally when one helper
serves both typical-value and IIV models:

```r
solve_typical <- function(mod, ev, ...) {
  ui <- rxode2::rxode(mod)
  if (any(!is.na(ui$iniDf$neta1))) {
    rxode2::rxSolve(mod, ev, omega = NA, ...)
  } else {
    rxode2::rxSolve(mod, ev, ...)
  }
}
```

## 10. A validation check that passes without testing anything

**Cause.** A lookup that matches no rows returns a zero-length
vector, and `all(logical(0))` is `TRUE`. A conclusions table then
reports "yes" for a claim it never evaluated. The usual trigger is
a label mismatch — including one from `format()`, which is
**vectorised** and pads to a common precision:

```r
format(c(0.5, 4, 6), trim = TRUE)   # "0.5" "4.0" "6.0"  <- 4 became "4.0"
```

so a generated `"1 g q8h (4.0 h)"` silently fails to match a
hand-written `"1 g q8h (4 h)"` elsewhere in the same file.

**Fix.** Format each element independently
(`vapply(x, format, character(1), trim = TRUE)`), derive both label
sets from one source, and make lookups fail loudly:

```r
cell <- function(reg, mic) {
  v <- tab$value[tab$regimen == reg & tab$MIC == mic]
  if (length(v) != 1L) stop("no unique row for '", reg, "' at MIC ", mic)
  v
}
stopifnot(all(wanted_labels %in% tab$regimen))  # guard %in% filters too
```

Whenever a check "passes", confirm it had rows to test. A gate
that cannot go red is worse than no gate.

## 11. A validation assertion that fails while the model is correct

Before changing a model to satisfy an assertion, check that the
assertion measures what it claims. Recurring cases:

* **Terminal half-life.** Time-to-50% measured from the moment of
  withdrawal includes the washout transient and reads long. Fit the
  slope over a window well after washout to recover `log(2)/k`.
* **NCA against Dose/CL.** A time grid that does not resolve `Tmax`
  understates AUC by several percent. Sample the distribution phase
  finely.
* **Concentrations decayed into solver noise** go slightly negative
  in the far tail; PKNCA then takes `log()` of a negative value and
  `aucinf.obs` is `NaN`. Assert the relative floor
  `all(conc >= -1e-6 * max(conc))` (never a strict `>= 0`), then trim
  each profile's post-peak tail below `1e-6 * max(conc)` (pattern 13).
* **A median across subjects is not the typical-value prediction.**
  With large IIV on a non-linear response, the median of the
  transform sits above the transform of the median. Assert the
  typical-value quantity against a typical-value threshold.

When the model turns out to be right, **tighten** the assertion to
the accuracy actually achieved rather than loosening it — that is
what makes it catch a future regression.

**That rule applies to DETERMINISTIC quantities only.** For anything
computed from a simulated cohort, "the accuracy actually achieved"
is one draw on one machine, and tightening to it produces an
assertion that fails everywhere else. See pattern 12.

## 12. An assertion that passes locally and fails in CI

**Cause.** `rxSetSeed()` makes an rxode2 simulation reproducible for
a **given number of solver threads**, not across thread counts: the
parallel RNG streams are partitioned per thread. A dev box solving
on 16 threads and a CI runner on 2 therefore draw *different
cohorts* from identical source. `set.seed()` does not help — it
seeds R's RNG, not rxode2's.

Any assertion on a cohort-derived quantity that is tight enough to
sit inside that spread will pass where it was written and fail
where it runs. This is the single largest source of CI-only vignette
failures: a 2026-08-31 consolidation shipped **twelve** of them, and
CI reported only four because each render shard aborts on its first
failure.

**Three shapes to never write on a simulated quantity:**

```r
# 1. The SIGN or ORDERING of a near-zero effect.
stopifnot(slope < 0)                    # flat effect -> sign is a coin flip
stopifnot(all(diff(pv) < 0))            # every adjacent pair ordered
stopifnot(all(x > 0))                   # one arm sits on zero
stopifnot(spread_C < spread_A)          # two noisy ranges raced

# 2. EXACT zero or equality.
stopifnot(all(pct_over_limit == 0))     # "no subject exceeds" = one draw

# 3. A bound with no headroom over one observed run.
stopifnot(abs(pct_diff) < 2)            # 2 was simply what that run gave
```

**Write instead:**

```r
# Magnitude, not sign, when the claim is that an effect is small:
stopifnot(abs(slope) < 8)
# Trend, not step-by-step monotonicity:
stopifnot(pv[length(pv)] < pv[1])
# A tolerance that admits the noise, not exact zero:
stopifnot(mean(pct_over_limit) < 2)
# An ABSOLUTE bound the paper itself states, not a race between two
# noisy statistics:
stopifnot(spread_C <= 15)   # paper reports 74/72/65%, a 9-point spread
```

**Choosing a bound.** Never take it from one run. Render the vignette
at more than one thread count and set the bound outside the range you
observe, then record that range in a comment so the next reader does
not "tighten" it back:

```r
# Realised 2.99 / 8.23 / 5.35 at 2 / 4 / 16 threads; 8 sat inside the
# noise. 12 still breaks on a mis-transcribed volume, dose or unit,
# which move Cmax by tens of percent.
stopifnot(max(abs(cmax_pct)) < 12)
```

Check the loosened form can still go red. Widening a bound on a
**proportion** past 100, or on a percentage past its achievable
range, produces a gate that cannot fail — worse than no gate
(pattern 10).

**When the assertion is right and the model disagrees, record the
deviation — do not widen until it passes.** If a claim is
reproducibly outside tolerance rather than flickering at its edge,
flag it and exclude it from the gate, keeping it visible in the
rendered table:

```r
claim <- function(text, value, achieved, deviation = FALSE) { ... }
stopifnot(all(tab$Pass[!tab$Deviation]))
```

and say in prose what is not reproduced, with the measured values
and the likely mechanism. A vignette that documents a known
disagreement is worth more than one whose gate was widened until the
disagreement disappeared.

**Do NOT "fix" this by pinning threads inside the vignette.** The
cohort would then depend on a call the reader has to notice, and the
published numbers would still be one draw. Write assertions that
hold for any cohort the model can produce.

## 13. A gate that only an analytic solution can meet: `rel_err < 1e-8`, `all(Cc >= 0)`, PKNCA half-life == log(2)*V/CL, "did not reproduce the analytic steady state"

Since the rxode2 build of 2026-09-24 (rxode2 issue 1389 / PR 1395)
`rxSolve()` no longer converts an ODE model to `linCmt()` by default
(`useLinCmt = getOption("rxode2.useLinCmt", FALSE)`). Every model is
integrated with LSODA at the default `rtol = 1e-6`, `atol = 1e-8`. A
gate written against the analytic path then sees: ~1e-6 relative
error on any closed-form identity; a negative undershoot of about
`atol` at troughs (so `all(Cc >= 0)` fails, and PKNCA's log-down
trapezoid returns `NaN` for the subject); ~1e-5 residual on `ss = 1`
records for slowly equilibrating subjects (the steady-state search
has its own `ssRtol = 1e-6` criterion, residual ~ `ssRtol / (k * tau)`);
and `NA` rows or "could not solve the system" when the step budget
runs out. About 55 articles failed in the sweep that followed the
build, while the host library (still on the analytic default) rendered
all of them.

**Write gates for the numeric path from the start:**

```r
# Identity-feeding solves: tight step tolerances, and tight steady-state
# tolerances whenever the event table carries ss = 1.
sim <- rxode2::rxSolve(mod, events = ev, rtol = 1e-10, atol = 1e-12,
                       ssRtol = 1e-10, ssAtol = 1e-12)
stopifnot(max(abs(sim$Cc / closed_form - 1)) < 1e-8)   # measured ~1e-10

# Non-negativity: a relative floor, never an absolute one (the undershoot is
# in state units and scales with dose and volume). No `na.rm = TRUE`: assert
# no NA first, so a failed subject stops the render instead of passing.
stopifnot(
  !anyNA(sim$Cc),
  all(sim$Cc >= -1e-6 * max(sim$Cc))
)

# Before PKNCA: assert no NA and that the undershoot is noise, floor it, and
# drop the numerically-zero TAIL so a half-life fit does not follow
# integrator noise. Floor only what follows the peak: a plain
# `Cc >= 1e-6 * max(Cc)` also deletes rising-phase points on lag / transit
# absorption models and shifts the trapezoid AUC. PKNCA drops NA
# concentrations silently (`conc.na = "drop"`), so this assertion is the
# only guard on its input.
stopifnot(
  !anyNA(sim$Cc),
  all(sim$Cc >= -1e-6 * max(sim$Cc))
)
conc <- sim |>
  dplyr::mutate(Cc = pmax(Cc, 0)) |>
  dplyr::group_by(id) |>
  dplyr::filter(time <= time[which.max(Cc)] | Cc >= 1e-6 * max(Cc)) |>
  dplyr::ungroup()

# Subjects that return NA: raise the step budget before anything else.
sim <- rxode2::rxSolve(mod, events = ev, maxsteps = 1e6)
```

- Measure the floor your gate actually achieves under the numeric path
  and keep the bound at least 10x above it; do not write "machine
  precision" or "seven orders of headroom" comments that only the
  analytic path earned.
- **Monte-Carlo gates.** The eta stream differs between the analytic and
  the ODE path after the first solve in a chunk, so a PTA or quantile
  gate tuned on one seed can flip. Size the cohort so the bound sits
  >= 3 binomial standard errors from the model-true value and write the
  arithmetic in a comment (pattern 12 has the general rule).
- Do not reach for `useLinCmt = TRUE` to make a gate pass, and never set
  `options(rxode2.useLinCmt = TRUE)`: the conversion drops transit,
  zero-order and production inputs for some models and was made opt-in
  for that reason. The ODE path is the validation. The one legitimate use
  is an event structure the numeric path provably cannot integrate (so far:
  an occasion-switched `ka` via a time-varying `OCC` covariate combined
  with lag-shifted doses, Tsirizani 2025 ritonavir -- liblsoda meets the
  parameter jump inside a step and returns `NA`). Then pass
  `useLinCmt = TRUE` explicitly on that solve, and FIRST verify the
  conversion is faithful: solve the subjects the ODE can integrate both
  ways with the same seed and require profile-level agreement (not just an
  AUC identity, which holds regardless of absorption shape); write the
  measured agreement and the mechanism into a comment beside the call.
- Never `filter(!is.na(Cc))`, `na.rm = TRUE`, `is.finite()` filters or
  `coalesce(Cc, 0)` on simulation output: each hides a subject rxode2
  could not solve. Assert `stopifnot(!anyNA(sim$Cc))` where the filter
  would have been. When failures are expected, count them, assert the
  count or rate, and say so in the text (SKILL.md, Phase 5, "Never filter
  or zero non-finite simulation output").
- `ss = 1` solves: pass `maxsteps = 1e6`. liblsoda's 70000-step budget is
  charged cumulatively across the steady-state search's dose-to-dose
  restarts, so a subject with a several-hundred-hour half-life comes back
  `NA` (or a single-subject solve aborts) for no better reason than its eta
  draw. Long dose-only run-ins and dense output grids (which cap `hmax`)
  hit the same limit.

## 14. A lagged dose that takes another record's covariates (no error; `f()` paired with the wrong occasion, dose level or flag)

Nothing fails. It applies whenever the model has `alag()` and an
`f()` (or `dur()` / `rate()`) that depends on a covariate that can
change within a subject: `OCC`, a per-dose `DOSE_<DRUG>_MG`,
`MULTI_DOSE*`, `SELFADMIN`, `FED`, a per-dose `CONMED_*`. The lag moves
each dose to its absorption time, and `rxSolve()` then decides which
record's covariates the dose uses. Measured on rxode2 5.1.8.9000 with a
lag of 0.5 h and a distinct covariate value on every record, including a
last record no other shares, so that each result names the record it came
from. "That record" below is an observation, or another dose (amt 10) into
the same compartment or into another compartment without its own lag,
unless the cell says otherwise; a lagged other compartment is below the
tables.

`f()`:

| Dose type | Other record carrying a different value | `addlKeepsCov = FALSE` (default) | `addlKeepsCov = TRUE`, `nonmem = TRUE` |
|---|---|---|---|
| bolus | none | own record | own record |
| bolus | same time as the dose | **that record**, unless it is a dose into another compartment | own record |
| bolus | inside the lag window | **that record** | own record |
| fixed duration (`dur` data column) | any | as a bolus | as a bolus |
| fixed rate | none, or inside the lag window | own record | **no single rule** (below) |
| fixed rate | same time as the dose | **that record** | **no single rule** (below) |
| `rate = -1` / `rate = -2` | none | own record | **record before the dose** |
| `rate = -1` / `rate = -2` | same time as the dose | **that record** | **that record**, unless it is a dose into the same compartment (then the record before the dose) |
| `rate = -1` / `rate = -2` | inside the lag window | own record | **record before the dose**; **that record** when the dose is the subject's first record |

Modelled `rate()` (`rate = -1`) and `dur()` (`rate = -2`):

| Other record carrying a different value | `addlKeepsCov = FALSE` (default) | `addlKeepsCov = TRUE` | `nonmem = TRUE` |
|---|---|---|---|
| none | own record | own record | own record |
| same time as the dose | **that record** | **that record** | **that record** if its row follows the dose's, else own record |
| inside the lag window | **that record** | **that record** | **that record** |

In this table a dose into the same compartment never supplies the value,
and neither does a record exactly at the dose's arrival time.

A dose into another compartment that has its own `alag()` is moved to its
own arrival, so whether it counts depends on that lag. Measured with the
probed dose at 24 h arriving at 24.5 h, under all three settings alike:
its `rate()` / `dur()` came from the other dose when that dose was recorded
at or after 24 h and arrived no later than 24.5 h, or was recorded before
24 h and arrived after 24.5 h; otherwise from its own record. With the
other compartment's lag as long as the dose's, a dose in its window never
counted. For `f()`, such a dose at the dose's own time supplied a
`rate = -2` dose's `f()` under `FALSE` but not under `TRUE` or
`nonmem = TRUE` (the record before the dose did).

More facts from the same probes:

- `alag()` itself is always read from the dose's own record.
- With no lag, every dose reads all three from its own record.
- "Record before the dose" is the last record at an earlier time; a record at the dose's own time does not count.
- A fixed-rate infusion's `f()` under `TRUE` / `nonmem = TRUE` depends on where unrelated records fall, and on the dose's own amount. Measured with the dose at 24 h, arriving at 24.5 h (amt 100 at rate 50, 2 h at f = 1), it reads:
  - the subject's first record when that record is at or before t = 0 (a dose or an observation), even over a record at the dose's own time; a first record at 0.5 to 5 h is not read;
  - otherwise a record at the dose's time (under `nonmem = TRUE` only if its row follows the dose's), or one from inside the lag window to 1 h after arrival;
  - a later record depending on the amount: one at 26 h is read at amt 101 and 200 but not at 100, one at 27 h only at 200, one at 30 h at none of them;
  - otherwise its own record.
- A lag longer than the dosing interval puts the next dose's record inside the window. For `f()` the rows above hold with that record as the lag-window record: a bolus under `FALSE` reads it, and a `rate = -1` / `rate = -2` infusion under `TRUE` still reads the record before the dose. A modelled `rate()` / `dur()` is not read from that dose record, under any setting, but from an observation inside the window, such as a sample after the next dose.
- On a bolus, the setting also moves the time at which the dose record's covariates start to apply to continuous parameters such as `ka`: the dose time with `FALSE`, the end of the lag with `TRUE`.
- `rxSolve()` sorts a same-time dose ahead of an observation whatever order the data frame has (`tieOrder = "evid"`). `nonmem = TRUE` sets `tieOrder = "data"` and keeps the row order.

**Shapes that trigger it:**

1. **A co-timed record carrying the previous value.** A trough sampled
   at the dose time, built with the observation sorted first and the
   per-dose column filled down, carries the previous dose's value;
   `rxSolve()` then sorts it after the dose. Wang 2020 delamanid: the
   observation at 480 h carried 100 mg into the first 200 mg dose,
   which took the 100 mg bioavailability (day-21 Cmax 394 instead of
   354 ng/mL). Goel 2016 sonidegib: observations hard-coded
   `MULTI_DOSE_PT = 0` ("ignored on observation rows"), which stripped
   the 16% multiple-dose F from every dose that shared its time with a
   weekly trough.
2. **Records inside the lag window.** A dense grid after a dose,
   labelled with a default or with the previous dose's value (Burns
   2015 tenofovir, `SELFADMIN`).
3. **An `OCC` that alternates per dose, with samples labelled by a
   fixed occasion.** Tsirizani 2025 ritonavir: evening doses were
   `OCC = 1` and every sample `OCC = 2`, so the evening dose inside the
   observed interval took the morning occasion. `addlKeepsCov = TRUE`
   was worse there: the doses are `rate = -2`, so every run-in dose
   took the other dose's occasion.

**Fix: build the records by dose interval, and state the setting.**

```r
# Per-dose columns are NA on observation rows. Sort a same-time dose
# first, as rxSolve() does, then carry each dose's values down to the
# records of its interval.
events <- dplyr::bind_rows(doses, obs) |>
  dplyr::arrange(id, time, dplyr::desc(evid)) |>
  dplyr::group_by(id) |>
  tidyr::fill(OCC, DOSE_X_MG, .direction = "down") |>
  dplyr::ungroup()
sim <- rxode2::rxSolve(mod, events, addlKeepsCov = FALSE)
```

- Pass `addlKeepsCov = FALSE` on every `rxSolve()` call that doses a
  lagged compartment, and say in Assumptions and deviations which
  records carry which values. With the records built this way `FALSE`
  pairs every dose with its own values, for every dose type, as long as
  the lag is shorter than the dosing interval.
- Do not reach for `addlKeepsCov = TRUE` as the fix. It is NONMEM's
  pairing only for bolus doses (and `dur`-column infusions). With a lag,
  a `rate = -1` / `rate = -2` infusion's `f()` comes from the record
  before it, or from a record at its own time if there is one, and a
  fixed-rate infusion's from a record that depends on where unrelated
  records fall and on its own amount, often the subject's first. Its modelled `rate()` /
  `dur()` still comes from a record at its time or inside its lag
  window, other than a dose into the same compartment.
- **A lag longer than the dosing interval** puts the next dose record
  inside the lag window, which no event table can avoid. For bolus-only
  models `TRUE` is then the setting that pairs every dose with its own
  record; say so and use it. For `rate = -2` / `rate = -1` / fixed-rate
  doses `FALSE` still gives `f()` its own record, but a modelled `dur()` /
  `rate()` comes from any observation inside the lag window (the samples
  after the next dose) under every setting: count the affected subjects
  and check them on AUC only (Tsirizani 2025, a 3.61-fold evening lag).
- **Check the pairing.** For bolus-only models, solve once with each
  setting: once the records are right, `f()` is paired the same under
  both, so any remaining difference comes from a continuous parameter
  inside the lag window and should be tiny. For any dose type, the
  model is linear in the doses: zero the between-occasion variability
  on the continuous parameters (`ka`), then require the full profile to
  equal the sum of solves of each dose group alone on its own values
  (the `superposition` chunk of `Tsirizani_2025_ritonavir.Rmd`; exact
  on the analytic path, about 1e-7 on the ODE path).
- **When the mis-pairing does not change results.** If the covariate
  only selects among independent, equal-variance occasion etas
  (Punyawudho 2025 dolutegravir, Schlachter 2026 atogepant), a dose
  paired with the neighbouring occasion's draw changes individual
  profiles but not the population distribution. Build the records by
  interval anyway, state the setting, and note it.

**Which interpolation rule: `locf`, stated where it matters.** This
applies to every covariate that changes within a subject, lagged doses or
not. Between two records `rxSolve()` holds a covariate at one record's
value: the earlier record's with `covsInterpolation = "locf"` (the
default), the later record's with `"nocb"`.

- Build every event table for `locf`: each record carries the value in
  force from that record until the next (a dose carries the occasion it
  opens, a visit the weight measured at it). This holds for models fitted
  in NONMEM too. NONMEM applies a record's values to the interval that
  ends at it, which is `nocb` (nonmem2rx validates against NONMEM with
  it), but a simulation states its own design, and a `locf` table states
  it directly. nlmixr2 estimates with `locf`.
- Use `nocb` only for a table built NONMEM's way, each record carrying
  the value for the interval that ends at it, such as a replayed source
  dataset or a NONMEM test case. Say so beside the call (Royston 2025
  letermovir).
- Never solve a table built for one rule with the other. Solving the
  library's `locf` tables with `nocb` moved the median subject's AUC by
  1% or more in 25 articles and by up to 43% (Jonsson 2011 ethambutol).
  The moves are largest where an occasion or dose level changes after a
  stretch with only dose records, such as a run-in; with a record within
  an hour before each change, no occasion article moved by 1%.
- Pass `covsInterpolation = "locf"` explicitly, and say in Assumptions
  and deviations which rule the tables follow, wherever the result
  depends on the rule: solve the subjects of each call that varies a
  covariate with `"locf"` and with `"nocb"`, and treat a move of 1% or
  more in the median subject's AUC as dependent.
  `design/covariate-interpolation-harness.R` runs that check over a
  whole article.
- For a covariate that changes continuously (postnatal or postmenstrual
  age, weight growth, a concentration fed in as a covariate), a step rule
  is a discretisation: put records densely enough that `locf` and `nocb`
  agree to the article's tolerance, or use `covsInterpolation = "linear"`
  where the values are defined at the records.

The study behind this rule, with the per-article measurements, is
`design/covariate-interpolation-convention.md`.

## 15. An `ss = 1` identity asserted as a maximum over the cohort fails on one draw

`max(abs(AUCtau / (Dose / CL) - 1)) < 0.02` over every subject of an
`ss = 1` cohort passes on most seeds and fails on the draw that
produces a subject whose steady-state search cannot converge. The
search repeats the dosing interval until the pre-dose concentration
changes by less than `ssRtol`, so it stops early when elimination is
slow, leaving a relative residual of about `ssRtol / (kel * tau)`.
For a half-life of months or years that residual is large.

- Gate the identity on `kel * tau`: residual <= `ssRtol / (kel * tau)`,
  so for a 2% bound at `ssRtol = 1e-6` require `kel * tau >= 5e-4`
  (residual at most 0.2%, 10x headroom). Count the excluded subjects
  and assert that they are few. Pass `ssRtol` explicitly so the cut
  and the solve use the same number. Worked example:
  `Shu_2024_posaconazole.Rmd`, chunk `pknca-auc-identity`.
- **`ss = 1` against an explicit multi-dose run** is limited by the
  explicit run's own shortfall from steady state, about
  `exp(-lambda_z * T)` for a run of length `T`, not by `ssRtol`. Gate
  that comparison on `lambda_z * T >= log(10 / bound)`, which puts the
  explicit run within a tenth of the bound of steady state. Roelofsen
  2023 cefotaxime reached 4.7% against a 5% bound on one seed, for a
  subject with a 185 h half-life. For a two-compartment model
  `lambda_z` is the smaller root of the characteristic equation,
  `(k_sum - sqrt(k_sum^2 - 4 * kel * k21)) / 2` with
  `k_sum = kel + k12 + k21`, not `kel`. Worked example:
  `Roelofsen_2023_cefotaxime.Rmd`, chunk `ss-check`.

## Process reminder

The runner-merge-claude-branches skill runs `verify_vignettes_parallel.R`
as a HARD gate before pushing the consolidation branch. Patterns
1-6 above are caught by that gate, but the cost of fixing them at
merge time is high (un-stacking 14 fixes from a 130-branch worktree
takes hours). **Fix them at the paper level, before you push the
per-paper branch.**

When you run Phase 5 step 2 (the per-paper RENDER_GATE), make sure
your vignette events table actually produces each algebraic
observable — at minimum, observation rows **on the relevant ODE
state** (`cmt = "central"`, etc.). rxode2 returns the observable
(e.g. `Cc`) as a column at those rows, so this exercises the
observable-computation path WITHOUT the slot-renumbering bug. Do
NOT write `cmt = "<observable-name>"` (`cmt = "Cc"`) to "exercise"
the pattern — that is the bug itself (pattern above). A render that
only doses (no observations) or that only observes with
`cmt = NA_character_` will pass the gate and still ship a broken
vignette.
