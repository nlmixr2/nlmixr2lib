Jusko_2025_dexamethasone_human <- function() {
  description <- paste(
    "Three-fraction fractional-input two-compartment (FI/2CM) pharmacokinetic",
    "model for dexamethasone (DEX) effluxing from dexamethasone-sodium-phosphate",
    "(DSP)-loaded erythrocytes after intravenous dosing in humans. The loaded",
    "red-cell dose empties into plasma through three parallel first-order release",
    "pathways -- a rapid unloading burst (kl), a fast phase (kf) and a slow phase",
    "(ks) carrying fractions f1, f2 and f3 of the dose -- feeding a two-compartment",
    "disposition model whose clearance and volumes were fixed from an independent",
    "human DEX study. Only 76% of the stated DSP prodrug dose is active DEX. Fit by",
    "maximum-likelihood nonlinear regression (ADAPT 5) to digitised mean plasma",
    "profiles; no between-subject variability. The expected red-cell concentration",
    "is reported as an algebraic observable (Crbc)."
  )
  reference <- paste(
    "Jusko WJ, Yu R. Pharmacokinetic Assessment of Drug Efflux from Erythrocytes",
    "Loaded with Corticosteroid Esters. Pharm Res. 2025;42(8):1299-1306.",
    "doi:10.1007/s11095-025-03913-4. Structural model: Fig. 1 and Equations 1-6;",
    "parameter values: Table I (DEX in humans column); plasma data digitised from",
    "reference [6].",
    sep = " "
  )
  vignette <- "Jusko_2025_corticosteroid_rbc"

  # Doses are given in mg (16.9 / 4.2 mg DSP) and volumes in mL (per-kg values
  # scaled by WT), so central / vc is mg/mL; the *1e6 in model() converts to
  # ng/mL, the unit of the DEX assay and of Table I concentrations.
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Each release depot receives a dose record carrying the FULL nominal DSP
  # dose; f(depot1..3) then split it (and apply the 0.76 active fraction).
  # Declared explicitly because auto-detection only recognises `depot`/`central`.
  dosing <- c("depot1", "depot2", "depot3")

  compartmentData <- list(
    depot1 = list(analyte = "dexamethasone", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "dexamethasone", units = "mg", specimen = "administration site", verified = TRUE),
    depot3 = list(analyte = "dexamethasone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dexamethasone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dexamethasone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Multiplies the per-kg disposition parameters (CL, Q, Vc, Vp in",
        "mL/h/kg and mL/kg from Table I) to absolute units. The disposition",
        "RATE constants (kel, k12, k21) are weight-independent because both the",
        "clearance and the volume scale with WT; weight enters only the",
        "amount-to-concentration conversion. Subject weights are not reported;",
        "the default 74.6 kg reproduces the reported human steady-state volume",
        "Vss = 72.44 L (= (Vc + Vp) * WT)."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "healthy subjects dosed with RBC-loaded dexamethasone sodium phosphate",
    dose_range = "16.9 mg and 4.2 mg DSP, single IV dose of loaded erythrocytes",
    notes = paste(
      "Mean plasma DEX concentration-time profiles were digitised (Gsys 2.4)",
      "from reference [6] (Coker et al.); the number of subjects behind each",
      "mean profile is not restated in Jusko & Yu 2025. The two-compartment",
      "disposition parameters were fixed from an independent human DEX study",
      "(Table I footnote, reference [8]). RBC-DSP delivery of corticosteroids",
      "(EryDex) is in clinical development; the modelled profiles are the",
      "healthy-subject data used to characterise the release kinetics."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Parallel release kinetics -- Table I (DEX in humans), Equations 1-3.
    # Three first-order pathways empty the loaded red-cell dose into plasma.
    # ------------------------------------------------------------------
    lka_burst <- fixed(log(4.3)) ; label("Phase 1 unloading-burst first-order release rate constant kl (1/h)") # Table I: kl = 4.3 (Fixed); optimised to capture Cmax/tmax (Results)
    lka_fast <- log(0.1248) ; label("Phase 2 fast first-order release rate constant kf (1/h)") # Table I: kf = 0.1248 (CV 11%); t1/2 = 5.5 h
    lka_slow <- log(0.006349) ; label("Phase 3 slow first-order release rate constant ks (1/h)") # Table I: ks = 0.006349 (CV 5.3%); t1/2 = 109 h

    # Dose fractions f1, f2, f3 (Table I), stick-broken onto the logit scale:
    # f1 = frel, f2 = (1 - frel) * frel2, f3 = (1 - frel) * (1 - frel2).
    logitfrel <- log(0.7211 / (1 - 0.7211)) ; label("Logit of the phase 1 dose fraction f1 (unitless)") # Table I: f1 = 0.7211 (CV 11%)
    logitfrel2 <- log(0.9706 / (1 - 0.9706)) ; label("Logit of the phase 2 share of the non-phase-1 dose (unitless)") # 0.9706 = f2/(1-f1) = 0.2707/(1-0.7211); f2 Table I = 0.2707 (CV 30%)

    # ------------------------------------------------------------------
    # Two-compartment disposition -- Table I (DEX in humans), Equations 4-5.
    # Per-kg values; CL estimated, the remainder fixed from reference [8].
    # ------------------------------------------------------------------
    lcl <- log(206) ; label("Elimination clearance CL (mL/h/kg)") # Table I: CL = 206 (CV 6.6%)
    lq <- fixed(log(9.27)) ; label("Distribution clearance CLd (mL/h/kg)") # Table I: CLd = 9.27 (Fixed, reference [8])
    lvc <- fixed(log(884.5)) ; label("Central volume Vc (mL/kg)") # Table I: Vc = 884.5 (Fixed, reference [8])
    lvp <- fixed(log(87.2)) ; label("Peripheral volume Vt (mL/kg)") # Table I: Vt = 87.2 (Fixed, reference [8])

    # Red-cell volume used by Equation 6 to predict the expected RBC
    # concentration; a fixed physiological constant, not estimated.
    lv_rbc <- fixed(log(2220)) ; label("Red blood cell volume VRBC (mL)") # Results: human RBC volume 2.22 L = 2220 mL

    # Residual error. The paper used a combined variance model
    # Var = (sigma1 + sigma2 * Y)^2 (Methods) but did not tabulate sigma1 /
    # sigma2, so both SDs are documented placeholders for simulation, not
    # paper-derived estimates (see vignette Errata).
    addSd <- 0.01 ; label("Additive residual SD; not reported, placeholder (ng/mL)")
    propSd <- 0.1 ; label("Proportional residual error; not reported, placeholder (fraction)")
  })

  model({
    # 1. Release and disposition parameters (no IIV; naive-pooled fit).
    ka_burst <- exp(lka_burst)
    ka_fast <- exp(lka_fast)
    ka_slow <- exp(lka_slow)
    frel <- expit(logitfrel)
    frel2 <- expit(logitfrel2)

    # Per-kg CL / Q / Vc / Vp scaled to absolute units by body weight.
    cl <- exp(lcl) * WT
    q <- exp(lq) * WT
    vc <- exp(lvc) * WT
    vp <- exp(lvp) * WT
    v_rbc <- exp(lv_rbc)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 2. Three parallel release depots feeding two-compartment disposition.
    d/dt(depot1) <- -ka_burst * depot1
    d/dt(depot2) <- -ka_fast * depot2
    d/dt(depot3) <- -ka_slow * depot3
    d/dt(central) <- ka_burst * depot1 + ka_fast * depot2 + ka_slow * depot3 -
      kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 3. Dose split across the three pathways. The 0.76 factor is the active
    # DEX fraction of the DSP prodrug dose (Methods: "actual DEX ... comprises
    # 76% of the stated doses of the pro-drugs").
    f(depot1) <- 0.76 * frel
    f(depot2) <- 0.76 * (1 - frel) * frel2
    f(depot3) <- 0.76 * (1 - frel) * (1 - frel2)

    # 4. Observations. central (mg) / vc (mL) = mg/mL; * 1e6 -> ng/mL.
    Cc <- central / vc * 1e6
    # Expected red-cell concentration (Equation 6): the drug still held in the
    # loaded cells (sum of the three release pools) divided by VRBC.
    Crbc <- (depot1 + depot2 + depot3) / v_rbc * 1e6

    Cc ~ add(addSd) + prop(propSd)
  })
}
