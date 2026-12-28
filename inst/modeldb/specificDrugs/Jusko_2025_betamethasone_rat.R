Jusko_2025_betamethasone_rat <- function() {
  description <- paste(
    "Preclinical (rat). Three-fraction fractional-input two-compartment (FI/2CM)",
    "pharmacokinetic model for betamethasone (BET) effluxing from",
    "betamethasone-sodium-phosphate (BSP)-loaded erythrocytes after intravenous",
    "dosing in rats. The loaded red-cell dose empties into plasma through three",
    "parallel first-order release pathways -- a rapid unloading burst (kl), a fast",
    "phase (kf) and a slow phase (ks) carrying fractions f1, f2 and f3 of the dose",
    "-- feeding a two-compartment disposition model whose clearance and volumes",
    "were fixed from an independent rat BET study. Only 76% of the stated BSP",
    "prodrug dose is active BET. Fit by maximum-likelihood nonlinear regression",
    "(ADAPT 5) to digitised mean plasma profiles; no between-subject variability.",
    "The expected red-cell concentration is reported as an algebraic observable",
    "(Crbc). A BSP-in-solution IV dose uses the same disposition by dosing central",
    "directly."
  )
  reference <- paste(
    "Jusko WJ, Yu R. Pharmacokinetic Assessment of Drug Efflux from Erythrocytes",
    "Loaded with Corticosteroid Esters. Pharm Res. 2025;42(8):1299-1306.",
    "doi:10.1007/s11095-025-03913-4. Structural model: Fig. 1 and Equations 1-6;",
    "parameter values: Table I (BET in rats column); data digitised from",
    "reference [13].",
    sep = " "
  )
  vignette <- "Jusko_2025_corticosteroid_rbc"

  # Doses in mg (mg/kg * WT) and per-kg volumes scaled by WT, so central / vc is
  # mg/mL; the *1e6 in model() converts to ng/mL (Table I / figure units).
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- c("depot1", "depot2", "depot3", "central")

  compartmentData <- list(
    depot1 = list(analyte = "betamethasone", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "betamethasone", units = "mg", specimen = "administration site", verified = TRUE),
    depot3 = list(analyte = "betamethasone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "betamethasone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "betamethasone", units = "mg", specimen = "plasma", verified = TRUE)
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
        "rate constants are weight-independent; because the doses are given",
        "per kg, weight cancels out of the plasma profile but scales the",
        "red-cell concentration. Rat body weight is not reported; the default",
        "0.25 kg is a nominal Sprague-Dawley value (the plasma profile is",
        "weight-independent, see notes)."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "rat",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "rats dosed with RBC-loaded betamethasone sodium phosphate and with BSP in solution",
    dose_range = "0.175 mg/kg BSP in loaded erythrocytes and in solution (single IV)",
    notes = paste(
      "Mean plasma BET concentration-time profiles were digitised (Gsys 2.4)",
      "from reference [13]; the number of animals behind each mean profile and",
      "the body weight are not restated in Jusko & Yu 2025. The two-compartment",
      "disposition parameters were fixed from an independent rat BET study",
      "(Table I footnote, reference [16]). See the vignette Errata for the",
      "Table I vs Results-text / Figure 4 discrepancy on the slow release",
      "constant ks."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Parallel release kinetics -- Table I (BET in rats), Equations 1-3.
    # ------------------------------------------------------------------
    lka_burst <- fixed(log(8.1)) ; label("Phase 1 unloading-burst first-order release rate constant kl (1/h)") # Table I: kl = 8.1 (Fixed)
    lka_fast <- log(0.04223) ; label("Phase 2 fast first-order release rate constant kf (1/h)") # Table I: kf = 0.04223 (CV 51%); t1/2 = 16.5 h
    # ks is transcribed from Table I. The Results text (t1/2 = 100.0 h, i.e.
    # ks = 0.006931 /h) and Figure 4's plotted curves imply a ~2.8x larger ks;
    # the printed Table I value is kept (maintainers' ruling: a parameter table
    # outranks prose and figures absent an erratum). See vignette Errata.
    lka_slow <- log(0.002444) ; label("Phase 3 slow first-order release rate constant ks (1/h)") # Table I: ks = 0.002444 (CV 71%)

    # f1 = frel, f2 = (1 - frel) * frel2, f3 = (1 - frel) * (1 - frel2).
    logitfrel <- log(0.2662 / (1 - 0.2662)) ; label("Logit of the phase 1 dose fraction f1 (unitless)") # Table I: f1 = 0.2662 (CV 42%)
    logitfrel2 <- log(0.4184 / (1 - 0.4184)) ; label("Logit of the phase 2 share of the non-phase-1 dose (unitless)") # 0.4184 = f2/(1-f1) = 0.307/(1-0.2662); f2 Table I = 0.307 (CV 39%)

    # ------------------------------------------------------------------
    # Two-compartment disposition -- Table I (BET in rats). CLd estimated,
    # the remainder fixed from reference [16].
    # ------------------------------------------------------------------
    lcl <- fixed(log(302)) ; label("Elimination clearance CL (mL/h/kg)") # Table I: CL = 302 (Fixed, reference [16])
    lq <- log(492) ; label("Distribution clearance CLd (mL/h/kg)") # Table I: CLd = 492 (CV 23%)
    lvc <- fixed(log(54.0)) ; label("Central volume Vc (mL/kg)") # Table I: Vc = 54.0 (Fixed, reference [16])
    lvp <- fixed(log(626)) ; label("Peripheral volume Vt (mL/kg)") # Table I: Vt = 626 (Fixed, reference [16])

    lv_rbc <- fixed(log(5.7)) ; label("Red blood cell volume VRBC (mL)") # Results: rat RBC volume 5.7 mL

    # Residual error: combined Var = (sigma1 + sigma2 * Y)^2 model (Methods),
    # sigma1 / sigma2 not tabulated; placeholders for simulation (see Errata).
    addSd <- 0.01 ; label("Additive residual SD; not reported, placeholder (ng/mL)")
    propSd <- 0.1 ; label("Proportional residual error; not reported, placeholder (fraction)")
  })

  model({
    ka_burst <- exp(lka_burst)
    ka_fast <- exp(lka_fast)
    ka_slow <- exp(lka_slow)
    frel <- expit(logitfrel)
    frel2 <- expit(logitfrel2)

    cl <- exp(lcl) * WT
    q <- exp(lq) * WT
    vc <- exp(lvc) * WT
    vp <- exp(lvp) * WT
    v_rbc <- exp(lv_rbc)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot1) <- -ka_burst * depot1
    d/dt(depot2) <- -ka_fast * depot2
    d/dt(depot3) <- -ka_slow * depot3
    d/dt(central) <- ka_burst * depot1 + ka_fast * depot2 + ka_slow * depot3 -
      kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 0.76 = active BET fraction of the BSP prodrug dose (Methods).
    f(depot1) <- 0.76 * frel
    f(depot2) <- 0.76 * (1 - frel) * frel2
    f(depot3) <- 0.76 * (1 - frel) * (1 - frel2)

    Cc <- central / vc * 1e6
    Crbc <- (depot1 + depot2 + depot3) / v_rbc * 1e6

    Cc ~ add(addSd) + prop(propSd)
  })
}
