Jusko_2025_dexamethasone_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Three-fraction fractional-input two-compartment",
    "(FI/2CM) pharmacokinetic model for dexamethasone (DEX) effluxing from",
    "dexamethasone-sodium-phosphate (DSP)-loaded erythrocytes after intravenous",
    "dosing in rabbits. The loaded red-cell dose empties into plasma through three",
    "parallel first-order release pathways -- a rapid unloading burst (kl), a fast",
    "phase (kf) and a slow phase (ks) carrying fractions f1, f2 and f3 of the dose",
    "-- feeding a two-compartment disposition model whose clearance and volumes",
    "were fixed from an independent rabbit DEX study. Only 76% of the stated DSP",
    "prodrug dose is active DEX. Fit by maximum-likelihood nonlinear regression",
    "(ADAPT 5) to digitised mean plasma and measured red-cell profiles; no",
    "between-subject variability. The red-cell concentration is reported as an",
    "algebraic observable (Crbc). A DSP-in-solution IV dose uses the same",
    "disposition by dosing central directly."
  )
  reference <- paste(
    "Jusko WJ, Yu R. Pharmacokinetic Assessment of Drug Efflux from Erythrocytes",
    "Loaded with Corticosteroid Esters. Pharm Res. 2025;42(8):1299-1306.",
    "doi:10.1007/s11095-025-03913-4. Structural model: Fig. 1 and Equations 1-6;",
    "parameter values: Table I (DEX in rabbits column); data digitised from",
    "reference [14].",
    sep = " "
  )
  vignette <- "Jusko_2025_corticosteroid_rbc"

  # Doses in mg (mg/kg * WT) and per-kg volumes scaled by WT, so central / vc is
  # mg/mL; the *1e6 in model() converts to ng/mL (Table I / figure units).
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Three release depots receive the RBC-loaded dose; central may be dosed
  # directly for the companion DSP-in-solution IV arm (Fig. 3).
  dosing <- c("depot1", "depot2", "depot3", "central")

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
        "rate constants are weight-independent; weight enters the",
        "amount-to-concentration conversion and, because the doses are given",
        "per kg, cancels out of the plasma profile but scales the red-cell",
        "concentration. Default 3.0 kg per the paper ('the 3.0 kg rabbits')."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "rabbit",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_median = "3.0 kg",
    disease_state = "rabbits dosed with RBC-loaded dexamethasone sodium phosphate and with DSP in solution",
    dose_range = "0.106 mg/kg DSP in loaded erythrocytes; 0.7 mg/kg DSP in solution (single IV)",
    notes = paste(
      "Mean plasma and measured red-cell DEX profiles were digitised (Gsys",
      "2.4) from reference [14]; the number of animals behind each mean",
      "profile is not restated in Jusko & Yu 2025. The two-compartment",
      "disposition parameters were fixed from an independent rabbit DEX study",
      "(Table I footnote, reference [15]). Red-cell:plasma ratio about 2800 in",
      "the terminal phase; in-vitro red-cell retention half-life about 80 h."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Parallel release kinetics -- Table I (DEX in rabbits), Equations 1-3.
    # ------------------------------------------------------------------
    lka_burst <- fixed(log(1.025)) ; label("Phase 1 unloading-burst first-order release rate constant kl (1/h)") # Table I: kl = 1.025 (Fixed)
    lka_fast <- log(0.1355) ; label("Phase 2 fast first-order release rate constant kf (1/h)") # Table I: kf = 0.1355 (CV 143%)
    lka_slow <- log(0.005016) ; label("Phase 3 slow first-order release rate constant ks (1/h)") # Table I: ks = 0.005016 (CV 23%)

    # f1 = frel, f2 = (1 - frel) * frel2, f3 = (1 - frel) * (1 - frel2).
    logitfrel <- log(0.9038 / (1 - 0.9038)) ; label("Logit of the phase 1 dose fraction f1 (unitless)") # Table I: f1 = 0.9038 (CV 4.2%)
    logitfrel2 <- log(0.3857 / (1 - 0.3857)) ; label("Logit of the phase 2 share of the non-phase-1 dose (unitless)") # 0.3857 = f2/(1-f1) = 0.0371/(1-0.9038); f2 Table I = 0.0371 (CV 91%)

    # ------------------------------------------------------------------
    # Two-compartment disposition -- Table I (DEX in rabbits), fixed from [15].
    # ------------------------------------------------------------------
    lcl <- fixed(log(312)) ; label("Elimination clearance CL (mL/h/kg)") # Table I: CL = 312 (Fixed, reference [15])
    lq <- fixed(log(1135)) ; label("Distribution clearance CLd (mL/h/kg)") # Table I: CLd = 1135 (Fixed, reference [15])
    lvc <- fixed(log(31.0)) ; label("Central volume Vc (mL/kg)") # Table I: Vc = 31.0 (Fixed, reference [15])
    lvp <- fixed(log(592)) ; label("Peripheral volume Vt (mL/kg)") # Table I: Vt = 592 (Fixed, reference [15])

    lv_rbc <- fixed(log(64.8)) ; label("Red blood cell volume VRBC (mL)") # Results: 3.0 kg rabbit RBC volume 64.8 mL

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

    # 0.76 = active DEX fraction of the DSP prodrug dose (Methods).
    f(depot1) <- 0.76 * frel
    f(depot2) <- 0.76 * (1 - frel) * frel2
    f(depot3) <- 0.76 * (1 - frel) * (1 - frel2)

    Cc <- central / vc * 1e6
    Crbc <- (depot1 + depot2 + depot3) / v_rbc * 1e6

    Cc ~ add(addSd) + prop(propSd)
  })
}
