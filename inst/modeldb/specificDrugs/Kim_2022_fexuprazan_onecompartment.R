Kim_2022_fexuprazan_onecompartment <- function() {
  description <- paste0(
    "One-compartment PK coupled to an indirect-response gastric-pH PD model ",
    "for oral fexuprazan (DWP14012, a potassium-competitive acid blocker) in ",
    "healthy adults (Kim et al. 2022, Scenario A). First-order absorption and ",
    "first-order elimination describe the apparent plasma kinetics (Ka, Vd/F, ",
    "CL/F fitted to the 20, 40 and 80 mg once-daily steady-state profiles of ",
    "Sunwoo 2018). The unbound plasma concentration (Cp * fu,p) inhibits the ",
    "zero-order production kin of pOH (negative log hydroxide molarity) in a ",
    "sigmoid-Imax indirect-response model; intragastric pH is 14 - pOH ",
    "(gastric juice is aqueous, pH + pOH = 14). Homeostasis is imposed by ",
    "deriving kout = kin / pOH_initial. Deterministic: the paper reports no ",
    "inter-individual variance and no residual-error model, so the model is ",
    "for typical-value simulation."
  )
  reference <- paste0(
    "Kim MS, Lee N, Lee A, Chae YJ, Chung SJ, Lee KR. Model-Based Prediction ",
    "of Acid Suppression and Proposal of a New Dosing Regimen of Fexuprazan ",
    "in Humans. Pharmaceuticals (Basel). 2022;15(6):709. ",
    "doi:10.3390/ph15060709"
  )
  vignette <- "Kim_2022_fexuprazan"
  paper_specific_parameters <- c(
    "lphbaseline"
  )

  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ng/mL"
  )

  # pOH is the indirect-response turnover pool (negative log hydroxide
  # molarity of gastric juice), not a drug-amount compartment.
  paper_specific_compartments <- c("pOH")

  compartmentData <- list(
    depot = list(analyte = "fexuprazan", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fexuprazan", units = "mg", specimen = "plasma", verified = TRUE),
    pOH = list(
      analyte = "hydroxide ion level pOH = -log10[OH-] of gastric juice",
      units = "pOH units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 2L,
    age_range = NULL,
    weight_range = NULL,
    sex_female_pct = NA_real_,
    race_ethnicity = "Training set Korean healthy male volunteers (Sunwoo 2018); validation set Korean, Caucasian and Japanese healthy volunteers (Hwang 2020).",
    disease_state = "Healthy volunteers",
    dose_range = "10-320 mg once daily orally for 7 days (pH data); PK fitted at 20, 40 and 80 mg once daily.",
    regions = "Republic of Korea (training); multinational (validation)",
    notes = paste0(
      "Ka, Vd/F and CL/F were estimated by non-linear regression of the ",
      "steady-state 20, 40 and 80 mg once-daily plasma profiles of Sunwoo ",
      "2018 (Results 3.1). The indirect-response PD parameters (kin, Imax, ",
      "IC50, gamma, pHbaseline) were fitted to the intragastric-pH profiles ",
      "after 10-320 mg once daily (Table 3, Scenario A). The paper tabulates ",
      "no subject-level demographics."
    )
  )

  ini({
    # ----------------------------------------------------------------
    # One-compartment PK -- Results 3.1 / Discussion. Apparent (CL/F,
    # Vd/F) because no intravenous data were available to resolve F.
    # ----------------------------------------------------------------
    lka <- log(0.00928)
    label("Log first-order absorption rate constant Ka (1/min)") # Results 3.1 'Ka ... 0.00928 min-1'
    lvc <- log(736000)
    label("Log apparent volume of distribution Vd/F (mL)") # Results 3.1 'volume of distribution (Vd/F) ... 736,000 mL'
    lcl <- log(1510)
    label("Log apparent clearance CL/F (mL/min)") # Results 3.1 'apparent clearance (CL/F) ... 1510 mL/min'

    # ----------------------------------------------------------------
    # Fraction unbound in plasma -- Methods 2.2.1. A measured constant,
    # not a fitted parameter; the sigmoid driver and IC50 are both on the
    # unbound plasma scale.
    # ----------------------------------------------------------------
    fu <- fixed(0.0645)
    label("Fraction of fexuprazan unbound in plasma, fu,p (unitless)") # Methods 2.2.1 'fu,p is the free plasma fexuprazan fraction (0.0645 in humans)'

    # ----------------------------------------------------------------
    # Indirect-response gastric-pH PD -- Table 3, Scenario A. pOH is the
    # negative log hydroxide molarity; pH = 14 - pOH.
    # ----------------------------------------------------------------
    lphbaseline <- log(1.30)
    label("Log baseline intragastric pH without drug (unitless)") # Table 3 Scenario A 'pHbaseline' = 1.30 (pH units)
    lkin <- log(0.132)
    label("Log zero-order pOH production rate kin (1/min)") # Table 3 Scenario A 'kin (pOH/min)' = 0.132
    imax <- 0.386
    label("Maximum fractional inhibition of kin, Imax (unitless)") # Table 3 Scenario A 'Imax (ratio)' = 0.386
    lic50 <- log(1.06)
    label("Log unbound plasma concentration at 50% inhibition IC50 (ng/mL)") # Table 3 Scenario A 'IC50 (ng/mL)' = 1.06 (unbound)
    lhill <- log(2.51)
    label("Log sigmoidicity (Hill) exponent gamma (unitless)") # Table 3 Scenario A 'gamma' = 2.51

    # ----------------------------------------------------------------
    # Residual error. The paper reports no residual-error model and no
    # inter-individual variance; encoded as zero rather than invented.
    # See the vignette Assumptions and deviations.
    # ----------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual error on plasma concentration; ZERO - not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl)
    kel <- cl / vc

    phbaseline <- exp(lphbaseline)
    kin <- exp(lkin)
    ic50 <- exp(lic50)
    hill <- exp(lhill)

    # Homeostasis (Methods 2.2.1): at baseline kin = kout * pOH_initial, so
    # kout = kin / pOH_initial with pOH_initial = 14 - pHbaseline.
    poh_initial <- 14 - phbaseline
    kout <- kin / poh_initial

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Plasma concentration: central (mg) / Vd/F (mL) = mg/mL; * 1e6 = ng/mL.
    Cc <- central / vc * 1e6
    # Unbound plasma concentration drives the inhibition (Methods 2.2.1,
    # Equation 3). max(,0) guards the non-integer power against solver-noise
    # negatives past elimination.
    Cc_unbound <- max(Cc, 0) * fu

    # Indirect response on pOH, Equation 3.
    d/dt(pOH) <- kin * (1 - imax * Cc_unbound^hill / (ic50^hill + Cc_unbound^hill)) -
      kout * pOH
    pOH(0) <- poh_initial

    # Intragastric pH, Methods 2.2.1 (pH + pOH = 14).
    gastric_ph <- 14 - pOH

    Cc ~ prop(propSd)
  })
}
