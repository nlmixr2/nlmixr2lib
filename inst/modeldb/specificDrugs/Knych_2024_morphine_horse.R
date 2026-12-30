Knych_2024_morphine_horse <- function() {
  description <- paste(
    "Veterinary (horse). Three-compartment population PK model for morphine",
    "in six adult Thoroughbred horses, jointly fit to single intravenous",
    "(0.2 mg/kg bolus) and multiple oral (0.8 mg/kg every 12 h) dosing",
    "(Knych 2024). First-order oral absorption with an estimated oral",
    "bioavailability (35.9%); intravenous doses enter the central",
    "compartment directly. The model is parameterised with respect to",
    "clearance, with all structural parameters reported per kilogram of body",
    "weight, so body weight enters by exact linear (per-kg) scaling of every",
    "volume and clearance. A multiplicative (proportional) residual error",
    "model was used. The two glucuronide metabolites (M3G, M6G) were",
    "characterised by non-compartmental analysis only and are not part of",
    "this compartmental model."
  )
  reference <- paste(
    "Knych HK, Mama KR, Steffey EP, McKemie DS, Barnych B, Kass PH.",
    "Pharmacokinetics and thermal anti-nociceptive effects of oral morphine",
    "in horses. Front Vet Sci. 2024;11:1461648.",
    "doi:10.3389/fvets.2024.1461648.",
    sep = " "
  )
  vignette <- "Knych_2024_morphine_horse"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The published model is parameterised per kilogram (Table 2: volumes",
        "in L/kg, clearances in mL/min/kg, doses in mg/kg), so body weight",
        "enters by exact linear scaling: each volume and clearance is the",
        "tabulated per-kg value multiplied by WT. This is allometric scaling",
        "with an exponent fixed to 1 (structural, not estimated), not a",
        "covariate effect the authors screened. Study horses weighed",
        "543 +/- 65.7 kg (Methods, Animals)."
      ),
      source_name = "weight (kg)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "morphine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "morphine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "morphine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "morphine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "horse (Thoroughbred)",
    n_subjects = 6,
    n_studies = 1,
    age_range = "4-7 years",
    weight_range = "543 +/- 65.7 kg (mean +/- SD)",
    sex_female_pct = NA,
    disease_state = "Healthy university-owned Thoroughbred research horses.",
    dose_range = paste(
      "Single intravenous 0.2 mg/kg morphine bolus; multiple oral 0.8 mg/kg",
      "morphine sulfate every 12 h for 4.5 days (9 doses). Balanced",
      "randomised 2-way cross-over with a >=2 week washout."
    ),
    regions = "United States (University of California, Davis)",
    notes = paste(
      "Demographics and design from Knych 2024 (Methods: Animals,",
      "Instrumentation and drug administration). Concentrations determined",
      "by validated LC-MS/MS (LOQ 0.25 ng/mL for morphine). Joint",
      "intravenous + oral data modelled with Phoenix NLME using FOCE-ELS;",
      "final structural model a 3-compartment model parameterised with",
      "respect to clearance (Table 2). Six horses, dense sampling to 96 h",
      "after the intravenous dose and after the final oral dose."
    )
  )

  ini({
    # Structural parameters. Table 2 reports model typical values (tv) per
    # kilogram of body weight; volumes in L/kg, clearances in mL/min/kg,
    # absorption rate in 1/h. The per-kg values are stored here verbatim and
    # scaled to the individual by WT in model() (volumes * WT; clearances
    # converted mL/min -> L/h and * WT).
    lka <- log(0.101)
    label("Absorption rate constant (1/h)") # Table 2: tvKa = 0.101 1/h (CV 5.49%)
    lvc <- log(1.72)
    label("Central volume of distribution per kg (L/kg)") # Table 2: tvV = 1.72 L/kg (CV 20.6%)
    lvp <- log(6.47)
    label("First peripheral volume of distribution per kg (L/kg)") # Table 2: tvV2 = 6.47 L/kg (CV 22.9%)
    lvp2 <- log(1.87)
    label("Second (deep) peripheral volume of distribution per kg (L/kg)") # Table 2: tvV3 = 1.87 L/kg (CV 18.4%)
    lcl <- log(35.4)
    label("Clearance per kg (mL/min/kg)") # Table 2: tvCl = 35.4 mL/min/kg (CV 6.24%)
    lq <- log(7.31)
    label("First intercompartmental clearance per kg (mL/min/kg)") # Table 2: tvCl2 = 7.31 mL/min/kg (CV 16.5%)
    lq2 <- log(18.7)
    label("Second (deep) intercompartmental clearance per kg (mL/min/kg)") # Table 2: tvCl3 = 18.7 mL/min/kg (CV 19.7%)
    lfdepot <- log(0.359)
    label("Oral bioavailability (fraction)") # Table 2: tvFbio = 35.9% (CV 8.35%)

    # Between-subject variability. Table 2 'Random effects' reports each as a
    # log-scale variance (the 'Estimate' column) alongside the derived per
    # cent CV. Check: V variance 0.203 -> sqrt(exp(0.203) - 1) = 47.4% CV, the
    # published value; likewise V2 0.007 -> 8.4%, Cl 0.012 -> 11.0%. So the
    # 'Estimate' is the omega^2 variance, used directly here. Several terms
    # (Ka, V3, Cl2) are reported as essentially zero and are kept verbatim.
    etalka ~ 2.06e-7
    # Table 2 random effect 'Ka': variance 2.06e-7 (derived CV 0.06%)
    etalvc ~ 0.203
    # Table 2 random effect 'V': variance 0.203 (derived CV 47.4%)
    etalvp ~ 0.007
    # Table 2 random effect 'V2': variance 0.007 (derived CV 8.20%)
    etalvp2 ~ 1.47e-5
    # Table 2 random effect 'V3': variance 1.47e-5 (derived CV 0.38%)
    etalcl ~ 0.012
    # Table 2 random effect 'Cl': variance 0.012 (derived CV 10.8%)
    etalq ~ 9.66e-8
    # Table 2 random effect 'Cl2': variance 9.66e-8 (derived CV 0.03%)
    etalq2 ~ 0.011
    # Table 2 random effect 'Cl3': variance 0.011 (derived CV 10.7%)

    # Residual variability. Table 2 reports a multiplicative (proportional)
    # residual error model with stdev0 = 0.016 (CV 4.30% is the RSE of the
    # estimate), described as 'the estimated residual standard deviation for
    # serum data'. Encoded verbatim as the proportional SD; see the vignette
    # Errata for a note on its unusually small magnitude.
    propSd <- 0.016
    label("Proportional residual error (fraction)") # Table 2: stdev0 = 0.016 (multiplicative error model)
  })

  model({
    # Per-kg structural parameters scaled to the individual by body weight.
    # Clearances are converted from mL/min/kg to L/h/kg (x 60 / 1000 = 0.06)
    # and then multiplied by WT; volumes (L/kg) are multiplied by WT.
    mlmin_perkg_to_lh <- 0.06 * WT # mL/min/kg -> L/h for this horse
    ka <- exp(lka + etalka) # 1/h
    vc <- exp(lvc + etalvc) * WT # L
    vp <- exp(lvp + etalvp) * WT # L
    vp2 <- exp(lvp2 + etalvp2) * WT # L
    cl <- exp(lcl + etalcl) * mlmin_perkg_to_lh # L/h
    q <- exp(lq + etalq) * mlmin_perkg_to_lh # L/h
    q2 <- exp(lq2 + etalq2) * mlmin_perkg_to_lh # L/h
    fdepot <- exp(lfdepot) # fraction

    # Micro-constants (clearance parameterisation).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Three-compartment disposition with first-order oral absorption.
    # Intravenous doses enter central directly (bioavailability 1); oral
    # doses enter depot and carry the estimated oral bioavailability.
    d/dt(depot) <- -ka * depot
    d/dt(central) <-
      ka * depot - kel * central -
      k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    f(depot) <- fdepot

    # Plasma morphine concentration. central is in mg and vc in L, so
    # central / vc is mg/L; multiply by 1000 to report ng/mL (the units of
    # the paper's concentrations and NCA tables).
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
