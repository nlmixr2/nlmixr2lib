Matsuki_2025_vancomycin <- function() {
  description <- paste0(
    "Two-compartment IV population PK model for vancomycin in Japanese ",
    "adult patients, used by Matsuki 2025 as the Bayesian prior to estimate ",
    "each patient's clearance and steady-state AUC from measured peak and ",
    "trough concentrations (Matsuki 2025 Table 1). The model is the ",
    "Yasuhara 1998 Japanese adult model with the upper limit of the ",
    "clearance-creatinine clearance relation raised from 85 to 120 mL/min: ",
    "CL (mL/min) = 0.797 x CLcr with CLcr capped at 120 mL/min, ",
    "Vss = 60.7 L, k12 = 0.525 1/h and k21 = 0.213 1/h, with log-normal ",
    "between-subject variability on all four parameters and a proportional ",
    "residual error. Matsuki 2025 does not refit the model. The steady-state ",
    "AUC it gives (daily dose / CL) is the AUC_VANCOMYCIN_SS input of the ",
    "companion exposure-safety models Matsuki_2025_vancomycin_aki_high_risk, ",
    "Matsuki_2025_vancomycin_aki_low_risk and Matsuki_2025_vancomycin_aki_all."
  )
  reference <- paste(
    "Matsuki Y, Kozima Y, Yanagi M, Sako K, Watanabe T, Yasuno N,",
    "Watanabe S. Vancomycin dosing design method considering risk factors for",
    "nephrotoxicity. J Pharm Health Care Sci. 2025;11:14.",
    "doi:10.1186/s40780-025-00416-7. Population PK parameters adapted from",
    "Yasuhara M, Iga T, Zenda H, Okumura K, Oguma T, Yano Y, Hori R.",
    "Population pharmacokinetics of vancomycin in Japanese adult patients.",
    "Ther Drug Monit. 1998;20:139-148. doi:10.1097/00007691-199804000-00003.",
    sep = " "
  )
  vignette <- "Matsuki_2025_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = FALSE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "tissue", verified = FALSE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault equation from serum creatinine (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column CLcr / Ccr. Raw Cockcroft-Gault in mL/min, NOT",
        "BSA-normalized, following the Takada_2025_vancomycin.R and",
        "Delattre_2010_amikacin.R precedent for storing raw Cockcroft-Gault",
        "under the canonical CRCL column. Clearance is proportional to CRCL",
        "up to 120 mL/min and constant above it (Matsuki 2025 Table 1",
        "footnote: the Yasuhara 1998 limit of 85 mL/min was changed to 120",
        "mL/min). The Matsuki 2025 cohort spans 4.9-120 mL/min (Tables 2",
        "and 4), median about 50 mL/min."
      ),
      source_name = "CLcr"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 212L,
    n_studies = 1L,
    n_observations = "Not refitted in Matsuki 2025: the model was used as a Bayesian prior for the measured steady-state peak (2 h after the end of the infusion) and trough concentrations of 212 patients. The original development cohort is that of Yasuhara 1998.",
    age_range = "Adults 18 years and older; median 79 years, range 19-98 years (Matsuki 2025 Table 2).",
    weight_range = "Median about 50 kg, range 27.0-135.7 kg (Table 2).",
    sex_female_pct = 44.8,
    race_ethnicity = "Japanese (single centre, Kashiwa Kosei General Hospital, Japan).",
    disease_state = "Adult inpatients treated with intravenous vancomycin for infection; patients on haemodialysis or continuous renal replacement therapy were excluded.",
    dose_range = "Intravenous vancomycin adjusted by therapeutic drug monitoring to an AUC of 400-600 mg*h/L; maintenance dose median about 26 mg/kg/day, range 3.5-63.9 mg/kg/day (Table 2).",
    regions = "Japan",
    renal_function = "Cockcroft-Gault creatinine clearance 4.9-120 mL/min (Table 2).",
    notes = paste(
      "The population statistics describe the Matsuki 2025 cohort in which",
      "the model was applied, not the Yasuhara 1998 development cohort.",
      "Concentrations were measured in serum by homogeneous enzyme",
      "immunoassay (Emit 2000, range 2.0-50.0 ug/mL, diluted above it) at",
      "steady state, 3-5 days after the start of therapy or 2-5 days after",
      "a dose change."
    )
  )

  ini({
    # Matsuki 2025 Table 1 ('Population pharmacokinetics parameters of VCM in
    # Japanese adult patients used for bayesian estimation', adapted from
    # Yasuhara 1998).
    lcl <- log(0.797); label("Clearance per unit creatinine clearance, CL / CLcr (unitless)") # Table 1: CL (mL/min) = 0.797 x CLcr (CLcr <= 120 mL/min)
    lvss <- log(60.7); label("Steady-state volume of distribution Vss (L)") # Table 1: Vss (L) = 60.7
    lk12 <- log(0.525); label("Central-to-peripheral rate constant k12 (1/h)") # Table 1: K12 (h-1) = 0.525
    lk21 <- log(0.213); label("Peripheral-to-central rate constant k21 (1/h)") # Table 1: K21 (h-1) = 0.213

    # Table 1 interindividual variability as percent CV; variances are
    # log(1 + CV^2) for log-normal etas.
    etalcl ~ 0.13822 # Table 1: omega CL = 38.5 pct, log(1 + 0.385^2)
    etalvss ~ 0.06252 # Table 1: omega Vss = 25.4 pct, log(1 + 0.254^2)
    etalk12 ~ 0.22314 # Table 1: omega k12 = 50.0 pct, log(1 + 0.500^2)
    etalk21 ~ 0.07862 # Table 1: omega k21 = 28.6 pct, log(1 + 0.286^2)

    propSd <- 0.237; label("Proportional residual error (fraction)") # Table 1: intra-individual variability delta = 23.7 pct
  })

  model({
    # Clearance is proportional to creatinine clearance up to 120 mL/min
    # (Table 1 footnote); mL/min -> L/h by * 0.06.
    crcl_capped <- min(CRCL, 120)
    cl <- exp(lcl + etalcl) * crcl_capped * 0.06
    vss <- exp(lvss + etalvss)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)

    # Vss = Vc + Vp and k12 * Vc = k21 * Vp, so Vc = Vss / (1 + k12 / k21).
    # The ODE is written with the inter-compartmental clearance q and the
    # peripheral volume vp, never the micro-constants k12 / k21: rxSolve()'s
    # default useLinCmt = TRUE silently collapses a two-compartment model
    # written with k12 / k21 to one compartment, but converts the q / vp form
    # correctly.
    vc <- vss / (1 + k12 / k21)
    vp <- vss - vc
    q <- k12 * vc

    d/dt(central) <- -(cl / vc) * central - (q / vc) * central +
      (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
