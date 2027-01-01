Lin_2026_icodec_onwards3 <- function() {
  description <- paste(
    "PK/PD simulation model for once-weekly insulin icodec in insulin-naive",
    "adults with type 2 diabetes, re-estimated on ONWARDS 3 data (Lin 2026).",
    "One-compartment PK with first-order absorption drives an effect",
    "compartment (insulin action); prebreakfast self-measured blood glucose",
    "(SMBG) falls hyperbolically with insulin action from an intercept, and",
    "HbA1c is an indirect response whose input is driven by (SMBG + offset).",
    "Typical values are the published medians of the individual-specific",
    "parameters (no variances were reported). Sibling: Lin_2026_icodec_onwards1."
  )
  reference <- paste(
    "Lin P, Desouza C, Fu A, Kristensen NR, Sogaard SB, Liebl A. Modeling the",
    "Impact of Monthly Titration of Once-Weekly Insulin Icodec in Insulin-Naive",
    "Type 2 Diabetes: Analysis Based on ONWARDS 1 and 3. Diabetes Ther. 2026.",
    "doi:10.1007/s13300-026-01928-7 (Supplementary Table S1).",
    "Unit conversion 1 U icodec = 6 nmol from the 700 U/mL formulation",
    "(Philis-Tsimikas A et al. Drugs. 2025;85:1253-1268.",
    "doi:10.1007/s40265-025-02201-0) and its 4,200 nmol/mL strength (Eto T et",
    "al. J Diabetes Investig. 2025;16:476-484. doi:10.1111/jdi.14384)."
  )
  vignette <- "Lin_2026_icodec"
  units <- list(time = "h", dosing = "U", concentration = "nmol/L")

  paper_specific_parameters <- c("offset_fpg")

  compartmentData <- list(
    depot = list(analyte = "insulin icodec", units = "U", specimen = "administration site", verified = TRUE),
    central = list(analyte = "insulin icodec", units = "U", specimen = "plasma", verified = TRUE),
    effect = list(
      analyte = "insulin action (effect-site icodec)",
      units = "nmol/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    Hba1c = list(analyte = "glycated hemoglobin (HbA1c)", units = "%", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 271L,
    n_studies = 1L,
    trial = "ONWARDS 3 (NCT04795531), icodec arm",
    age_range = "26-78 years",
    age_mean = "57.5 years (SD 10.2)",
    weight_range = "43.5-151.4 kg",
    weight_mean = "85.5 kg (SD 20.1)",
    bmi_mean = "29.9 kg/m^2 (SD 5.2)",
    sex_female_pct = 38.0,
    race_ethnicity = c(White = 60.5, Asian = 27.7, Black = 3.0, Other = 3.6, NotReported = 5.2, HispanicLatino = 25.5),
    disease_state = paste(
      "Insulin-naive type 2 diabetes; baseline HbA1c 8.6% (SD 1.1, range",
      "6.8-11.6); diabetes duration 11.1 years (SD 6.6)."
    ),
    dose_range = paste(
      "Insulin icodec subcutaneously once weekly, started at 70 U/week and",
      "titrated weekly by +/- 20 U (or no change) to a prebreakfast SMBG",
      "target of 4.4-7.2 mmol/L (double-blind, double-dummy); 26-week treatment period used for estimation."
    ),
    regions = "Multinational",
    notes = paste(
      "Supplementary Table S2: participants of the ONWARDS 3 icodec arm for",
      "whom all individual-specific model parameters could be obtained.",
      "Individual PK parameters were estimated from ONWARDS 3 PK samples within",
      "the ONWARDS-programme population PK analysis."
    )
  )

  ini({
    # ---- PK (Supplementary Table S1, ONWARDS 3 medians) ----
    lka <- log(0.175); label("Absorption rate constant kA (1/h)") # Table S1 ONWARDS 3: kA = 0.175 1/h
    lcl <- log(0.0443); label("Apparent clearance CL/F (L/h)") # Table S1 ONWARDS 3: CL = 0.0443 L/h
    lvc <- log(9.42); label("Apparent volume of distribution V/F (L)") # Table S1 ONWARDS 3: V = 9.42 L

    # ---- SMBG sub-model (Table S1) ----
    lke0 <- log(0.0167); label("Insulin-action turnover rate constant p2 (1/h)") # Table S1 ONWARDS 3: p2 = 0.0167 1/h
    lrbase_fpg <- log(9.86); label("SMBG intercept INT, prebreakfast SMBG without insulin (mmol/L)") # Table S1 ONWARDS 3: INT = 9.86 mmol/L
    lslope_icodec <- log(0.0372); label("Initial slope SLOPE of SMBG on insulin action (mmol/L/(nmol/L))") # Table S1 ONWARDS 3: SLOPE = 0.0372 mmol/L/(nmol/L)
    lec50 <- log(1 / 0.00394); label("Insulin action at half the maximal SMBG reduction, 1/alpha (nmol/L)") # Table S1 ONWARDS 3: alpha = 0.00394 1/(nmol/L); ec50 = 1/alpha = 253.8 nmol/L

    # ---- HbA1c indirect response (Table S1) ----
    lkin_hba1c <- log(0.0891); label("HbA1c input rate kin per unit (SMBG + OFFSET) (%/(mmol/L)/week)") # Table S1 ONWARDS 3: kin = 0.0891 %/(mmol/L)/weeks
    lkout_hba1c <- log(0.181); label("HbA1c first-order loss rate constant kout (1/week)") # Table S1 ONWARDS 3: kout = 0.181 1/weeks
    offset_fpg <- 7.05; label("Glucose offset OFFSET added to SMBG in the HbA1c input (mmol/L)") # Table S1 ONWARDS 3: OFFSET = 7.05 mmol/L
  })
  model({
    # 1 U insulin icodec = 6 nmol (700 U/mL = 4,200 nmol/mL); see reference.
    nmol_per_unit <- 6

    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    ke0 <- exp(lke0)
    rbase_fpg <- exp(lrbase_fpg)
    slope_icodec <- exp(lslope_icodec)
    ec50 <- exp(lec50)

    # kin and kout are reported per week; model time is hours.
    kin_hba1c <- exp(lkin_hba1c) / 168
    kout_hba1c <- exp(lkout_hba1c) / 168

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- nmol_per_unit * central / vc

    # Effect compartment: insulin action in nmol/L with the single turnover
    # parameter p2.
    d/dt(effect) <- ke0 * (Cc - effect)

    # SMBG = INT - SLOPE * IA / (1 + alpha * IA), written with alpha = 1/ec50.
    fpg <- rbase_fpg - slope_icodec * effect / (1 + effect / ec50)

    # HbA1c turnover driven by SMBG; starts at its insulin-free steady state.
    Hba1c(0) <- kin_hba1c * (rbase_fpg + offset_fpg) / kout_hba1c
    d/dt(Hba1c) <- kin_hba1c * (fpg + offset_fpg) - kout_hba1c * Hba1c
  })
}
