Gueorguieva_2025_donanemab <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous donanemab in",
    "participants with early symptomatic Alzheimer's disease (phase 1b,",
    "TRAILBLAZER-ALZ, TRAILBLAZER-EXT and TRAILBLAZER-ALZ 2). Linear",
    "elimination from the central compartment; allometric baseline-weight",
    "scaling (reference 72 kg) with fixed exponents 0.8 on CL and Q and 1",
    "on V1 and V2; clearance rises linearly with the natural log of the",
    "time-varying antidrug-antibody titer. IIV on CL, V1 and V2;",
    "combined proportional and additive residual error.",
    sep = " "
  )
  reference <- paste(
    "Gueorguieva I, Chow K, Chua L, Shcherbinin S, Zimmer JA, Evans CD,",
    "Wang H, Nery ESM, Brooks DA, Sims JR. Donanemab exposure-response in",
    "early symptomatic Alzheimer's disease. Alzheimers Dement.",
    "2025;21(7):e70491. doi:10.1002/alz.70491.",
    sep = " "
  )
  vignette <- "Gueorguieva_2025_donanemab"

  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "donanemab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "donanemab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling normalised to 72 kg with exponents fixed at 0.8",
        "for CL and Q and 1 for V1 and V2 (Gueorguieva 2025 Supplementary",
        "Table 1 footnotes a-d; Methods 'Population PK model'). The",
        "abbreviation list of Supplementary Table 1 defines WT as weight at",
        "baseline.",
        sep = " "
      ),
      source_name = "WT"
    ),
    ADA_TITER = list(
      description = paste(
        "Time-varying antidrug-antibody titer as a reciprocal dilution",
        "(e.g. 10, 20, ..., 2560). Reciprocal-dilution zero-encoding:",
        "ADA-negative records carry ADA_TITER = 1 so that log(1) = 0 removes",
        "the titer effect. Values below 1 (including 0) are treated as 1 by",
        "the model, so a dataset that codes negatives as 0 also works.",
        sep = " "
      ),
      units = "(reciprocal dilution)",
      type = "continuous",
      negative_value = 1,
      reference_category = NULL,
      notes = paste(
        "CL = 0.0255 * (WT/72)^0.8 * (1 + 0.0487 * ln(titer(t)))",
        "(Supplementary Table 1 footnote e). The paper's typical participant",
        "for the 12.1-day terminal half-life has a maximum titer of 1:2560",
        "(Results 'Population pharmacokinetics'). The paper does not say",
        "how ADA-negative records were coded; the log-linear form requires",
        "a value whose log is 0, hence the encoding above.",
        sep = " "
      ),
      source_name = "titer"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2131L,
    n_studies = 4L,
    age_range = "54-88 years",
    age_mean = "74.0 years",
    weight_range = "31.8-157 kg",
    weight_mean = "73.8 kg",
    sex_female_pct = 55.0,
    race_ethnicity = c(
      White = 89.9,
      Black = 2.9,
      Asian = 6.3,
      `American Indian or Alaska Native` = 0.3,
      `Native Hawaiian or Other Pacific Islander` = 0.0,
      Other = 0.2,
      Unknown = 0.3,
      `Hispanic origin` = 6.87
    ),
    disease_state = paste(
      "Early symptomatic Alzheimer's disease (MCI due to AD or mild",
      "dementia; the phase 1b study also enrolled mild-to-moderate AD",
      "dementia) with amyloid pathology",
      sep = " "
    ),
    dose_range = paste(
      "IV: single 10, 20 or 40 mg/kg; 10 mg/kg Q2W for 24 weeks; 10 or",
      "20 mg/kg Q4W for 72 weeks (phase 1b); 700 mg Q4W for three doses",
      "then 1400 mg Q4W to 72 weeks, with dose stopping when amyloid",
      "cleared (TRAILBLAZER-ALZ, TRAILBLAZER-EXT, TRAILBLAZER-ALZ 2)",
      sep = " "
    ),
    regions = "Multinational (Japanese participants included; per-region breakdown not reported)",
    apoe4_carrier_pct = 66.4,
    crcl_mean = "70.0 mL/min (range 8.1-179.9)",
    notes = paste(
      "PK analysis column of Gueorguieva 2025 Table 1: phase 1b n = 46,",
      "TRAILBLAZER-ALZ n = 131, TRAILBLAZER-EXT Part B n = 54,",
      "TRAILBLAZER-ALZ 2 (placebo-controlled portion and safety addendum)",
      "n = 1900. Renal function: normal 16.3%, mild 47.9%, moderate 34.8%,",
      "severe impairment 0.9%. Hepatic: normal 95.1%, mild 4.5%, moderate",
      "0.3%. Eta shrinkage (final model): CL 15.1%, V1 36.7%, V2 17.9%",
      "(Supplementary Table 1). Below-LLOQ data were handled with the M3",
      "method.",
      sep = " "
    )
  )

  ini({
    # Structural parameters for a 72-kg participant with no titer effect
    # (Supplementary Table 1, final model).
    lcl <- log(0.0255); label("Clearance for a 72-kg participant without antidrug antibodies (L/h)") # Supplementary Table 1: CL = 0.0255 L/h (95% CI 0.0243, 0.0271)
    lvc <- log(3.36); label("Central volume of distribution V1 for a 72-kg participant (L)") # Supplementary Table 1: V1 = 3.36 L (95% CI 3.31, 3.40)
    lvp <- log(4.83); label("Peripheral volume of distribution V2 for a 72-kg participant (L)") # Supplementary Table 1: V2 = 4.83 L (95% CI 4.26, 5.73)
    lq <- log(0.0200); label("Intercompartmental clearance Q for a 72-kg participant (L/h)") # Supplementary Table 1: Q = 0.0200 L/h (95% CI 0.0163, 0.0248)

    # Allometric exponents, fixed (Methods 'Population PK model': 'a fixed
    # exponent of 0.8 for clearances and a fixed exponent of 1 for volumes').
    cov_wt_cl_q <- fixed(0.8); label("Allometric exponent on (WT/72) for CL and Q (unitless)") # Supplementary Table 1 footnotes a and d
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on (WT/72) for V1 and V2 (unitless)") # Supplementary Table 1 footnotes b and c

    cov_ada_titer_cl <- 0.0487; label("Fractional increase in CL per unit natural log of the ADA titer (unitless)") # Supplementary Table 1: 'Effect of titer' = 0.0487 (95% CI 0.0436, 0.0552); footnote e

    # IIV: CV% = 100 * sqrt(exp(OMEGA) - 1) (Supplementary Table 1 footnote
    # g), so omega^2 = log(1 + (CV/100)^2).
    etalcl ~ 0.060155 # Supplementary Table 1: BPV CL 24.9% -> log(1 + 0.249^2)
    etalvc ~ 0.034371 # Supplementary Table 1: BPV V1 18.7% -> log(1 + 0.187^2)
    etalvp ~ 0.632187 # Supplementary Table 1: BPV V2 93.9% -> log(1 + 0.939^2)

    propSd <- 0.444; label("Proportional residual error (fraction)") # Supplementary Table 1: Proportional 44.4% (95% CI 43.3, 45.4)
    addSd <- 0.0915; label("Additive residual error (ug/mL)") # Supplementary Table 1: Additive 91.5 ng/mL (95% CI 79.5, 106) = 0.0915 ug/mL
  })

  model({
    # Footnote e: ln(titer(t)); a titer below 1 is held at 1 so that ADA-negative
    # records coded 0 give no effect instead of log(0).
    ada_titer_use <- max(ADA_TITER, 1)
    ada_cl <- 1 + cov_ada_titer_cl * log(ada_titer_use)

    # Supplementary Table 1 footnotes a-e
    cl <- exp(lcl + etalcl) * (WT / 72)^cov_wt_cl_q * ada_cl
    vc <- exp(lvc + etalvc) * (WT / 72)^cov_wt_vc_vp
    vp <- exp(lvp + etalvp) * (WT / 72)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 72)^cov_wt_cl_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
