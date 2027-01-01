Gueorguieva_2026_donanemab <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous donanemab in",
    "participants with early symptomatic Alzheimer's disease (phase 1b,",
    "TRAILBLAZER-ALZ, TRAILBLAZER-EXT, TRAILBLAZER-ALZ 2 with its long-term",
    "extension and safety addendum, and TRAILBLAZER-ALZ 6). Linear",
    "elimination from the central compartment; allometric baseline-weight",
    "scaling (reference 72 kg) with fixed exponents 0.8 on CL and Q and 1",
    "on V1 and V2; clearance rises linearly with the natural log of the",
    "time-varying antidrug-antibody titer. IIV on CL, V1 and V2;",
    "combined proportional and additive residual error. Update of",
    "Gueorguieva_2025_donanemab with 3606 participants.",
    sep = " "
  )
  reference <- paste(
    "Gueorguieva I, Chow K, Chua L, Elhefnawy M, Shcherbinin S, Zimmer JA,",
    "Evans CD, Wang H, Nery ESM, Brooks DA, Sims JR. Donanemab",
    "exposure-response including",
    "TRAILBLAZER-ALZ 6 and long-term off-treatment data from TRAILBLAZER-ALZ 2.",
    "Alzheimers Dement. 2026;22(12):e72066. doi:10.1002/alz.72066.",
    sep = " "
  )
  vignette <- "Gueorguieva_2026_donanemab"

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
        "for CL and Q and 1 for V1 and V2 (Supplementary Table 1 footnotes",
        "b-e; Results 'exponent of 0.8 for clearance terms and exponent of 1",
        "for volume terms').",
        sep = " "
      ),
      source_name = "WT"
    ),
    ADA_TITER = list(
      description = paste(
        "Time-varying antidrug-antibody titer as a reciprocal dilution",
        "(e.g. 10, 20, ..., 20480). Reciprocal-dilution zero-encoding:",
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
        "CL = 0.028 * (WT/72)^0.8 * (1 + 0.0406 * ln(titer(t)))",
        "(Supplementary Table 1 footnote f). The paper's typical participant",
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
    n_subjects = 3606L,
    n_studies = 5L,
    age_range = "54-88 years",
    age_mean = "73.6 years",
    weight_range = "31.8-157 kg",
    weight_mean = "74.1 kg",
    sex_female_pct = 55.8,
    race_ethnicity = c(
      White = 91.0,
      Black = 3.3,
      Asian = 5.0,
      `American Indian or Alaska Native` = 0.2,
      Other = 0.5,
      `Hispanic origin` = 5.9
    ),
    disease_state = paste(
      "Early symptomatic Alzheimer's disease (MCI due to AD or mild",
      "dementia; the phase 1b study also enrolled mild-to-moderate AD",
      "dementia) with amyloid pathology",
      sep = " "
    ),
    dose_range = paste(
      "IV: single 10, 20 or 40 mg/kg; 10 mg/kg Q2W for 24 weeks; 10 or",
      "20 mg/kg Q4W for 72 weeks (phase 1b); standard regimen 700 mg Q4W",
      "for three doses then 1400 mg Q4W; modified titration 350, 700 and",
      "1050 mg Q4W then 1400 mg Q4W (TRAILBLAZER-ALZ 6); dosing switched to",
      "placebo when amyloid plaque met the treatment completion criteria",
      sep = " "
    ),
    regions = "Multinational (Japanese participants included; per-region breakdown not reported)",
    apoe4_carrier_pct = 66.9,
    crcl_mean = "72.5 mL/min (range 8.1-203.5)",
    notes = paste(
      "PK analysis column of Gueorguieva 2026 Table 1: phase 1b n = 46,",
      "TRAILBLAZER-ALZ n = 131, TRAILBLAZER-EXT Part B n = 54,",
      "TRAILBLAZER-ALZ 2 (placebo-controlled portion, long-term extension",
      "and safety addendum) n = 2533, TRAILBLAZER-ALZ 6 n = 842 (Results).",
      "Renal function: normal 18.5%, mild 47.7%, moderate 32.9%, severe",
      "impairment 0.8%. Hepatic: normal 94.7%, mild 4.7%, moderate 0.3%.",
      "Eta shrinkage (final model): CL 13.0%, V1 43.7%, V2 23.1%",
      "(Supplementary Table 1).",
      sep = " "
    )
  )

  ini({
    # Structural parameters for a 72-kg participant with no titer effect
    # (Supplementary Table 1, final model).
    lcl <- log(0.028); label("Clearance for a 72-kg participant without antidrug antibodies (L/h)") # Supplementary Table 1: Clearance = 0.028 L/hr (95% CI 0.0265, 0.0288)
    lvc <- log(3.46); label("Central volume of distribution V1 for a 72-kg participant (L)") # Supplementary Table 1: V1 = 3.46 L (95% CI 3.43, 3.50)
    lvp <- log(5.61); label("Peripheral volume of distribution V2 for a 72-kg participant (L)") # Supplementary Table 1: V2 = 5.61 L (95% CI 5.04, 6.18)
    lq <- log(0.0233); label("Intercompartmental clearance Q for a 72-kg participant (L/h)") # Supplementary Table 1: Q = 0.0233 L/hr (95% CI 0.0199, 0.0265)

    # Allometric exponents, fixed (Supplementary Table 1 footnotes b-e).
    cov_wt_cl_q <- fixed(0.8); label("Allometric exponent on (WT/72) for CL and Q (unitless)") # Supplementary Table 1 footnotes b and e
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on (WT/72) for V1 and V2 (unitless)") # Supplementary Table 1 footnotes c and d

    cov_ada_titer_cl <- 0.0406; label("Fractional increase in CL per unit natural log of the ADA titer (unitless)") # Supplementary Table 1: 'Effect of titer' = 0.0406 (95% CI 0.0366, 0.0445); footnote f

    # IIV: CV% = 100 * sqrt(exp(OMEGA) - 1) (Supplementary Table 1 footnote
    # g), so omega^2 = log(1 + (CV/100)^2).
    etalcl ~ 0.0923248 # Supplementary Table 1: BPV Clearance 31.1% -> log(1 + 0.311^2)
    etalvc ~ 0.0315384 # Supplementary Table 1: BPV V1 17.9% -> log(1 + 0.179^2)
    etalvp ~ 0.46459 # Supplementary Table 1: BPV V2 76.9% -> log(1 + 0.769^2)

    propSd <- 0.458; label("Proportional residual error (fraction)") # Supplementary Table 1: Proportional 45.8% (95% CI 44.7, 46.8)
    addSd <- 0.0769; label("Additive residual error (ug/mL)") # Supplementary Table 1: Additive 76.9 ng/mL (95% CI 70.5, 83.2) = 0.0769 ug/mL
  })

  model({
    # Footnote f: ln(titer(t)); a titer below 1 is held at 1 so that
    # ADA-negative records coded 0 give no effect instead of log(0).
    ada_titer_use <- max(ADA_TITER, 1)
    ada_cl <- 1 + cov_ada_titer_cl * log(ada_titer_use)

    # Supplementary Table 1 footnotes b-f
    cl <- exp(lcl + etalcl) * (WT / 72)^cov_wt_cl_q * ada_cl
    vc <- exp(lvc + etalvc) * (WT / 72)^cov_wt_vc_vp
    vp <- exp(lvp + etalvp) * (WT / 72)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 72)^cov_wt_cl_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Supplementary Figure 9A
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
