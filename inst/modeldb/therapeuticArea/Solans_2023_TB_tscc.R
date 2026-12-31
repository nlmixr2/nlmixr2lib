Solans_2023_TB_tscc <- function() {
  description <- "Parametric Weibull time-to-event model for the time to stable sputum culture conversion (two consecutive culture-negative MGIT samples with no positive culture afterwards) in adults with pulmonary multidrug-resistant or extensively drug-resistant tuberculosis treated for 26 weeks with bedaquiline + pretomanid + high-dose linezolid (BPaL) in the Nix-TB trial. Baseline MGIT time to positivity, centred at the cohort median of 16.38 days, acts linearly on the Weibull hazard rate and on the shape. No drug-exposure term (no trough, daily exposure or cumulative AUC was significant), no IIV."
  reference <- paste(
    "Solans BP, Imperial MZ, Olugbosi M, Savic RM. Analysis of Dynamic",
    "Efficacy Endpoints of the Nix-TB Trial. Clin Infect Dis.",
    "2023;76(11):1903-1910. doi:10.1093/cid/ciad051.",
    "Estimates from Table 2; hazard and covariate equations from the",
    "Supplementary Material 'Model Equations'.",
    sep = " "
  )
  vignette <- "Solans_2023_TB_nixtb"
  units <- list(
    time = "day",
    dosing = "(none; no drug-exposure term in the model)",
    concentration = "(none; output is the probability of remaining culture-positive, sur)"
  )
  paper_specific_parameters <- c("lgam_haz")

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of stable sputum culture conversion",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )
  covariateData <- list(
    TTP_MGIT_BASE = list(
      description = "Baseline MGIT time to positivity (baseline disease burden)",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "Centred at 16.38 days, the population median baseline TTP printed in the Supplementary Material ('16.38 represents the population median baseline TTP value'; Results round it to 16 days). Higher values mean a lower bacterial burden. Only participants with a positive baseline culture (93 of 109) were analysed, so the value lies below the 42-day culture limit.",
      source_name = "Baseline_i (baseline TTP)"
    )
  )
  population <- list(
    species = "human",
    n_subjects = 93L,
    n_studies = 1L,
    age_range = "17-60 years (median 35)",
    weight_range = "29-112 kg (median 55); BMI 12.4-41.1 kg/m^2 (median 19.7)",
    sex_female_pct = 49,
    race_ethnicity = NULL,
    disease_state = "Smear-positive pulmonary tuberculosis with a positive baseline culture: extensively drug-resistant (67%) or multidrug-resistant (33%, treatment-intolerant or non-responsive). HIV-positive 47%; cavities on chest X-ray in 85% (unilateral 43%, bilateral 42%).",
    dose_range = "Bedaquiline 400 mg once daily for 2 weeks then 200 mg three times weekly for 24 weeks, pretomanid 200 mg daily and linezolid 1200 mg daily for 26 weeks (linezolid reduced or interrupted for adverse events at the investigators' discretion). No exposure term in the model.",
    regions = "South Africa (Nix-TB, NCT02333799)",
    notes = "Solans 2023 Results 'Patient Population' and Table 1: 93 of the 109 Nix-TB participants (85%) had a positive baseline culture and were analysed. Karnofsky score 100 (6%), 90 (42%), 80 (30%), 70 (19%), 60 (2%)."
  )
  ini({
    # Table 2, 'Time-to-culture-negative-status model'. Time in days.
    llam_haz <- log(0.031); label("Weibull hazard rate BASEH at the median baseline TTP of 16.38 days (1/day)") # Table 2 'Base .031 (5.04) [.029-.035]'
    lgam_haz <- log(1.61); label("Weibull shape beta at the median baseline TTP (unitless)") # Table 2 'Shape 1.61 (7.18) [1.48-1.90]'
    # PsN stepwise-covariate linear form P * (1 + theta * (x - 16.38)); see
    # the vignette for the printed '(1 + theta) x (Baseline - 16.38)'.
    cov_ttp_lam_haz <- 0.0095; label("Baseline TTP effect on the Weibull hazard rate; fractional change per day of baseline TTP from 16.38 days (1/day)") # Table 2 'Baseline TTP effect on base .0095 (24.89) [.0012-.019]'
    cov_ttp_gam_haz <- -0.018; label("Baseline TTP effect on the Weibull shape; fractional change per day of baseline TTP from 16.38 days (1/day)") # Table 2 'Baseline TTP effect on shape -.018 (26.13) [-.019-.004]'
  })
  model({
    # Supplementary 'Model Equations': baseline TTP modifies both Weibull
    # parameters, centred at the population median 16.38 days.
    lam_haz <- exp(llam_haz) * (1 + cov_ttp_lam_haz * (TTP_MGIT_BASE - 16.38))
    gam_haz <- exp(lgam_haz) * (1 + cov_ttp_gam_haz * (TTP_MGIT_BASE - 16.38))

    # Supplementary 'Model Equations': h(t) = BASEH * beta * (BASEH * t)^(beta - 1).
    # The 1e-6 offset keeps the term finite at t = 0 when beta < 1, which
    # happens for a baseline TTP above about 37.4 days.
    del <- 1e-6
    hazard <- lam_haz * gam_haz * (lam_haz * t + del)^(gam_haz - 1)
    d/dt(cumhaz) <- hazard
    # Probability of not yet having reached stable culture conversion.
    sur <- exp(-cumhaz)
  })
}
