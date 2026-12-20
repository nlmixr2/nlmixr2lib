Ding_2024_adalimumab <- function() {
  description <- "One-compartment population PK model for subcutaneous adalimumab with first-order absorption and linear elimination in Chinese adults with ankylosing spondylitis (Ding 2024). Apparent (CL/F, V/F) parameterisation with theory-based fat-free mass (FFM) allometric scaling (exponents 0.75 on CL/F and 1 on V/F, reference FFM 56.1 kg) and a continuous power effect of time-varying anti-drug antibody signal-to-negative-control ratio (ADA-S/N, reference 30, exponent 0.292) on CL/F measured by an ultra-sensitive, drug-tolerant immunomagnetic-separation ECL immunoassay. Exponential inter-individual variability on CL/F and additive residual error. The fixed subcutaneous absorption rate constant (ka) was not printed in Ding 2024 and is taken from its cited structural reference (Zeng 2022, ankylosing spondylitis patients: 0.0298 1/h = 0.7152 1/day)."
  reference <- paste(
    "Ding X, Xue L, Wang M, Zhu S, Zhu K, Jiang S, Wu J, Miao L.",
    "Dynamics and implications of anti-drug antibodies against adalimumab",
    "using ultra-sensitive and highly drug-tolerant assays.",
    "Front Immunol. 2024;15:1429544.",
    "doi:10.3389/fimmu.2024.1429544.",
    "Fixed ka sourced from cited ref 14:",
    "Zeng X, Zhang J, Yu J, Wu X, Chen Y, Wu J, Yang X, Wang J, Cao G.",
    "Adv Clin Exp Med. 2022;31(5):499-509.",
    "doi:10.17219/acem/145947.",
    sep = " "
  )
  vignette <- "Ding_2024_adalimumab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    FFM = list(
      description        = "Fat-free mass",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Theory-based allometric size metric scaled to standard adult male FFM of 56.1 kg with exponents 0.75 on CL/F and 1 on V/F (Ding 2024 Supplementary Table S4). Methods cite normal fat mass (NFM) per Xue et al. 2017 (ref 15; Holford NFM framework using Janmahasatian 2005 FFM), which reduces to FFM (Ffat = 0) in the final Table S4 equations.",
      source_name        = "FFM"
    ),
    ADA_SIGNAL_TO_NOISE = list(
      description        = "Anti-drug antibody immunoassay signal-to-negative-control ratio (ADA-S/N)",
      units              = "(ratio)",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-varying ratio of sample ECL signal to pooled drug-naive negative-control plasma signal after immunomagnetic ADA enrichment (sensitivity 0.4 ng/mL, drug tolerance 100 ug/mL). Strictly positive and measured in every sample: ~1 in ADA-negative samples (screening cut point factor S/N = 1.05), reaching >1000 in strongly positive samples. Uncalibrated and assay-specific (never pool across assays); enters CL/F as (ADA_SIGNAL_TO_NOISE / 30)^0.292 (Ding 2024 Supplementary Table S4). Use LOCF or linear interpolation on longitudinal records.",
      source_name        = "ADA"
    )
  )

  compartmentData <- list(
    depot   = list(analyte = "adalimumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "adalimumab", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 49L, # Ding 2024 Methods & Supp Table S2: 49 ankylosing spondylitis patients in longitudinal PK cohort
    n_observations = 201L, # Ding 2024 Results: 201 longitudinal plasma samples collected at baseline and pre-dose troughs
    n_studies      = 1L, # Single-center prospective observational cohort (Sep 2021 - May 2023)
    age_range      = "median 37 years (IQR 30-44)", # Ding 2024 Supp Table S2
    age_median     = "37 years", # Ding 2024 Supp Table S2
    weight_range   = "median 70 kg (IQR 60-75)", # Ding 2024 Supp Table S2
    weight_median  = "70 kg", # Ding 2024 Supp Table S2
    height_range   = "median 170 cm (IQR 165-172)", # Ding 2024 Supp Table S2
    height_median  = "170 cm", # Ding 2024 Supp Table S2
    sex_female_pct = 24.5, # Ding 2024 Supp Table S2: 37/49 (75.5%) male, 12/49 (24.5%) female
    race_ethnicity = "Chinese (single-center cohort, Suzhou, China)",
    disease_state  = "Ankylosing spondylitis (initiating or continuing adalimumab; biologically naive or prior biologic >= 6 months; no concomitant immunomodulatory drugs)",
    dose_range     = "40 mg SC every 2 weeks (real-life clinical setting; plasma samples collected at baseline and prior to each subsequent injection)",
    regions        = "China (Department of Rheumatology, First Affiliated Hospital of Soochow University, Suzhou)",
    notes          = "Baseline demographics are Ding 2024 Supplementary Table S2. Plasma adalimumab concentrations were quantified by validated sandwich ELISA (LLOQ 62.5 ng/mL = 0.0625 mg/L; Supplementary Table S3); ADA-S/N was measured by immunomagnetic separation + MSD-ECL (SCPF 1.05; 44/49 = 90% developed persistent ADA within 24 weeks). A separate retrospective cross-sectional TDM cohort of 12 patients (8 Crohn's disease, 4 ankylosing spondylitis; Supplementary Table S5) was analyzed for ADA vs disease relapse and was not used in popPK estimation."
  )

  ini({
    # Structural parameters (reference subject: FFM = 56.1 kg, ADA-S/N = 30)
    # Ding 2024 Methods fixes KA due to sparse pre-dose sampling based on ref 14
    # (Zeng 2022) without printing the value; Zeng 2022 Table 3 theta_KApop =
    # 0.0298 1/h for AS patients (Eq. 7 TYPE = 1), converted inline to 1/day.
    lka <- fixed(log(0.0298 * 24)); label("First-order SC absorption rate constant ka, taken from Zeng 2022 AS patients (1/day)")  # Cited ref 14 (Zeng 2022 Table 3 & Eq. 7): 0.0298 1/h * 24 h/day = 0.7152 1/day
    lcl <- log(0.862);              label("Apparent clearance CL/F at FFM 56.1 kg and ADA-S/N 30 (L/day)")                      # Ding 2024 Supp Table S4: CL/F = 0.862 L/d (RSE 10%; bootstrap 0.874, 95% CI 0.703-1.04)
    lvc <- log(14.5);               label("Apparent central volume of distribution V/F at FFM 56.1 kg (L)")                     # Ding 2024 Supp Table S4: V/F = 14.5 L (RSE 6.8%; bootstrap 14.4, 95% CI 12.5-16.4)

    # Allometric and covariate exponents
    e_ffm_cl                 <- fixed(0.75); label("Allometric exponent of FFM on CL/F (unitless)")                   # Ding 2024 Supp Table S4 equation: (FFM/56.1)^0.75
    e_ffm_vc                 <- fixed(1);    label("Allometric exponent of FFM on V/F (unitless)")                    # Ding 2024 Supp Table S4 equation: FFM/56.1
    e_ada_signal_to_noise_cl <- 0.292;       label("Power exponent of ADA signal-to-noise ratio on CL/F (unitless)")  # Ding 2024 Supp Table S4: ADA for CL/F = 0.292 (RSE 16.4%; bootstrap 0.296, 95% CI 0.187-0.376)

    # Inter-individual variability (exponential model; IIV retained on CL/F only)
    etalcl ~ 0.118064  # Ding 2024 Supp Table S4 'IIV_CL/F' = 0.354 (RSE 13.6%), Results text '35.4%'; log-normal variance log(0.354^2 + 1) = 0.118064

    # Residual unexplained variability (additive error only retained in final model)
    addSd <- 0.410; label("Additive residual error (mg/L)")  # Ding 2024 Supp Table S4: Additive error = 0.410 mg/L (RSE 21%; bootstrap 0.392, 95% CI 0.140-0.548)
  })

  model({
    # Individual PK parameters (Ding 2024 Supp Table S4 equations)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (FFM / 56.1)^e_ffm_cl * (ADA_SIGNAL_TO_NOISE / 30)^e_ada_signal_to_noise_cl
    vc <- exp(lvc) * (FFM / 56.1)^e_ffm_vc

    # Elimination micro-constant
    kel <- cl / vc

    # One-compartment SC absorption and linear elimination (NONMEM ADVAN2 TRANS2)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Plasma adalimumab concentration: dose (mg) / V/F (L) = mg/L (= ug/mL)
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
