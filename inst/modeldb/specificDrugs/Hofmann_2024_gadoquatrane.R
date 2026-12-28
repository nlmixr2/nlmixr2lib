Hofmann_2024_gadoquatrane <- function() {
  description <- paste(
    "Three-compartment population pharmacokinetic model with linear",
    "elimination for the tetrameric macrocyclic gadolinium-based MRI",
    "contrast agent gadoquatrane in healthy adults (Hofmann 2024), fitted in",
    "NONMEM 7.4 (FOCE-I) to 1355 gadolinium plasma concentrations from 98",
    "participants pooled from three phase 1 studies (the first-in-human",
    "dose-escalation study in mostly White men and women, a study in",
    "Japanese men, and a sparsely sampled dose-response study). Doses and",
    "concentrations are expressed as gadolinium (4 Gd per gadoquatrane",
    "molecule). All clearances (CL, Q2, Q3) scale with body weight to the",
    "fixed power 0.75 and all volumes (V1, V2, V3) to the fixed power 1,",
    "normalised to the 69 kg median; estimated glomerular filtration rate",
    "is the only retained covariate, a linear 0.471% change in CL per",
    "mL/min/1.73 m^2 from the 110 mL/min/1.73 m^2 median. Log-normal IIV on",
    "CL, V1 and V2; proportional residual error. Companion file",
    "Hofmann_2024_gadoquatrane_QTcF.R carries the paper's concentration-QTc",
    "analysis.",
    sep = " "
  )
  reference <- paste(
    "Hofmann BM, Riecke K, Klein S, Berse M, Rottmann A, Sutter G,",
    "Ebert W.",
    "Pharmacokinetics, Safety, and Tolerability of the Novel Tetrameric,",
    "High-Relaxivity, Macrocyclic Gadolinium-Based Contrast Agent",
    "Gadoquatrane in Healthy Adults.",
    "Invest Radiol. 2024;59(2):140-149. doi:10.1097/RLI.0000000000001043.",
    "Population PK estimates from Supplemental Digital Content Chapter 5,",
    "Table S5-1 (http://links.lww.com/RLI/A877).",
    sep = " "
  )
  vignette <- "Hofmann_2024_gadoquatrane"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  compartmentData <- list(
    central = list(analyte = "gadoquatrane (as gadolinium)", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "gadoquatrane (as gadolinium)", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "gadoquatrane (as gadolinium)", units = "umol", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of every clearance (exponent 0.75) and every volume (exponent 1), both fixed at the 'commonly accepted scaling coefficients' (Hofmann 2024 Results, Population Pharmacokinetic Evaluation). Reference weight 69 kg, the median of the analysis population (Table S5-1 footnote).",
      source_name = "BW"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate, BSA-normalised.",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear centred effect on CL: CL multiplied by (1 + 0.00471 * (CRCL - 110)), from Table S5-1 'eGFR on CL = 0.471 %, percent change in CL per one eGFR unit from the median eGFR of 110 mL/min/1.73 m2'. The estimating equation (MDRD, CKD-EPI, ...) is not stated in the paper or supplement. All participants were healthy volunteers, so renal impairment was not represented.",
      source_name = "eGFR"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age; tested in the covariate search and not retained.",
      units = "years",
      type = "continuous",
      notes = "Hofmann 2024 Results: 'None of the other tested covariates was significant -- neither age nor sex or racial subgroup'; Supplement Chapter 5 lists age among the pre-selected covariates."
    ),
    SEXF = list(
      description = "Sex (1 = female); tested and not retained.",
      units = "(binary)",
      type = "binary",
      notes = "Not significant (Hofmann 2024 Results, Population Pharmacokinetic Evaluation)."
    ),
    RACE_ASIAN = list(
      description = "Asian racial subgroup; tested and not retained.",
      units = "(binary)",
      type = "binary",
      notes = "Racial subgroup (Caucasian, Asian, African American) tested and not significant (Supplement Chapter 5; Results)."
    ),
    RACE_BLACK = list(
      description = "African American racial subgroup; tested and not retained.",
      units = "(binary)",
      type = "binary",
      notes = "Racial subgroup (Caucasian, Asian, African American) tested and not significant (Supplement Chapter 5; Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 98L,
    n_studies = 3L,
    n_observations = 1355L,
    age_range = "adults; study means 26-40 years (first-in-human 34 +/- 5.8, Japanese 26 +/- 5.8, dose-response 40 +/- 9.1 years; Supplement Chapter 4)",
    weight_range = "median 69 kg; study means 62-74 kg (first-in-human 70 +/- 9.6, Japanese 62 +/- 9.1, dose-response 74 +/- 10.3 kg)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Mostly White (first-in-human 94% White, dose-response 95% White) plus 18 Japanese men; per-group counts for the pooled analysis not reported",
    disease_state = "Healthy volunteers",
    dose_range = "Single IV doses of 0.01-0.2 mmol Gd/kg body weight, as 5-minute infusions (0.025, 0.05, 0.1 mmol Gd/kg) or bolus injections at 1-2 mL/s (0.01, 0.03, 0.06, 0.1, 0.2 mmol Gd/kg)",
    renal_function = "Median eGFR 110 mL/min/1.73 m^2 (Table S5-1 footnote); range not reported",
    regions = "Germany (Berlin) and Japan (Fukuoka)",
    notes = "Pooled from the first-in-human study (36 dosed participants, dense sampling to 72 h), a study in 18 healthy Japanese men (dense sampling) and a 4 x 4 cross-over dose-response study in 43 mostly White men and women (sparse sampling); Hofmann 2024 Methods and Supplement Chapters 4-5. Sex split of the pooled population is not reported (first-in-human 50% men, dose-response 51% men, Japanese study all men)."
  )

  ini({
    # Hofmann 2024 Supplement Table S5-1, final population PK model,
    # typical values for a 69 kg participant with eGFR 110 mL/min/1.73 m^2.
    lcl <- log(7.42)
    label("Clearance CL at 69 kg (L/h)") # Table S5-1 'CL 7.42 L/h' (RSE 1.4%)
    lvc <- log(7.46)
    label("Central volume of distribution V1 at 69 kg (L)") # Table S5-1 'V1 7.46 L' (RSE 5.1%)
    lq <- log(8.35)
    label("Intercompartmental clearance Q2 (central-peripheral1) at 69 kg (L/h)") # Table S5-1 'Q2 8.35 L/h' (RSE 9.5%)
    lvp <- log(7.50)
    label("First peripheral volume V2 at 69 kg (L)") # Table S5-1 'V2 7.50 L' (RSE 4.4%)
    lq2 <- log(0.0474)
    label("Intercompartmental clearance Q3 (central-peripheral2) at 69 kg (L/h)") # Table S5-1 'Q3 0.0474 L/h' (RSE 7.3%)
    lvp2 <- log(1.31)
    label("Second peripheral volume V3 at 69 kg (L)") # Table S5-1 'V3 1.31 L' (RSE 7.1%)

    # Allometric exponents fixed at the 'commonly accepted scaling
    # coefficients of 0.75 and 1' (Hofmann 2024 Results, Population
    # Pharmacokinetic Evaluation); not listed among the estimates.
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric exponent of body weight on CL, Q2 and Q3 (unitless)") # Results 'scaling coefficients of 0.75 and 1'
    cov_wt_vc_vp <- fixed(1)
    label("Allometric exponent of body weight on V1, V2 and V3 (unitless)") # Results 'scaling coefficients of 0.75 and 1'

    # Table S5-1 'eGFR on CL 0.471 %': percent change in CL per one eGFR
    # unit from the median eGFR of 110 mL/min/1.73 m2 -> 0.00471 per unit.
    cov_crcl_cl <- 0.00471
    label("Linear fractional change in CL per mL/min/1.73 m^2 of eGFR, centred at 110 (1/(mL/min/1.73 m^2))") # Table S5-1 'eGFR on CL 0.471 %' (RSE 20.7%)

    # IIV variances from the Table S5-1 omega^2 column. The adjacent CV
    # column is permuted relative to it (17.9% belongs to 0.0317, 11.5% to
    # 0.0131); the omega^2 column is used, see the vignette.
    etalcl ~ 0.0131 # Table S5-1 'CL (omega2) 0.0131' (RSE 15.5%)
    etalvc ~ 0.0317 # Table S5-1 'V1 (omega2) 0.0317' (RSE 19.5%)
    etalvp ~ 0.0110 # Table S5-1 'V2 (omega2) 0.0110' (RSE 35.8%)

    propSd <- 0.18166
    label("Proportional residual error (fraction)") # Table S5-1 'prop_1 (sigma2) 0.0330' -> sqrt(0.0330)
  })

  model({
    wt_ref <- 69
    crcl_ref <- 110

    cl <- exp(lcl + etalcl) * (WT / wt_ref)^cov_wt_cl_q * (1 + cov_crcl_cl * (CRCL - crcl_ref))
    vc <- exp(lvc + etalvc) * (WT / wt_ref)^cov_wt_vc_vp
    q <- exp(lq) * (WT / wt_ref)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / wt_ref)^cov_wt_vc_vp
    q2 <- exp(lq2) * (WT / wt_ref)^cov_wt_cl_q
    vp2 <- exp(lvp2) * (WT / wt_ref)^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Dose in umol Gd, volumes in L -> Cc in umol Gd/L
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
