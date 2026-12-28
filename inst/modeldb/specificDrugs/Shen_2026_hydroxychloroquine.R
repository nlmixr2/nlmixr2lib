Shen_2026_hydroxychloroquine <- function() {
  description <- paste0(
    "One-compartment population PK model with first-order absorption for ",
    "oral hydroxychloroquine whole-blood concentrations in 580 Chinese ",
    "adults with systemic lupus erythematosus on long-term maintenance ",
    "therapy, fitted to 872 steady-state trough therapeutic drug monitoring ",
    "samples (Shen 2026). KA (0.77 1/h) and V/F (1220 L) are fixed to ",
    "literature values; CL/F scales with body weight (power, centred on ",
    "59.29 kg) and is 30.7% higher in men (exponential sex effect), with ",
    "exponential IIV on CL/F only and a proportional residual error."
  )
  reference <- paste(
    "Shen et al. Pharmacokinetic determinants of hydroxychloroquine",
    "whole-blood exposure in Chinese patients with systemic lupus",
    "erythematosus: a population modeling study based on real-world",
    "therapeutic drug monitoring. Front Pharmacol. 2026;17:1984722.",
    "doi:10.3389/fphar.2026.1984722. PMID 43121652."
  )
  vignette <- "Shen_2026_hydroxychloroquine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "hydroxychloroquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "hydroxychloroquine", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F centred on 59.290826 kg, the reference individual of Table 3 and the final-model equation in Results 'Final model'. Value contemporaneous with each TDM sample (Methods 'Data preparation'). Table 1: median 58 kg (IQR 52-65; range 26-107) across 872 observations.",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female)",
      notes = "The paper codes SEXN = 1 for male and 0 for female (Methods 'Covariate analysis'); the model uses SEXN = 1 - SEXF, so the reference individual (SEXN = 0) is a woman and exp(0.268169) = 1.307 is the male/female CL/F ratio. 536 of 580 patients (92.4%) were women (Table 1).",
      source_name = "SEXN"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on CL/F as an exponential effect on centred age after WT and SEXN (Table 2, Model 3: coefficient 0.002427, dOFV -1.588); not retained."
    ),
    EGFR = list(
      description = "Estimated glomerular filtration rate (MDRD equation)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Tested on CL/F with ALB as exponential effects on centred covariates (Table 2, Model 4: EGFR coefficient -0.000193, dOFV -0.704 jointly with ALB); not retained. Table 1 median 134.35 (range 4.4-293.4)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Tested on CL/F (Table 2, Model 4: coefficient 0.002699); not retained. Table 1 median 38.3 g/L (range 16.3-83.4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 580L,
    n_studies = 1L,
    n_observations = 872L,
    age_range = "16-70 years (median 33, IQR 30-38; observation level)",
    weight_range = "26-107 kg (median 58, IQR 52-65; observation level)",
    sex_female_pct = 92.4,
    race_ethnicity = "Chinese (single centre, Nanjing)",
    disease_state = "Systemic lupus erythematosus (1997 ACR revised criteria) on continuous hydroxychloroquine for more than 3 months under a stable maintenance regimen. 48 of 580 patients (8.3%) had eGFR < 60 and 25 (4.3%) eGFR < 30 mL/min/1.73 m^2 at their first included occasion.",
    dose_range = "100-400 mg/day orally: 100 mg/day (0.5% of observations), 200 mg/day (19.2%), 300 mg/day (4.1%), 400 mg/day (76.3%); once daily (15.8%), twice daily (80.0%) or three times daily (4.1%).",
    regions = "China (Department of Rheumatology and Immunology, Nanjing Drum Tower Hospital, October 2023 - October 2025)",
    assay = "Whole-blood HPLC with fluorescence detection",
    notes = "Retrospective real-world TDM study; every sample is a pre-dose trough assumed at steady state, modelled in NONMEM (FOCEI) as an SS = 1 dose with the observation at the nominal time since last dose (8, 12 or 24 h for tid, bid and qd). Demographics from Table 1."
  )

  ini({
    lcl <- log(23.862); label("Apparent clearance CL/F for a 59.29-kg woman (L/h)") # Table 3 THETA1 = 23.862 L/h (RSE 2.50%)
    lka <- fixed(log(0.77)); label("First-order absorption rate constant (1/h)") # Table 3 THETA2 = 0.77 1/h, fixed to a literature value
    lvc <- fixed(log(1220)); label("Apparent volume of distribution V/F (L)") # Table 3 THETA3 = 1220 L, fixed to a literature value
    cov_wt_cl <- 0.247429; label("Power exponent of body weight on CL/F (unitless)") # Table 3 THETA4 = 0.247429 (RSE 46.95%)
    cov_male_cl <- 0.268169; label("Exponential coefficient of male sex on CL/F (unitless)") # Table 3 THETA5 = 0.268169 (RSE 29.27%)

    etalcl ~ 0.241728 # Table 3 OMEGA11 'IIV on CL/F variance' = 0.241728

    propSd <- 0.31931; label("Proportional residual error (fraction)") # Table 3 SIGMA11 = 0.101962 (variance); SD = sqrt(0.101962) = 0.31931
  })
  model({
    # Final covariate model (Results 'Final model'):
    # CL/F = 23.862 * (WT/59.290826)^0.247429 * EXP(0.268169 * SEXN), SEXN = 1 for men
    cl <- exp(lcl + etalcl) * (WT / 59.290826)^cov_wt_cl * exp(cov_male_cl * (1 - SEXF))
    ka <- exp(lka)
    vc <- exp(lvc)

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # Dose in mg and volume in L give mg/L; x 1000 converts to ng/mL (whole blood)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
