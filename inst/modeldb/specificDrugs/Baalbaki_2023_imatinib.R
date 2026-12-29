Baalbaki_2023_imatinib <- function() {
  description <- "One-compartment population PK model with first-order absorption for oral imatinib in adults hospitalised with COVID-19 (CounterCOVID, N = 168) pooled with a historical CML/GIST cohort (N = 105) (Baalbaki 2023). The ODE carries the unbound-referenced amount with linear elimination of unbound drug; total concentration (Cc) is derived algebraically from unbound concentration (Cu) through saturable binding to alpha-1-acid glycoprotein (AAG). Body weight, age and albumin act on unbound apparent clearance as power functions, the clearance random effect is Box-Cox transformed, and administration through a nasogastric tube lowers relative bioavailability."
  reference <- paste(
    "Baalbaki N, Duijvelaar E, Said MM, Schippers J, Bet PM, Twisk J, Mathot RAA,",
    "Aman J, Bogaard HJ, Bartelink IH. Pharmacokinetics and pharmacodynamics of",
    "imatinib for optimal drug repurposing from cancer to COVID-19. Eur J Pharm Sci.",
    "2023;184:106418. doi:10.1016/j.ejps.2023.106418.",
    "Model structure, covariate parameterisation, reference values and residual",
    "error form from the predecessor analysis: Bartelink IH, Bet PM, Widmer N, et al.",
    "Elevated acute phase proteins affect pharmacokinetics in COVID-19 trials:",
    "Lessons from the CounterCOVID-imatinib study. CPT Pharmacometrics Syst",
    "Pharmacol. 2021;10(12):1497-1511. doi:10.1002/psp4.12718 (Supplements S2 and S3,",
    "NONMEM control streams; Supplement S1 and Table S2).",
    sep = " "
  )
  vignette <- "Baalbaki_2023_imatinib"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    depot = list(analyte = "imatinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(
      analyte = "imatinib",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Unbound-referenced amount: central / vc is the UNBOUND concentration because vc is the unbound apparent volume Vd/Fu. Total concentration is derived algebraically through AAG binding."
    )
  )

  covariateData <- list(
    AAG = list(
      description = "Plasma alpha-1-acid glycoprotein concentration; the saturable binding protein for imatinib",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TIME-VARYING and structural: AAG enters the binding equation that converts unbound to",
        "total concentration (Baalbaki 2023 Table 2 footnote; Bartelink 2021 Supplement S2 $ERROR",
        "CTOT), not a covariate power term, so it has no reference value. Measured by ELISA.",
        "Baalbaki 2023 Table 1: median 1.88 g/L (IQR 1.62-2.18) in the 168 COVID-19 patients;",
        "Bartelink 2021 Table 1: median 0.80-0.84 g/L in CML/GIST. The source column is AAGI",
        "(imputed AAG).",
        sep = " "
      ),
      source_name = "AAGI"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on unbound apparent clearance, normalised to 75 kg (MEANBW = 75 in the",
        "predecessor control stream, Bartelink 2021 Supplement S3). Baalbaki 2023 Table 1 median",
        "84.0 kg (IQR 75.0-95.3) in COVID-19 patients.",
        sep = " "
      ),
      source_name = "BW2"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on unbound apparent clearance, normalised to 50 years (MEANAG = 50 in",
        "Bartelink 2021 Supplement S3). Baalbaki 2023 Table 1 median 65 years (IQR 57-73).",
        sep = " "
      ),
      source_name = "AGE"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on unbound apparent clearance, normalised to 34 g/L (MEANALB = 34 in",
        "Bartelink 2021 Supplement S3). Baalbaki 2023 Table 1 median 34.0 g/L (IQR 30.0-38.0).",
        sep = " "
      ),
      source_name = "ALBI"
    ),
    ROUTE_NGT = list(
      description = "1 = dose given through a nasogastric tube (tablet dissolved in water during mechanical ventilation), 0 = oral tablet",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral tablet; relative bioavailability 1)",
      notes = paste(
        "Per-dose-record covariate: set it on each dose record. Baalbaki 2023 Methods (PK-estimation):",
        "during mechanical ventilation in the ICU, tablets were dissolved in water and given through a",
        "nasogastric tube, and the duration of nasogastric tube feeding was included in the analysis.",
        "33 of 168 COVID-19 patients (20%) received the drug through a nasogastric tube at some time",
        "(Table 1). The paper's figure label is SONDEANY.",
        sep = " "
      ),
      source_name = "SONDE"
    )
  )

  covariatesDataExcluded <- list(
    ICU_ADMISSION = list(
      description = "Admission to the intensive care unit within the 28-day study period",
      units = "(binary)",
      type = "binary",
      notes = "Retained on clearance in the predecessor model (Bartelink 2021) but no longer significant once the nasogastric-tube effect on bioavailability was included (dOFV -6.265; Baalbaki 2023 Results, PK-parameters)."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      notes = "Retained on clearance in the predecessor model (Bartelink 2021) but not significant in the final Baalbaki 2023 model (dOFV -0.28; Results, PK-parameters)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 273L,
    n_studies = 2L,
    n_observations = "COVID-19: 648 total and 48 unbound imatinib concentrations from 168 patients; CML/GIST: 475 total and 150 unbound concentrations from 105 patients (Baalbaki 2023 Abstract and Results; Bartelink 2021 Methods)",
    age_range = "COVID-19 median 65 years (IQR 57-73); CML/GIST median 60.3 years (Bartelink 2021)",
    weight_range = "COVID-19 median 84.0 kg (IQR 75.0-95.3); CML/GIST median 71.0 kg (Bartelink 2021)",
    sex_female_pct = 23.2,
    race_ethnicity = "Not reported (Dutch multicentre trial and Dutch/Swiss historical oncology cohorts).",
    disease_state = paste(
      "Adults hospitalised with confirmed SARS-CoV-2 infection and SpO2 < 94% or PaO2 < 9 kPa",
      "(CounterCOVID, imatinib arm), pooled with outpatients with chronic myeloid leukaemia or",
      "gastrointestinal stromal tumour at steady state. 33 COVID-19 patients (20%) were admitted to",
      "the ICU and 16 (10%) needed invasive ventilation.",
      sep = " "
    ),
    dose_range = "COVID-19: 800 mg oral loading dose on day 0, then 400 mg once daily on days 1-9. CML/GIST: 100-800 mg once daily at steady state.",
    regions = "Netherlands (CounterCOVID); Switzerland and Netherlands (historical CML/GIST datasets)",
    notes = paste(
      "Baseline characteristics of the COVID-19 cohort are in Baalbaki 2023 Table 1; those of the",
      "CML/GIST cohort are in Bartelink 2021 Table 1. sex_female_pct = 23.2 is for the COVID-19",
      "cohort (129 of 168 male). AAG median 1.88 g/L in COVID-19 vs 0.80 g/L in CML/GIST.",
      sep = " "
    )
  )

  ini({
    # Final estimates of Baalbaki 2023 Table 2 ('Final AAG-PK model'). The
    # analysis estimated all population parameters on an exponential scale and
    # reports exp(theta) (Baalbaki 2023 Methods PK-estimation; Bartelink 2021
    # Supplement S1 Eq 2), so every printed value is a natural-scale number.
    lka <- log(0.682); label("First-order absorption rate constant ka (1/h)") # Baalbaki 2023 Table 2 'KA (L/h)' = 0.682 (RSE 1.7%); unit printed as L/h, read as 1/h
    lcl <- log(307.4); label("Apparent clearance of unbound imatinib CL/Fu (L/h)") # Baalbaki 2023 Table 2 'CL/Fu (L/h)' = 307.4 (RSE 0.3%)
    lvc <- log(7785.3); label("Apparent volume of distribution of unbound imatinib Vd/Fu (L)") # Baalbaki 2023 Table 2 'Vd/Fu (L)' = 7785.3 (RSE 0.3%)
    lkd <- log(290); label("Imatinib-AAG dissociation constant Kd (ug/L)") # Baalbaki 2023 Table 2 'KD (ug/L)' = 290 (RSE 1%)

    # Covariate effects on CL/Fu: exp(theta) printed, so the power exponent
    # on (covariate / reference) is log(<Table 2 value>).
    cov_wt_cl <- log(1.38); label("Power exponent of (WT/75) on unbound apparent clearance (unitless)") # Baalbaki 2023 Table 2 'Bodyweight (kg)' = 1.38 (RSE 3.7%) = exp(theta)
    cov_age_cl <- log(0.594); label("Power exponent of (AGE/50) on unbound apparent clearance (unitless)") # Baalbaki 2023 Table 2 'Age (years)' = 0.594 (RSE 1.9%) = exp(theta)
    cov_alb_cl <- log(1.174); label("Power exponent of (ALB/34) on unbound apparent clearance (unitless)") # Baalbaki 2023 Table 2 'Albumin' = 1.174 (RSE 3.2%) = exp(theta)

    # Relative bioavailability of a dose given through a nasogastric tube.
    cov_route_ngt_fdepot <- log(0.656); label("Log relative bioavailability of a nasogastric-tube dose vs an oral tablet (unitless)") # Baalbaki 2023 Table 2 'Fnasogastric tube' = 0.656 (RSE 8.7%)

    # Box-Cox shape of the clearance random effect (Petersson form). The
    # predecessor control stream applies it to ETA(1) on CL (Bartelink 2021
    # Supplement S3: PHI = EXP(ETA(1)); ETATR = (PHI**BXPAR-1)/BXPAR).
    boxcox_lcl <- 0.1755; label("Box-Cox shape parameter for the IIV on CL/Fu (unitless)") # Baalbaki 2023 Table 2 'Box dis' = 0.1755 (RSE 56.8%)

    # IIV is exponential and Table 2 gives %CV, so omega^2 = log(1 + CV^2):
    #   CL/Fu 29.5%  -> log(1 + 0.295^2)  = 0.083445
    #   Vd/Fu 35.5%  -> log(1 + 0.355^2)  = 0.118694
    #   ka    129.5% -> log(1 + 1.295^2)  = 0.984706
    # covariance CL-V = 0.549 * sqrt(0.083445 * 0.118694) = 0.054637
    etalcl + etalvc ~ c(0.083445, 0.054637, 0.118694) # Baalbaki 2023 Table 2 IIV CL 29.5% (RSE 5.6%, shrinkage 28%), IIV V 35.5% (RSE 6.9%, shrinkage 38%), 'corr. IIV Cl-V' 0.549 (RSE 15.9%)
    etalka ~ 0.984706 # Baalbaki 2023 Table 2 IIV Ka 129.5% (RSE 5.6%, shrinkage 58%)

    # Proportional residual error on each analyte. The predecessor control
    # stream writes CFREE*EXP(ERR) and CTOT*EXP(ERR) on untransformed data,
    # which under FOCE-I is a proportional error. The cross-endpoint residual
    # covariance ('Corr. Error' = 0.0218) cannot be expressed with separate
    # endpoint error lines and is omitted (see vignette Errata).
    propSd <- 0.162; label("Proportional residual error for total imatinib Cc (fraction)") # Baalbaki 2023 Table 2 'RUV on Ctotal' = 16.2% (RSE 4.1%, shrinkage 7%)
    propSd_Cc_unbound <- 0.144; label("Proportional residual error for unbound imatinib Cu (fraction)") # Baalbaki 2023 Table 2 'RUV on Cunbound' = 14.4% (RSE 1.8%, shrinkage 15%)
  })

  model({
    # Box-Cox transformed clearance random effect (Bartelink 2021 Supplement S3).
    phi_lcl <- (exp(etalcl)^boxcox_lcl - 1) / boxcox_lcl

    # Covariates enter as log(covariate / reference) on the exponential scale
    # (Bartelink 2021 Supplement S1 Eq 2), i.e. as power functions. Reference
    # values are the predecessor control stream's MEANBW = 75, MEANAG = 50,
    # MEANALB = 34 (Bartelink 2021 Supplement S3).
    cl <- exp(lcl + cov_wt_cl * log(WT / 75) + cov_age_cl * log(AGE / 50) +
      cov_alb_cl * log(ALB / 34) + phi_lcl)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    kd <- exp(lkd)

    kel <- cl / vc

    # The ODE carries the unbound-referenced amount: elimination is linear in
    # the unbound concentration (Bartelink 2021 Supplement S2 $PK/$DES:
    # K20 = CLF/V, CFREE = A(2)/S2 with S2 = V/1000).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- exp(cov_route_ngt_fdepot * ROUTE_NGT)

    # Unbound concentration in ug/L (dose in mg, volume in L).
    Cc_unbound <- 1000 * central / vc

    # Total concentration through saturable binding to AAG
    # (Bartelink 2021 Supplement S2 $ERROR CTOT; Baalbaki 2023 Table 2 footnote
    # with its '+ Kd/Cu' typesetting error corrected to '+ Cu'). The scaling
    # factor L = 11700 (fixed) converts AAG in g/L to ug/L of
    # imatinib-equivalent binding sites.
    Cc <- Cc_unbound * 11700 * AAG / (kd + Cc_unbound) + Cc_unbound

    Cc ~ prop(propSd)
    Cc_unbound ~ prop(propSd_Cc_unbound)
  })
}
