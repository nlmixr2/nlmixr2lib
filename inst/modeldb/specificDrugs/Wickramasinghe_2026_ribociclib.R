Wickramasinghe_2026_ribociclib <- function() {
  description <- "Joint parent-metabolite population PK model for oral ribociclib and its major CYP3A-formed metabolite LEQ803 (N-desmethyl ribociclib) in adults with primary brain cancer (glioblastoma or meningioma) given 400, 600 or 900 mg once daily for 5 days before tumour resection (Wickramasinghe 2026). Ribociclib is one-compartment with first-order absorption and two parallel first-order elimination arms from the central compartment: CYP3A-mediated metabolic conversion to LEQ803 (CLpm), an exponential function of the on-treatment 24 h plasma 4beta-hydroxycholesterol concentration (uncentred), and elimination by all other pathways (CLp/Fother), a power function of body height centred at 175.26 cm. LEQ803 is one-compartment with first-order elimination (CLm). Amounts are molar (umol), so the formation flux transfers parent to metabolite one-for-one without a molecular-weight ratio. Log-normal IIV on all six structural parameters; residual-error magnitudes were not reported and are fixed to zero."
  reference <- "Wickramasinghe C, Bao X, Jiang Y, Jiang J, Yue Y, Sanai N, Li J. Plasma 4beta-Hydroxycholesterol Predicts Ribociclib CYP3A-Mediated Metabolism, but Not Plasma Exposure, in Patients with Primary Brain Cancer. Cancers (Basel). 2026;18(16):2667. doi:10.3390/cancers18162667"
  vignette <- "Wickramasinghe_2026_ribociclib"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  covariateData <- list(
    HT = list(
      description = "Body height at baseline",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Power effect on the non-LEQ803 apparent clearance, TV_CLp/Fother = theta4 * (Height / 175.26)^beta1 (Table 2 footnote dagger); 175.26 cm is the population median quoted in that footnote (Table 1 median 175 cm, range 155-198).",
      source_name = "Height"
    ),
    HYDROXYCHOLESTEROL_4BETA = list(
      description = "Plasma 4beta-hydroxycholesterol concentration (endogenous hepatic CYP3A activity biomarker)",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "On-treatment value measured 24 h after the day-5 ribociclib dose (i.e. after 5 days of once-daily dosing, when ribociclib's time-dependent CYP3A inhibition has lowered it from baseline); held constant per subject for the whole 5-day course. Enters the LEQ803 formation clearance UNCENTRED as TV_CLpm = theta5 * exp(beta2 * 4betaOHC_24h) (Table 2 footnote double-dagger); at the quoted population median 0.05248 umol/L this gives 6.48 L/h, Table 2's typical CLpm. Figure 2C: 24 h median 0.051, IQR 0.033-0.069, range 0.015-0.125 umol/L, mean 0.054 (SD 0.026).",
      source_name = "4betaOHC_24h (Table 2) / OH_cholesterol_24h (Table 3)"
    )
  )

  # Covariates Wickramasinghe 2026 screened by GAM and stepwise covariate
  # modelling but did not retain (Methods 2.3 'Covariate Model Development';
  # Results 3.3). Documentation only -- none is referenced in model().
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained. 16 of 46 patients female (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened; not retained. Median 58 (27-72) years (Table 1)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened; not retained. Median 82 (54-115) kg (Table 1)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened; not retained. Median 1.99 (1.52-2.49) m^2 (Table 1)."
    ),
    ALB = list(
      description = "Plasma albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened; not retained. Predose median 4.4 (3-5), printed in Table 1 as mg/dL (the values are g/dL)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened; not retained. Predose median 23 (7-231) IU/L (Table 1)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened; not retained. Predose median 20 (11-115) IU/L (Table 1)."
    ),
    BILI = list(
      description = "Total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; not retained. Predose median 0.7 (0.3-1.9) mg/dL (Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; not retained. Predose median 0.865 (0.51-1.49) mg/dL (Table 1)."
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Screened; not retained. Predose median 105.93 (68.74-269.65) mL/min (Table 1)."
    ),
    RACE_WHITE = list(
      description = "White race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained. 44 of 46 patients white (Table 1)."
    ),
    HYDROXYCHOLESTEROL_4BETA_CHOLESTEROL_RATIO = list(
      description = "Plasma 4beta-hydroxycholesterol / cholesterol ratio (baseline, 4 h and 24 h)",
      units = "(ratio)",
      type = "continuous",
      notes = "Screened together with the baseline and 4 h 4beta-hydroxycholesterol concentrations (Figure 2); only the 24 h concentration was retained, on CLpm (Results 3.3)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ribociclib", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ribociclib", units = "umol", specimen = "plasma", verified = TRUE),
    central_leq803 = list(
      analyte = "LEQ803 (N-desmethyl ribociclib)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 2L,
    age_range = "median 58 years (27-72)",
    weight_range = "median 82 kg (54-115)",
    height_range = "median 175 cm (155-198)",
    sex_female_pct = 34.8,
    race_ethnicity = "44 of 46 white",
    disease_state = "Newly diagnosed or recurrent high-grade glioma (glioblastoma; 38 patients) or meningioma (8 patients) scheduled for cranial tumour resection; ECOG performance status 0-2.",
    dose_range = "Ribociclib 900 mg once daily for 5 days (NCT02933736, n = 20, monotherapy) or 400 or 600 mg once daily for 5 days with everolimus 2.5-10 mg daily or a single 50-70 mg dose on day 5 (NCT03834740, n = 26).",
    regions = "United States (Ivy Brain Tumor Center, Barrow Neurological Institute, Phoenix, AZ)",
    co_medication = "All 46 patients received concomitant drugs during the trial (Table 1); no ribociclib-everolimus PK interaction was identified (Results 3.2).",
    n_observations = "Plasma sampled pre-dose and 0.5, 1, 2, 4, 7 and 24 h after the day-5 dose; LEQ803 quantified only in the 26 patients of NCT03834740 (400/600 mg).",
    notes = "Two Phase 0/II window-of-opportunity trials (Methods 2.1; Table 1). Plasma 4beta-hydroxycholesterol measured at baseline and 4 and 24 h after the day-5 dose (Methods 2.2; Figure 2). Fitted in MONOLIX 2024R1 (SAEM) to log-transformed concentrations."
  )

  ini({
    lka <- log(0.52); label("First-order absorption rate constant Ka (1/h)") # Table 2 'theta1 (Ka)' Final Model = 0.52 (RSE 19.7%)
    lvc <- log(995.61); label("Apparent volume of distribution of ribociclib Vp/F (L)") # Table 2 'theta2 (Vp/F)' Final Model = 995.61 (RSE 11.0%)
    lcl_nonmet <- log(51.38); label("Apparent ribociclib clearance via pathways other than LEQ803 formation, CLp/Fother, at height 175.26 cm (L/h)") # Table 2 'theta4 (CLp/Fother)' Final Model = 51.38 (RSE 5.85%)
    cov_ht_cl_nonmet <- 2.04; label("Power exponent of height (cm / 175.26) on CLp/Fother (unitless)") # Table 2 'beta1 (Height on CLp/Fother)' = 2.04 (RSE 43.7%)
    lcl_met <- log(3.57); label("CYP3A-mediated metabolic clearance of ribociclib to LEQ803, CLpm, at zero 4beta-hydroxycholesterol (L/h)") # Table 2 'theta5 (CLpm)' Final Model = 3.57 (RSE 17.6%)
    cov_hydroxycholesterol_4beta_cl_met <- 11.35; label("Exponential coefficient of 24 h plasma 4beta-hydroxycholesterol on CLpm (L/umol)") # Table 2 'beta2 (4betaOHC_24 h on Clpm)' = 11.35 (RSE 27.7%)
    lvc_leq803 <- log(23.39); label("Volume of distribution of LEQ803 Vm (L)") # Table 2 'theta3 (Vm)' Final Model = 23.39 (RSE 20.2%)
    lcl_leq803 <- log(53.14); label("Systemic clearance of LEQ803 CLm (L/h)") # Table 2 'theta6 (CLm)' Final Model = 53.14 (RSE 15.1%)

    # IIV: Table 2 Final Model CV% converted with omega^2 = log(1 + CV^2)
    etalka ~ 0.81288 # Table 2 'IIV of Ka %' Final = 112 -> log(1 + 1.12^2)
    etalvc ~ 0.12831 # Table 2 'IIV of Vp/F %' Final = 37 -> log(1 + 0.37^2)
    etalcl_nonmet ~ 0.13488 # Table 2 'IIV of CLp/Fother %' Final = 38 -> log(1 + 0.38^2)
    etalcl_met ~ 0.04727 # Table 2 'IIV of CLpm %' Final = 22 -> log(1 + 0.22^2); Table 3 'CLpm_IIV' = 0.24 (see vignette Errata)
    etalvc_leq803 ~ 0.06541 # Table 2 'IIV of Vm %' Final = 26 -> log(1 + 0.26^2)
    etalcl_leq803 ~ 0.03922 # Table 2 'IIV of CLm %' Final = 20 -> log(1 + 0.20^2)

    # Residual error: combined additive + proportional for both analytes
    # (Methods 2.3); magnitudes not reported anywhere in the article. The article
    # says log-transformed concentrations were fitted but does not state the scale
    # of the combined error terms.
    propSd <- fixed(0); label("Proportional residual error on ribociclib; not reported in source (fraction)") # Methods 2.3: combined error selected, no value reported
    addSd <- fixed(0); label("Additive residual error on ribociclib; not reported in source (umol/L)") # Methods 2.3: combined error selected, no value reported
    propSd_leq803 <- fixed(0); label("Proportional residual error on LEQ803; not reported in source (fraction)") # Methods 2.3: combined error selected, no value reported
    addSd_leq803 <- fixed(0); label("Additive residual error on LEQ803; not reported in source (umol/L)") # Methods 2.3: combined error selected, no value reported
  })

  model({
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    # Table 2 footnote dagger: TV_CLp/Fother = theta4 * (Height / 175.26)^beta1
    cl_nonmet <- exp(lcl_nonmet + etalcl_nonmet) * (HT / 175.26)^cov_ht_cl_nonmet
    # Table 2 footnote double-dagger: TV_CLpm = theta5 * exp(beta2 * 4betaOHC_24h),
    # uncentred (6.48 L/h at the 0.05248 umol/L median)
    cl_met <- exp(lcl_met + cov_hydroxycholesterol_4beta_cl_met * HYDROXYCHOLESTEROL_4BETA + etalcl_met)
    vc_leq803 <- exp(lvc_leq803 + etalvc_leq803)
    cl_leq803 <- exp(lcl_leq803 + etalcl_leq803)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl_met + cl_nonmet) / vc * central
    # Molar amounts: each umol of ribociclib metabolised by CLpm forms one umol of LEQ803
    d/dt(central_leq803) <- cl_met / vc * central - cl_leq803 / vc_leq803 * central_leq803

    Cc <- central / vc
    Cc_leq803 <- central_leq803 / vc_leq803

    Cc ~ add(addSd) + prop(propSd)
    Cc_leq803 ~ add(addSd_leq803) + prop(propSd_leq803)
  })
}
