AlArashi_2025_vonWillebrandFactor <- function() {
  description <- paste(
    "One-compartment population PK model for von Willebrand factor activity",
    "(VWF:Act, IU/mL) after intravenous plasma-derived VWF/FVIII concentrate",
    "(Haemate P, 2.4:1 VWF:FVIII ratio) in 19 pregnant women with von",
    "Willebrand disease (VWD; 6 type 1, 13 type 2) during delivery and the",
    "postpartum period (Al Arashi 2025). Exogenous VWF:Act distributes into",
    "a single central compartment (V = 6490 mL/70 kg, CL = 250 mL/h/70 kg)",
    "with a priori allometric body-weight scaling at a 70 kg reference",
    "(exponents fixed to 0.75 on CL and 1 on V) and an estimated log-normal",
    "endogenous baseline (0.359 IU/mL) added to the exogenous concentration.",
    "Inter-individual variability is log-normal on baseline (87.3% CV), CL",
    "(29.6% CV), and V (21.5% CV); residual variability is proportional",
    "(14.2%). Paired with the independent FVIII:C model from the same paper",
    "(see modellib('AlArashi_2025_factorviii')).",
    sep = " "
  )
  reference <- paste(
    "Al Arashi W, Cloesmeijer ME, Leebeek FWG, Duvekot JJ, Kruip MJHA,",
    "Mathot RAA, Cnossen MH. Replacement therapy in pregnant women with von",
    "Willebrand disease during delivery: Factor levels and pharmacokinetics.",
    "HemaSphere. 2025;9(1):e70061. doi:10.1002/hem3.70061.",
    "PMID:39760000. PMCID:PMC11696247.",
    sep = " "
  )
  vignette <- "AlArashi_2025_vonWillebrandFactor_factorviii"
  units <- list(time = "h", dosing = "IU", concentration = "IU/mL")

  covariateData <- list(
    WT = list(
      description        = "Body weight (third trimester)",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Third-trimester body weight (except one woman measured in the second",
        "trimester; Table 2 footnote b). A priori allometric scaling at a 70 kg",
        "reference with exponents fixed to 0.75 on CL and 1 on V (Table 3",
        "footnote; Supplemental Methods Eq. 1). Cohort median 75 kg, IQR",
        "71.75-85 kg (n = 17; Table 2). Time-fixed per pregnancy.",
        sep = " "
      ),
      source_name        = "Body weight"
    )
  )

  # Covariates screened in stepwise forward inclusion / backward exclusion
  # (Methods; Results; Supplemental Methods) but not retained in the final
  # model. Documented here for provenance; not referenced in model().
  # Additional non-canonical dataset covariates screened and not retained
  # (VWD type, mode of delivery, duration of delivery) are recorded in
  # population$notes.
  covariatesDataExcluded <- list(
    LBM = list(
      description = "Calculated lean body mass (Boer 1984 formula)",
      units       = "kg",
      type        = "continuous",
      notes       = "Screened on CL and V via power function; did not improve model fit over body weight allometric scaling (Methods; Results)."
    ),
    AGE = list(
      description = "Maternal age",
      units       = "years",
      type        = "continuous",
      notes       = "Screened on CL and V via power function; not significant (Results). Cohort median 28 years, IQR 24-30 years (Table 2)."
    ),
    BLOOD_GROUP_O = list(
      description = "ABO blood group O indicator (1 = group O, 0 = non-O)",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened on CL and V as a categorical covariate; not significant (Results). 9 of 19 women (47%) had blood group O (Table 2)."
    ),
    VWF = list(
      description = "Endogenous VWF:Act level in the third trimester (>= 28 weeks gestational age)",
      units       = "IU/mL",
      type        = "continuous",
      notes       = "Screened on CL and V; not significant (Results). Cohort median 0.26 IU/mL, IQR 0.15-0.45 IU/mL (n = 18; Table 2)."
    ),
    FVIII_BL = list(
      description = "Endogenous FVIII:C level in the third trimester (>= 28 weeks gestational age)",
      units       = "IU/mL",
      type        = "continuous",
      notes       = "Screened on CL and V; not significant (Results). Cohort median 1.09 IU/mL, IQR 0.69-1.43 IU/mL (n = 18; Table 2)."
    )
  )

  compartmentData <- list(
    central = list(
      analyte  = "von Willebrand factor",
      units    = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 19L,
    n_studies      = 1L,
    n_observations = 95L,
    age_median     = "28 years (IQR 24-30 years)",
    weight_median  = "75 kg (IQR 71.75-85 kg, n = 17; third trimester)",
    sex_female_pct = 100,
    disease_state  = paste(
      "Pregnant women with von Willebrand disease (6 type 1, 13 type 2;",
      "historically lowest VWF:Ag/VWF:Ab/VWF:CB <= 0.30 IU/mL and/or",
      "FVIII:C <= 0.40 IU/mL) receiving prophylactic replacement therapy",
      "during delivery and postpartum (Table 2).",
      sep = " "
    ),
    dose_range     = paste(
      "Intravenous Haemate P (plasma-derived VWF/FVIII concentrate, 2.4:1",
      "VWF:FVIII ratio). Initial FVIII dosage median 32.6 IU/kg (IQR",
      "23.5-39.9, n = 12; corresponding to ~78.2 IU/kg VWF:Act) under Dutch",
      "2009 guideline (target peak >= 1.00 IU/mL) and 53.3 IU/kg (IQR",
      "38.9-69.8, n = 5; ~128.0 IU/kg VWF:Act) under Dutch 2020 guideline",
      "(target peak >= 1.50 IU/mL); median treatment duration 3 days (IQR 2-4).",
      sep = " "
    ),
    regions        = "The Netherlands (Erasmus MC, University Medical Center Rotterdam; single center)",
    notes          = paste(
      "Retrospective single-center cohort from the WiN and WiN-pro studies",
      "(NCT03521583), January 2008 to August 2022; PopPK developed on first",
      "documented pregnancy per woman (n = 19, 95 VWF:Act measurements, none",
      "below LLOQ of 0.02 IU/mL; Results). VWF:Act measured by monoclonal",
      "antibody assay (VWF:Ab, 2005-2012) or VWF:GP1bM assay (from 2012",
      "onward). Additional covariates screened and not retained in the final",
      "model included VWD type (6 type 1 vs 13 type 2), mode of delivery (16",
      "vaginal vs 3 cesarean section), and duration of delivery (Methods;",
      "Results; Table 2). Estimated in NONMEM 7.3.",
      sep = " "
    )
  )

  ini({
    # Structural parameters for a typical 70 kg pregnant woman (Table 3).
    lrbase <- log(0.359) ; label("Typical endogenous baseline VWF:Act (IU/mL)")           # Table 3: VWF Baseline = 0.359 IU/mL (RSE 16%; bootstrap 0.363 [0.268-0.484])
    lcl    <- log(250)   ; label("Clearance of VWF:Act at 70 kg reference (mL/h)")        # Table 3: VWF CL = 250 mL/h/70 kg (RSE 9%; bootstrap 249 [215-295])
    lvc    <- log(6490)  ; label("Central volume of distribution of VWF:Act at 70 kg reference (mL)") # Table 3: VWF V = 6490 mL/70 kg (RSE 8%; bootstrap 6514 [5533-7388])

    # A priori allometric body-weight exponents (Table 3 footnote; Supplemental Methods Eq. 1).
    e_wt_cl <- fixed(0.75) ; label("Allometric body-weight exponent on CL (unitless)")    # Table 3 footnote & Supp Methods Eq. 1: exponent fixed at 0.75 for CL
    e_wt_vc <- fixed(1)    ; label("Allometric body-weight exponent on V (unitless)")     # Table 3 footnote & Supp Methods Eq. 1: exponent fixed at 1 for V

    # Inter-individual variability: Table 3 reports CV% = sqrt(exp(omega^2) - 1) * 100,
    # so omega^2 = log(1 + CV^2). No IIV correlations were reported.
    etalrbase ~ 0.566523  # log(1 + 0.873^2); Table 3: VWF IIV Baseline = 87.3% CV (RSE 11%) [Shrinkage 1%]
    etalcl    ~ 0.083988  # log(1 + 0.296^2); Table 3: VWF IIV CL = 29.6% CV (RSE 22%) [Shrinkage 25%]
    etalvc    ~ 0.045188  # log(1 + 0.215^2); Table 3: VWF IIV Vd = 21.5% CV (RSE 32%) [Shrinkage 31%]

    # Residual variability: proportional error only for VWF:Act (Table 3; Supp Methods Eq. 4).
    propSd <- 0.142 ; label("Proportional residual error SD on VWF:Act (fraction)")       # Table 3: VWF Proportional error = 14.2% (RSE 11%; bootstrap 13.9 [10.2-17.0])
  })

  model({
    # 1. Allometric body-weight scaling referenced to 70 kg (Table 3; Supp Methods Eq. 1)
    wt_ratio <- WT / 70

    # 2. Individual PK parameters (Supp Methods Eq. 2)
    rbase <- exp(lrbase + etalrbase)
    cl    <- exp(lcl + etalcl) * wt_ratio^e_wt_cl
    vc    <- exp(lvc + etalvc) * wt_ratio^e_wt_vc

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment IV disposition for exogenous VWF:Act (dose in IU VWF into central)
    d/dt(central) <- -kel * central

    # 5. Observed total VWF:Act (IU/mL) = exogenous contribution (IU / mL) + endogenous baseline.
    # For a linear one-compartment model with time-invariant CL, V, and baseline,
    # adding rbase to central / vc is algebraically identical to constant endogenous
    # production kin = cl * rbase with central(0) = rbase * vc.
    Cc <- central / vc + rbase

    # 6. Proportional residual error (Table 3; Supp Methods Eq. 4)
    Cc ~ prop(propSd)
  })
}
