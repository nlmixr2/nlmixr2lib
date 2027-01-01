vanMoort_2021_factorviii <- function() {
  description <- "Two-compartment population PK model for factor VIII (FVIII) concentrates in adult severe and moderate hemophilia A patients of normal weight, overweight and obesity (van Moort 2021). All four disposition parameters are scaled by ideal body weight (IBW, Devine formula) relative to the cohort median of 73.1 kg with estimated exponents of 1.65 on CL and Q and 1.34 on V1 and V2; typical CL, V1, Q and V2 at 73.1 kg are 236 mL/h, 2840 mL, 122 mL/h and 821 mL. IBW was preferred over body weight, lean body mass, adjusted body weight and BMI. IIV on CL (37.6%) and V1 (14.1%) is correlated (r = 0.456). The measured endogenous FVIII level is added to the prediction. The model carried a fixed correction for the B-domain-deleted product Refacto AF whose value is not reported; it is kept as a placeholder fixed at 0. Residual error is combined additive (0.65 IU/dL) + proportional (13.7%)."
  reference <- "van Moort I, Preijers T, Hazendonk HCAM, Schutgens REG, Laros-van Gorkom BAP, Nieuwenhuizen L, van der Meer FJM, Fijnvandraat K, Leebeek FWG, Meijer K, Mathot RAA, Cnossen MH; OPTI-CLOT study group. Dosing of factor VIII concentrate by ideal body weight is more accurate in overweight and obese haemophilia A patients. Br J Clin Pharmacol. 2021;87(6):2602-2613. doi:10.1111/bcp.14670. PMID:33232535."
  vignette <- "vanMoort_2021_factorviii"
  units <- list(time = "h", dosing = "IU", concentration = "IU/mL")

  paper_specific_parameters <- c("f_underread_bdd")

  compartmentData <- list(
    central = list(analyte = "factor viii", units = "IU", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "factor viii", units = "IU", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    IBW = list(
      description = "Ideal body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power-of-ratio scaling (IBW / 73.1)^e with estimated exponents 1.65 on CL and Q and 1.34 on V1 and V2 (van Moort 2021 Methods Eq. 1, Table 2 final model and footnote equations). 73.1 kg is the cohort median IBW (Table 1; range 46.0-88.5 kg). The source computed IBW with the male Devine formula of Supplementary Table S1, IBW (kg) = 50 + 2.3 * (HT_cm * 0.394 - 60), where 0.394 converts cm to inches; compute IBW externally with that formula before passing it to the model. Time-fixed per subject.",
      source_name = "IBW"
    ),
    FORM_FVIII_BDD = list(
      description = "B-domain-deleted recombinant FVIII product indicator (1 = Refacto AF / moroctocog alfa; 0 = full-length recombinant or plasma-derived FVIII)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (full-length recombinant or plasma-derived FVIII)",
      notes = "The final model was built on Supplementary Table S2 model 13, 'Model 10 with correction for FVIII-BDD' (OFV -186.1, the structural/comparator model of Tables 2 and 3), so it carried a correction for samples after Refacto AF (4 of 57 patients, Table 1). The parameter count did not change from model 10 (9 -> 9), so the correction was fixed, but its value is not reported anywhere in the paper or supplement. Encoded in the form used by the same group's models (Preijers 2021): measured FVIII = prediction * (1 - theta_bdp * FORM_FVIII_BDD), with theta_bdp held at fixed(0); with that value the covariate has no effect. NovoEight (B-domain-truncated, 5 patients) is coded 0.",
      source_name = "FVIII-BDD"
    ),
    FVIIIRECENT = list(
      description = "Endogenous baseline plasma FVIII:C activity of the patient",
      units = "IU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "van Moort 2021 Methods: 'The endogenous baseline FVIII activity level for each patient ... at time of individual PK profiling was calculated by subtraction from predicted FVIII levels'; the baseline level was collected per patient. Encoded as an additive term on the predicted FVIII level (the form of the same modeller's Preijers 2021 model). All patients had a baseline <= 0.05 IU/mL (65% severe, < 0.01 IU/mL; Table 1). Set to 0 to simulate exogenous (drug-attributable) FVIII only. Time-fixed per subject.",
      source_name = "endogenous baseline FVIII level"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 57L,
    n_studies = 2L,
    n_observations = 173L,
    age_range = "18.4-76.9 years",
    age_median = "48.0 years",
    weight_range = "53.0-133 kg",
    weight_median = "83.0 kg",
    ibw_range = "46.0-88.5 kg (median 73.1)",
    height_range = "1.48-1.95 m (median 1.78)",
    bmi_range = "19.0-42.6 kg/m^2 (median 26.3); 26 normal weight (BMI < 25), 21 overweight (25-30), 10 obese (> 30)",
    sex_female_pct = 0,
    race_ethnicity = "not reported; Netherlands",
    disease_state = "Severe (65%, FVIII < 0.01 IU/mL) or moderate (FVIII 0.01-0.05 IU/mL) hemophilia A without inhibitors (< 0.2 BU)",
    dose_range = "Single IV bolus of 50 IU/kg FVIII concentrate for PK profiling, with up to 6 previous prophylactic doses recorded",
    regions = "Netherlands (6 academic hemophilia treatment centres)",
    products = "Advate 60%, Kogenate FS 23%, NovoEight 9%, Refacto AF 7%, plasma-derived Aafact 2%",
    notes = "48 patients from the perioperative OPTI-CLOT trial (preoperative PK profiling) and 9 from a PK-tool study (van Moort 2021 Methods, Table 1). Typically 3 FVIII levels at 4, 24 and 48 h post dose, one-stage clotting assay measured locally. Hemophilia A is X-linked recessive; the cohort is taken as all-male (sex not tabulated)."
  )

  ini({
    # Structural PK parameters at the median IBW of 73.1 kg (Table 2 'Final
    # model' column, printed in mL and mL/h; stored in L and L/h).
    lcl <- log(0.236); label("Clearance CL at IBW 73.1 kg (L/h)")                 # Table 2 final model: CL = 236 mL/h (RSE 5%)
    lvc <- log(2.840); label("Central volume V1 at IBW 73.1 kg (L)")              # Table 2 final model: V1 = 2840 mL (RSE 8%)
    lq  <- log(0.122); label("Inter-compartmental clearance Q at IBW 73.1 kg (L/h)") # Table 2 final model: Q = 122 mL/h (RSE 24%)
    lvp <- log(0.821); label("Peripheral volume V2 at IBW 73.1 kg (L)")           # Table 2 final model: V2 = 821 mL (RSE 47%)

    # Estimated allometric exponents (Table 2 'Covariate relations'); the
    # footnote equations apply the CL exponent to Q and the V1 exponent to V2.
    cov_ibw_cl <- 1.65; label("Exponent of (IBW/73.1) on CL and Q (unitless)")  # Table 2 final model: CL allometric exponent = 1.65 (RSE 21%)
    cov_ibw_vc <- 1.34; label("Exponent of (IBW/73.1) on V1 and V2 (unitless)") # Table 2 final model: V1 allometric exponent = 1.34 (RSE 19%)

    # B-domain-deleted product correction: fixed in the source model
    # (Supplementary Table S2 model 13) but its value is unreported.
    f_underread_bdd <- fixed(0); label("Fractional under-read of measured FVIII for B-domain-deleted Refacto AF; unreported in source (unitless)") # Supplementary Table S2 model 13 'correction for FVIII-BDD'; value not reported

    # IIV (exponential). Table 2 reports %CV; omega^2 = log(1 + CV^2).
    # Covariance = r * sqrt(omega2_CL * omega2_V1) with r = 0.456.
    etalcl + etalvc ~ c(0.13223,
                        0.023266, 0.019686) # Table 2 final model: IIV CL 37.6 %CV, IIV V1 14.1 %CV, correlation CL-V1 45.6 %

    # Residual error, combined additive + proportional (Table 2 final model).
    addSd  <- 0.0065; label("Additive residual SD (IU/mL)")      # Table 2 final model: additive 0.65 IU/dL (RSE 35%) = 0.0065 IU/mL
    propSd <- 0.137;  label("Proportional residual SD (fraction)") # Table 2 final model: proportional 13.7% (RSE 22%)
  })
  model({
    # Table 2 footnote:
    #   CL = 236 * (IBW/IBWmed)^1.65 * exp(eta_CL)
    #   V1 = 2840 * (IBW/IBWmed)^1.34 * exp(eta_V1)
    #   Q  = 122 * (IBW/IBWmed)^1.65
    #   V2 = 821 * (IBW/IBWmed)^1.34
    # IBWmed = 73.1 kg (Table 1).
    ibws <- IBW / 73.1
    cl <- exp(lcl + etalcl) * ibws^cov_ibw_cl
    vc <- exp(lvc + etalvc) * ibws^cov_ibw_vc
    q <- exp(lq) * ibws^cov_ibw_cl
    vp <- exp(lvp) * ibws^cov_ibw_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in IU and vc in L give IU/L; divide by 1000 for IU/mL. The
    # endogenous baseline is added and the BDD-product correction applied
    # as in the same group's Preijers 2021 model.
    Cc <- (central / vc / 1000 + FVIIIRECENT) * (1 - f_underread_bdd * FORM_FVIII_BDD)
    Cc ~ add(addSd) + prop(propSd)
  })
}
