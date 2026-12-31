Hu_2021_glucoseMinimal <- function() {
  description <- "Bergman glucose minimal model of intravenous glucose tolerance test (IVGTT and insulin-modified IVGTT) data from 497 subjects with or without type 2 diabetes (44 pooled study groups); hierarchical (EM-algorithm) population model of glucose effectiveness at zero insulin (GEZI), insulin sensitivity (SI), remote-insulin-action rate constant (p2) and glucose distribution volume (V), with type 2 diabetes on GEZI and SI, BMI and insulin-modified test type on SI, and body weight on V. Plasma insulin is an error-free linearly interpolated forcing function (INS)."
  reference <- paste(
    "Hu S, Lu Y, Tura A, Pacini G, D'Argenio DZ. (2021).",
    "An Analysis of Glucose Effectiveness in Subjects With or Without Type 2 Diabetes via Hierarchical Modeling.",
    "Front Endocrinol (Lausanne) 12:641713.",
    "doi:10.3389/fendo.2021.641713.",
    sep = " "
  )
  vignette <- "Hu_2021_glucoseMinimal"
  paper_specific_compartments <- c("insulin_action")
  paper_specific_parameters <- c("lglucose_effectiveness_zero_insulin", "linsulin_sensitivity")

  paper_specific_parameters <- c(
    "lglucose_effectiveness_zero_insulin",
    "linsulin_sensitivity"
  )

  units <- list(
    time = "min",
    dosing = "mmol",
    concentration = "mmol/L"
  )

  compartmentData <- list(
    central = list(analyte = "Glucose", units = "mmol", specimen = "plasma", verified = TRUE),
    insulin_action = list(analyte = "Insulin", units = "1/min", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    DIS_DIAB = list(
      description = "Type 2 diabetes indicator (1 = type 2 diabetes, 0 = non-diabetic)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-diabetic, ND)",
      notes = "Glucose-tolerance category assessed by American Diabetes Association guidelines; the cohort contains no type 1 diabetes, so DIS_DIAB = 1 means type 2 diabetes here. Linear-fractional effects on the typical values of GEZI (1 - 0.473 * T2D) and SI (1 - 0.479 * T2D), Hu 2021 Results equations for GEZI and SI.",
      source_name = "T2D"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on SI centred at the pooled median 25.3 kg/m^2 (Hu 2021 Table 2 median; Results equation for SI). Missing BMI in some studies was imputed in the source (study mean or PopGen virtual-population weights; Hu 2021 Methods 'Clinical Study Data').",
      source_name = "BMI"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on V centred at the pooled median 75 kg (Hu 2021 Table 2 median; Discussion equation V(L) = 12.0 * (weight/75)^0.865). Time-fixed per subject. Also sets the IVGTT glucose dose (0.3 g/kg) in the event table.",
      source_name = "weight"
    ),
    IVGTT_INSULIN_MODIFIED = list(
      description = "Insulin-modified intravenous glucose tolerance test indicator (1 = IM-IVGTT, 0 = standard IVGTT)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (standard IVGTT)",
      notes = "Test-type indicator. In the IM-IVGTT a short insulin infusion of 0.03-0.05 U/kg is given at 20 min after the 0.3 g/kg glucose bolus (Hu 2021 Methods 'Minimal Model'). Linear-fractional effect on the typical value of SI (1 - 0.345 * IM), Hu 2021 Results equation for SI. The insulin infusion itself is not modelled: it enters only through the measured insulin profile INS.",
      source_name = "IM"
    ),
    FPG = list(
      description = "Basal plasma glucose concentration Gbasal of the minimal model",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-subject, time-fixed. Hu 2021 defines Gbasal as the measured glucose at the end point of the test (the last sample, 180-360 min after the bolus) rather than a predose sample (Methods, text after Eqs. 1-2). It sets the steady-state glucose input (GEZI + Xbasal) * Gbasal * V and the initial glucose amount Gbasal * V; the bolus then gives G(0) = Gbasal + Dose / V. Not a covariate on any parameter.",
      source_name = "Gbasal"
    ),
    INS_BL = list(
      description = "Basal plasma insulin concentration Ibasal of the minimal model",
      units = "pmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-subject, time-fixed. Hu 2021 defines Ibasal as the measured insulin at the end point of the test (Methods, text after Eqs. 1-2). Sets the basal insulin action Xbasal = SI * Ibasal, which is both the initial condition X(0) and the term holding glucose at Gbasal before the bolus. Not a covariate on any parameter.",
      source_name = "Ibasal"
    ),
    INS = list(
      description = "Plasma insulin concentration time course (forcing function)",
      units = "pmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying regressor supplied on every row and linearly interpolated between rows via linear(INS), as in the source ('The function I(t) was defined by linearly interpolating the measured insulin concentrations', Hu 2021 Methods). The model does not describe insulin kinetics; users supply the observed or an assumed insulin profile, including the insulin infusion of an IM-IVGTT.",
      source_name = "I(t)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age (screened, not retained)",
      units = "years",
      type = "continuous",
      notes = "Tested on GEZI and SI (power model centred at the median 40 years) but not retained; a decreasing GEZI-age association was noted but was not significant (Hu 2021 Results)."
    ),
    HT = list(
      description = "Height (screened, not retained)",
      units = "cm",
      type = "continuous",
      notes = "Tested on GEZI and SI but not retained (Hu 2021 Results)."
    ),
    SEXF = list(
      description = "Sex (screened, not retained)",
      units = "(binary)",
      type = "binary",
      notes = "Tested on GEZI and SI but not retained; 41 subjects had no recorded sex (Hu 2021 Results, Table 2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 497L,
    n_studies = 44L,
    age_range = "9.7-86 years",
    age_median = "40.0 years (mean 41.4)",
    weight_range = "40-157 kg",
    weight_median = "75.0 kg (mean 79.7)",
    bmi_range = "15.9-53.9 kg/m^2 (median 25.3)",
    sex_female_pct = 52.4,
    race_ethnicity = NA_character_,
    disease_state = "343 non-diabetic (ND) subjects and 154 subjects with type 2 diabetes (T2D), obese and non-obese; no other conditions altering glucose regulation",
    dose_range = "Intravenous glucose bolus 0.3 g/kg at time 0 (standard IVGTT, 268 subjects) or the same bolus plus a short 0.03-0.05 U/kg insulin infusion at 20 min (insulin-modified IVGTT, 229 subjects); 180-360 min of sampling with 12-30 glucose samples per subject. Samples before 5 min were excluded from the fit.",
    regions = NA_character_,
    notes = "Pooled analysis of 44 study groups from previously performed IVGTT / IM-IVGTT studies (Hu 2021 Table 1; references 8 and 16-38 of the paper, plus several unpublished groups); recruiting regions are not stated. Demographics after imputation in Table 2: sex 239 female / 217 male / 41 not available (52.4% female among those with recorded sex). Figure 4 group sizes: ND IVGTT 238, ND IM-IVGTT 105, T2D IVGTT 30, T2D IM-IVGTT 123. Missing age / weight / height / BMI were imputed by study means or the PopGen virtual-population generator (Methods 'Clinical Study Data')."
  )

  ini({
    # Typical values: Hu 2021 Table 3, 'With covariates' column (final model).
    # Reference subject: non-diabetic, standard IVGTT, BMI 25.3 kg/m^2, 75 kg.
    lglucose_effectiveness_zero_insulin <- log(0.0210); label("Glucose effectiveness at zero insulin GEZI, ND reference (1/min)") # Hu 2021 Table 3 'GEZI' = 0.0210 (RSE 3.73%)
    linsulin_sensitivity <- log(6.26e-5); label("Insulin sensitivity SI, ND standard-IVGTT reference at BMI 25.3 (L/(pmol*min))") # Hu 2021 Table 3 'SI' = 6.26e-5 (RSE 6.33%)
    lkdecay_insulin_action <- log(0.0420); label("Remote insulin action rate constant p2 (1/min)") # Hu 2021 Table 3 'p2' = 0.0420 (RSE 3.65%)
    lvc <- log(12.0); label("Glucose distribution volume V at 75 kg (L)") # Hu 2021 Table 3 'V' = 12.0 (RSE 1.56%)

    # Covariate effects: Hu 2021 Table 3 'Covariate effects' rows; equation forms
    # from the Results (GEZI, SI) and Discussion (V) equations.
    cov_diab_glucose_effectiveness_zero_insulin <- -0.473; label("Fractional change in GEZI for type 2 diabetes (fraction)") # Hu 2021 Table 3 'T2D on GEZI' = -0.473 (RSE 8.73%)
    cov_diab_insulin_sensitivity <- -0.479; label("Fractional change in SI for type 2 diabetes (fraction)") # Hu 2021 Table 3 'T2D on SI' = -0.479 (RSE 9.95%)
    cov_bmi_insulin_sensitivity <- -2.14; label("Power exponent of BMI/25.3 on SI (unitless)") # Hu 2021 Table 3 'BMI on SI' = -2.14 (RSE 8.43%)
    cov_ivgttim_insulin_sensitivity <- -0.345; label("Fractional change in SI for an insulin-modified IVGTT (fraction)") # Hu 2021 Table 3 'IM-IVGTT on SI' = -0.345 (RSE 19.4%)
    cov_wt_vc <- 0.865; label("Power exponent of WT/75 on V (unitless)") # Hu 2021 Table 3 'weight on V' = 0.865 (RSE 6.49%)

    # IIV: log-normal on all four parameters, full 4 x 4 covariance.
    # Table 3 IIV CV% = 100 * sqrt(Sigma_ii) (Results text defining IIV), so
    # variance = (CV/100)^2: GEZI 0.461^2, SI 0.838^2, p2 0.449^2, V 0.268^2.
    # Correlations from the Table 3 footnote: GEZI-SI -0.14, GEZI-p2 0.77,
    # GEZI-V -0.07 (printed as a second 'GEZI and p2'), SI-p2 -0.05,
    # SI-V 0.14, p2-V -0.31; covariance = r * SD_i * SD_j.
    etalglucose_effectiveness_zero_insulin + etalinsulin_sensitivity + etalkdecay_insulin_action + etalvc ~ c(
      0.212521,
      -0.0540845, 0.702244,
      0.159382, -0.0188131, 0.201601,
      -0.00864836, 0.0314418, -0.0373029, 0.071824
    ) # Hu 2021 Table 3 IIV CV% 46.1 / 83.8 / 44.9 / 26.8 and footnote correlations

    # Residual error: proportional to predicted glucose.
    propSd <- 0.0706; label("Proportional residual error on plasma glucose (fraction)") # Hu 2021 Table 3 'Proportional error' = 0.0706 (RSE 0.358%)
  })

  model({
    # Plasma insulin is an error-free forcing function, linearly interpolated
    # between measured samples (Hu 2021 Methods, text after Eqs. 1-2).
    linear(INS)

    # Individual parameters: covariate model on the typical value, log-normal
    # IIV around it (Hu 2021 Results / Discussion equations).
    glucose_effectiveness_zero_insulin <- exp(lglucose_effectiveness_zero_insulin + etalglucose_effectiveness_zero_insulin) * (1 + cov_diab_glucose_effectiveness_zero_insulin * DIS_DIAB)
    insulin_sensitivity <- exp(linsulin_sensitivity + etalinsulin_sensitivity) *
      (1 + cov_diab_insulin_sensitivity * DIS_DIAB) *
      (1 + cov_ivgttim_insulin_sensitivity * IVGTT_INSULIN_MODIFIED) *
      (BMI / 25.3)^cov_bmi_insulin_sensitivity
    kdecay_insulin_action <- exp(lkdecay_insulin_action + etalkdecay_insulin_action)
    vc <- exp(lvc + etalvc) * (WT / 75)^cov_wt_vc

    # Basal remote insulin action Xbasal = SI * Ibasal (Hu 2021 Eq. 2 initial condition).
    xbasal <- insulin_sensitivity * INS_BL

    # Hu 2021 Eqs. 1-2, with glucose carried as an amount (mmol) so the
    # IVGTT bolus is an ordinary dose:
    #   dG/dt = -(GEZI + X) * G + (GEZI + Xbasal) * Gbasal,  G(0) = Gbasal + Dose / V
    #   dX/dt = -p2 * X + p2 * SI * I(t),                     X(0) = SI * Ibasal
    # Here X is the total (not above-basal) remote insulin action, so the
    # glucose input term carries Xbasal and the system rests at
    # G = Gbasal, X = Xbasal when I(t) = Ibasal.
    d/dt(central) <- -(glucose_effectiveness_zero_insulin + insulin_action) * central + (glucose_effectiveness_zero_insulin + xbasal) * FPG * vc
    d/dt(insulin_action) <- -kdecay_insulin_action * insulin_action + kdecay_insulin_action * insulin_sensitivity * INS

    central(0) <- FPG * vc
    insulin_action(0) <- xbasal

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
