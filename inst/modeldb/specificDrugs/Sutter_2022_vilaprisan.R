Sutter_2022_vilaprisan <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption and an",
    "absorption lag time for oral vilaprisan (a selective progesterone",
    "receptor modulator) in healthy women and women with uterine fibroids",
    "(Sutter 2022). Central volume scales linearly with body weight (fixed",
    "exponent 1, reference 67 kg) and apparent clearance is lower in obese",
    "subjects (BMI >= 30 kg/m^2). Proportional residual error estimated",
    "separately for the phase 1 proof-of-concept study. The individual",
    "steady-state AUC(0-24) from this model drives the companion",
    "induced-amenorrhoea exposure-response model",
    "Sutter_2022_vilaprisan_amenorrhea."
  )
  reference <- paste(
    "Sutter G, Frei M, Schultze-Mosgau MH, Petersdorf K, Seitz C, Ploeger BA.",
    "Assessment of the safe and efficacious dose of the selective progesterone",
    "receptor modulator vilaprisan for the treatment of patients with uterine",
    "fibroids by exposure-response modelling and simulation.",
    "Br J Clin Pharmacol. 2022;88(2):734-741. doi:10.1111/bcp.15014"
  )
  vignette <- "Sutter_2022_vilaprisan"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear (exponent fixed to 1) scaling of V2/F with reference 67 kg,",
        "the median body weight of the PK population (Supplementary Table 6",
        "footnote b; Supplementary Table 4 'All' median 67 kg)."
      ),
      source_name = "WGHT"
    ),
    BMI = list(
      description = "Baseline body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as a categorical split only: CL/F is multiplied by",
        "FBMI_GE30_CL = 0.773 when BMI >= 30 kg/m^2 (obese) and by 1",
        "otherwise (Supplementary Methods 'PopPK model development' and",
        "Supplementary Table 6). The dichotomisation is done inside model()."
      ),
      source_name = "BMI"
    ),
    STUDY_VILA_POC = list(
      description = "1 = subject from the phase 1 proof-of-concept study of vilaprisan in healthy tubal-ligated women, 0 = any other study",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phase 1 PD study, ASTEROID 1 or ASTEROID 2)",
      notes = paste(
        "Selects the residual error only: prop_1 (23.5%) for the PoC study,",
        "prop_2 (30.8%) for the other three studies (Supplementary Table 6).",
        "The PoC study dosed under supervision, in the morning and fasted.",
        "Set to 0 for simulation of the patient population."
      ),
      source_name = "Study"
    )
  )

  covariatesDataExcluded <- list(
    FFM = list(
      description = "Fat-free mass at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Pre-selected (Supplementary Table 3) but not retained in the final model.",
      source_name = "FFM"
    ),
    AGE = list(
      description = "Age at informed consent",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Pre-selected (Supplementary Table 3) but not retained in the final model.",
      source_name = "Age"
    ),
    REGION_NORTHAMERICA = list(
      description = "Enrolled in the USA or Canada",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (outside North America)",
      notes = paste(
        "Statistically significant on V2/F in the forward-inclusion /",
        "backward-elimination search but deliberately excluded from the final",
        "model (Supplementary Methods); likewise a study effect on V2/F."
      ),
      source_name = "North America"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "vilaprisan", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "vilaprisan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vilaprisan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 414L,
    n_studies = 4L,
    n_observations = 2717L,
    age_range = "21-50 years",
    age_median = "41 years",
    weight_range = "37-153 kg",
    weight_median = "67 kg",
    bmi_range = "16.9-58.8 kg/m^2 (median 24.7)",
    sex_female_pct = 100,
    race_ethnicity = c(White = 70.8, Asian = 13.8, Black = 12.6, Hispanic = 2.4, Other = 0.5),
    disease_state = "Healthy premenopausal women (two phase 1 studies) and women with uterine fibroids and heavy menstrual bleeding (ASTEROID 1, ASTEROID 2)",
    dose_range = "0.1-5 mg oral vilaprisan once daily for 12 weeks (ASTEROID 2: 2 mg for up to 24 weeks)",
    regions = "Europe, North America, Asia",
    notes = paste(
      "Phase 1 PoC (n = 57, 1051 samples), phase 1 PD (n = 67, 819),",
      "ASTEROID 1 (n = 217, 600) and ASTEROID 2 (n = 73, 247); Sutter 2022",
      "Table 1 and Supplementary Table 4 (placebo-treated subjects excluded).",
      "NONMEM FOCE-I."
    )
  )

  ini({
    # Supplementary Table 6, final popPK model column. CL/F and V2/F apply to
    # a non-obese 67 kg subject.
    lka <- log(0.496); label("Absorption rate constant (1/h)") # Suppl. Table 6 'ka' = 0.496 1/h (RSE 11.8%)
    ltlag <- log(0.134); label("Absorption lag time (h)") # Suppl. Table 6 'AL1' = 0.134 h (RSE 30.8%)
    lcl <- log(13.4); label("Apparent clearance CL/F, BMI < 30 kg/m^2 (L/h)") # Suppl. Table 6 'CL/F' = 13.4 L/h (RSE 2.30%)
    lvc <- log(92.1); label("Apparent central volume V2/F at 67 kg (L)") # Suppl. Table 6 'V2/F' = 92.1 L (RSE 14.3%), footnote b: 67 kg subject
    lvp <- log(472); label("Apparent peripheral volume V3/F (L)") # Suppl. Table 6 'V3/F' = 472 L (RSE 9.36%)
    lq <- log(38.7); label("Apparent intercompartmental clearance Q/F (L/h)") # Suppl. Table 6 'Q/F' = 38.7 L/h (RSE 5.09%)

    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V2/F (unitless)") # Suppl. Table 6 'Exponent for V2/F scaling' = 1 fixed
    cov_bmi_cl <- 0.773; label("Multiplicative factor on CL/F for BMI >= 30 kg/m^2 (unitless)") # Suppl. Table 6 'FBMI_GE30_CL' = 0.773 (RSE 5.19%)

    # Omega variances; Suppl. Table 6 footnote a: CV% = sqrt(exp(omega^2) - 1) * 100.
    etalcl ~ 0.142 # Suppl. Table 6 'CL/F (omega^2)' = 0.142 (CV 39.1%, shrinkage 8.80%)
    etalvc ~ 0.296 # Suppl. Table 6 'V2/F (omega^2)' = 0.296 (CV 58.7%, shrinkage 35.7%)

    # Sigma variances; Suppl. Table 6 footnote a: CV% = sqrt(sigma^2) * 100.
    propSd <- 0.308; label("Proportional residual SD, phase 1 PD study and ASTEROID 1 and 2 (fraction)") # Suppl. Table 6 'prop_2' sigma^2 = 0.095, CV 30.8%
    propSd_Cc_vila_poc <- 0.235; label("Proportional residual SD, phase 1 proof-of-concept study (fraction)") # Suppl. Table 6 'prop_1' sigma^2 = 0.055, CV 23.5%
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * cov_bmi_cl^(BMI >= 30)
    vc <- exp(lvc + etalvc) * (WT / 67)^cov_wt_vc
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- exp(ltlag)

    # Dose in mg and volume in L give mg/L; x1000 for ug/L (the AUC unit of the
    # exposure-response analysis is ug*h/L).
    Cc <- 1000 * central / vc

    propSd_eff <- propSd * (1 - STUDY_VILA_POC) + propSd_Cc_vila_poc * STUDY_VILA_POC
    Cc ~ prop(propSd_eff)
  })
}
