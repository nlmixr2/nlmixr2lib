FDA_2016_reslizumab_fev1 <- function() {
  description <- paste(
    "Sigmoid Emax time-course exposure-response model for FEV1 with",
    "intravenous reslizumab in patients with asthma (4 studies, n = 955):",
    "FEV1 = baseline + Emax * week^S / (T50^S + week^S), with age, sex and",
    "race effects on the baseline and a maximum response that falls with",
    "baseline BMI and rises linearly with the steady-state average reslizumab",
    "concentration (Cav,ss); additive inter-individual variability on the",
    "baseline and Emax, lognormal on the Hill coefficient, additive residual",
    "error. No PK layer: Cav,ss is supplied as the CAV covariate. Sponsor",
    "(Teva) Report CP-15-001, as printed in FDA BLA 761033 Clinical",
    "Pharmacology Review p. 91 and Table 12."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(Pediatric Clinical Pharmacology Review, PREA): BLA 761033 ORIG-1",
    "(Cinqair / reslizumab; applicant Teva). Reference ID 3861614; approval",
    "2016-03-23. Section 4.2 Appendix - Pharmacometrics Review, Section 1.1.5",
    "(equations, p. 91), Section 2.2.2, Table 12 (sponsor Report CP-15-001,",
    "page 11) and Section 3.4 (p. 105). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/761033%20reslizumab%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2016_reslizumab"
  units <- list(
    time = "week",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "FEV1 (L)"
  )

  covariateData <- list(
    CAV = list(
      description = "Steady-state average serum reslizumab concentration Cav,ss for the patient's regimen; 0 for placebo",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual Cav,ss predicted by the sponsor population PK model",
        "(modellib('FDA_2016_reslizumab')); constant within a patient. Median",
        "Cav,ss 0, 4.8 and 44.2 ug/mL for placebo, 0.3 and 3 mg/kg every 4 weeks",
        "(Review p. 91). Enters Emax linearly and uncentred."
      ),
      source_name = "Cav,ss"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear additive effect on baseline FEV1 centred on 47 years (Review p. 91).",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Sex; 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Additive shift on baseline FEV1 (Review p. 91 defines SEXF as 1 = female, 0 = male).",
      source_name = "SEXF"
    ),
    RACE_BLACK = list(
      description = "1 = Black, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White when RACE_ASIAN and RACE_OTHER are also 0)",
      notes = "Additive shift on baseline FEV1.",
      source_name = "RACB"
    ),
    RACE_ASIAN = list(
      description = "1 = Asian, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White when RACE_BLACK and RACE_OTHER are also 0)",
      notes = "Additive shift on baseline FEV1.",
      source_name = "RACA"
    ),
    RACE_OTHER = list(
      description = "1 = race other than White, Black or Asian, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White when RACE_BLACK and RACE_ASIAN are also 0)",
      notes = "Additive shift on baseline FEV1. Review p. 91: 'RACO is for non-White, non-Black, and non-Asian'.",
      source_name = "RACO"
    ),
    BMI = list(
      description = "Baseline body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the placebo (Cav,ss-independent) part of Emax, centred on 27 kg/m^2 (Review p. 91).",
      source_name = "BMI"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested and not retained (Review Section 2.2.2), with concomitant leukotriene antagonists, anticholinergics and theophylline."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 955L,
    n_studies = 4L,
    n_observations = "27431 FEV1 measurements",
    disease_state = "Asthma (Studies 290, 10, 3081 and 3082)",
    dose_range = "Intravenous reslizumab 0.3, 1 or 3 mg/kg (every 4 weeks in Phase 3; every 12 weeks in Study 290) and placebo",
    age_median = "47 years",
    notes = paste(
      "Fitted by the sponsor (Teva) in NONMEM. The FDA reviewer re-ran the",
      "model and found that fixing the Cav,ss slope to 0 raised the objective",
      "function by 17.635 (Review p. 105)."
    )
  )

  ini({
    # Baseline FEV1 (L): Review p. 91 equation and Table 12 (p. 101 / PDF p. 98).
    rbase <- 2.48; label("Baseline FEV1 for a 47-year-old White male (L)") # Table 12 'BL: baseline FEV1 (L)' 2.48 (%SEM 1.47); p. 91 equation
    cov_age_rbase <- -0.0237; label("Change in baseline FEV1 per year of age above 47 (L/year)") # Table 12 'BL: slope for age on baseline FEV1 (L/y)' -0.0237 (%SEM 5.99)
    cov_sexf_rbase <- -0.597; label("Additive shift in baseline FEV1 for females (L)") # Table 12 'BL: additive shift for sex' -0.597 (%SEM 6.79)
    cov_race_black_rbase <- -0.387; label("Additive shift in baseline FEV1 for Black race (L)") # Table 12 'BL: additive shift for black race' -0.387 (%SEM 22.9)
    cov_race_asian_rbase <- -0.527; label("Additive shift in baseline FEV1 for Asian race (L)") # Table 12 'BL: additive shift for Asian race' -0.527 (%SEM 10.7)
    cov_race_other_rbase <- -0.340; label("Additive shift in baseline FEV1 for other race (L)") # Table 12 'BL: additive shift for other race' -0.340 (%SEM 19.1)

    # Maximum FEV1 response (L).
    emax <- 0.171; label("Cav,ss-independent maximum FEV1 response at BMI 27 kg/m^2 (L)") # Table 12 'EMAX: maximum FEV1 response (L)' 0.171 (%SEM 16.3)
    cov_bmi_emax <- -2.22; label("Power exponent of BMI/27 on the Cav,ss-independent Emax (unitless)") # Table 12 'EMAX: power for BMI on Emax' -2.22 (%SEM 20.8)
    cov_cav_emax <- 0.003379; label("Slope of Emax on Cav,ss (L/(ug/mL))") # p. 91 equation and p. 105 text 0.003379; Table 12 prints 0.00379 (%SEM 24.2), see vignette

    # Time course.
    let50 <- log(13.3); label("Time to half-maximal response T50 (week)") # Table 12 'T50: time to half maximal response (weeks)' 13.3 (%SEM 9.21); p. 91 equation
    lhill <- log(0.275); label("Hill coefficient S of the time course (unitless)") # Table 12 'S: Hill coefficient' 0.275 (%SEM 8.49); p. 91 equation

    # Inter-individual variability. Table 12 prints 'SD' for the baseline and
    # Emax (additive, in L) and '%CV' for S (lognormal).
    etarbase ~ 0.3025 # Table 12 BL IIV '0.550 SD' (%SEM 5.19) -> 0.550^2, additive (L)
    etaemax ~ 0.2830 # Table 12 EMAX IIV '0.532 SD' (%SEM 12.7) -> 0.532^2, additive (L)
    etalhill ~ 1.376 # Table 12 S IIV '172 %CV' (%SEM 10.2) -> log(1 + 1.72^2) = 1.376

    addSd_FEV1 <- 0.236; label("Additive residual SD on FEV1 (L)") # Table 12 'Additive residual error' 0.0558 (0.236 SD)
  })
  model({
    fev1_bl <- rbase + cov_age_rbase * (AGE - 47) + cov_sexf_rbase * SEXF +
      cov_race_black_rbase * RACE_BLACK + cov_race_asian_rbase * RACE_ASIAN +
      cov_race_other_rbase * RACE_OTHER + etarbase
    emax_i <- emax * (BMI / 27)^cov_bmi_emax + cov_cav_emax * CAV + etaemax
    et50 <- exp(let50)
    hill <- exp(lhill + etalhill)

    # time is weeks since the first dose (Review p. 91: Week_ij).
    FEV1 <- fev1_bl + emax_i * time^hill / (et50^hill + time^hill)
    FEV1 ~ add(addSd_FEV1)
  })
}
