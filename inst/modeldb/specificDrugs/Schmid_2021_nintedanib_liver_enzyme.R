Schmid_2021_nintedanib_liver_enzyme <- function() {
  description <- paste(
    "Exposure-safety time-to-first-event model for liver enzyme elevations",
    "(first ALT and/or AST elevation to at least 3 x ULN within 52 weeks) under",
    "nintedanib in adults with chronic fibrosing interstitial lung disease",
    "(Schmid 2021; pooled TOMORROW, INPULSIS-1/2, SENSCIS and INBUILD trials).",
    "Weibull baseline hazard h0(t) = lambda * gamma * t^(gamma - 1) multiplied",
    "by a log-linear drug effect exp(slope * log(1 + CTROUGH)), where CTROUGH is",
    "the population-PK-predicted steady-state pre-dose nintedanib plasma",
    "concentration (ng/mL) and the slope is scaled by (1 + cov_sexf_slope) for",
    "females and by (1 + cov_study_inbuild_slope) for INBUILD subjects. No",
    "inter-individual variability; the output is the event-free survival",
    "probability. Sister model for diarrhea from the same paper:",
    "modellib('Schmid_2021_nintedanib_diarrhea')."
  )
  reference <- paste(
    "Schmid U, Weber B, Sarr C, Freiwald M.",
    "Exposure-safety analyses of nintedanib in patients with chronic",
    "fibrosing interstitial lung disease.",
    "BMC Pulm Med. 2021;21:244.",
    "doi:10.1186/s12890-021-01598-0. PMCID PMC8293560.",
    "Parameter values are the final-model estimates in Table 4 (2014 INBUILD",
    "reference ranges for ALT and AST).",
    sep = " "
  )
  vignette <- "Schmid_2021_nintedanib_exposure_safety"

  paper_specific_parameters <- c(
    "lgam_haz"
  )

  units <- list(
    time = "day",
    dosing = "(no dose events; nintedanib exposure enters through the CTROUGH covariate column, in ng/mL)",
    concentration = "probability (the model output `sur` is the probability of remaining free of a liver enzyme elevation, not a drug concentration)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "liver enzyme elevation hazard",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Population-PK-predicted steady-state pre-dose (trough) nintedanib plasma concentration, the exposure driver of the log-linear drug effect on the hazard.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL nintedanib plasma concentration; landmark = pre-dose at steady",
        "state (Cpre,ss). Derived as the empirical-Bayes dose-normalised",
        "Cpre,ss from the IPF population PK model of Schmid et al., Pulm",
        "Pharmacol Ther 2018 (Schmid 2021 reference 10; not packaged -- the",
        "related NSCLC + IPF model is modellib('Schmid_2017_nintedanib'),",
        "whose output is in nmol/L, not ng/mL) multiplied by the actual single dose taken",
        "on each day, so the column is TIME-VARYING within a subject: it steps",
        "with dose reductions and is 0 during treatment interruptions and for",
        "every placebo subject (Schmid 2021 Methods, 'Safety endpoints and",
        "exposure metrics'). Enters the hazard as exp(slope * log(1 + CTROUGH)),",
        "so CTROUGH = 0 gives the placebo (Weibull baseline) hazard. Observed",
        "median at 150 mg BID about 10.5 ng/mL (5th-95th percentile about",
        "6-20 ng/mL; Schmid 2021 Figure 1 and Results)."
      ),
      source_name = "Cpre,ss"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Scales the drug-effect slope by (1 + cov_sexf_slope) in females (Schmid 2021 Table 4 footnote: PH_Gender refers to females and is set to 0 for males). Acts only on the drug effect, so placebo females and males share the same hazard.",
      source_name = "Gender"
    ),
    STUDY_INBUILD = list(
      description = "1 = subject from the INBUILD phase III trial (progressive fibrosing ILD other than IPF); 0 = TOMORROW, INPULSIS-1/2 or SENSCIS.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (TOMORROW, INPULSIS-1, INPULSIS-2 or SENSCIS)",
      notes = "Scales the drug-effect slope by (1 + cov_study_inbuild_slope) for INBUILD subjects (Schmid 2021 Table 4 footnote: PH_Study refers to INBUILD and is set to 0 for TOMORROW, INPULSIS and SENSCIS). The effect arises from the 2014 central-laboratory ALT/AST reference ranges used for the INBUILD primary analysis; with the 2019 updated ranges it was no longer significant (Schmid 2021 Results and Discussion).",
      source_name = "Study (PH_Study)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested in the stepwise covariate analysis on the drug-effect slope; not retained (Schmid 2021 Additional file 1 Tables S3-S5)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested; significant univariately but not after adjusting for sex (Schmid 2021 Results; Additional file 1 Tables S3-S5)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Tested in IPF; significant univariately but not after adjusting for sex (Schmid 2021 Results; Additional file 1 Table S3)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Tested in IPF; significant univariately but not after adjusting for sex (Schmid 2021 Results; Additional file 1 Table S3)."
    ),
    SMOKE = list(
      description = "Smoking status (never vs ex vs current)",
      units = "(categorical)",
      type = "categorical",
      notes = "Tested in IPF; not retained (Schmid 2021 Additional file 1 Table S3)."
    ),
    FVCPP = list(
      description = "Baseline FVC percent predicted (disease severity)",
      units = "% predicted",
      type = "continuous",
      notes = "Tested on the pooled data; not retained (Schmid 2021 Additional file 1 Table S5)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2642L,
    n_studies = 5L,
    age_range = "study means 54-67 years (SD 7.8-12.2)",
    weight_range = "study means 70-82 kg (SD 14.7-17.4)",
    sex_female_pct = NA_real_,
    race_ethnicity = c(White = 66, Asian = 26, Black = 2, Other_or_missing = 5),
    disease_state = paste(
      "Chronic fibrosing interstitial lung disease: idiopathic pulmonary",
      "fibrosis (TOMORROW, INPULSIS-1, INPULSIS-2; n = 1403), systemic",
      "sclerosis-associated ILD (SENSCIS; n = 576) and chronic fibrosing ILDs",
      "with a progressive phenotype other than IPF (INBUILD; n = 663)."
    ),
    dose_range = "Placebo or nintedanib 50, 100 or 150 mg BID orally (TOMORROW); placebo or 150 mg BID (INPULSIS-1/2, SENSCIS, INBUILD); dose reduction and interruption allowed for adverse events.",
    regions = "Multinational (Europe, Asia, North America, rest of the world).",
    notes = paste(
      "Schmid 2021 Table 2 gives baseline demographics per trial. 1515",
      "nintedanib-treated and 1127 placebo subjects; 106 subjects had a liver",
      "enzyme elevation within 52 weeks (Table 3). The overall female",
      "percentage is not reported in the paper. Race percentages are",
      "approximate pooled values computed from Table 2."
    )
  )

  ini({
    # Final exposure-liver enzyme elevation model, Schmid 2021 Table 4 (first
    # block: 2014 reference ranges of ALT and AST for INBUILD). NONMEM
    # $ESTIMATION METHOD = 0 LIKE; time-to-first-event likelihood.
    llam_haz <- log(0.000994)
    label("Weibull scale factor lambda of the baseline hazard; cumulative baseline hazard is lambda * t^gamma with t in days (1/day)") # Table 4: Scale factor lambda = 0.000994 1/day (RSE 37.9%)
    lgam_haz <- log(0.371)
    label("Weibull shape factor gamma of the baseline hazard (unitless)") # Table 4: Shape factor gamma = 0.371 (RSE 11.2%)
    slope <- 0.579
    label("Log-linear drug-effect coefficient PH_Cpre on log(1 + CTROUGH), males in TOMORROW/INPULSIS/SENSCIS (unitless)") # Table 4: Log-linear coefficient of drug effect (male, TOMORROW, INPULSIS, SENSCIS) = 0.579 (RSE 21.8%)
    cov_sexf_slope <- 0.668
    label("Fractional increase of the drug-effect coefficient in females, PH_Gender (unitless)") # Table 4: Gender on log-linear coefficient (female) = 0.668 (RSE 34.1%)
    cov_study_inbuild_slope <- 0.328
    label("Fractional increase of the drug-effect coefficient in INBUILD subjects, PH_Study (unitless)") # Table 4: Study on log-linear coefficient (INBUILD) = 0.328 (RSE 36.6%)

    # The source likelihood is the time-to-event density; this placeholder
    # residual only lets nlmixr2 accept the survival output for simulation.
    addSd <- fixed(0.001)
    label("Placeholder additive residual SD on the survival probability; not from the source (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    lam_haz <- exp(llam_haz)
    gam_haz <- exp(lgam_haz)

    # Table 4 equations: h(t) = lambda * f(Cpre,ss) * gamma * t^(gamma - 1),
    # f(Cpre,ss) = exp(PH_Cpre * log(1 + Cpre,ss) * (1 + PH_Gender) * (1 + PH_Study)).
    drug_eff <- exp(slope * log(1 + CTROUGH) *
      (1 + cov_sexf_slope * SEXF) * (1 + cov_study_inbuild_slope * STUDY_INBUILD))

    # The offset keeps t^(gamma - 1) finite at t = 0 (gamma < 1). It removes
    # lambda * f * del^gamma from the cumulative hazard, which is why it is this
    # small: with gamma = 0.371 that is about 4e-5 of the day-1 value (a 1e-6
    # day offset would remove 0.6%).
    del <- 1e-12
    hazard <- lam_haz * drug_eff * gam_haz * (t + del)^(gam_haz - 1)

    cumhaz(0) <- 0
    d/dt(cumhaz) <- hazard

    # Probability of no liver enzyme elevation (ALT and/or AST >= 3 x ULN) by t.
    sur <- exp(-cumhaz)

    sur ~ add(addSd)
  })
}
