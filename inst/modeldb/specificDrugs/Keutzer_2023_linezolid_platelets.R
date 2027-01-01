Keutzer_2023_linezolid_platelets <- function() {
  description <- paste(
    "Indirect-response model of thrombocyte (platelet) counts during and",
    "after linezolid treatment in adults with multidrug- or extensively",
    "drug-resistant tuberculosis (Keutzer 2023). Linezolid inhibits",
    "thrombocyte production linearly in the time-varying model-predicted",
    "daily linezolid AUC0-24h: dPLT/dt = kin * (1 - slope * AUC) - kout * PLT",
    "with kout = kin / baseline. A two-class mixture assigns each patient a",
    "positive slope (subpopulation 1, decreasing counts, 92.7%) or a",
    "negative slope (subpopulation 2, increasing counts, 7.3%); age acts",
    "linearly on the slope. Inter-individual variability on kin, baseline,",
    "slope (shared by both classes) and on the proportional residual error.",
    "The exposure driver AUC_LINEZOLID_TOTAL is supplied as a data column",
    "(predicted from the Mockeliunas 2022 population PK model,",
    "modellib('Mockeliunas_2022_linezolid'))."
  )
  reference <- paste(
    "Keutzer L, Mockeliunas L, Sturkenboom MGG, Bolhuis MS, Akkerman OW,",
    "Simonsson USH (2023). Derivation and Clinical Utility of Safety Targets",
    "for Linezolid-Related Adverse Events in Drug-Resistant Tuberculosis",
    "Treatment. Pharmaceuticals (Basel) 16(11):1575.",
    "doi:10.3390/ph16111575.",
    "Exposure driver AUC_LINEZOLID_TOTAL from the upstream popPK model",
    "modellib('Mockeliunas_2022_linezolid') (doi:10.3390/pharmaceutics14040753).",
    sep = " "
  )
  vignette <- "Keutzer_2023_linezolid"
  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; the exposure driver is the AUC_LINEZOLID_TOTAL data column, in mg*h/L)",
    concentration = "10^9/L (thrombocyte count)"
  )

  compartmentData <- list(
    PLT = list(
      analyte = "thrombocytes (platelets)",
      units = "10^9/L",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_LINEZOLID_TOTAL = list(
      description = "Model-predicted total linezolid plasma AUC over 0-24 h on the current treatment day.",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Required, time-varying input. Keutzer 2023 Section 4.2 predicted it",
        "for every treatment day from the empirical Bayes estimates of the",
        "Mockeliunas 2022 linezolid population PK model",
        "(modellib('Mockeliunas_2022_linezolid')), so it follows dose changes",
        "and the time-dependent auto-inhibition of clearance. TOTAL (bound +",
        "unbound) plasma concentration. Set to 0 once linezolid is stopped,",
        "which lets the count recover. The typical 70 kg patient reaches",
        "about 117 mg*h/L at 600 mg once daily and 236 mg*h/L at 1200 mg",
        "once daily. Not the free hollow-fiber exposure of AUC_LINEZOLID."
      ),
      source_name = "AUC0-24h"
    ),
    AGE = list(
      description = "Age at admission (years).",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear effect on the drug slope, centred at 32 years. Methods",
        "4.3.1 centres continuous covariates on the median, which is not",
        "printed; 32 years is the mean of Table 1 (range 15-70)."
      ),
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 73L,
    n_studies = 1L,
    age_range = "15-70 years (mean 32) in the full 75-patient data set (Table 1)",
    weight_range = "35.3-88.9 kg (mean 60.7) in the full 75-patient data set (Table 1)",
    sex_female_pct = 44,
    race_ethnicity = "WHO region of birth (75 patients): European 37%, Eastern Mediterranean 23%, African 15%, Western Pacific 15%, South-East Asia 8%, Americas 3% (Table 1)",
    disease_state = "Multidrug- or extensively drug-resistant tuberculosis treated with linezolid in combination with other antituberculosis drugs",
    dose_range = "Linezolid 150-1200 mg daily (starting doses 600 or 1200 mg daily; 63% of patients had a dose reduction), median treatment 182 days (16-611)",
    regions = "Netherlands (TB Center Beatrixoord, University Medical Center Groningen), 2007-2021",
    notes = paste(
      "Retrospective therapeutic-drug-monitoring cohort of 75 patients; 2",
      "with thrombocytopenia at the start of linezolid were excluded, leaving",
      "73, of whom 15 (21%) developed thrombocytopenia (< 150 x 10^9/L) and",
      "1 (1%) severe thrombocytopenia (< 50 x 10^9/L) (Table 2).",
      "Thrombocyte counts during and after treatment were modelled; the",
      "baseline is the pre-treatment count closest to the start of",
      "linezolid. Fitted with FOCE-I in NONMEM 7.4.3 using $MIXTURE."
    )
  )

  ini({
    lkin <- log(6.72)
    label("Zero-order thrombocyte production rate kin (10^9/L/day)")
    # Table 4 row 'kin (10^9/L/day) Zero-order input rate' = 6.72 (90% CI 0.60-12.83)

    lrbase <- log(279)
    label("Baseline thrombocyte count (10^9/L)")
    # Table 4 row 'base (10^9/L) Baseline thrombocyte count' = 279 (261.87-296.14)

    lkinhib_cohort1 <- log(0.0022)
    label("Linear inhibition of thrombocyte production per unit AUC0-24h, subpopulation 1 (L/(mg*h))")
    # Table 4 row 'Slope1 (mg-1*L*h-1) Linear drug effect for patients belonging to subpopulation 1' = 0.0022 (0.001-0.003)

    kinhib_cohort2 <- -0.0027
    label("Linear inhibition of thrombocyte production per unit AUC0-24h, subpopulation 2 (negative = stimulation) (L/(mg*h))")
    # Table 4 row 'Slope2 (mg-1*L*h-1) Linear drug effect for patients belonging to subpopulation 2' = -0.0027 (-0.004 to -0.001)

    cov_age_kinhib <- 0.0206
    label("Linear effect of age on the drug slope, centred at 32 years (1/year)")
    # Table 4 row 'betaAge Age effect on slope' = 0.0206 (0-0.048); form 1 + beta * (AGE - median) of Methods 4.3.1

    p_cohort2 <- 0.073
    label("Mixture probability of subpopulation 2 (increasing thrombocyte counts) (fraction)")
    # Table 4 row 'p Proportion of patients belonging to subpopulation 2' = 0.073 (0-0.17)

    # Table 4 'IIV' column. Its footnote says 'coefficient of variation', but
    # the values are variances of the log-normal etas: read as variances they
    # reproduce the Table 6 / Table S2 thrombocytopenia targets and the
    # Results 2.2.4 dose-group percentages, read as CVs they predict about 1%
    # thrombocytopenia at AUC 111 mg*h/L instead of 20% (vignette).
    etalkin ~ 1.82
    # Table 4 row 'kin' IIV = 1.82 (0.86-2.78), variance
    etalrbase ~ 0.0789
    # Table 4 row 'base' IIV = 0.0789 (0.05-0.11), variance
    etalkinhib ~ 0.18
    # Table 4 rows 'Slope1' and 'Slope2' IIV = 0.18 (0.04-0.32), one variance shared by both subpopulations (Results 2.2.2)
    etapropSd ~ 0.103
    # Table 4 row 'epsilon' IIV = 0.103 (0.05-0.15), variance of the eta on the residual error

    propSd <- sqrt(0.0207)
    label("Proportional residual error SD before the per-patient modifier (fraction)")
    # Table 4 row 'epsilon (%) Proportional residual error' = 2.07 (1.58-2.57), read as a variance of 2.07 x 10^-2 (vignette Assumptions)
  })

  model({
    kin <- exp(lkin + etalkin)
    rbase <- exp(lrbase + etalrbase)
    kout <- kin / rbase

    # Two-class $MIXTURE on the drug slope. mix() draws the class per subject
    # at simulation time: subpopulation 2 (increasing counts) with
    # probability p_cohort2, otherwise subpopulation 1. A 'mixest' data column
    # (1 = subpopulation 2, 2 = subpopulation 1) pins the class.
    kinhib_typ <- mix(kinhib_cohort2, p_cohort2, exp(lkinhib_cohort1))

    # Age acts linearly on the slope; one exponential eta is shared by both
    # subpopulations, so the sign of the slope is preserved.
    kinhib <- kinhib_typ * (1 + cov_age_kinhib * (AGE - 32)) * exp(etalkinhib)

    # Equation (6): linezolid inhibits thrombocyte production linearly in
    # the daily AUC0-24h. kout = kin / base keeps the pre-treatment steady
    # state at the baseline.
    d/dt(PLT) <- kin * (1 - kinhib * AUC_LINEZOLID_TOTAL) - kout * PLT
    PLT(0) <- rbase

    # Proportional residual error with inter-individual variability on its
    # magnitude (Results 2.2.2, 'IIV in ... residual error').
    propSd_i <- propSd * exp(etapropSd)
    PLT ~ prop(propSd_i)
  })
}
