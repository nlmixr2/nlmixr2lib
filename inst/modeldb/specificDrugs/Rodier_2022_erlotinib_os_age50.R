Rodier_2022_erlotinib_os_age50 <- function() {
  description <- paste(
    "Relative-hazard layer of the multivariable Cox proportional-hazards",
    "exposure-EFFICACY model for overall survival (OS) in adults with",
    "EGFR-mutant non-small cell lung cancer treated with first- or",
    "second-line erlotinib (Rodier 2022, n = 41), fitted to test whether",
    "the osimertinib finding was a class effect. Covariates: the",
    "erlotinib trough (HR 1.19 per 100 ng/mL); ECOG performance status >=",
    "2 (HR 2.97); age >= 50 years (HR 0.08 versus younger patients); ex-",
    "or current smoking (HR 2.29 versus non-smokers). This is the variant",
    "with age dichotomised at 50 years; the other is",
    "Rodier_2022_erlotinib_os. The model returns hr against a reference",
    "patient with trough 1387 ng/mL (the cohort median), ECOG 0-1,",
    "younger than 50 years, non-smoker. NO BASELINE HAZARD IS ENCODED: a",
    "Cox regression leaves h0(t) unspecified, so only ratios of hr are",
    "meaningful. Exposure enters as the CTROUGH data column; the",
    "erlotinib population PK model that generated it (Cardoso 2020) is",
    "not in nlmixr2lib."
  )
  reference <- paste(
    "Rodier T, Puszkiel A, Cardoso E, Balakirouchenane D, Narjoz C,",
    "Arrondeau J, Fallet V, Khoudour N, Guidi M, Vidal M, Decleves X,",
    "Csajka C, Alexandre J, Cadranel J, Fabre E, Wislez M, Goldwasser F,",
    "Blanchet B. Exposure-Response Analysis of Osimertinib in Patients with",
    "Advanced Non-Small-Cell Lung Cancer. Pharmaceutics. 2022;14(9):1844.",
    "doi:10.3390/pharmaceutics14091844.",
    "Hazard ratios from Table 7 (multivariate models, risk of death).",
    "Individual erlotinib troughs derive from the population PK model of",
    "Cardoso E, et al. Clin Ther. 2020;42(7):1302-1316,",
    "doi:10.1016/j.clinthera.2020.05.008."
  )
  vignette <- "Rodier_2022_egfr_tki_exposure_response"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH data column)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Mean individual model-predicted steady-state erlotinib trough concentration (Cmin,ss) over the whole treatment period",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma erlotinib (parent only; the OSI-420 metabolite is not",
        "included) at steady state. Rodier 2022 Methods 2.6: Cmin,ss was",
        "predicted from the individual empirical-Bayes parameters of the",
        "Cardoso 2020 erlotinib population PK model at every sampling",
        "occasion and the mean of all occasions was used. That PK model is",
        "not in nlmixr2lib. Enters LINEARLY per 100 ng/mL (Table 7 row",
        "'Cmin,ss/100'), centred here at the cohort median of 1387 ng/mL",
        "(Table 2, Results 3.6); the centring does not change the coefficient."
      ),
      source_name = "Cmin,ss/100"
    ),
    ECOG_GE2 = list(
      description = "Baseline ECOG performance status >= 2 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG performance status 0-1)",
      notes = "Rodier 2022 Methods 2.8 dichotomises ECOG PS as 0-1 versus >= 2; Table 7 row 'ECOG PS >= 2'.",
      source_name = "ECOG PS"
    ),
    SMOKE_NEVER = list(
      description = "Never-smoker indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (non-smoker) is the paper's reference; the ever-smoker side (0 = ex- or current smoker) carries the coefficient",
      notes = paste(
        "Rodier 2022 codes smoking status as non-smoker versus ex-smoker",
        "or current smoker (Methods 2.8), and Table 7 states the hazard",
        "ratio on the ever-smoker side, so the model applies it to",
        "(1 - SMOKE_NEVER), unpaired, as Claret_2014_motesanib_tumorsize_OS",
        "does."
      ),
      source_name = "Smoking status"
    ),
    AGE = list(
      description = "Age at the start of erlotinib",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through the dichotomy (AGE >= 50), formed inside model() (Table 7 row 'Age >= 50'); patients younger than 50 are the paper's reference, so the model's reference patient is younger than 50 although the cohort median is 73.3 years (Table 2).",
      source_name = "Age >= 50"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 41L,
    n_studies = 1L,
    age_range = "median 73.3 years (IQR 60.1-81.1) (Table 2)",
    sex_female_pct = 61,
    race_ethnicity = c(Caucasian = 78, Other = 22),
    disease_state = "EGFR-mutant non-small cell lung cancer treated with erlotinib in the first (61%) or second (39%) line",
    dose_range = "Erlotinib 25-400 mg orally once daily (starting dose 150 mg in 90.2%)",
    regions = "France (Paris)",
    notes = paste(
      "Consecutive patients included between August 2010 and December",
      "2017, a subgroup of the Cardoso 2020 erlotinib PK cohort with",
      "efficacy data (Methods 2.6). Baseline characteristics from Table 2;",
      "the row printed as 'BMI (kg/m2) 61.0 [54.0-72.0]' is evidently body",
      "weight in kg. 95% of patients died and all progressed (Discussion)."
    )
  )

  ini({
    # Rodier 2022 Table 7, 'Multivariate Models', risk of death column,
    # second block (age >= 50 dichotomy). Only hazard ratios with 95% CIs are printed, so each
    # coefficient is the natural log of the printed HR and carries its
    # two-decimal rounding.
    #
    # The ECOG row of this block prints its CI as '1.32-1.30', which
    # cannot bracket 2.97; the point estimate is used as printed and
    # the misprint is recorded in the vignette Errata.
    #
    # NO BASELINE HAZARD IS ENCODED; see the description.
    cov_ctrough_haz <- log(1.19); label("Log hazard ratio for death per 100 ng/mL of the mean steady-state erlotinib trough; HR 1.19 (1/(100 ng/mL))") # Table 7, multivariate, risk of death: 'Cmin,ss/100' HR 1.19 (1.08-1.30), p < 0.001
    cov_ecog_ge2_haz <- log(2.97); label("Log hazard ratio for death with ECOG performance status >= 2 versus 0-1; HR 2.97 (unitless)") # Table 7, multivariate, risk of death: 'ECOG PS >= 2' HR 2.97 (printed 1.32-1.30), p < 0.001
    cov_age_ge50_haz <- log(0.08); label("Log hazard ratio for death at age >= 50 years versus younger; HR 0.08 (unitless)") # Table 7, multivariate, risk of death: 'Age >= 50' HR 0.08 (0.02-0.34), p = 0.001
    cov_smoke_ever_haz <- log(2.29); label("Log hazard ratio for death in ex- or current smokers versus non-smokers; HR 2.29 (unitless)") # Table 7, multivariate, risk of death: 'Smoking status (ex-smoker and current smoker vs. non-smoker)' HR 2.29 (1.12-4.69), p = 0.023
  })

  model({
    # Linear predictor against the reference patient (trough 1387 ng/mL (the cohort median), ECOG 0-1, younger than 50 years, non-smoker);
    # h(t) = h0(t) * hr for an unspecified baseline h0(t).
    lhr <- cov_ctrough_haz * (CTROUGH - 1387) / 100 +
      cov_ecog_ge2_haz * ECOG_GE2 +
      cov_age_ge50_haz * (AGE >= 50) +
      cov_smoke_ever_haz * (1 - SMOKE_NEVER)

    hr <- exp(lhr)
  })
}
