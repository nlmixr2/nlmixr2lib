Koomen_2020_dapagliflozin_gti <- function() {
  description <- paste(
    "Repeated time-to-event (RTTE) model for genital tract infections in",
    "adults with type 2 diabetes treated with dapagliflozin or placebo, pooled",
    "from three phase III trials (Koomen 2020). Weibull hazard on the time",
    "since the subject's previous infection (or since study start),",
    "h = lam * shp * D * (lam * tsince + 1e-6)^(shp * D - 1), in which",
    "dapagliflozin lowers the Weibull shape through D = 1 - AUC / (C50 + AUC)",
    "of the per-subject steady-state 24 h AUC (AUC_DAPA); the 1e-6 offset is",
    "part of the fitted model and bounds the hazard, so the 24-week event",
    "probability peaks near 600 ng*h/mL. Female sex raises the scale lam and",
    "non-European enrolment multiplies the hazard. No inter-individual",
    "variability. The cumulative hazard is an ODE state and the survivor",
    "function is exposed."
  )
  reference <- paste(
    "Koomen JV, Stevens J, Heerspink HJL.",
    "Exposure-response relationships of dapagliflozin on cardiorenal risk",
    "markers and adverse events: A pooled analysis of 13 phase II/III trials.",
    "Br J Clin Pharmacol. 2020;86(11):2192. doi:10.1111/bcp.14318."
  )
  vignette <- "Koomen_2020_dapagliflozin"
  units <- list(
    time = "h",
    dosing = "n/a (no drug-dosing events; dapagliflozin exposure enters through the per-subject AUC_DAPA covariate)",
    concentration = "n/a (cumhaz is a dimensionless cumulative hazard and sur a probability)"
  )

  covariateData <- list(
    AUC_DAPA = list(
      description = "Model-predicted steady-state 24 h dapagliflozin AUC of the subject, supplied as a drug-exposure covariate.",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Median of 1000 simulations per subject from the van der Walt 2013",
        "population PK model (modellib('vanderWalt_2013_dapagliflozin')).",
        "0 for placebo. The model divides it by 1000 (AUC = AUCMED/1000), so",
        "lec50 is in ug*h/mL."
      ),
      source_name = "AUCMED"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Source column SEX is coded 1 = male, 2 = female; the code uses (SEX - 1) = SEXF directly. Female multiplies the Weibull scale lam by exp(cov_sexf_lam_haz).",
      source_name = "SEX"
    ),
    REGION_EUROPE = list(
      description = "Enrolment region, 1 = Europe, 0 = outside Europe",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (Europe)",
      notes = paste(
        "Source column REGION coded 1-4 with 3 = European and 1, 2, 4 =",
        "non-European, so REGION_EUROPE = (REGION == 3). The hazard of a",
        "non-European subject is multiplied by exp(cov_region_europe_haz); the",
        "effect is applied as exp(cov_region_europe_haz * (1 - REGION_EUROPE))",
        "so that the published value keeps its sign and the European",
        "reference keeps the published scale."
      ),
      source_name = "REGION"
    ),
    T_PREV_EVENT_CLOCK = list(
      description = "Time on the model clock of the subject's most recent previous genital tract infection, 0 before the first one.",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The source NONMEM code integrates the hazard on T - TP, where TP is",
        "reset to 0 for each new subject (IF(NEWIND.NE.2) TP = 0) and moves",
        "to the event time after each event. Supply it as a step function of",
        "time (constant between events, last observation carried forward);",
        "for a forward simulation without simulated events, set it to 0 so",
        "the hazard runs on time since study start."
      ),
      source_name = "TP"
    )
  )

  paper_specific_parameters <- c("lgam_haz")

  compartmentData <- list(
    cumhaz = list(
      analyte = "Cumulative hazard of a genital tract infection",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2430L,
    n_subjects_pooled = 7005L,
    n_studies = 3L,
    studies = "MB102014 (add-on to metformin), MB102067 and MB102080 (T2D with cardiovascular disease, usual care); the only included trials whose datasets held adverse-event information.",
    age_mean_sd = "57.9 (10.4) years (Table 2, all 7005 pooled subjects; not reported for the RTTE subset)",
    sex_female_pct = 44.7,
    race_ethnicity = c(Caucasian = 85.4, Asian = 7.6, `African American` = 3.4, Other = 3.6),
    disease_state = "Adults with type 2 diabetes mellitus.",
    dose_range = "Placebo or dapagliflozin 2.5, 5 or 10 mg once daily in the three RTTE trials (Table 1).",
    regions = "Multinational; European versus non-European enrolment is a covariate.",
    n_events = "87 genital tract infections in 77 patients over the 24-week study period.",
    notes = "Model in Supplement 7 (code and Supplemental Table 7), Laplacian estimation in NONMEM 7.3. The data time scale is days (see the vignette); the model clock here is hours."
  )

  ini({
    llam_haz <- log(7.26e-6 / 1000 / 24); label("Weibull scale lam of the infection hazard for a male (1/h)") # Supplemental Table 7 theta1 'Baseline' = 7.26e-6 (RSE 50.93%); LAM = BASE/1000 per day, divided by 24 for per-hour time
    lgam_haz <- log(0.3591); label("Weibull shape of the infection hazard without drug (unitless)") # Supplemental Table 7 theta2 'Shape' = 0.3591 (RSE 11.42%)
    lec50 <- log(0.164); label("AUC halving the Weibull shape, on the AUC_DAPA/1000 scale (ug*h/mL)") # Supplemental Table 7 theta3 'C50' = 0.164 (RSE 39.07%)
    cov_region_europe_haz <- 0.9329; label("Log hazard ratio for non-European versus European enrolment (unitless)") # Supplemental Table 7 theta4 'Covariate Region' = 0.9329 (RSE 37.23%)
    cov_sexf_lam_haz <- 1.39; label("Log multiplier of the Weibull scale lam for a female (unitless)") # Supplemental Table 7 theta5 'Covariate Sex' = 1.39 (RSE 72.42%)

    # The source fits the RTTE likelihood directly, so there is no
    # observation-error model to translate. This placeholder additive residual
    # on the survivor function lets nlmixr2 accept the model for forward
    # simulation; it is not from the source.
    addSd <- 0.001; label("Placeholder additive residual error on the survivor-function output sur (unitless)")
  })

  model({
    auc <- AUC_DAPA / 1000

    # Supplement 7 code. BASE = THETA(1) * EXP(ETA(1)) * EXP(COV2) with the
    # eta held at 0; LAM = BASE / 1000.
    lam <- exp(llam_haz + cov_sexf_lam_haz * SEXF)
    shp <- exp(lgam_haz)
    drug <- 1 - auc / (exp(lec50) + auc)
    cov_region <- cov_region_europe_haz * (1 - REGION_EUROPE)

    # DEL = 1E-6 is part of the fitted hazard, not only a guard against
    # 0^(negative) at tsince = 0: with shp * drug < 1 it caps the hazard near
    # each reset and makes the event probability fall at high exposure.
    del <- 1e-6
    tsince <- t - T_PREV_EVENT_CLOCK
    hazard <- lam * shp * drug * (lam * tsince + del)^(shp * drug - 1) * exp(cov_region)

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0

    # Probability of no infection since the start of the integration window.
    sur <- exp(-cumhaz)
    sur ~ add(addSd)
  })
}
