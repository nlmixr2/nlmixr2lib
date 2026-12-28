Koomen_2020_dapagliflozin_uti <- function() {
  description <- paste(
    "Repeated time-to-event (RTTE) model for urinary tract infections in",
    "adults with type 2 diabetes treated with dapagliflozin or placebo, pooled",
    "from three phase III trials (Koomen 2020). Weibull hazard on the time",
    "since the subject's previous infection (or since study start),",
    "h = lam * shp * (lam * tsince + 1e-6)^(shp - 1) * exp(covariates) *",
    "exp(slope * AUC), with a log-linear effect of the per-subject",
    "steady-state 24 h dapagliflozin AUC (AUC_DAPA). Female sex raises the",
    "Weibull shape tenfold; the number of previous infections, European",
    "enrolment and ACE-inhibitor use act on the log hazard. No",
    "inter-individual variability. The cumulative hazard is an ODE state and",
    "the survivor function is exposed."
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
        "cov_auc_dapa_haz is per ug*h/mL."
      ),
      source_name = "AUCMED"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Source column SEX is coded 1 = male, 2 = female; the code uses (SEX - 1) = SEXF directly. Female multiplies the Weibull shape by 1 + cov_sexf_gam_haz.",
      source_name = "SEX"
    ),
    REGION_EUROPE = list(
      description = "Enrolment region, 1 = Europe, 0 = outside Europe",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (outside Europe)",
      notes = "Source column REGION coded 1-4 with 3 = European and 1, 2, 4 = non-European, so REGION_EUROPE = (REGION == 3). European enrolment adds cov_region_europe_haz to the log hazard.",
      source_name = "REGION"
    ),
    CONMED_ACEI = list(
      description = "Use of an angiotensin-converting enzyme inhibitor, 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ACE inhibitor)",
      notes = "Adds cov_conmed_acei_haz to the log hazard (Supplement 8 code COV4 = ACEYN*THETA(7)).",
      source_name = "ACEYN"
    ),
    T_PREV_EVENT_CLOCK = list(
      description = "Time on the model clock of the subject's most recent previous urinary tract infection, 0 before the first one.",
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
    ),
    N_PREV_EVENT = list(
      description = "Number of the subject's previous urinary tract infections during the study.",
      units = "(count)",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Source SCOUNT, the previous-infection counter, reset to 0 for each new",
        "subject (IF(NEWIND.NE.2) SCOUNT = 0) and incremented after each",
        "event. Enters linearly on the log hazard (COV2 = SCOUNT*THETA(4)),",
        "so each previous infection multiplies the hazard by",
        "exp(cov_n_prev_event_haz). Set to 0 for a forward simulation without",
        "simulated events."
      ),
      source_name = "SCOUNT"
    )
  )

  paper_specific_parameters <- c("lgam_haz")

  compartmentData <- list(
    cumhaz = list(
      analyte = "Cumulative hazard of a urinary tract infection",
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
    n_events = "108 urinary tract infections in 92 patients over the 24-week study period.",
    notes = "Model in Supplement 8 (code and Supplemental Table 8), Laplacian estimation in NONMEM 7.3. The data time scale is days (see the vignette); the model clock here is hours."
  )

  ini({
    llam_haz <- log(4.14e-5 / 1000 / 24); label("Weibull scale lam of the infection hazard (1/h)") # Supplemental Table 8 theta1 'Baseline' = 4.14e-5 (RSE 35.7%); LAM = BASE/1000 per day, divided by 24 for per-hour time
    lgam_haz <- log(0.0084); label("Weibull shape of the infection hazard for a male (unitless)") # Supplemental Table 8 theta2 'Shape' = 0.0084 (RSE 27.3%)
    cov_sexf_gam_haz <- 9.2; label("Fractional increase of the Weibull shape for a female (unitless)") # Supplemental Table 8 theta3 'Covariate sex' = 9.2 (RSE 33.2%); SHP = THETA(2)*(1 + (SEX-1)*THETA(3))
    cov_n_prev_event_haz <- 0.9286; label("Log hazard ratio per previous urinary tract infection (unitless)") # Supplemental Table 8 theta4 'Covariate previous infection' = 0.9286 (RSE 20.1%)
    cov_region_europe_haz <- -1.22; label("Log hazard ratio for European versus non-European enrolment (unitless)") # Supplemental Table 8 theta5 'Covariate region' = -1.22 (RSE 23.0%)
    cov_auc_dapa_haz <- 0.6366; label("Log hazard ratio per unit of AUC_DAPA/1000 (mL/(ug*h))") # Supplemental Table 8 theta6 'Drug effect' = 0.6366 (RSE 41.9%)
    cov_conmed_acei_haz <- 0.5068; label("Log hazard ratio for ACE-inhibitor use (unitless)") # Supplemental Table 8 theta7 'Covariate ACE' = 0.5068 (RSE 39.4%)

    # The source fits the RTTE likelihood directly, so there is no
    # observation-error model to translate. This placeholder additive residual
    # on the survivor function lets nlmixr2 accept the model for forward
    # simulation; it is not from the source.
    addSd <- 0.001; label("Placeholder additive residual error on the survivor-function output sur (unitless)")
  })

  model({
    auc <- AUC_DAPA / 1000

    # Supplement 8 code. BASE = THETA(1) * EXP(ETA(1)) with the eta held at 0;
    # LAM = BASE / 1000.
    lam <- exp(llam_haz)
    shp <- exp(lgam_haz) * (1 + cov_sexf_gam_haz * SEXF)
    loghr <- cov_n_prev_event_haz * N_PREV_EVENT +
      cov_region_europe_haz * REGION_EUROPE +
      cov_conmed_acei_haz * CONMED_ACEI +
      cov_auc_dapa_haz * auc

    # DEL = 1E-6 is part of the fitted hazard (it bounds the hazard near each
    # reset), so it is kept as published.
    del <- 1e-6
    tsince <- t - T_PREV_EVENT_CLOCK
    hazard <- lam * shp * (lam * tsince + del)^(shp - 1) * exp(loghr)

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0

    # Probability of no infection since the start of the integration window.
    sur <- exp(-cumhaz)
    sur ~ add(addSd)
  })
}
