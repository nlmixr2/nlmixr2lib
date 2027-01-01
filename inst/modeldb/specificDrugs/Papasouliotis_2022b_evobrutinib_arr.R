Papasouliotis_2022b_evobrutinib_arr <- function() {
  description <- paste(
    "Cross-sectional negative-binomial exposure-response model of the number of multiple",
    "sclerosis relapses over each patient's time in trial (to week 48) in adults with relapsing",
    "multiple sclerosis given evobrutinib 25 mg q.d., 75 mg q.d. or 75 mg b.i.d. fasted (phase II,",
    "NCT02975349). The mean count is ARR * t, with t the time in trial in years (log offset) and",
    "the annualized relapse rate ARR a steep sigmoid step in the individual model-predicted",
    "evobrutinib AUC0-24 at steady state (AUC_EVOBRUTINIB): 0.52 relapses/year at low exposure",
    "and 0.11 at high exposure, switching at 355 h*ng/mL with a fixed exponent of 100. No random",
    "effects; the AUC can be generated with the companion PK model Papasouliotis_2022b_evobrutinib."
  )
  reference <- paste(
    "Papasouliotis O, Mitchell D, Girard P, Dangond F, Dyroff M. Determination of a clinically",
    "effective evobrutinib dose: Exposure-response analyses of a phase II relapsing multiple",
    "sclerosis study. Clin Transl Sci. 2022;15(12):2888-2898. doi:10.1111/cts.13407"
  )
  vignette <- "Papasouliotis_2022b_evobrutinib"
  units <- list(
    time = "year (time in trial; place the observation record at the patient's follow-up t)",
    dosing = "n/a (no dose events; evobrutinib acts through the AUC_EVOBRUTINIB data column)",
    concentration = "n/a",
    relapse_count = "count of relapses over the time in trial",
    arr = "relapses/year"
  )

  covariateData <- list(
    AUC_EVOBRUTINIB = list(
      description = "Individual model-predicted evobrutinib AUC over 24 h at steady state (AUC0-24,SS)",
      units = "h*ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the sigmoid step of Equation 3. Derived in the source from the updated",
        "population PK model (Papasouliotis_2022b_evobrutinib with DIS_RMS = 1); for a b.i.d.",
        "regimen it is the AUC over the whole 24 h day. The fitted exposures ranged up to",
        "4555 h*ng/mL (Table S6). At AUC = 0 the model returns the low-exposure ARR."
      ),
      source_name = "AUC0-24,SS"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 154L,
    n_studies = 1L,
    age_range = "adults (not reported in this paper)",
    weight_range = "not reported in this paper",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in this paper",
    disease_state = "relapsing multiple sclerosis (phase II Study MS200527_0086, NCT02975349)",
    dose_range = "evobrutinib 25 mg q.d. (n = 50), 75 mg q.d. (n = 51) or 75 mg b.i.d. (n = 53) fasted for 48 weeks",
    regions = "not reported in this paper",
    notes = paste(
      "Modified intention-to-treat patients on evobrutinib from randomization (Figure 1",
      "caption, n = 154; arm counts summed from Table S6). Observed mean ARR by AUC quintile",
      "0.63, 0.42, 0.00, 0.14 and 0.07 (Table S6). Fitted with SAS 9.04 proc nlmixed."
    )
  )

  # B0 / B1 are the two plateaus of this paper's sigmoid step in log ARR.
  paper_specific_parameters <- c("larr_inf")

  ini({
    # Table S3 final estimates (Equation 3)
    lrbase_arr <- -0.6622; label("Log annualized relapse rate at low exposure, B0 (events/year)") # Table S3 'B0' = -0.6622 (SE 0.2916); exp(B0) = 0.52
    larr_inf <- -2.1946; label("Log annualized relapse rate at high exposure, B1 (events/year)") # Table S3 'B1' = -2.1946 (SE 0.3638); exp(B1) = 0.11
    lauc50 <- log(355.09); label("AUC0-24,SS at half the log-ARR step, STEP_AUC (h*ng/mL)") # Table S3 'STEP_AUC' = 355.09 (SE 12.2514)
    hill <- fixed(100); label("Exponent of the AUC step (unitless)") # Equation 3 exponent 100, a constant (not in Table S3)

    # Negative-binomial overdispersion, variance = lambda + ovdp * lambda^2
    loverdispersion <- log(2.8986); label("Negative-binomial overdispersion (unitless)") # Table S3 'OVDP' = 2.8986 (SE 1.3180)
  })

  model({
    auc50 <- exp(lauc50)
    overdispersion <- exp(loverdispersion)

    # Equation 3: log(ARR) = B0 + (B1 - B0) / (1 + (STEP_AUC / AUC)^100).
    # Written as a ratio so that it stays finite for any AUC; at AUC = 0 the
    # step term is 0 and ARR = exp(B0).
    step <- 0
    if (AUC_EVOBRUTINIB > 0) {
      step <- 1 / (1 + (auc50 / AUC_EVOBRUTINIB)^hill)
    }
    arr <- exp(lrbase_arr + (larr_inf - lrbase_arr) * step)

    # Log time in trial (years) is the offset: expected relapses over t years.
    lambda <- arr * t
    size <- 1 / overdispersion
    relapse_count ~ dnbinomMu(size, lambda)
  })
}
