Papasouliotis_2022b_evobrutinib_cel <- function() {
  description <- paste(
    "Cross-sectional negative-binomial exposure-response model of the total number of",
    "gadolinium-enhancing (Gd+) T1 MRI lesions summed over the week 12, 16, 20 and 24 scans in",
    "adults with relapsing multiple sclerosis given placebo or evobrutinib 25 mg q.d., 75 mg q.d.",
    "or 75 mg b.i.d. fasted (phase II, NCT02975349). The log mean count falls linearly with the",
    "individual model-predicted evobrutinib AUC0-24 at steady state (AUC_EVOBRUTINIB, 0 for",
    "placebo), from a separate intercept and overdispersion for patients with and without Gd+ T1",
    "lesions at baseline. No random effects and no time dimension; the AUC can be generated with",
    "the companion PK model Papasouliotis_2022b_evobrutinib."
  )
  reference <- paste(
    "Papasouliotis O, Mitchell D, Girard P, Dangond F, Dyroff M. Determination of a clinically",
    "effective evobrutinib dose: Exposure-response analyses of a phase II relapsing multiple",
    "sclerosis study. Clin Transl Sci. 2022;15(12):2888-2898. doi:10.1111/cts.13407"
  )
  vignette <- "Papasouliotis_2022b_evobrutinib"
  units <- list(
    time = "n/a (static model: one observation per patient covering weeks 12-24; no time dimension)",
    dosing = "n/a (no dose events; evobrutinib acts through the AUC_EVOBRUTINIB data column)",
    concentration = "n/a",
    cel_count = "total number of Gd+ T1 lesions over the week 12, 16, 20 and 24 scans"
  )

  covariateData <- list(
    AUC_EVOBRUTINIB = list(
      description = "Individual model-predicted evobrutinib AUC over 24 h at steady state (AUC0-24,SS)",
      units = "h*ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the log mean linearly and uncentred; 0 for placebo-treated patients (Table S7,",
        "exposure category [0, 0]). Derived in the source from the updated population PK model",
        "(Papasouliotis_2022b_evobrutinib with DIS_RMS = 1); for a b.i.d. regimen it is the",
        "AUC over the whole 24 h day (both doses)."
      ),
      source_name = "AUC0-24,SS"
    ),
    GADOLINIUM_T1_LESIONS_BL = list(
      description = "Number of Gd+ T1 lesions on the baseline MRI",
      units = "lesions",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Used only as the indicator 0 versus > 0 lesions at baseline (Equation 1): it selects",
        "the intercept (b01 or b02) and the overdispersion (OVDP1 or OVDP2). In the fitted",
        "mITT population 123 patients had 0 and 84 had > 0 Gd+ T1 lesions at baseline."
      ),
      source_name = "T1 Gd+ lesions at baseline (0 / > 0)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 207L,
    n_studies = 1L,
    age_range = "adults (not reported in this paper)",
    weight_range = "not reported in this paper",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in this paper",
    disease_state = "relapsing multiple sclerosis (phase II Study MS200527_0086, NCT02975349)",
    dose_range = paste(
      "placebo, evobrutinib 25 mg q.d., 75 mg q.d. or 75 mg b.i.d. fasted for 24 weeks",
      "(the dimethyl fumarate reference arm was not part of the exposure-response data)"
    ),
    regions = "not reported in this paper",
    notes = paste(
      "Modified intention-to-treat population (Methods 'Exposure-response analysis'); 123",
      "patients with 0 and 84 with > 0 Gd+ T1 lesions at baseline (Figure 2 caption; Table S7).",
      "Fitted with SAS 9.04 proc nlmixed."
    )
  )

  ini({
    # Table S1 final estimates; log mean = intercept - b1 * AUC (Equation 1)
    lrbase_gd0 <- 0.1697; label("Log mean total Gd+ T1 lesion count at AUC 0, no Gd+ lesions at baseline (lesions)") # Table S1 'b01' = 0.1697 (SE 0.2648)
    lrbase_gdpos <- 1.9688; label("Log mean total Gd+ T1 lesion count at AUC 0, > 0 Gd+ lesions at baseline (lesions)") # Table S1 'b02' = 1.9688 (SE 0.1945)
    cov_auc_cel <- 0.000923; label("Decrease in the log mean lesion count per unit AUC0-24,SS (mL/(h*ng))") # Table S1 'b1' = 0.000923 (SE 0.000289); Equation 1 subtracts b1 x AUC

    # Negative-binomial overdispersion, variance = lambda + ovdp * lambda^2
    loverdispersion_gd0 <- log(5.9176); label("Negative-binomial overdispersion, no Gd+ lesions at baseline (unitless)") # Table S1 'OVDP1' = 5.9176 (SE 1.4938)
    loverdispersion_gdpos <- log(1.9445); label("Negative-binomial overdispersion, > 0 Gd+ lesions at baseline (unitless)") # Table S1 'OVDP2' = 1.9445 (SE 0.3636)
  })

  model({
    # Indicator of any Gd+ T1 lesion at baseline (Equation 1 strata)
    gdpos <- 0
    if (GADOLINIUM_T1_LESIONS_BL > 0) {
      gdpos <- 1
    }

    lrbase_cel <- (1 - gdpos) * lrbase_gd0 + gdpos * lrbase_gdpos
    ovdp <- exp((1 - gdpos) * loverdispersion_gd0 + gdpos * loverdispersion_gdpos)

    # Equation 1: log(lambda) = b0x - b1 * AUC0-24,SS
    lambda <- exp(lrbase_cel - cov_auc_cel * AUC_EVOBRUTINIB)
    size <- 1 / ovdp
    cel_count ~ dnbinomMu(size, lambda)
  })
}
