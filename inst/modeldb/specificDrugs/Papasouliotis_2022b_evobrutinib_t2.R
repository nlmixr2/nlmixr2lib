Papasouliotis_2022b_evobrutinib_t2 <- function() {
  description <- paste(
    "Cross-sectional negative-binomial exposure-response model of the total number of new or",
    "enlarging T2 MRI lesions summed over the week 12, 16, 20 and 24 scans in adults with",
    "relapsing multiple sclerosis given placebo or evobrutinib 25 mg q.d., 75 mg q.d. or 75 mg",
    "b.i.d. fasted (phase II, NCT02975349). The log mean count falls linearly with the individual",
    "model-predicted evobrutinib AUC0-24 at steady state (AUC_EVOBRUTINIB, 0 for placebo). No",
    "random effects and no time dimension; the AUC can be generated with the companion PK model",
    "Papasouliotis_2022b_evobrutinib."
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
    t2_lesion_count = "total number of new or enlarging T2 lesions over the week 12, 16, 20 and 24 scans"
  )

  covariateData <- list(
    AUC_EVOBRUTINIB = list(
      description = "Individual model-predicted evobrutinib AUC over 24 h at steady state (AUC0-24,SS)",
      units = "h*ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the log mean linearly and uncentred; 0 for placebo-treated patients (Table S8,",
        "exposure category [0, 0]). Derived in the source from the updated population PK model",
        "(Papasouliotis_2022b_evobrutinib with DIS_RMS = 1); for a b.i.d. regimen it is the",
        "AUC over the whole 24 h day (both doses)."
      ),
      source_name = "AUC0-24,SS"
    )
  )

  covariatesDataExcluded <- list(
    T2_LESION_VOLUME_BL = list(
      description = "Baseline T2 lesion volume (<= 13 cc or > 13 cc)",
      units = "cc",
      type = "continuous",
      notes = paste(
        "Used only to split the descriptive quartile summaries (Table S8, Figure 2b); it is",
        "not a term of Equation 2."
      )
    )
  )

  paper_specific_compartments <- c("t2_lesion_count")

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
      "Modified intention-to-treat population (Methods 'Exposure-response analysis'); 108",
      "patients with baseline T2 lesion volume <= 13 cc and 99 with > 13 cc (Figure 2 caption;",
      "Table S8). Fitted with SAS 9.04 proc nlmixed."
    )
  )

  ini({
    # Table S2 final estimates; log mean = b0 + b1 * AUC (Equation 2)
    lrbase <- 1.7985; label("Log mean total new/enlarging T2 lesion count at AUC 0 (lesions)") # Table S2 'b0' = 1.7985 (SE 0.1653)
    cov_auc_t2_lesion_count <- -0.00086; label("Change in the log mean lesion count per unit AUC0-24,SS (mL/(h*ng))") # Table S2 'b1' = -0.00086 (SE 0.000258)

    # Negative-binomial overdispersion, variance = lambda + ovdp * lambda^2
    loverdispersion <- log(3.1824); label("Negative-binomial overdispersion (unitless)") # Table S2 'OVDP' = 3.1824 (SE 0.3898)
  })

  model({
    # Equation 2: log(lambda) = b0 + b1 * AUC0-24,SS
    lambda <- exp(lrbase + cov_auc_t2_lesion_count * AUC_EVOBRUTINIB)
    overdispersion <- exp(loverdispersion)
    size <- 1 / overdispersion
    t2_lesion_count ~ dnbinomMu(size, lambda)
  })
}
