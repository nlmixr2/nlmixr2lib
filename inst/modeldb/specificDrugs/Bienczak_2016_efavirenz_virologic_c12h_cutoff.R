Bienczak_2016_efavirenz_virologic_c12h_cutoff <- function() {
  description <- paste(
    "Univariable repeated-measures Cox proportional-hazards model for",
    "virological nonsuppression (plasma HIV-1 RNA > 100 copies/mL) in",
    "treatment-naive HIV-infected African children on once-daily efavirenz",
    "in the CHAPAS-3 trial (Bienczak 2016, Table 2 dichotomised-threshold",
    "model for C12h). The exposure driver CMID_INTERVAL is the",
    "steady-state efavirenz plasma concentration 12 h after the dose (C12h), predicted from the empirical Bayes",
    "estimates of the companion population PK model",
    "modellib('Bienczak_2016_efavirenz'). It enters only through the",
    "profile-likelihood threshold 1.12 mg/L: a child at or below the",
    "threshold has a hazard of nonsuppression 6.14-fold that of a child above it.",
    "No other covariate is in this model. Because the fit is a semiparametric",
    "Cox regression (Andersen-Gill, Efron ties), the baseline hazard is",
    "unspecified by construction; the model returns the RELATIVE hazard hr",
    "against the above-threshold reference group, not an absolute survivor",
    "function. The model is algebraic and deterministic (no ODE state, no",
    "drug input, no IIV, no residual error). The final multivariate model is",
    "modellib('Bienczak_2016_efavirenz_virologic')."
  )
  reference <- paste(
    "Bienczak A, Denti P, Cook A, Wiesner L, Mulenga V, Kityo C, Kekitiinwa A,",
    "Gibb DM, Burger D, Walker AS, McIlleron H.",
    "Plasma Efavirenz Exposure, Sex, and Age Predict Virological Response in",
    "HIV-Infected African Children.",
    "J Acquir Immune Defic Syndr. 2016;73(2):161-168.",
    "doi:10.1097/QAI.0000000000001032.",
    "Threshold and hazard ratio from Table 2 (dichotomised-exposure column),",
    "the Results 'Hazard of Virological Nonsuppression' and Table 5.",
    "The upstream population PK model that generates the exposure covariate is",
    "Bienczak A, Cook A, Wiesner L, et al. Br J Clin Pharmacol.",
    "2016;82(1):185-198, doi:10.1111/bcp.12934; see",
    "modellib('Bienczak_2016_efavirenz').",
    sep = " "
  )
  vignette <- "Bienczak_2016_efavirenz_virologic"
  paper_specific_parameters <- c(
    "cmid_interval_cut"
  )

  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method)",
    dosing = "n/a (exposure-response model; efavirenz exposure enters as the CMID_INTERVAL covariate, not as a dose record)",
    concentration = "hr (hazard of virological nonsuppression relative to CMID_INTERVAL > 1.12 mg/L, unitless); not a drug concentration"
  )

  covariateData <- list(
    CMID_INTERVAL = list(
      description = "Steady-state efavirenz plasma concentration 12 h after a once-daily dose (Bienczak 2016 'C12h', the mid-dose concentration).",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "(a) TOTAL efavirenz plasma exposure.",
        "(b) Landmark: 12 h after a once-daily (24 h interval) oral dose at steady state; one value per paired PK / viral-load visit,",
        "applied to the whole interval from the preceding to the current",
        "viral-load measurement, so the column is time-varying within a child.",
        "(c) Predicted, not measured: computed from the individual empirical",
        "Bayes parameters of the Bienczak 2016 population PK model",
        "(modellib('Bienczak_2016_efavirenz')) at each PK visit (Bienczak 2016",
        "Methods, 'Statistical Analysis').",
        "Treatment-naive medians (IQR) by suppression group 1.40 (0.5-2.83) to 2.25 (1.43-4.11) mg/L (Table 1).",
        "The model consumes this column ONLY through the indicator",
        "(CMID_INTERVAL <= cmid_interval_cut), with cmid_interval_cut = 1.12 mg/L."
      ),
      source_name = "C12h"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 106L,
    n_studies = 1L,
    n_observations = 345L,
    n_events = 38L,
    age_range = "Children 13 years or younger at enrolment; treatment-naive baseline age medians (IQR) 3.5 (3.2-8.5) to 4.3 (3.5-4.7) years across suppression groups (Table 1)",
    weight_range = "Treatment-naive baseline weight medians (IQR) 12.3 (12.0-17.5) to 14.5 (13.5-16.0) kg across suppression groups (Table 1)",
    sex_female_pct = 53.2,
    race_ethnicity = "African (Uganda and Zambia)",
    disease_state = "HIV-1 infection, antiretroviral-therapy-naive at enrolment, starting first-line efavirenz-based combination therapy",
    dose_range = "Once-daily oral efavirenz by WHO weight bands with lamivudine plus abacavir, stavudine or zidovudine (CHAPAS-3)",
    regions = "Four clinical sites in Uganda and Zambia",
    notes = "Same 345 paired samples from 106 treatment-naive children as modellib('Bienczak_2016_efavirenz_virologic'). Table 5 sample split at this threshold: 19/34 below vs 19/274 above the threshold (not suppressed / suppressed samples); sensitivity 50.0%, specificity 88.9%."
  )

  ini({
    # ==================================================================
    # Bienczak 2016 Table 2, univariable dichotomised-exposure model:
    #
    #   h_ij(t) = h0(t) * exp( b * I(C12h_ij <= 1.12 mg/L) )
    #
    # The table prints the hazard ratio 'vs C12h > 1.12', so
    # the above-threshold group is the reference. Only the hazard ratio is
    # printed, so b is encoded as log(HR). No baseline hazard, no IIV
    # and no residual error. For comparison, the log-linear univariable
    # model in Table 2 gives HR 0.58 (0.43 to 0.77) per doubling, AIC 305.76.
    # ==================================================================

    # Threshold picked by profile likelihood (lowest AIC over candidate
    # cut points) and then held for the hazard-ratio fit, hence fixed().
    cmid_interval_cut <- fixed(1.12); label("Efavirenz C12h threshold; at or below it is the higher-hazard group (mg/L)") # Results 'Hazard of Virological Nonsuppression': threshold 1.12 (95% CI from resimulations 0.47 to 1.56); Table 5

    cov_cmid_interval_cut_haz <- log(6.14); label("Log hazard ratio for virological nonsuppression, C12h at or below versus above the threshold (unitless)") # Table 2 dichotomised column: HR 6.14 (2.64 to 14.27), P < 0.0001, AIC 304.55; Table 5
  })

  model({
    # Paper wording: reference group '> threshold'; the at-risk group is
    # therefore '<= threshold'.
    belowCut <- (CMID_INTERVAL <= cmid_interval_cut)

    lhr <- cov_cmid_interval_cut_haz * belowCut
    hr <- exp(lhr)
  })
}
