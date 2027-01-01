Chen_2021_inotuzumabOzogamicin_mrd_trt <- function() {
  description <- paste0(
    "Static landmark binomial logistic treatment-response model comparing the ",
    "probability of achieving minimal residual disease (MRD) negativity ",
    "(<1e-4 leukemic blasts in bone marrow by central flow cytometry) for ",
    "inotuzumab ozogamicin (InO) versus investigator's choice of standard ",
    "chemotherapy in adults with relapsed or refractory CD22-positive B-cell ",
    "acute lymphoblastic leukemia (ALL) (Chen 2021, N = 366 pooled from ",
    "Study 1010 InO n = 72, INO-VATE InO n = 156, and INO-VATE control ",
    "chemotherapy n = 138). The probability of MRD-negativity is ",
    "expit(logit_ref + cov_trt_logit * TRT + cov_ecog_ge1_logit * ECOG_GE1 + ",
    "cov_tum_cytogenetic_complex_t411_logit * TUM_CYTOGENETIC_COMPLEX_T411 + ",
    "cov_tum_cytogenetic_missing_logit * TUM_CYTOGENETIC_MISSING + ",
    "cov_blstabl_logit * log(BLSTABL * 1e9 + 1) + cov_hct_prior_logit * ",
    "HCT_PRIOR), where TRT = 1 for InO and 0 for control chemotherapy ",
    "(OR = 12.735, 95% CI 7.0300-24.3163), ECOG_GE1 = 1 for baseline ECOG ",
    "performance status >= 1, the two cytogenetic indicators contrast ",
    "adverse complex/t(4;11) and missing/insufficient-metaphase cytogenetics ",
    "against reference (normal >=20 metaphases, Ph+, or other), BLSTABL is ",
    "baseline absolute peripheral-blood blast count in canonical ",
    "10^9 counts/L converted inline to raw cells/L with a +1 zero-floor to ",
    "match Chen 2021 Figure 2 (x-axis 0-30), and HCT_PRIOR = 1 for prior ",
    "study HSCT. Fitted with R glm(family = 'binomial') (version 3.0.2). ",
    "No PK layer, no ODE, no between-subject random effects, and no residual ",
    "error (Bernoulli likelihood; a fixed placeholder additive SD is included ",
    "for rxode2 compatibility). Sibling models from the same paper: ",
    "Chen_2021_inotuzumabOzogamicin_crcri_er, ",
    "Chen_2021_inotuzumabOzogamicin_mrd_er, ",
    "Chen_2021_inotuzumabOzogamicin_vod_sos, and ",
    "Chen_2021_inotuzumabOzogamicin_crcri_trt."
  )
  reference <- paste(
    "Chen J, Haughey M, Vandendries E, DeAngelo DJ, Kantarjian HM, Ruiz-Garcia A.",
    "Characterization of the Relationship of Inotuzumab Ozogamicin Exposure With",
    "Efficacy and Safety End Points in Adults With Relapsed or Refractory Acute",
    "Lymphoblastic Leukemia. Clin Transl Sci. 2021;14(1):184-193.",
    "doi:10.1111/cts.12841.",
    sep = " "
  )
  vignette <- "Chen_2021_inotuzumabOzogamicin"

  units <- list(
    time = "n/a (static landmark treatment-response model; no time dimension)",
    dosing = "n/a (no dose events; treatment arm enters as the TRT covariate column)",
    concentration = "prob_mrd_negative (probability of achieving MRD-negativity, 0-1)"
  )

  covariateData <- list(
    TRT = list(
      description = "Treatment arm indicator: 1 = inotuzumab ozogamicin (InO), 0 = investigator's choice of standard chemotherapy (FLAG, mitoxantrone/cytarabine, or high-dose cytarabine).",
      units = "(categorical)",
      type = "categorical",
      reference_category = "0 (control chemotherapy arm)",
      notes = paste0(
        "Chen 2021 Methods, Table 4, and Figure 2. Source column 'ARM' ",
        "(1 = InO, 0 = control). Odds of achieving MRD-negativity are ",
        "12.735-fold higher with InO than with control chemotherapy ",
        "(95% CI 7.0300-24.3163, P < 0.0001)."
      ),
      source_name = "ARM"
    ),
    ECOG_GE1 = list(
      description = "Dichotomized baseline Eastern Cooperative Oncology Group (ECOG) performance status indicator: 1 = ECOG PS >= 1 (scores 1, 2, or 3), 0 = ECOG PS 0.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline ECOG PS 0)",
      notes = paste0(
        "Chen 2021 Results p. 188, Table 4, and Figure 2. Source column ",
        "'BECOGC' (0 for ECOG = 0, 1 for ECOG >= 1)."
      ),
      source_name = "BECOGC"
    ),
    TUM_CYTOGENETIC_COMPLEX_T411 = list(
      description = "Adverse baseline ALL cytogenetics indicator: 1 = complex cytogenetics or t(4;11), 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal cytogenetics with >=20 metaphases, Ph+, or other when TUM_CYTOGENETIC_MISSING = 0)",
      notes = paste0(
        "Chen 2021 Results p. 186, Table 4 footnote b, and Figure 2. Mutually ",
        "exclusive with TUM_CYTOGENETIC_MISSING. Source column 'BCYTOC1' ",
        "(labeled 'BCYTO=1' in Figure 2)."
      ),
      source_name = "BCYTOC1"
    ),
    TUM_CYTOGENETIC_MISSING = list(
      description = "Missing or insufficient-metaphase baseline ALL cytogenetics indicator: 1 = missing cytogenetic information OR normal baseline cytogenetics with <20 or unknown number of metaphases, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (informative cytogenetics -- normal >=20 metaphases, Ph+, or other when TUM_CYTOGENETIC_COMPLEX_T411 = 0)",
      notes = paste0(
        "Chen 2021 Results p. 186 and Table 4 footnote c. Mutually exclusive ",
        "with TUM_CYTOGENETIC_COMPLEX_T411. Pools missing cytogenetics with ",
        "normal karyotypes having <20 or unknown metaphases as its own level ",
        "separate from reference. Source column 'BCYTOC2'."
      ),
      source_name = "BCYTOC2"
    ),
    BLSTABL = list(
      description = "Baseline absolute blast count in peripheral blood.",
      units = "10^9 counts/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Canonical BLSTABL is in 10^9 counts/L (matching Wu_2024_inotuzumab.R, ",
        "adult BCP-ALL median 0.82 x 10^9 counts/L). Chen 2021 fitted the ",
        "logistic regression on natural-log peripheral-blood blasts in raw ",
        "cells/L with zero blasts mapped to 0 (Figure 2 x-axis 0-30, non-zero ",
        "dots 17-27). model() converts canonical BLSTABL inline via ",
        "log(BLSTABL * 1e9 + 1)."
      ),
      source_name = "BLSTABL"
    ),
    HCT_PRIOR = list(
      description = "Prior study hematopoietic stem cell transplantation indicator: 1 = underwent HSCT prior to study therapy, 0 = no prior HSCT.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no prior HSCT)",
      notes = paste0(
        "Chen 2021 Table 4 and Figure 2. Source column 'PSCT'. In Table 1 ",
        "(N = 377), 77 patients (20%) had prior HSCT (23/72 in Study 1010, ",
        "28/162 in INO-VATE InO, 26/143 in INO-VATE Control). Distinct from ",
        "HCT_POST (post-therapy HSCT in the VOD/SOS model)."
      ),
      source_name = "PSCT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      notes = "Screened in the full treatment-response covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.05; not retained."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the full treatment-response covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.05; not retained."
    ),
    BSA_BASE = list(
      description = "Baseline body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened in the full treatment-response covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.05; not retained."
    ),
    BLAST_CD22_PCT = list(
      description = "Baseline percentage of CD22-positive leukemic blasts",
      units = "%",
      type = "continuous",
      notes = "Screened in the treatment-response covariate model; not retained in the pooled InO-vs-chemotherapy model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 366L,
    n_studies = 2L,
    n_observations = "366 binary MRD-negativity records (one per patient with available MRD assessment; Table 2: Study 1010 InO n = 72, INO-VATE InO n = 156, INO-VATE Control n = 138)",
    age_range = "18-79 years (median 46.0 years; Chen 2021 Table 1 Total column)",
    weight_range = "30.9-192.0 kg (median 76.0 kg; Chen 2021 Table 1 Total column)",
    bsa_range = "1.3-3.1 m^2 (median 1.9 m^2; Chen 2021 Table 1 Total column)",
    sex_female_pct = 38.2,
    race_ethnicity = c(White = 71.6, Black = 2.4, Asian = 15.1, Other = 10.9),
    disease_state = "Adults with relapsed or refractory CD22-positive B-cell ALL. MRD-negativity defined as <1e-4 leukemic blasts/mononuclear (Study 1010) or blasts/nucleated (INO-VATE) cells by central bone-marrow flow cytometry among patients achieving CR/CRi (Supplementary Text S1).",
    dose_range = "InO (n = 228 with MRD): 1.2-1.8 mg/m^2/cycle or 0.8 + 0.5 + 0.5 mg/m^2 on days 1, 8, 15 of 21-28-day cycles. Control (n = 138 with MRD): investigator's choice of FLAG, mitoxantrone/cytarabine, or high-dose cytarabine (Supplementary Text S1).",
    regions = "Multi-regional (global Study 1010 NCT01363297 and phase III INO-VATE NCT01564784)",
    notes = paste0(
      "Eleven of 377 patients (6 INO-VATE InO, 5 INO-VATE Control) lacked MRD ",
      "evaluation, leaving N = 366 (Table 2); demographics reflect the N = 377 ",
      "pooled set in Table 1. Observed MRD-negativity (Table 2): 41/72 (57%) ",
      "Study 1010 InO, 97/156 (62%) INO-VATE InO, 23/138 (17%) INO-VATE ",
      "Control, 161/366 (44%) total. Final model goodness of fit (Table 4): ",
      "delta D = 121.5361, Hosmer-Lemeshow P = 0.351."
    )
  )

  ini({
    # ==================================================================
    # Chen 2021 Table 4 ('Treatment-response analysis with MRD-negativity
    # as efficacy endpoint') and Results p. 188:
    #   logit(P) = -0.630 + 2.544 * ARM - 0.730 * BECOGC
    #              - 0.958 * BCYTOC1 - 0.738 * BCYTOC2
    #              - 0.059 * log(BLSTABL) + 0.939 * PSCT
    #
    # All seven coefficients were estimated by R glm(family = 'binomial').
    # Note minor publisher sign typos in Table 4 95% CIs where the upper
    # bound of negative CIs dropped its minus sign (Intercept -0.0350,
    # BECOG>0 -0.1916, BCYTOC1 -0.3152, BCYTOC2 -0.0651, Log(BLSTABL)
    # -0.0362 -- all confirmed by the corresponding OR upper CI bounds).
    # ==================================================================
    logit_ref                            <- -0.630 ; label("Logit of MRD-negativity for control arm, ECOG 0, ref cytogenetics, zero blasts, no prior HSCT (unitless)") # Chen 2021 Table 4, MRD treatment-response model, Intercept = -0.630 (P = 0.0412)
    cov_trt_logit                          <-  2.544 ; label("Log-odds shift of MRD-negativity for InO arm vs control chemotherapy arm (unitless)")                        # Chen 2021 Table 4, MRD treatment-response model, ARM = 2.544 (OR 12.735, P < 0.0001)
    cov_ecog_ge1_logit                     <- -0.730 ; label("Log-odds shift of MRD-negativity for baseline ECOG PS >= 1 vs ECOG PS 0 (unitless)")                         # Chen 2021 Table 4, MRD treatment-response model, 'BECOG> 0' = -0.730 (OR 0.482, P = 0.0086)
    cov_tum_cytogenetic_complex_t411_logit <- -0.958 ; label("Log-odds shift of MRD-negativity for complex or t(4;11) cytogenetics vs reference (unitless)")               # Chen 2021 Table 4, MRD treatment-response model, 'Baseline cytogenetics' (BCYTOC1) = -0.958 (OR 0.383, P = 0.0040)
    cov_tum_cytogenetic_missing_logit      <- -0.738 ; label("Log-odds shift of MRD-negativity for missing or <20-metaphase cytogenetics vs reference (unitless)")         # Chen 2021 Table 4, MRD treatment-response model, 'Baseline cytogenetics (missing/unknown)' (BCYTOC2) = -0.738 (OR 0.478, P = 0.0335)
    cov_blstabl_logit                      <- -0.059 ; label("Log-odds of MRD-negativity per unit increase in natural-log peripheral-blood blast count (unitless)")        # Chen 2021 Table 4, MRD treatment-response model, 'Log(BLSTABL)' = -0.059 (OR 0.942, P < 0.0001)
    cov_hct_prior_logit                    <-  0.939 ; label("Log-odds shift of MRD-negativity for prior study HSCT vs no prior HSCT (unitless)")                          # Chen 2021 Table 4, MRD treatment-response model, PSCT = 0.939 (OR 2.557, P = 0.0029)

    # ==================================================================
    # Source likelihood is Bernoulli (no residual variance estimated).
    # Placeholder fixed additive residual SD for rxode2 compatibility.
    # ==================================================================
    addSd_prob_mrd_negative <- fixed(0.001) ; label("Placeholder additive residual SD on typical-value MRD-negativity probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Convert canonical BLSTABL (10^9 counts/L) to raw cells/L with +1 zero
    # floor so BLSTABL = 0 maps to 0 and non-zero counts span ~17-27,
    # matching Chen 2021 Figure 2 ('Log (Blast at Baseline)', 0-30).
    log_blstabl <- log(BLSTABL * 1e9 + 1)

    # Linear predictor (Chen 2021 Results p. 188 and Table 4).
    logit_mrd_negative <- logit_ref +
      cov_trt_logit * TRT +
      cov_ecog_ge1_logit * ECOG_GE1 +
      cov_tum_cytogenetic_complex_t411_logit * TUM_CYTOGENETIC_COMPLEX_T411 +
      cov_tum_cytogenetic_missing_logit * TUM_CYTOGENETIC_MISSING +
      cov_blstabl_logit * log_blstabl +
      cov_hct_prior_logit * HCT_PRIOR

    prob_mrd_negative <- expit(logit_mrd_negative)

    # Deterministic probability of achieving MRD-negativity. Downstream
    # callers can sample binary outcomes with rbinom(n, 1, prob_mrd_negative).
    prob_mrd_negative ~ add(addSd_prob_mrd_negative)
  })
}
