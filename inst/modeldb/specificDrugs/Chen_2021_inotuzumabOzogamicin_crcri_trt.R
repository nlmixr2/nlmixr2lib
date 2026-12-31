Chen_2021_inotuzumabOzogamicin_crcri_trt <- function() {
  description <- paste0(
    "Static landmark binomial logistic treatment-response model comparing the ",
    "probability of achieving complete remission or complete remission with ",
    "incomplete hematologic recovery (CR/CRi) for inotuzumab ozogamicin (InO) ",
    "versus investigator's choice of standard chemotherapy in adults with ",
    "relapsed or refractory CD22-positive B-cell acute lymphoblastic leukemia ",
    "(ALL) (Chen 2021, N = 377 pooled from Study 1010 InO n = 72, INO-VATE ",
    "InO n = 162, and INO-VATE control chemotherapy n = 143). The probability ",
    "of CR/CRi is expit(logit_ref + cov_trt_logit * TRT + cov_ecog_ge1_logit * ",
    "ECOG_GE1 + cov_blstabl_logit * log(BLSTABL * 1e9 + 1)), where TRT = 1 for ",
    "InO and 0 for control chemotherapy (OR = 7.128, 95% CI 4.2733-12.2623), ",
    "ECOG_GE1 = 1 for baseline ECOG performance status >= 1, and BLSTABL is ",
    "the baseline absolute peripheral-blood blast count in canonical ",
    "10^9 counts/L converted inline to raw cells/L with a +1 zero-floor to ",
    "match Chen 2021 Figure 2 (x-axis 0-30, zero blasts at 0, non-zero ",
    "observations 17-27). Fitted with R glm(family = 'binomial') (version ",
    "3.0.2). No PK layer, no ODE, no between-subject random effects, and no ",
    "residual error (Bernoulli likelihood; a fixed placeholder additive SD is ",
    "included for rxode2 compatibility). Sibling models from the same paper: ",
    "Chen_2021_inotuzumabOzogamicin_crcri_er, ",
    "Chen_2021_inotuzumabOzogamicin_mrd_er, ",
    "Chen_2021_inotuzumabOzogamicin_vod_sos, and ",
    "Chen_2021_inotuzumabOzogamicin_mrd_trt."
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
    concentration = "prob_crcri (probability of achieving CR/CRi, 0-1)"
  )

  covariateData <- list(
    TRT = list(
      description = "Treatment arm indicator: 1 = inotuzumab ozogamicin (InO), 0 = investigator's choice of standard chemotherapy (FLAG, mitoxantrone/cytarabine, or high-dose cytarabine).",
      units = "(categorical)",
      type = "categorical",
      reference_category = "0 (control chemotherapy arm)",
      notes = paste0(
        "Chen 2021 Methods, Table 4, and Figure 2. Source column 'ARM' ",
        "(1 = InO, 0 = control). Odds of achieving CR/CRi are 7.128-fold ",
        "higher with InO than with control chemotherapy (95% CI 4.2733-12.2623, ",
        "P < 0.0001). No individual chemotherapy regimen differed significantly ",
        "from another (alpha = 0.01)."
      ),
      source_name = "ARM"
    ),
    ECOG_GE1 = list(
      description = "Dichotomized baseline Eastern Cooperative Oncology Group (ECOG) performance status indicator: 1 = ECOG PS >= 1 (scores 1, 2, or 3), 0 = ECOG PS 0.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline ECOG PS 0)",
      notes = paste0(
        "Chen 2021 Results p. 188, Table 4, and Figure 2. Because only 3 ",
        "patients had ECOG PS 3, scores 2 and 3 were pooled, and the ordered ",
        "0-2 variable was reduced to the dichotomous indicator BECOGC (0 for ",
        "ECOG = 0, 1 for ECOG >= 1). In Table 1 (N = 377): ECOG 0 in 129 (34%), ",
        "ECOG >= 1 in 247 (66%), missing in 1 (<1%)."
      ),
      source_name = "BECOGC"
    ),
    BLSTABL = list(
      description = "Baseline absolute blast count in peripheral blood.",
      units = "10^9 counts/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Canonical BLSTABL is in 10^9 counts/L (matching Wu_2024_inotuzumab.R, ",
        "where the adult BCP-ALL median for the same 234 InO patients is ",
        "0.82 x 10^9 counts/L). Chen 2021 fitted the logistic regression on ",
        "natural-log peripheral-blood blasts in raw cells/L with zero blasts ",
        "mapped to 0: Figure 2's x-axis ('Log (Blast at Baseline)') spans 0 to ",
        "30, with observed zero-blast patients at x = 0 and non-zero patients ",
        "spanning x = 17 to 27 (corresponding to ~0.024 to 530 x 10^9 cells/L; ",
        "log(0.82e9 + 1) = 20.52). model() therefore converts canonical BLSTABL ",
        "inline via log(BLSTABL * 1e9 + 1), which is exact at BLSTABL = 0 and ",
        "within 1e-7 of log(BLSTABL * 1e9) for all positive clinical counts."
      ),
      source_name = "BLSTABL"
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
      notes = "Screened in the treatment-response covariate model; not retained in the pooled InO-vs-chemotherapy model (Discussion notes targeted-therapy covariates were not retained across mechanisms of action)."
    ),
    HCT_PRIOR = list(
      description = "Prior study hematopoietic stem cell transplant indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the treatment-response CR/CRi model and eliminated at alpha = 0.05 (retained in the treatment-response MRD model, Table 4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 377L,
    n_studies = 2L,
    n_observations = "377 binary CR/CRi records (one per patient; Table 2: Study 1010 InO n = 72, INO-VATE InO n = 162, INO-VATE Control n = 143)",
    age_range = "18-79 years (median 46.0 years; Chen 2021 Table 1 Total column)",
    weight_range = "30.9-192.0 kg (median 76.0 kg; Chen 2021 Table 1 Total column)",
    bsa_range = "1.3-3.1 m^2 (median 1.9 m^2; Chen 2021 Table 1 Total column)",
    sex_female_pct = 38.2,
    race_ethnicity = c(White = 71.6, Black = 2.4, Asian = 15.1, Other = 10.9),
    disease_state = "Adults with relapsed or refractory CD22-positive B-cell ALL. CR/CRi defined as <5% bone marrow blasts and absence of peripheral-blood leukemic blasts, with or without complete hematologic recovery (Supplementary Text S1).",
    dose_range = "InO (n = 234): 1.2-1.8 mg/m^2/cycle or 0.8 + 0.5 + 0.5 mg/m^2 on days 1, 8, 15 of 21-28-day cycles. Control (n = 143): investigator's choice of FLAG, mitoxantrone/cytarabine, or high-dose cytarabine (Supplementary Text S1).",
    regions = "Multi-regional (global Study 1010 NCT01363297 and phase III INO-VATE NCT01564784)",
    notes = paste0(
      "Demographics from Chen 2021 Table 1 Total column (N = 377; 233 male ",
      "[62%], 144 female [38%]; salvage 1 in 59%, salvage 2 in 33%, salvage 3 ",
      "in 7%). Observed CR/CRi (Table 2): 49/72 (68%) Study 1010 InO, 120/162 ",
      "(74%) INO-VATE InO, 50/143 (35%) INO-VATE Control, 219/377 (58%) ",
      "total. Final model goodness of fit (Table 4): delta D = 94.1272, ",
      "Hosmer-Lemeshow P = 0.6076."
    )
  )

  ini({
    # ==================================================================
    # Chen 2021 Table 4 ('Treatment-response analysis with CR/CRi as
    # efficacy endpoint') and Results p. 188:
    #   Logit(P) = 0.573 + 1.964 * ARM - 0.873 * BECOGC - 0.063 * log(BLSTABL)
    #
    # All four coefficients were estimated by R glm(family = 'binomial').
    # Note minor publisher sign typos in Table 4 95% CIs for BECOG>0
    # ('-1.4084, 0.3583' -> -0.3583, confirmed by OR upper CI
    # exp(-0.3583) = 0.6989) and Log(BLSTABL) ('-0.0865, 0.0410' ->
    # -0.0410, confirmed by OR upper CI exp(-0.0410) = 0.9598).
    # ==================================================================
    logit_ref        <-  0.573 ; label("Logit of CR/CRi probability for control arm, ECOG PS 0, zero peripheral blasts (unitless)") # Chen 2021 Table 4, CR/CRi treatment-response model, Intercept = 0.573 (P = 0.0317)
    cov_trt_logit      <-  1.964 ; label("Log-odds shift of CR/CRi for InO arm vs control chemotherapy arm (unitless)")               # Chen 2021 Table 4, CR/CRi treatment-response model, ARM = 1.964 (OR 7.128, P < 0.0001)
    cov_ecog_ge1_logit <- -0.873 ; label("Log-odds shift of CR/CRi for baseline ECOG PS >= 1 vs ECOG PS 0 (unitless)")                # Chen 2021 Table 4, CR/CRi treatment-response model, 'BECOG> 0' = -0.873 (OR 0.418, P = 0.0011)
    cov_blstabl_logit  <- -0.063 ; label("Log-odds of CR/CRi per unit increase in natural-log peripheral-blood blast count (unitless)") # Chen 2021 Table 4, CR/CRi treatment-response model, 'Log(BLSTABL)' = -0.063 (OR 0.939, P < 0.0001)

    # ==================================================================
    # Source likelihood is Bernoulli (no residual variance estimated).
    # Placeholder fixed additive residual SD for rxode2 compatibility.
    # ==================================================================
    addSd_prob_crcri <- fixed(0.001) ; label("Placeholder additive residual SD on typical-value CR/CRi probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Convert canonical BLSTABL (10^9 counts/L) to raw cells/L with +1 zero
    # floor so BLSTABL = 0 maps to 0 and non-zero counts span ~17-27,
    # matching Chen 2021 Figure 2 ('Log (Blast at Baseline)', 0-30).
    log_blstabl <- log(BLSTABL * 1e9 + 1)

    # Linear predictor (Chen 2021 Results p. 188 and Table 4).
    logit_crcri <- logit_ref +
      cov_trt_logit * TRT +
      cov_ecog_ge1_logit * ECOG_GE1 +
      cov_blstabl_logit * log_blstabl

    prob_crcri <- expit(logit_crcri)

    # Deterministic probability of achieving CR/CRi. Downstream callers can
    # sample binary outcomes with rbinom(n, 1, prob_crcri).
    prob_crcri ~ add(addSd_prob_crcri)
  })
}
