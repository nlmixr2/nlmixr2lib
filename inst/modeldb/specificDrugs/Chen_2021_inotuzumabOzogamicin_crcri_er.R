Chen_2021_inotuzumabOzogamicin_crcri_er <- function() {
  description <- paste0(
    "Static landmark binomial logistic exposure-response model for achieving ",
    "complete remission or complete remission with incomplete hematologic ",
    "recovery (CR/CRi) in adults with relapsed or refractory CD22-positive ",
    "B-cell acute lymphoblastic leukemia (ALL) treated with inotuzumab ",
    "ozogamicin (InO) (Chen 2021, n = 234 pooled from phase I/II Study 1010 ",
    "and phase III INO-VATE). The probability of CR/CRi is ",
    "expit(logit_ref + cov_blast_cd22_pct_logit * BLAST_CD22_PCT + ",
    "cov_cav_logit * log(CAV)), where CAV is the individual average InO plasma ",
    "concentration (cAUC / timeframe up to the time of event or end of ",
    "treatment, in ng/mL) derived from the upstream Garrett 2019 population ",
    "PK model (modellib('Garrett_2019_inotuzumab')), and BLAST_CD22_PCT is ",
    "the hybrid baseline percentage of CD22-positive leukemic blasts (bone ",
    "marrow, imputed from peripheral blood when missing). Fitted with R ",
    "glm(family = 'binomial') (version 3.0.2). No PK layer, no ODE, no ",
    "between-subject random effects, and no residual error (Bernoulli ",
    "likelihood; a fixed placeholder additive SD is included for rxode2 ",
    "compatibility). Sibling models from the same paper: ",
    "Chen_2021_inotuzumabOzogamicin_mrd_er, ",
    "Chen_2021_inotuzumabOzogamicin_vod_sos, ",
    "Chen_2021_inotuzumabOzogamicin_crcri_trt, and ",
    "Chen_2021_inotuzumabOzogamicin_mrd_trt."
  )
  reference <- paste(
    "Chen J, Haughey M, Vandendries E, DeAngelo DJ, Kantarjian HM, Ruiz-Garcia A.",
    "Characterization of the Relationship of Inotuzumab Ozogamicin Exposure With",
    "Efficacy and Safety End Points in Adults With Relapsed or Refractory Acute",
    "Lymphoblastic Leukemia. Clin Transl Sci. 2021;14(1):184-193.",
    "doi:10.1111/cts.12841.",
    "Individual InO exposure metrics derive from the upstream population PK",
    "model: Garrett M, Ruiz-Garcia A, Parivar K, Hee B, Boni J.",
    "J Pharmacokinet Pharmacodyn. 2019;46(3):211-222.",
    "doi:10.1007/s10928-018-9614-9; see modellib('Garrett_2019_inotuzumab').",
    sep = " "
  )
  vignette <- "Chen_2021_inotuzumabOzogamicin"

  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_crcri (probability of achieving CR/CRi, 0-1; CAV in ng/mL)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average inotuzumab ozogamicin plasma concentration up to the time of CR/CRi event or end of treatment (cAUC divided by timeframe). Supplied as data from the upstream Garrett 2019 population PK model.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Chen 2021 Methods and Table 3: 'Cavg, average concentration calculated ",
        "as the ratio of cAUC over its respective timeframe'. Enters on the ",
        "natural-log scale and uncentred: log(CAV) with CAV in ng/mL (must be ",
        "strictly positive). Observed range in Chen 2021 Figure 1a spans ",
        "approximately 5 to 175 ng/mL. Individual PK parameters were obtained ",
        "from modellib('Garrett_2019_inotuzumab')."
      ),
      source_name = "Cavg"
    ),
    BLAST_CD22_PCT = list(
      description = "Baseline percentage of leukemic blasts expressing surface CD22 (0-100%); hybrid variable using bone-marrow blasts when available and peripheral-blood blasts when bone-marrow data are missing.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Chen 2021 Results p. 186 and Table 3 footnote a: 'BMCD22h was a hybrid ",
        "variable created using values from the percentage of leukemic blasts ",
        "that were CD22-positive in bone marrow at baseline; when this value ",
        "was missing, it was imputed by using the percentage of leukemic blasts ",
        "that were CD22-positive from peripheral blood at baseline'. Enters ",
        "linearly and uncentred on the 0-100 percentage scale. In Table 1 ",
        "(InO arms, n = 234): <70% in 10 patients (4%), 70-90% in 38 (16%), ",
        ">=90% in 165 (71%), missing in 21 (9%)."
      ),
      source_name = "BMCD22h"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      notes = "Screened in the full covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.05; not retained."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the full covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.05; not retained."
    ),
    BSA_BASE = list(
      description = "Baseline body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened in the full covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.05; not retained."
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened in the full covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.05; not retained."
    ),
    CRCL = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Screened in the full covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.05; not retained."
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the exposure-response full covariate model and not retained (retained in the treatment-response CR/CRi model, Table 4)."
    ),
    BLSTABL = list(
      description = "Baseline absolute blasts in peripheral blood",
      units = "10^9 counts/L",
      type = "continuous",
      notes = "Screened in the exposure-response full covariate model and not retained (retained in the treatment-response CR/CRi model, Table 4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 234L,
    n_studies = 2L,
    n_observations = "234 binary CR/CRi records (one per patient; landmark analysis, no repeated measures)",
    age_range = "20-79 years (Study 1010 median 45.0, range 20-79; INO-VATE InO median 46.5, range 20-78; Chen 2021 Table 1)",
    weight_range = "30.9-153.5 kg (Study 1010 median 77.7, range 30.9-153.5; INO-VATE InO median 72.0, range 45.0-133.9; Chen 2021 Table 1)",
    bsa_range = "1.3-2.8 m^2 (median 1.9 m^2 in both InO cohorts; Chen 2021 Table 1)",
    sex_female_pct = 39.7,
    race_ethnicity = c(White = 70.5, Black = 2.6, Asian = 15.8, Other = 11.1),
    disease_state = "Adults with relapsed or refractory CD22-positive B-cell acute lymphoblastic leukemia (ALL). CR/CRi defined as <5% bone marrow blasts and absence of peripheral-blood leukemic blasts, with or without complete hematologic recovery (Supplementary Text S1).",
    dose_range = "Study 1010 (n = 72): 1.2, 1.6, or 1.8 mg/m^2/cycle (phase I escalation) or 0.8 mg/m^2 day 1 and 0.5 mg/m^2 days 8 and 15 of 28-day cycles (expansion/phase II). INO-VATE InO (n = 162): 0.8 mg/m^2 day 1 and 0.5 mg/m^2 days 8 and 15 of 21-28-day cycles (Supplementary Text S1).",
    regions = "Multi-regional (global Study 1010 NCT01363297 and phase III INO-VATE NCT01564784)",
    notes = paste0(
      "Demographics pooled from Chen 2021 Table 1 (Study 1010 InO n = 72 + ",
      "INO-VATE InO n = 162; 141 male [60.3%], 93 female [39.7%]; race: ",
      "165 White, 6 Black, 37 Asian, 26 Other). Observed CR/CRi in Table 2: ",
      "49/72 (68%) in Study 1010 and 120/162 (74%) in INO-VATE InO, ",
      "169/234 (72.2%) pooled. Final model goodness of fit (Table 3): ",
      "deviance reduction delta D = 66.75759, Hosmer-Lemeshow P = 0.1261."
    )
  )

  ini({
    # ==================================================================
    # Chen 2021 Table 3 ('Exposure-response analysis with CR/CRi as
    # efficacy endpoint and Cavg as exposure metric') and Results p. 186:
    #   Logit(P) = -11.202 + 0.051 * BMCD22h + 2.108 * log(Cavg)
    #
    # All three regression coefficients were estimated by R glm(family =
    # 'binomial'), so none is wrapped in fixed(). Note a minor publisher
    # sign typo in Table 3 for the intercept 95% CI ('-15.7610, 7.2808',
    # omitting the minus sign on -7.2808); the point estimate -11.202 is
    # unaffected and confirmed by Figure 1a.
    # ==================================================================
    logit_ref              <- -11.202 ; label("Logit of CR/CRi probability at Cavg = 1 ng/mL and 0% CD22-positive blasts (unitless)")          # Chen 2021 Table 3, CR/CRi ER model, Intercept = -11.202 (P < 0.0001)
    cov_blast_cd22_pct_logit <-   0.051 ; label("Log-odds of CR/CRi per 1 percentage-point increase in baseline CD22-positive blasts (unitless)") # Chen 2021 Table 3, CR/CRi ER model, 'Baseline CD22+, %' = 0.051 (OR 1.052, P = 0.0007)
    cov_cav_logit            <-   2.108 ; label("Log-odds of CR/CRi per unit increase in natural-log InO Cavg (unitless)")                        # Chen 2021 Table 3, CR/CRi ER model, 'Log(Cavg), ng/mL' = 2.108 (OR 8.229, P < 0.0001)

    # ==================================================================
    # Source likelihood is Bernoulli (no residual variance estimated).
    # Placeholder fixed additive residual SD for rxode2 compatibility.
    # ==================================================================
    addSd_prob_crcri <- fixed(0.001) ; label("Placeholder additive residual SD on typical-value CR/CRi probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor (Chen 2021 Results p. 186 and Table 3).
    # CAV is in ng/mL (natural log, uncentred); BLAST_CD22_PCT is in % (0-100).
    logit_crcri <- logit_ref +
      cov_blast_cd22_pct_logit * BLAST_CD22_PCT +
      cov_cav_logit * log(CAV)

    prob_crcri <- expit(logit_crcri)

    # Deterministic probability of achieving CR/CRi. Downstream callers can
    # sample binary outcomes with rbinom(n, 1, prob_crcri).
    prob_crcri ~ add(addSd_prob_crcri)
  })
}
