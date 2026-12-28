Chen_2021_inotuzumabOzogamicin_mrd_er <- function() {
  description <- paste0(
    "Static landmark binomial logistic exposure-response model for achieving ",
    "minimal residual disease (MRD) negativity (<1e-4 leukemic blasts in bone ",
    "marrow by central flow cytometry) in adults with relapsed or refractory ",
    "CD22-positive B-cell acute lymphoblastic leukemia (ALL) treated with ",
    "inotuzumab ozogamicin (InO) (Chen 2021, n = 228 pooled from phase I/II ",
    "Study 1010 and phase III INO-VATE). The probability of MRD-negativity is ",
    "expit(logit_ref + cov_tum_cytogenetic_complex_t411_logit * ",
    "TUM_CYTOGENETIC_COMPLEX_T411 + cov_tum_cytogenetic_missing_logit * ",
    "TUM_CYTOGENETIC_MISSING + cov_cav_logit * log(CAV) + ",
    "cov_blast_cd22_pct_logit * BLAST_CD22_PCT), where CAV is the individual ",
    "average InO plasma concentration (cAUC / timeframe up to the time of ",
    "event or end of treatment, in ng/mL) derived from the upstream Garrett ",
    "2019 population PK model (modellib('Garrett_2019_inotuzumab')), ",
    "BLAST_CD22_PCT is the hybrid baseline percentage of CD22-positive ",
    "leukemic blasts, and the two cytogenetic indicators contrast adverse ",
    "complex/t(4;11) and missing/insufficient-metaphase cytogenetics against ",
    "the reference group (normal >=20 metaphases, Ph+, or other). Fitted with ",
    "R glm(family = 'binomial') (version 3.0.2). No PK layer, no ODE, no ",
    "between-subject random effects, and no residual error (Bernoulli ",
    "likelihood; a fixed placeholder additive SD is included for rxode2 ",
    "compatibility). Sibling models from the same paper: ",
    "Chen_2021_inotuzumabOzogamicin_crcri_er, ",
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
    concentration = "prob_mrd_negative (probability of achieving MRD-negativity, 0-1; CAV in ng/mL)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average inotuzumab ozogamicin plasma concentration up to the time of MRD-negativity event or end of treatment (cAUC divided by timeframe). Supplied as data from the upstream Garrett 2019 population PK model.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Chen 2021 Methods and Table 3: 'Cavg, average concentration calculated ",
        "as the ratio of cAUC over its respective timeframe'. Enters on the ",
        "natural-log scale and uncentred: log(CAV) with CAV in ng/mL (must be ",
        "strictly positive). Observed range in Chen 2021 Figures 1b and 1d ",
        "spans approximately 5 to 175 ng/mL. Individual PK parameters were ",
        "obtained from modellib('Garrett_2019_inotuzumab')."
      ),
      source_name = "Cavg"
    ),
    BLAST_CD22_PCT = list(
      description = "Baseline percentage of leukemic blasts expressing surface CD22 (0-100%); hybrid variable using bone-marrow blasts when available and peripheral-blood blasts when bone-marrow data are missing.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Chen 2021 Results p. 186 and Table 3: hybrid bone-marrow/peripheral-",
        "blood baseline CD22-positive blast percentage. Enters linearly and ",
        "uncentred on the 0-100 percentage scale."
      ),
      source_name = "BMCD22h"
    ),
    TUM_CYTOGENETIC_COMPLEX_T411 = list(
      description = "Adverse baseline ALL cytogenetics indicator: 1 = complex cytogenetics or t(4;11), 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal cytogenetics with >=20 metaphases, Ph+, or other when TUM_CYTOGENETIC_MISSING = 0)",
      notes = paste0(
        "Chen 2021 Results p. 186 and Table 3 footnote c: 'abnormalities ",
        "designated as t(4;11) and complex cytogenetics'. Mutually exclusive ",
        "with TUM_CYTOGENETIC_MISSING. Source column 'BCYTOC1' (also printed ",
        "'BCYTO1' in the p. 186 equation and 'BCYTO = 1' in Figure 1b)."
      ),
      source_name = "BCYTOC1"
    ),
    TUM_CYTOGENETIC_MISSING = list(
      description = "Missing or insufficient-metaphase baseline ALL cytogenetics indicator: 1 = missing cytogenetic information OR normal baseline cytogenetics with <20 or unknown number of metaphases, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (informative cytogenetics -- normal >=20 metaphases, Ph+, or other when TUM_CYTOGENETIC_COMPLEX_T411 = 0)",
      notes = paste0(
        "Chen 2021 Results p. 186 and Table 3 footnote d: 'missing information ",
        "and normal baseline cytogenetics with fewer than 20 metaphases or with ",
        "an unknown number of metaphases'. Mutually exclusive with ",
        "TUM_CYTOGENETIC_COMPLEX_T411; pools missing with insufficient-",
        "metaphase normal karyotypes as its own level separate from reference. ",
        "Source column 'BCYTOC2' (printed 'BCYTO2' in the p. 186 equation)."
      ),
      source_name = "BCYTOC2"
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
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the exposure-response full covariate model and not retained (retained in the treatment-response MRD model, Table 4)."
    ),
    BLSTABL = list(
      description = "Baseline absolute blasts in peripheral blood",
      units = "10^9 counts/L",
      type = "continuous",
      notes = "Screened in the exposure-response full covariate model and not retained (retained in the treatment-response MRD model, Table 4)."
    ),
    HCT_PRIOR = list(
      description = "Prior study hematopoietic stem cell transplant indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the exposure-response full covariate model and not retained (retained in the treatment-response MRD model, Table 4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 228L,
    n_studies = 2L,
    n_observations = "228 binary MRD-negativity records (one per patient with available PK and MRD assessment; Table 2: Study 1010 n = 72, INO-VATE InO n = 156)",
    age_range = "20-79 years (Table 1 InO cohorts: Study 1010 median 45.0, INO-VATE InO median 46.5)",
    weight_range = "30.9-153.5 kg (Table 1 InO cohorts)",
    bsa_range = "1.3-2.8 m^2 (Table 1 InO cohorts)",
    sex_female_pct = 39.7,
    race_ethnicity = c(White = 70.5, Black = 2.6, Asian = 15.8, Other = 11.1),
    disease_state = "Adults with relapsed or refractory CD22-positive B-cell ALL. MRD-negativity defined as <1e-4 leukemic blasts/mononuclear (Study 1010) or blasts/nucleated (INO-VATE) cells by central bone-marrow flow cytometry among patients achieving CR/CRi (Supplementary Text S1).",
    dose_range = "Study 1010: 1.2-1.8 mg/m^2/cycle (phase I) or 0.8 + 0.5 + 0.5 mg/m^2 on days 1, 8, 15 of 28-day cycles. INO-VATE InO: 0.8 + 0.5 + 0.5 mg/m^2 on days 1, 8, 15 of 21-28-day cycles (Supplementary Text S1).",
    regions = "Multi-regional (global Study 1010 NCT01363297 and phase III INO-VATE NCT01564784)",
    notes = paste0(
      "Six of 162 INO-VATE InO patients lacked MRD evaluation, leaving ",
      "n = 228 (Table 2); demographics reflect the n = 234 InO exposure-",
      "response set in Table 1. Observed MRD-negativity (Table 2): 41/72 ",
      "(57%) in Study 1010 and 97/156 (62%) in INO-VATE InO, 138/228 (60.5%) ",
      "pooled. Final model goodness of fit (Table 3): deviance reduction ",
      "delta D = 86.54063, Hosmer-Lemeshow P = 0.21. Note that the printed ",
      "equation on p. 186 accidentally duplicates the line ",
      "'+2.325 * log(Cavg) + 0.066 * BMCD22h'; Table 3 and Figures 1b/1d ",
      "confirm each term enters once."
    )
  )

  ini({
    # ==================================================================
    # Chen 2021 Table 3 ('Exposure-response analysis with MRD-negativity
    # as efficacy endpoint and Cavg as exposure metric') and Results
    # p. 186 (excluding the typesetter's duplicate third line of the
    # p. 186 equation):
    #   Logit(P) = -14.104 - 1.184 * BCYTOC1 - 0.600 * BCYTOC2
    #              + 2.325 * log(Cavg) + 0.066 * BMCD22h
    #
    # All five coefficients were estimated by R glm(family = 'binomial').
    # Note minor publisher sign typos in Table 3 95% CIs for Intercept
    # ('-19.4441, 9.5273' -> -9.5273) and BCYTOC1 ('-2.0554, 0.3366' ->
    # -0.3366, confirmed by OR upper CI exp(-0.3366) = 0.7142).
    # ==================================================================
    logit_ref                            <- -14.104 ; label("Logit of MRD-negativity at Cavg = 1 ng/mL, 0% CD22+ blasts, reference cytogenetics (unitless)") # Chen 2021 Table 3, MRD ER model, Intercept = -14.104 (P < 0.0001)
    cov_tum_cytogenetic_complex_t411_logit <-  -1.184 ; label("Log-odds shift of MRD-negativity for complex or t(4;11) cytogenetics vs reference (unitless)")  # Chen 2021 Table 3, MRD ER model, 'Baseline cytogenetics' (BCYTOC1) = -1.184 (OR 0.306, P = 0.0067)
    cov_tum_cytogenetic_missing_logit      <-  -0.600 ; label("Log-odds shift of MRD-negativity for missing or <20-metaphase cytogenetics vs reference (unitless)") # Chen 2021 Table 3, MRD ER model, 'Baseline cytogenetics (missing/unknown)' (BCYTOC2) = -0.600 (OR 0.549, P = 0.2191)
    cov_cav_logit                          <-   2.325 ; label("Log-odds of MRD-negativity per unit increase in natural-log InO Cavg (unitless)")                 # Chen 2021 Table 3, MRD ER model, 'Log(Cavg), ng/mL' = 2.325 (OR 10.222, P < 0.0001)
    cov_blast_cd22_pct_logit               <-   0.066 ; label("Log-odds of MRD-negativity per 1 percentage-point increase in baseline CD22-positive blasts (unitless)") # Chen 2021 Table 3, MRD ER model, 'Baseline CD22+, %' = 0.066 (OR 1.069, P = 0.0001)

    # ==================================================================
    # Source likelihood is Bernoulli (no residual variance estimated).
    # Placeholder fixed additive residual SD for rxode2 compatibility.
    # ==================================================================
    addSd_prob_mrd_negative <- fixed(0.001) ; label("Placeholder additive residual SD on typical-value MRD-negativity probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor (Chen 2021 Table 3; duplicate line in p. 186 prose
    # equation omitted as confirmed by Table 3 and Figures 1b and 1d).
    logit_mrd_negative <- logit_ref +
      cov_tum_cytogenetic_complex_t411_logit * TUM_CYTOGENETIC_COMPLEX_T411 +
      cov_tum_cytogenetic_missing_logit * TUM_CYTOGENETIC_MISSING +
      cov_cav_logit * log(CAV) +
      cov_blast_cd22_pct_logit * BLAST_CD22_PCT

    prob_mrd_negative <- expit(logit_mrd_negative)

    # Deterministic probability of achieving MRD-negativity. Downstream
    # callers can sample binary outcomes with rbinom(n, 1, prob_mrd_negative).
    prob_mrd_negative ~ add(addSd_prob_mrd_negative)
  })
}
