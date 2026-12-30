Turner_2023_nsclc_orr_mbma <- function() {
  description <- paste(
    "MBMA.",
    "Stage 1 of the sequential two-stage model-based meta-analysis (MBMA)",
    "of metastatic non-small cell lung cancer (mNSCLC) treated with",
    "standard-of-care programmed cell death protein-1 (PD-1) inhibitors",
    "(pembrolizumab and nivolumab, pooled as a class) with or without",
    "chemotherapy, or chemotherapy alone (Turner 2023 Table 1, ORR block).",
    "Mixed-effects logistic regression fitted to study-arm and subgroup",
    "overall response rate (ORR, RECIST 1.1 complete or partial response)",
    "data from 15 published phase I-III trials and retrospective cohorts",
    "(6,645 patients; 7 KEYNOTE trials, Aguilar 2019, and 7 CheckMate",
    "trials) curated in the Certara Clinical Outcomes Database. Log-odds of",
    "arm ORR depend on first-line versus second-line-or-greater therapy,",
    "percent squamous histology, continuous PD-L1 tumor proportion score",
    "(TPS) on PD-1 inhibitor arms, PD-1 inhibitor treatment indicator, and",
    "PD-1 inhibitor combination-therapy indicator, plus a between-trial",
    "random effect (SD 0.164 on the logit scale; variance 0.026896).",
    "Random effects are between-trial and NOT between-subject. Simulation",
    "scope: landmark study-arm ORR proportion in [0, 1] for synthetic",
    "control arm benchmarking; NOT suitable for individual-patient response",
    "simulation. Companion Stage 2 overall-survival model:",
    "Turner_2023_nsclc_os_mbma."
  )

  reference <- paste(
    "Turner DC, Wada R, Zhou H, Wang X, de Greef R, Valiathan C, Zhang L,",
    "Zhang N, Kuchimanchi M, Chen TT, Ballas M, Visser SAG.",
    "Model-based meta-analysis of non-small cell lung cancer with standard",
    "of care PD-1 inhibitors and chemotherapy for early development decision",
    "making. CPT Pharmacometrics Syst Pharmacol. 2023;12(11):1751-1763.",
    "doi:10.1002/psp4.12917. PMID:36642813. PMCID:PMC10681483.",
    "ORR structural equation and final parameter estimates: Methods",
    "'Overall response rate model' Equation 1 and Results Table 1 (ORR",
    "block); study inventory and cohort characteristics: Supporting",
    "Information Tables S1 and S2.",
    sep = " "
  )

  vignette <- "Turner_2023_nsclc_mbma"

  units <- list(
    time = "not applicable (landmark study-arm ORR meta-analysis; no time dimension)",
    dosing = "n/a (MBMA covariate-driven predictor; no dosing compartment)",
    concentration = "fraction/arm (prob_orr is the study-arm proportion of patients with RECIST 1.1 complete or partial response on a 0-1 scale; not a drug concentration)"
  )

  covariateData <- list(
    TRT_ANTIPD1 = list(
      description = "Study-arm indicator for anti-PD-1 inhibitor treatment (pembrolizumab or nivolumab, as monotherapy or in combination).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (chemotherapy alone)",
      source_name = "(1 if PD[L]-1 inhibitor, 0 if other) (Turner 2023 Table 1)",
      notes = "MBMA study-arm-level indicator. 1 = PD-1 inhibitor monotherapy or combination arm (pembrolizumab and nivolumab showed similar estimates and were pooled as a single class); 0 = chemotherapy alone. Enters both as a main effect (-0.596 at 0% PD-L1) and gating the continuous PD-L1 TPS slope (+1.813) and combination indicator (+1.036)."
    ),
    CONMED_CHEMO = list(
      description = "Study-arm indicator that the PD-1 inhibitor is given as combination therapy (primarily with platinum-based chemotherapy).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (monotherapy, or chemotherapy alone when TRT_ANTIPD1 = 0)",
      source_name = "(1 if PD[L]-1 inhibitor in combination therapy, 0 if other) (Turner 2023 Table 1)",
      notes = "MBMA study-arm-level indicator. Multiplied by TRT_ANTIPD1 inside model() so the combination term (+1.036) is active only on PD-1 inhibitor combination arms (giving net log-odds +1.036 - 0.596 = +0.440, OR 1.55 vs chemotherapy alone at 0% PD-L1). Note that the ORR dataset also included nivolumab + ipilimumab combination cohorts (CheckMate 012 Cohort 2 and CheckMate 227; Table S2) under PD-1 combination therapy."
    ),
    LINE_1L = list(
      description = "Study-arm indicator for first-line (1L) therapy versus second-line-or-greater (>=2L) therapy.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 in this model's parameterization (first-line); the source covariate is the opposite-polarity >=2L indicator, formed inside model() as (1 - LINE_1L)",
      source_name = "(1 if >=2L, 0 if 1L) (Turner 2023 Table 1)",
      notes = "MBMA study-arm-level indicator. Turner 2023 encodes the covariate as (1 if >=2L, 0 if 1L) with coefficient -0.597 (OR 0.55 vs 1L). Forming line2plus <- 1 - LINE_1L inside model() preserves both the 1L intercept reference (-1.048) and the exact published sign (-0.597)."
    ),
    TUMTP_SQUAM_PCT = list(
      description = "Study-arm-level percentage (0-100) of enrolled patients with squamous NSCLC histology.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      source_name = "% squamous histology (Turner 2023 Table 1); Sq (Table S2)",
      notes = "Reference value: 0% (all non-squamous histology). MBMA study-arm-level covariate scaled in percent (0-100); divided by 100 inside model() to match Table 1 (+0.154 * % squamous histology / 100). A 10-percentage-point increase gives OR = exp(0.0154) = 1.0155 (reported as 1.02). Included a priori based on clinical judgment."
    ),
    PDL1_TUM = list(
      description = "Study-arm-level continuous PD-L1 tumor proportion score (TPS, 0-100%), measured by 22C3 assay or equivalent.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      source_name = "continuous PD-L1 TPS value (Turner 2023 Table 1); PD-L1 expression (Table S2, Appendix S1)",
      notes = "Reference value: 0% (PD-L1 negative, <1% TPS). MBMA study-arm-level covariate scaled in percent (0-100); divided by 100 and gated by TRT_ANTIPD1 inside model() to match Table 1 (+1.813 * (PDL1_TUM / 100) * TRT_ANTIPD1). A 10-percentage-point increase on PD-1 arms gives OR = exp(0.1813) = 1.199 (reported as 1.20). CheckMate 5% cutoffs were converted to KEYNOTE 1% cutoffs in the logit domain using CheckMate 012 (Appendix S1). For Figure 3 scenarios, the paper maps PD-L1 categories to 0% (negative), 25% (weak), 70% (high), and 95% (superhigh); Appendix S1 assigns 75% to 'high' when computing arm-level weighted midpoints."
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Study-arm patient age.",
      units = "years",
      type = "continuous",
      notes = "Screened during forward search (p < 0.05 log-likelihood criterion; Methods 'Covariates') and not retained in the final ORR model."
    ),
    SEXM_PCT = list(
      description = "Study-arm percentage of male patients (0-100%).",
      units = "%",
      type = "continuous",
      notes = "Screened and not retained in the final ORR model. Median across 110 Table S2 strata rows is 58% (range 0-100% including sex-stratified subgroups). Source column 'Males' (Table S2)."
    ),
    SMOKE_PCT = list(
      description = "Study-arm percentage of current or former smokers (0-100%).",
      units = "%",
      type = "continuous",
      notes = "Screened and not retained in the final ORR model. Median across 110 Table S2 strata rows is 86% (range 0-100% including smoking-stratified subgroups). Source column 'Smokers' (Table S2)."
    ),
    PS_ECOG_0_PCT = list(
      description = "Study-arm percentage of patients with ECOG performance status 0 (0-100%).",
      units = "%",
      type = "continuous",
      notes = "Screened and not retained in the final ORR model. Median across 110 Table S2 strata rows is 35% (range 0-100% including ECOG-stratified subgroups). Source column 'Ps0' (Table S2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6645L,
    n_studies = 15L,
    age_range = "Adult patients with metastatic NSCLC; arm-level age not tabulated in Table S2 (Methods 'Covariates').",
    weight_range = "Not reported; body weight was not a covariate.",
    sex_female_pct = 42.0,
    disease_state = "Metastatic non-small cell lung cancer (mNSCLC), 1L and >=2L settings; median 23% squamous histology (range 0-100%), median 35% ECOG PS 0 (range 0-100%), median 86% smokers (range 0-100%) across 110 Table S2 strata rows.",
    dose_range = "Standard trial regimens of pembrolizumab, nivolumab, PD-1 inhibitor combinations, and chemotherapy; dose was not modeled.",
    regions = "Multinational phase I-III clinical trials and one retrospective PD-L1 cohort published 2012 to December 2019 (Certara Clinical Outcomes Database).",
    treatments = "7 KEYNOTE pembrolizumab trials (KEYNOTE-001, -010, -021, -024, -042, -189, -407), Aguilar 2019 retrospective pembrolizumab cohort, and 7 CheckMate nivolumab trials (CheckMate 003, 012, 017, 026, 057, 063, 227) with chemotherapy control arms (Table S1).",
    notes = paste(
      "Study-arm/subgroup-level MBMA (15 studies, 6,645 patients with ORR outcomes in Table S1; 110 arm/subgroup strata tabulated in Table S2).",
      "Each 'subject' in nlmixr2 represents a trial arm or subgroup stratum, not an individual patient.",
      "The random effect eta_study_logite0 is between-trial variability (SD 0.164 on the logit scale), NOT between-subject variability.",
      "sex_female_pct is derived as 100 minus the 58% median male percentage across the 110 Table S2 strata rows.",
      "Log-likelihoods of stratified trial data were weighted by 1/n where n is the number of stratifications (Methods and Appendix S1).",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # ORR MODEL FIXED EFFECTS (Turner 2023 Table 1, ORR block)
    # logit(ORR_ij) = Intercept + Covariate Terms_ij + eta_study_logite0
    # All six structural parameters are estimated point estimates with SEs.
    # =========================================================================
    logite0 <- -1.048
    label("Logit of reference ORR for 1L chemotherapy with 0% squamous histology (unitless)") # Table 1 ORR row 'Chemotherapy intercept' = -1.048 (SE 0.091)

    cov_line2_logite0 <- -0.597
    label("Additive logit shift on ORR for second-line-or-greater therapy versus 1L (unitless)") # Table 1 ORR row '>=2L' = -0.597 (SE 0.112); OR = 0.55

    cov_squam_logite0 <- 0.154
    label("Additive logit shift on ORR per 100% squamous histology (unitless)") # Table 1 ORR row '% Squamous histology' = +0.154 (SE 0.146); OR = 1.02 per 10%

    cov_pdl1_logite0 <- 1.813
    label("Additive logit shift on ORR per 100% continuous PD-L1 TPS on PD-1 inhibitor arms (unitless)") # Table 1 ORR row 'PD-L1 expression w/PD-1 inhibitor treatment' = +1.813 (SE 0.140); OR = 1.20 per 10%

    cov_combo_logite0 <- 1.036
    label("Additive logit shift on ORR for PD-1 inhibitor combination therapy versus PD-1 monotherapy (unitless)") # Table 1 ORR row 'PD-1 inhibitor combination therapy' = +1.036 (SE 0.111)

    cov_antipd1_logite0 <- -0.596
    label("Additive logit shift on ORR for PD-1 inhibitor treatment versus chemotherapy alone at 0% PD-L1 (unitless)") # Table 1 ORR row 'PD-1 inhibitor' = -0.596 (SE 0.102); mono OR = 0.55, combo net +0.440 OR = 1.55

    # =========================================================================
    # BETWEEN-TRIAL RANDOM EFFECT (Turner 2023 Table 1, ORR block)
    # MBMA between-trial variance on logit(ORR), NOT between-subject BSV.
    # Table 1 reports eta ~ N(0, 0.164^2); variance = 0.164^2 = 0.026896.
    # =========================================================================
    eta_study_logite0 ~ 0.026896 # Table 1 ORR row 'Random effect': eta ~ N(0, 0.164^2), variance 0.164^2 = 0.026896

    # =========================================================================
    # PLACEHOLDER RESIDUAL ERROR
    # Turner 2023 maximizes a stratification-weighted binomial log-likelihood
    # on responder counts (Appendix S1) and estimates no scalar residual SD.
    # A small nominal additive SD binds prob_orr for nlmixr2 forward solves.
    # =========================================================================
    addSd_prob_orr <- fixed(0.001)
    label("Placeholder additive residual SD on typical-value arm ORR proportion; not published (fraction)") # not from source; nominal placeholder for observation binding
  })

  model({
    # Source covariate '>=2L' is the complement of the canonical LINE_1L
    line2plus <- 1 - LINE_1L

    # Combination indicator is active only on PD-1 inhibitor arms
    is_io_combo <- TRT_ANTIPD1 * CONMED_CHEMO

    # Turner 2023 Table 1 (ORR block) and Methods Equation 1
    logit_orr <- logite0 +
      cov_line2_logite0 * line2plus +
      cov_squam_logite0 * (TUMTP_SQUAM_PCT / 100) +
      cov_pdl1_logite0 * (PDL1_TUM / 100) * TRT_ANTIPD1 +
      cov_combo_logite0 * is_io_combo +
      cov_antipd1_logite0 * TRT_ANTIPD1 +
      eta_study_logite0

    # Predicted study-arm overall response rate in [0, 1]
    prob_orr <- expit(logit_orr)

    prob_orr ~ add(addSd_prob_orr)
  })
}
attr(Turner_2023_nsclc_orr_mbma, "message") <-
  paste(
    "MBMA Stage 1: Study-arm overall response rate (ORR) in metastatic NSCLC",
    "for PD-1 inhibitors (pembrolizumab, nivolumab) and chemotherapy (Turner 2023,",
    "15 studies, 6,645 patients). Mixed-effects logistic regression.",
    "Inputs: TRT_ANTIPD1 (binary), CONMED_CHEMO (binary), LINE_1L (binary),",
    "TUMTP_SQUAM_PCT (%), PDL1_TUM (%). Output: prob_orr (proportion in [0, 1]).",
    "Random effect eta_study_logite0 is between-trial (SD 0.164), NOT between-subject.",
    "Companion OS model: Turner_2023_nsclc_os_mbma.",
    sep = " "
  )
Turner_2023_nsclc_orr_mbma
