Gao_2021_parpi_roc_pfs_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of progression-free survival (PFS) for ",
    "FDA-approved PARP inhibitors (olaparib, niraparib, rucaparib) as ",
    "maintenance therapy in recurrent ovarian cancer (ROC), fitted to ",
    "study-arm-level digitised Kaplan-Meier PFS curves from 8 randomised ",
    "controlled trials (16 treatment arms, 1,169 patients). PFS time follows ",
    "a two-parameter log-normal hazard distribution ",
    "S(t) = 1 - Phi((ln(t) - mu) / sigma) with log-scale location mu = 2.96 ",
    "(median PFS exp(2.96) = 19.30 months) for PARPi combination therapy ",
    "(reference) and scale sigma = 0.999. Monotherapy versus combination ",
    "therapy was the only retained covariate, reducing mu proportionally by ",
    "21.5% (mu = 2.96 * (1 - 0.215) = 2.3236, median PFS 10.21 months). ",
    "Individual PARPi drug, biomarker status (BRCAm/BRCAwt/HRDp), ECOG ",
    "performance status, age, blinding and platinum sensitivity were screened ",
    "and not retained in the final NONMEM model (the paper's subgroup ",
    "simulations pool arm-level post-hoc estimates by random-effects ",
    "meta-analysis). Random effects are MBMA BETWEEN-STUDY variability only ",
    "(exponential on mu and sigma, SDs 0.159 and 0.142), and the combined ",
    "additive plus proportional residual error is weighted by each arm's ",
    "binomial standard error sqrt(S(t)*(1 - S(t))/N_ARM). There is no ODE, ",
    "no dosing event and no PK layer; time is in months and the model ",
    "outputs the study-arm PFS probability prob_pfs, median PFS median_pfs ",
    "(months), instantaneous hazard hazard_pfs and cumulative hazard ",
    "cumhazard_pfs. Simulation scope is STUDY-ARM-LEVEL PFS curves, NOT ",
    "individual-patient event times."
  )

  reference <- paste(
    "Gao L, Chen R, Li T, Li L, Zheng Q.",
    "Quantitative Analysis of the Efficacy of PARP Inhibitors as Maintenance",
    "Therapy in Recurrent Ovarian Cancer.",
    "Front Pharmacol. 2021;12:771836.",
    "doi:10.3389/fphar.2021.771836.",
    "PMID:34819864. PMCID:PMC8606554.",
    "Structural and error equations: Methods 'Model Building' Eqs. 4-10.",
    "Final covariate equation and parameter estimates: Results 'Model",
    "Establishment' Eq. 11 and Table 2. Included trial arms and VPC:",
    "Supplementary Table S1 and Figure S4.",
    sep = " "
  )

  vignette <- "Gao_2021_parpi_roc_pfs_mbma"

  paper_specific_parameters <- c(
    "lmean_log_time_pfs"
  )

  units <- list(
    time = "month",
    dosing = "n/a (no dosing events; treatment regimen enters only through the binary monotherapy indicator CONMED_ANTINEO_NONE)",
    concentration = "probability/arm (prob_pfs is the study-arm progression-free survival probability on 0-1; there is no drug concentration)"
  )

  covariateData <- list(
    CONMED_ANTINEO_NONE = list(
      description = "Study-arm antineoplastic-monotherapy indicator: 1 = PARP inhibitor administered as monotherapy (no concomitant antineoplastic agent), 0 = PARP inhibitor administered in combination with another antineoplastic (chemotherapy, bevacizumab or cediranib).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (PARPi combination therapy, per Gao 2021 Eq. 11 where theta_Combo = 0 for combination therapy and -0.215 for monotherapy)",
      notes = paste(
        "MBMA study-arm-level indicator, not an individual-patient covariate.",
        "Matches Gao 2021 Eq. 11 directly with no polarity flip: combination",
        "therapy is the reference level (mu_pop = 2.96, median PFS 19.30",
        "months) and monotherapy applies the proportional shift",
        "cov_mono_mu_pfs = -0.215 (mu_pop = 2.96 * 0.785 = 2.3236, median PFS",
        "10.21 months). Across the 8 trials, 1,077 patients received PARPi",
        "monotherapy and 92 received PARPi combination therapy (Results",
        "'Characteristics of the Included Studies'; Table 1).",
        sep = " "
      ),
      source_name = "Combo / type of therapy (Gao 2021 Eq. 11 and Table 2 row 'Combo on mu')"
    ),
    N_ARM = list(
      description = "Number of patients in the study arm contributing to the observed Kaplan-Meier PFS curve.",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Study-design quantity supplied per observation row; enters only the",
        "binomial standard-error weight SE_ji = sqrt(S*(1 - S)/N_ARM) of the",
        "residual error model (Gao 2021 Eqs. 7-8), following the",
        "He_2021_psoriasis_pasi75_mbma and Yu_2022_crohns_cdai150_mbma",
        "convention. Does not affect typical-value predictions. Across the",
        "16 included arms (Supplementary Table S1), arm sizes ranged from",
        "approximately 20 to 245 patients.",
        sep = " "
      ),
      source_name = "Ni (Gao 2021 Eq. 8, 'the sample size of study i')"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Study-arm median age of enrolled patients.",
      units = "years",
      type = "continuous",
      notes = "Screened as a continuous covariate (Eq. 9) and not retained in forward/backward selection (p < 0.05 backward criterion; Methods 'Model Building'). Arm medians ranged from 53.5 to 67.0 years (overall median 58.1 years; Table 1)."
    ),
    PS_ECOG_0_PCT = list(
      description = "Study-arm percentage (0-100) of patients with baseline ECOG performance status 0.",
      units = "%",
      type = "continuous",
      notes = "Screened and not retained in the final model. Table 1 medians (range): BRCAm 70.0% (50.0-84.0%), BRCAwt 70.0% (68.9-74.0%), HRDp 70.0%."
    ),
    PS_ECOG_1_PCT = list(
      description = "Study-arm percentage (0-100) of patients with baseline ECOG performance status 1.",
      units = "%",
      type = "continuous",
      notes = "Screened and not retained in the final model. Table 1 medians (range): BRCAm 28.0% (15.0-40.6%), BRCAwt 28.0% (18.0-30.0%), HRDp 28.0%."
    ),
    PLATINUM_RESISTANT = list(
      description = "Study-arm indicator for partially platinum-resistant recurrent ovarian cancer (progression/relapse within 12 months of platinum chemotherapy) versus platinum-sensitive disease.",
      units = "(binary)",
      type = "binary",
      notes = "Not retained as a covariate in the final NONMEM model (Discussion: only 64 partially platinum-resistant patients across 2 arms of Kaye 2012 vs 1,105 platinum-sensitive patients). Evaluated post hoc via random-effects meta-analysis of arm EBEs (Table 3, Figure 2)."
    ),
    BIOMARKER_STATUS = list(
      description = "Study-arm biomarker stratum (BRCA mutated, BRCA wild-type, or HRD-positive).",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened and not retained in the final NONMEM model (669 BRCAm, 100 BRCAwt, 400 HRDp across 9, 3 and 4 treatment groups; Table 1). Evaluated post hoc via random-effects meta-analysis of arm EBEs (Table 3, Figure 2). Documented here only; no register entry is minted."
    ),
    TRIAL_BLINDING = list(
      description = "Study-level indicator of trial blinding (double-blind versus open-label RCT).",
      units = "(binary)",
      type = "binary",
      notes = "Screened as a study-design covariate and not retained (4 of 8 trials were double-blind, 4 open-label; Supplementary Table S1). A sensitivity analysis excluding open-label studies yielded consistent estimates (Table 2, Sensitivity analysis column). Documented here only; no register entry is minted."
    ),
    PARPI_DRUG = list(
      description = "PARP inhibitor administered in the study arm (olaparib, niraparib, or rucaparib).",
      units = "(categorical)",
      type = "categorical",
      notes = "Not retained in the final NONMEM model (501 olaparib, 302 niraparib, 366 rucaparib per Results text; Conclusion: 'no significant difference in PFS between olaparib, niraparib, and rucaparib'). Evaluated post hoc via arm-level meta-analysis (Table 3, Figure 2). Documented here only; no register entry is minted."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1169L,
    n_studies = 8L,
    n_arms = 16L,
    age_range = "arm median ages 53.5-67.0 years (overall median 58.1 years; Table 1)",
    sex_female_pct = 100,
    disease_state = paste(
      "Recurrent ovarian cancer (ROC) receiving PARP inhibitor maintenance",
      "therapy: 1,105 platinum-sensitive and 64 partially platinum-resistant;",
      "biomarker strata: 669 BRCAm (9 arms), 100 BRCAwt (3 arms), 400",
      "HRD-positive (4 arms); median ECOG 0 70.0% (range 50.0-84.0%),",
      "ECOG 1 28.0% (range 15.0-40.6%) (Table 1).",
      sep = " "
    ),
    dose_range = paste(
      "Olaparib 400-800 mg/day (tablets 150 mg BID or capsules 200/400 mg",
      "BID, n = 501), niraparib 300 mg QD (n = 302), rucaparib 1,200 mg/day",
      "(600 mg BID, n = 366). Monotherapy n = 1,077; combination therapy",
      "n = 92 (cediranib, bevacizumab, or chemotherapy). Dose was not",
      "modelled directly (Table 1; Supplementary Table S1).",
      sep = " "
    ),
    regions = "Multinational randomised phase II and III trials identified from PubMed, EMBASE and Cochrane Library to 6 February 2020.",
    notes = paste(
      "Study-arm-level MBMA fitted in NONMEM 7.3 (FOCE) to Kaplan-Meier PFS",
      "curves digitised with GetData 2.26 from 8 RCTs (Kaye 2012, Ledermann",
      "2014 [Study 19], Oza 2015 [Study 41], Mirza 2016 [NOVA], Coleman 2017",
      "[ARIEL3], Pujade-Lauraine 2017 [SOLO2], Mirza 2019 [AVANOVA2], Liu",
      "2019; 16 arms total, Supplementary Table S1 and Figure S5). Random",
      "effects are BETWEEN-STUDY, not between-subject. A sensitivity analysis",
      "excluding the 4 open-label trials is reported in Table 2 and excluded",
      "from extraction as a robustness check.",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # Structural parameters -- Gao 2021 Table 2 ('List of final model
    # parameters, bootstrap results and sensitivity analysis') and Eq. 11.
    # All structural parameters are estimated point estimates (not fixed).
    #
    # Both sigma and mu carry exponential between-study random effects per
    # Eq. 6 (P_i = P_pop * exp(eta_i)), so both are stored on the log scale
    # (lsigma_pfs, lmu_pfs) and back-transformed inside model().
    # =========================================================================

    lsd_log_time_pfs <- log(0.999)
    label("Scale parameter sigma of the log-normal PFS hazard distribution (unitless)") # Gao 2021 Table 2, row 'sigma' = 0.999 (SE 4.1%, bootstrap median 0.997, 95% CI 0.921-1.083)

    lmean_log_time_pfs <- log(2.96)
    label("Location parameter mu of the log-normal PFS distribution for PARPi combination therapy; log-months, median PFS = exp(mu) = 19.30 months (unitless)") # Gao 2021 Table 2, row 'mu' = 2.96 (SE 3.4%, bootstrap median 2.96, 95% CI 2.68-3.19) and Eq. 11

    cov_mono_mean_log_time_pfs <- -0.215
    label("Proportional shift in mu for PARPi monotherapy relative to combination therapy (unitless)") # Gao 2021 Table 2, row 'Combo on mu' = -0.215 (SE 22.3%, bootstrap median -0.213, printed 95% CI -0.302~0.108) and Eq. 11

    # =========================================================================
    # BETWEEN-STUDY variability -- Gao 2021 Table 2 ('Variability parameters')
    # and Eq. 6 (P_i = P_pop * exp(eta_i)). These are MBMA inter-STUDY random
    # effects, NOT individual-patient BSV, so they use the eta_study_* prefix.
    #
    # SCALE VERIFICATION: Table 2 prints bare numbers for eta(sigma) = 0.142
    # (SE 15.0%) and eta(mu) = 0.159 (SE 11.5%) without stating SD versus
    # variance. Two independent checks settle the reading as SDs (omega), so
    # the variances entered in ini() are 0.142^2 = 0.020164 and 0.159^2 =
    # 0.025281:
    #   (1) Figure S4 (VPC of the final model) has a 95% band of [0.32, 0.75]
    #       at 10 months and [0.01, 0.14] at 60 months for monotherapy.
    #       Treating 0.142 and 0.159 as variances (SD 0.377 and 0.399) gives
    #       [0.06, 1.00] at 10 months and [0.00, 0.83] at 60 months, which is
    #       ruled out; treating them as SDs matches Figure S4 closely.
    #   (2) With 16 arms (df = 15), the theoretical minimum RSE of a variance
    #       estimate is sqrt(2/15) = 36.5%, whereas the RSE of an SD is half
    #       that (18.3%), matching Table 2's 15.0% and 11.5%.
    # =========================================================================

    eta_study_lsd_log_time_pfs ~ 0.020164 # Gao 2021 Table 2, row 'eta(sigma)' = 0.142 (SE 15.0%, bootstrap 0.134, 95% CI 0.070-0.171); SD = 0.142 -> variance = 0.142^2 = 0.020164
    eta_study_lmean_log_time_pfs ~ 0.025281 # Gao 2021 Table 2, row 'eta(mu)' = 0.159 (SE 11.5%, bootstrap 0.150, 95% CI 0.104-0.186); SD = 0.159 -> variance = 0.159^2 = 0.025281

    # =========================================================================
    # RESIDUAL ERROR -- Gao 2021 Table 2 and Eqs. 7-8:
    #   Obs = Pred * (1 + SE * eps1) + SE * eps2,
    #   SE  = sqrt(Obs * (1 - Obs) / N_ARM).
    # Read as SDs consistent with the eta rows in the same Table 2 block
    # (and matching He_2021_psoriasis_pasi75_mbma). Table 2 prints 'eps(pop)'
    # as a typographical error for proportional error 'eps(prop)'. In model(),
    # SE is evaluated using the model prediction prob_pfs so the model can be
    # simulated forward without observed data.
    # =========================================================================

    addSd <- 1.241
    label("Unit-SE additive residual SD multiplier on SE = sqrt(S*(1-S)/N_ARM) (unitless)") # Gao 2021 Table 2, row 'eps(add)' = 1.241 (SE 20.4%, bootstrap 1.200, 95% CI 0.456-1.694)

    propSd <- 0.429
    label("Unit-SE proportional residual SD multiplier on S*SE = S*sqrt(S*(1-S)/N_ARM) (unitless)") # Gao 2021 Table 2, row 'eps(pop)' [typo for prop] = 0.429 (SE 26.5%, bootstrap 0.432, 95% CI 0.269-0.715)
  })

  model({
    # 1. Study-arm log-normal parameters (Eqs. 6 and 11).
    #    CONMED_ANTINEO_NONE = 0 for combination therapy (reference),
    #    CONMED_ANTINEO_NONE = 1 for monotherapy.
    sd_log_time_pfs <- exp(lsd_log_time_pfs + eta_study_lsd_log_time_pfs)
    mean_log_time_pfs <- exp(lmean_log_time_pfs + eta_study_lmean_log_time_pfs) * (1 + cov_mono_mean_log_time_pfs * CONMED_ANTINEO_NONE)

    # 2. Study-arm median PFS in months (log-normal median = exp(mu)).
    median_pfs <- exp(mean_log_time_pfs)

    # 3. Log-normal survival function S(t) = exp(-int_0^t h(u) du) = 1 - Phi(Z)
    #    (analytic integral of Eqs. 4-5), plus instantaneous hazard h(t) and
    #    cumulative hazard H(t). The 1e-6 offset keeps log(t) finite at t = 0
    #    where S(0) = 1.
    t_pos <- t + 1e-6
    z_pfs <- (log(t_pos) - mean_log_time_pfs) / sd_log_time_pfs
    prob_pfs <- 1 - pnorm(z_pfs)

    pdf_pfs <- exp(-0.5 * z_pfs * z_pfs) / (t_pos * sd_log_time_pfs * sqrt(2 * pi))
    hazard_pfs <- pdf_pfs / (prob_pfs + 1e-30)
    cumhazard_pfs <- -log(prob_pfs + 1e-30)

    # 4. Binomial-SE-weighted combined residual error (Eqs. 7-8).
    se_arm <- sqrt(max(prob_pfs * (1 - prob_pfs), 0) / N_ARM)
    addSd_arm <- addSd * se_arm
    propSd_arm <- propSd * se_arm
    prob_pfs ~ add(addSd_arm) + prop(propSd_arm)
  })
}
