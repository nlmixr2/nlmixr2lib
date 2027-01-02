Pourzanjani_2024_lu177psma617_tgi <- function() {
  description <- paste(
    "Biexponential tumor growth inhibition (TGI) model of the sum of longest",
    "diameters (SLD, mm) with a tumor-driven nontarget-progression hazard, fit",
    "by Bayesian inversion of the published progression-free survival curve",
    "and response counts of the VISION trial (metastatic castration-resistant",
    "prostate cancer after chemotherapy; lutetium-177-PSMA-617 plus standard",
    "of care versus standard of care alone). The SLD is the sum of a",
    "drug-sensitive and a more resistant fraction that share one growth rate",
    "and are killed at arm-specific rates: SLD(t) = SLD0 * (f *",
    "exp((kg - kkill) * t) + (1 - f) * exp((kg - kkill_resist) * t)). The",
    "growth rate is log-normal regularized to an upper bound of 0.02/day, the",
    "sensitive fraction is logit-normal and the baseline SLD is log-normal",
    "(median 10 mm, fixed). Nontarget progression (new or progressing",
    "nontarget lesions, or death) has hazard exp(lambda0 + lambda1 * SLD +",
    "lambda2 * dSLD/dt), with lambda and the log-normal SLD measurement error",
    "fixed from an undisclosed individual-level prostate cancer dataset. The",
    "treatment arm is the covariate TRT (1 = standard of care, 2 =",
    "lutetium-177-PSMA-617 plus standard of care); time 0 is randomization.",
    "Sister fits of the same model: Pourzanjani_2024_enzalutamide_tgi",
    "(PREVAIL) and Pourzanjani_2024_cabazitaxel_docetaxel_tgi (FIRSTANA).",
    sep = " "
  )
  reference <- paste(
    "Pourzanjani A, Modi S, Connarn J, Zhang X, Upreti V, Lin CW, Mehta K.",
    "A novel Bayesian generative approach for estimating tumor dynamics from",
    "published studies. CPT Pharmacometrics Syst Pharmacol.",
    "2024;13(8):1341-1353. doi:10.1002/psp4.13163. PMID: 38778515.",
    "PMCID: PMC11330188. Model structure: Methods equations for R(t) and",
    "h(t); population distributions, priors and the fixed sigma and lambda:",
    "Supplementary Materials (Data S1); authors' Stan model and R driver:",
    "Data S2 and Data S3; posterior medians: Table 1 (VISION rows).",
    sep = " "
  )
  vignette <- "Pourzanjani_2024_mcrpc_tgi"
  units <- list(
    time = "day",
    dosing = "none (no dose events; the treatment arm enters as the covariate TRT)",
    concentration = "mm (the output sld is the sum of the longest diameters of target lesions, not a drug concentration)"
  )

  # sensitive_cells and resistant_cells hold the SLD contributions (mm) of the
  # two tumor fractions of the biexponential model; cumhaz is the cumulative
  # hazard of nontarget progression.
  compartmentData <- list(
    sensitive_cells = list(
      analyte = "drug-sensitive ('normal') fraction of the target-lesion SLD, R0 * f * exp((kg - kkill) * t)",
      units = "mm",
      specimen = "not applicable",
      verified = TRUE
    ),
    resistant_cells = list(
      analyte = "more resistant fraction of the target-lesion SLD, R0 * (1 - f) * exp((kg - kkill_resist) * t)",
      units = "mm",
      specimen = "not applicable",
      verified = TRUE
    ),
    cumhaz = list(
      analyte = "cumulative hazard of nontarget progression (new lesion, nontarget-lesion progression or death)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    TRT = list(
      description = "VISION treatment arm",
      units = "(categorical)",
      type = "categorical",
      reference_category = "1 (standard of care alone)",
      notes = "Time-fixed. 1 = standard of care (SOC) alone; 2 = lutetium-177-PSMA-617 plus SOC (Lu177). Selects the arm-specific kill rates kkill and kkill_resist; the growth, fraction and baseline distributions are shared by the two arms (Table 1). Any other value gives zero kill rates.",
      source_name = "arm (Stan data array 'arm')"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 581L,
    n_studies = 1L,
    age_range = "not reported",
    weight_range = "not reported",
    sex_female_pct = 0,
    race_ethnicity = "not reported",
    disease_state = "Metastatic castration-resistant prostate cancer after taxane chemotherapy (post-chemo), phase 3 VISION trial (2021)",
    dose_range = "Lutetium-177-PSMA-617 plus standard of care (n = 385) or standard of care alone (n = 196); doses not modelled",
    regions = "not reported",
    data_source = "Published summary data only: digitized progression-free survival curve with its risk table, number of responders (PR + CR) and of complete responders per arm",
    notes = paste(
      "Pourzanjani 2024 Table 1 (VISION rows): SOC N = 196, 64 PR + CR, 0 CR;",
      "Lu177 N = 385, 184 PR + CR, 17 CR. Table 1 prints median PFS 8.7 months",
      "for SOC and 3.4 months for Lu177 (see the vignette on this ordering).",
      "No individual patient data were used.",
      sep = " "
    )
  )

  ini({
    # Pourzanjani 2024 Table 1 prints posterior medians (90% credible
    # intervals) of the population and arm-specific parameters; all rate
    # constants are per day. The parameterization follows the authors' Stan
    # model (Data S3): kg_i = c * v / (c + v) with v = TVkg * exp(omega_kg *
    # eta), f_i = inv_logit(TVf + omega_f * eta), R0_i = TVR0 * exp(omega_R0 *
    # eta). Table 1 mu is TVkg (natural scale, before regularization) for kg
    # and TVf (logit scale) for f; tau is the SD of the normal random effect.

    lrbase_sld <- fixed(log(10))
    label("Median baseline SLD R0 (mm)") # Supplement 'Details on Priors': mu_R0 = 10 for all studies; Data S2 TVR0 = 10
    lkgrow <- log(0.02)
    label("Typical tumor growth rate before regularization, TVkg (1/day)") # Table 1 VISION mu_kg = 0.02 (0.01-0.04)
    kgrow_max <- fixed(0.02)
    label("Upper bound c of the regularized log-normal growth rate (1/day)") # Supplement 'Choice of Population Distributions': c fixed to 0.02/day; Data S3 reg_tails(..., 0.02)
    logitfsen <- 1.34
    label("Logit of the typical initial drug-sensitive fraction, TVf (unitless)") # Table 1 VISION mu_f = 1.34 (0.42-2.16)

    lkkill_soc <- log(0.006)
    label("Kill rate of the sensitive fraction, SOC arm, kkill (1/day)") # Table 1 VISION SOC kkill = 0.006 (0.003-0.010)
    lkkill_resist_soc <- log(0.001)
    label("Kill rate of the resistant fraction, SOC arm, kkillr (1/day)") # Table 1 VISION SOC kkillr = 0.001 (0.0001-0.003)
    lkkill_lu177psma617 <- log(0.020)
    label("Kill rate of the sensitive fraction, Lu177 + SOC arm, kkill (1/day)") # Table 1 VISION Lu177 kkill = 0.020 (0.016-0.025)
    lkkill_resist_lu177psma617 <- log(0.005)
    label("Kill rate of the resistant fraction, Lu177 + SOC arm, kkillr (1/day)") # Table 1 VISION Lu177 kkillr = 0.005 (0.002-0.008)

    # Nontarget-progression hazard h(t) = exp(lambda0 + lambda1 * R(t) +
    # lambda2 * R'(t)), R in mm and R' in mm/day (Data S3 ode_rhs).
    lhaz_base <- fixed(-6.4)
    label("Baseline hazard of nontarget progression at zero SLD and zero SLD slope, exp(lambda0) (1/day)") # Supplement 'Details on Priors for Observational Noise and Nontarget Hazard Parameters': lambda0 = -6.4 (fixed)
    cov_sld_haz <- fixed(0.014)
    label("Change in the log nontarget hazard per mm of SLD, lambda1 (1/mm)") # Supplement: lambda1 = 0.014 (fixed)
    cov_dsld_haz <- fixed(2.6)
    label("Change in the log nontarget hazard per mm/day of SLD rate of change, lambda2 (day/mm)") # Supplement: lambda2 = 2.6 (fixed)

    # Random effects are standard normal scaled by tau (Data S3), so the
    # variance is tau^2. Kill rates carry no IIV (Data S3 omega_kkill = 0).
    etalrbase_sld ~ fixed(0.25) # Supplement: tau_R0 = 0.5 for all studies; 0.5^2 = 0.25
    etalkgrow ~ 0.6084 # Table 1 VISION tau_kg = 0.78 (0.52-1.01); 0.78^2 = 0.6084
    etalogitfsen ~ 3.3124 # Table 1 VISION tau_f = 1.82 (1.22-2.43); 1.82^2 = 3.3124

    expSd <- fixed(0.1)
    label("Log-scale SLD measurement error SD, sigma (unitless)") # Supplement: sigma = 0.1 (fixed); Data S2 sigma = 0.1
  })
  model({
    rbase_sld <- exp(lrbase_sld + etalrbase_sld)
    # Regularized log-normal growth rate: log-normal below p_max, bounded by it.
    kgrow_unbounded <- exp(lkgrow + etalkgrow)
    kgrow <- kgrow_max * kgrow_unbounded / (kgrow_max + kgrow_unbounded)
    fsen <- expit(logitfsen + etalogitfsen)

    # Arm-specific kill rates (TRT 1 = SOC, 2 = Lu177 + SOC).
    kkill <- exp(lkkill_soc) * (TRT == 1) + exp(lkkill_lu177psma617) * (TRT == 2)
    kkill_resist <- exp(lkkill_resist_soc) * (TRT == 1) +
      exp(lkkill_resist_lu177psma617) * (TRT == 2)

    sensitive_cells(0) <- rbase_sld * fsen
    resistant_cells(0) <- rbase_sld * (1 - fsen)
    d/dt(sensitive_cells) <- (kgrow - kkill) * sensitive_cells
    d/dt(resistant_cells) <- (kgrow - kkill_resist) * resistant_cells

    sld <- sensitive_cells + resistant_cells
    dsld <- (kgrow - kkill) * sensitive_cells + (kgrow - kkill_resist) * resistant_cells

    # The authors' Stan code stops integrating once the cumulative hazard
    # exceeds 100 (survival exp(-100), numerically zero). A fast-growing
    # tumor can push the log hazard past the double-precision range within a
    # single step; bounding it at 10 (22000/day, which carries the cumulative
    # hazard from 0 to 100 in under 0.005 day) keeps the state finite without
    # moving a progression across a scan.
    log_haz_nontarget <- lhaz_base + cov_sld_haz * sld + cov_dsld_haz * dsld
    haz_nontarget <- exp(min(log_haz_nontarget, 10))
    d/dt(cumhaz) <- haz_nontarget
    sur_nontarget <- exp(-cumhaz)

    sld ~ lnorm(expSd)
  })
}
