Nguyen_2017_sofosbuvir_ledipasvir <- function() {
  description <- paste(
    "Population multiscale HCV viral-kinetic model of four sofosbuvir-based",
    "regimens in adults with chronic hepatitis C genotype 1 (Nguyen 2017):",
    "sofosbuvir + ribavirin (24 weeks, SPARE), sofosbuvir + ledipasvir (12",
    "weeks, SYNERGY) and sofosbuvir + ledipasvir + GS-9669 (radalbuvir) or",
    "+ GS-9451 (vedroprevir) (6 weeks, SYNERGY). The total plasma HCV RNA is",
    "the approximate analytic solution of the Rong multiscale model (Eq. 1)",
    "after a delay Tlag: the regimen blocks intracellular viral RNA",
    "production (eps_alpha) and, for the ledipasvir-containing regimens,",
    "virion assembly/secretion (eps_s; fixed to 0 for sofosbuvir +",
    "ribavirin); the regimen also shifts the infected-cell loss rate delta.",
    "The extended model splits the total into infectious and non-infectious",
    "virus: the probability that a released virion is infectious decays as",
    "p0 * exp(-lambda * t) during treatment (Eq. 3, Model 1), with lambda",
    "calibrated per regimen to a 95% SVR; a supplementary Model 2 drops it",
    "at once to a constant p_I (Eq. S14). The infectious-virus outputs are",
    "not observed; the cure boundary is 6.7e-5 IU/mL. Time is days since",
    "treatment start; the solution describes the on-treatment decline only.",
    sep = " "
  )
  reference <- paste(
    "Nguyen THT, Guedj J, Uprichard SL, Kohli A, Kottilil S, Perelson AS.",
    "The paradox of highly effective sofosbuvir-based combination therapy",
    "despite slow viral decline: can we still rely on viral kinetics?",
    "Sci Rep. 2017;7:10233. doi:10.1038/s41598-017-09776-z.",
    "Model equations from Eqs. 1-3 and the Supplementary Text (Eqs. 11-14);",
    "final estimates from Table 1, Table 2 (p0 = 1% row) and Table S3.",
    sep = " "
  )
  vignette <- "Nguyen_2017_sofosbuvir_ledipasvir"

  paper_specific_parameters <- c("llog10rbase", "lsf_kdeg_vrna", "finf0", "lfinf_m2", "lk_assembly_secretion")

  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; each regimen acts with constant effectiveness from time 0, the start of treatment)",
    concentration = "log10(IU/mL) for log10_viral_load; IU/mL for vl, vl_inf and vl_inf_m2"
  )

  covariateData <- list(
    TRT_LEDIPASVIR = list(
      description = "Ledipasvir-containing regimen indicator: 1 = sofosbuvir + ledipasvir with or without GS-9669 or GS-9451 (SYNERGY), 0 = sofosbuvir + ribavirin (SPARE).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sofosbuvir + ribavirin, the SPARE trial)",
      notes = "Time-fixed per subject. Switches on the assembly/secretion block eps_s (fixed to 0 without an NS5A or protease inhibitor), shifts the logit of eps_alpha from 0.9996 to 0.98, lowers delta from 0.198 to 0.141 /day unless GS-9451 is also given, and switches on the decline of the infectious fraction (lambda) and the Model 2 infectious fraction p_I.",
      source_name = "Treatment group (SOF + RBV vs SOF + LDV +/- DAA)"
    ),
    TRT_RADALBUVIR = list(
      description = "GS-9669 (radalbuvir, non-nucleoside NS5B polymerase inhibitor) add-on indicator: 1 = sofosbuvir + ledipasvir + GS-9669, 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no GS-9669)",
      notes = "Only meaningful with TRT_LEDIPASVIR = 1; mutually exclusive with TRT_VEDROPREVIR. Changes only lambda (0.247 vs 0.166 /day at p0 = 1%) and the Model 2 p_I (3.5e-7 vs 9.5e-7); the total-virus parameters equal those of sofosbuvir + ledipasvir (Table 1).",
      source_name = "SOF + LDV + GS-9669 treatment group"
    ),
    TRT_VEDROPREVIR = list(
      description = "GS-9451 (vedroprevir, NS3/4A protease inhibitor) add-on indicator: 1 = sofosbuvir + ledipasvir + GS-9451, 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no GS-9451)",
      notes = "Only meaningful with TRT_LEDIPASVIR = 1; mutually exclusive with TRT_RADALBUVIR. Keeps delta at 0.198 /day (grouped with sofosbuvir + ribavirin in Table 1) and changes lambda (0.217 /day at p0 = 1%) and the Model 2 p_I (1.2e-6).",
      source_name = "SOF + LDV + GS-9451 treatment group"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 114L,
    n_studies = 2L,
    age_range = NA_character_,
    sex_female_pct = 36.7,
    race_ethnicity = "Black 87.5%, White 10.8%, Hispanic 1.7% (Table S1, all 120 enrolled patients)",
    disease_state = "Treatment-naive adults with chronic HCV genotype 1a (70%) or 1b infection; HAI fibrosis 0-2 in about 70% (SPARE) and stage F3-4 in 32% of SYNERGY patients; baseline HCV RNA median 6.1-6.8 log10 IU/mL by group.",
    dose_range = "Sofosbuvir 400 mg once daily with weight-based or low-dose (600 mg/day) ribavirin for 24 weeks (SPARE, n = 60 enrolled); sofosbuvir 400 mg + ledipasvir 90 mg once daily for 12 weeks, or for 6 weeks with GS-9669 250 mg twice daily or GS-9451 80 mg once daily (SYNERGY, n = 20 per group).",
    regions = "United States (NIAID-sponsored trials)",
    notes = "Pooled SPARE (NCT01441180) and SYNERGY (NCT01805882) on-treatment HCV RNA (Abbott RealTime assay, LOQ 12 IU/mL, LOD 3 IU/mL). Six SPARE patients were excluded (five non-adherent rebounds, one baseline viral load of 63 IU/mL), leaving 114 of the 120 in Table S1; the SPARE ribavirin arms were pooled as one group. Observed SVR 69%, 100%, 95% and 95% for SOF + RBV, SOF + LDV, SOF + LDV + GS-9669 and SOF + LDV + GS-9451."
  )

  ini({
    # Viral-kinetic parameters (Table 1; time in days)
    llog10rbase <- log(5.96)
    label("Baseline (pre-treatment) HCV RNA on the log10 scale, log10(V0) (log10 IU/mL)") # Table 1: log10(V0) = 5.96 (RSE 1%)
    lkel_virus <- log(14.4)
    label("Plasma virion clearance rate c (1/day)") # Table 1: c = 14.4 (RSE 12%)
    lkdeath_infected <- log(0.198)
    label("Loss rate of infected cells delta, SOF + RBV or SOF + LDV + GS-9451 (1/day)") # Table 1: delta SOF+RBV or SOF+LDV+GS-9451 = 0.198 (RSE 7%)
    cov_trt_ledipasvir_kdeath_infected <- log(0.141 / 0.198)
    label("Log-scale shift of delta for SOF + LDV with or without GS-9669 (unitless)") # Table 1: delta SOF+LDV+/-GS-9669 = 0.141 (RSE 9%), p = 0.0025
    ltlag_effect <- log(0.071)
    label("Delay Tlag before the treatment effect starts (day)") # Table 1: Tlag = 0.071 (RSE 8%), variability 0
    lkprod_vrna <- fixed(log(40))
    label("Intracellular viral RNA production rate alpha (1/day)") # Table 1: alpha = 40, fixed (RSE '-')
    lk_assembly_secretion <- log(4.44)
    label("Virion assembly and secretion rate rho (1/day)") # Table 1: rho = 4.44 (RSE 9%)
    lkdeg_vrna <- log(0.87)
    label("Intracellular viral RNA degradation rate mu (1/day)") # Table 1: mu = 0.87 (RSE 9%), variability 0
    lsf_kdeg_vrna <- fixed(log(1))
    label("Drug-induced enhancement factor kappa of intracellular RNA degradation (unitless)") # Table 1: kappa = 1, fixed; Methods: fixed to 1 for identifiability

    # Treatment effectiveness (Table 1; logit-normal)
    logitefficacy_rna_production <- logit(0.9996)
    label("Effectiveness in blocking viral RNA production eps_alpha, SOF + RBV (fraction)") # Table 1: eps_alpha SOF+RBV = 0.9996 (RSE 2%)
    cov_trt_ledipasvir_efficacy_rna_production <- logit(0.98) - logit(0.9996)
    label("Logit-scale shift of eps_alpha for SOF + LDV with or without GS-9669 or GS-9451 (unitless)") # Table 1: eps_alpha SOF+LDV+/-DAA = 0.98 (RSE 5%), p < 1e-10
    logitefficacy_assembly_secretion <- logit(0.997)
    label("Effectiveness in blocking virion assembly/secretion eps_s, SOF + LDV with or without GS-9669 or GS-9451 (fraction)") # Table 1: eps_s SOF+LDV+/-DAA = 0.997 (RSE 3%); Methods: eps_s fixed to 0 for SOF+RBV

    # Extended model: proportion of infectious virus (not estimated from data)
    finf0 <- fixed(0.01)
    label("Pre-treatment proportion of infectious virus p0 (fraction)") # Methods: p0 fixed at values from 0.1% to 100%; Results and Table 2 use p0 = 1% as the main case
    lkdecay_finf <- fixed(log(0.166))
    label("Model 1 decay rate lambda of the infectious proportion, SOF + LDV at p0 = 1% (1/day)") # Table 2: SOF + LDV, p0 = 1%, lambda = 0.166 (95th percentile; calibrated, not estimated)
    cov_trt_radalbuvir_kdecay_finf <- fixed(log(0.247 / 0.166))
    label("Log-scale shift of lambda for SOF + LDV + GS-9669 at p0 = 1% (unitless)") # Table 2: SOF + LDV + GS-9669, p0 = 1%, lambda = 0.247
    cov_trt_vedroprevir_kdecay_finf <- fixed(log(0.217 / 0.166))
    label("Log-scale shift of lambda for SOF + LDV + GS-9451 at p0 = 1% (unitless)") # Table 2: SOF + LDV + GS-9451, p0 = 1%, lambda = 0.217
    lfinf_m2 <- fixed(log(9.5e-7))
    label("Model 2 on-treatment proportion of infectious virus p_I, SOF + LDV (fraction)") # Table S3: SOF+LDV, 8 weeks, pI = 9.5e-7
    cov_trt_radalbuvir_finf_m2 <- fixed(log(3.5e-7 / 9.5e-7))
    label("Log-scale shift of Model 2 p_I for SOF + LDV + GS-9669 (unitless)") # Table S3: SOF+LDV+GS-9669, 6 weeks, pI = 3.5e-7
    cov_trt_vedroprevir_finf_m2 <- fixed(log(1.2e-6 / 9.5e-7))
    label("Log-scale shift of Model 2 p_I for SOF + LDV + GS-9451 (unitless)") # Table S3: SOF+LDV+GS-9451, 6 weeks, pI = 1.2e-6

    # Between-subject variability (Table 1 'Variability' column = Monolix omega,
    # the SD of the random effect). Log-normal on log10(V0), c, delta and rho;
    # logit-normal on eps_alpha and eps_s. Tlag, alpha, mu and kappa: 0.
    etallog10rbase ~ 0.017689 # Table 1: log10(V0) variability 0.133 (RSE 4%); 0.133^2
    etalkel_virus ~ 0.844561 # Table 1: c variability 0.919 (RSE 11%); 0.919^2
    etalkdeath_infected ~ 0.369664 # Table 1: delta variability 0.608 (RSE 4%), shared by both groups; 0.608^2
    etalk_assembly_secretion ~ 0.5625 # Table 1: rho variability 0.75 (RSE 9%); 0.75^2
    etalogitefficacy_rna_production ~ 1.0404 # Table 1: eps_alpha variability 1.02 (RSE 9%), shared by both groups; 1.02^2
    etalogitefficacy_assembly_secretion ~ 0.725904 # Table 1: eps_s variability 0.852 (RSE 13%); 0.852^2

    # Residual error on log10 HCV RNA: the paper does not report it.
    addSd_log10_viral_load <- fixed(0)
    label("Additive residual SD on log10 HCV RNA (log10 IU/mL)") # not reported in the paper
  })

  model({
    log10_v0 <- exp(llog10rbase + etallog10rbase)
    v0 <- 10^log10_v0
    kel_virus <- exp(lkel_virus + etalkel_virus)
    # delta 0.141 /day for SOF + LDV and SOF + LDV + GS-9669; 0.198 /day for
    # SOF + RBV and SOF + LDV + GS-9451 (Table 1).
    kdeath_infected <- exp(lkdeath_infected + cov_trt_ledipasvir_kdeath_infected * TRT_LEDIPASVIR * (1 - TRT_VEDROPREVIR) + etalkdeath_infected)
    tlag_effect <- exp(ltlag_effect)
    kprod_vrna <- exp(lkprod_vrna)
    k_assembly_secretion <- exp(lk_assembly_secretion + etalk_assembly_secretion)
    kdeg_vrna <- exp(lkdeg_vrna)
    sf_kdeg_vrna <- exp(lsf_kdeg_vrna)
    efficacy_rna_production <- expit(logitefficacy_rna_production + cov_trt_ledipasvir_efficacy_rna_production * TRT_LEDIPASVIR + etalogitefficacy_rna_production)
    # eps_s is fixed to 0 without an NS5A or protease inhibitor (Methods).
    efficacy_assembly_secretion <- TRT_LEDIPASVIR * expit(logitefficacy_assembly_secretion + etalogitefficacy_assembly_secretion)

    # Eq. 1 definitions: A, B and the pre-treatment scaling N.
    a_r <- (1 - efficacy_rna_production) * kprod_vrna
    b_rna <- (1 - efficacy_assembly_secretion) * k_assembly_secretion + sf_kdeg_vrna * kdeg_vrna
    n_ss <- k_assembly_secretion * (kprod_vrna + kdeath_infected) / (kdeath_infected * (k_assembly_secretion + kdeg_vrna + kdeath_infected))
    pref <- (1 - efficacy_assembly_secretion) * kel_virus * k_assembly_secretion / n_ss
    coef_cell <- a_r / (b_rna * kdeath_infected)
    coef_rna <- n_ss / k_assembly_secretion - coef_cell

    # The solution is V0 until the delay Tlag has elapsed.
    t_eff <- (t - tlag_effect) * (t > tlag_effect)
    e_c <- exp(-kel_virus * t_eff)

    # Eq. 1: total virus (infectious + non-infectious), the observed quantity.
    vl <- v0 * (e_c + pref * (coef_cell / (kdeath_infected - kel_virus) * (e_c - exp(-kdeath_infected * t_eff)) +
      coef_rna / (b_rna + kdeath_infected - kel_virus) * (e_c - exp(-(b_rna + kdeath_infected) * t_eff))))

    # Eq. 3 (Model 1): infectious virus when the infectious proportion of newly
    # released virions decays as p0 * exp(-lambda * t). lambda is 0 (constant
    # proportion p0) for SOF + RBV, for which no lambda was calibrated.
    kdecay_finf <- TRT_LEDIPASVIR * exp(lkdecay_finf + cov_trt_radalbuvir_kdecay_finf * TRT_RADALBUVIR +
      cov_trt_vedroprevir_kdecay_finf * TRT_VEDROPREVIR)
    vl_inf <- finf0 * v0 * (e_c + pref * (coef_cell / (kdeath_infected + kdecay_finf - kel_virus) *
      (e_c - exp(-(kdeath_infected + kdecay_finf) * t_eff)) +
      coef_rna / (b_rna + kdeath_infected + kdecay_finf - kel_virus) * (e_c - exp(-(b_rna + kdecay_finf + kdeath_infected) * t_eff))))

    # Supplementary Eq. 14 (Model 2): the infectious proportion of newly
    # released virions drops at once to p_I; virions present at treatment
    # start keep the pre-treatment proportion p0. p_I = p0 for SOF + RBV.
    finf_m2 <- TRT_LEDIPASVIR * exp(lfinf_m2 + cov_trt_radalbuvir_finf_m2 * TRT_RADALBUVIR +
      cov_trt_vedroprevir_finf_m2 * TRT_VEDROPREVIR) + (1 - TRT_LEDIPASVIR) * finf0
    vl_inf_m2 <- finf0 * v0 * e_c + finf_m2 * (vl - v0 * e_c)

    log10_viral_load <- log10(vl)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
