Zitzmann_2026_bemnifosbuvir <- function() {
  description <- paste(
    "Multiscale HCV viral-kinetic model of once-daily oral bemnifosbuvir",
    "monotherapy (150, 300 or 600 mg/day for 7 days) in adults with chronic",
    "hepatitis C (Zitzmann 2026, best-fitting triple-mode-of-action model",
    "M42). The age-structured multiscale model (target cells, infected",
    "cells, intracellular HCV RNA, free virus) is encoded through its",
    "published analytic solution for the plasma viral load, a",
    "tri-exponential decline after a pharmacological delay tau, together",
    "with the analytic solution for serum ALT released by dying infected",
    "cells. The drug acts with constant effectiveness (no PK): it blocks",
    "intracellular HCV RNA production (eps_alpha) and virion",
    "assembly/secretion (eps_s), and multiplies intracellular RNA",
    "degradation by kappa; replication-template decay gamma is fixed to 0.",
    "The assigned daily dose (salt form) enters as a categorical covariate",
    "on eps_alpha and kappa (reference 150 mg/day); eps_s is",
    "dose-independent. Time is days since treatment start; the solution",
    "describes the on-treatment decline only. The paper does not report the",
    "random-effect variances or residual-error SDs, so every eta and every",
    "residual SD is fixed to 0 and simulations are typical-value.",
    sep = " "
  )
  reference <- paste(
    "Zitzmann C, Ribeiro RM, Marc A, Zhou XJ, Perelson AS. Bemnifosbuvir:",
    "An HCV NS5B Inhibitor With Multiple Modes of Action. Clin Pharmacol",
    "Ther. 2026;120(2):552-562. doi:10.1002/cpt.70342.",
    "Model equations from main-text Eqs. (1)-(3); final estimates from",
    "Supporting Information Table S6 (model M42) and Table 2 / Table S4",
    "(model M42 row).",
    sep = " "
  )
  vignette <- "Zitzmann_2026_bemnifosbuvir"

  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; the assigned daily dose enters as the covariate DOSE_BEMNIFOSBUVIR_MGD and the drug effect is constant from time 0, the start of treatment)",
    concentration = "log10(IU/mL) for log10_viral_load; log(U/L) for lnalt"
  )

  covariateData <- list(
    DOSE_BEMNIFOSBUVIR_MGD = list(
      description = "Assigned once-daily oral bemnifosbuvir dose, expressed as the salt form (600 mg salt = 553 mg free base).",
      units = "mg/day",
      type = "continuous",
      notes = paste(
        "Time-fixed per subject; only the three studied levels 150, 300 and",
        "600 mg/day are meaningful. model() derives the indicators",
        "(DOSE_BEMNIFOSBUVIR_MGD == 300) and (DOSE_BEMNIFOSBUVIR_MGD == 600);",
        "any other value takes the 150 mg/day estimates. The column holds the",
        "SALT dose the paper reports, not the free-base dose. The paper",
        "reports the per-dose values of eps_alpha and kappa directly (Table",
        "S6); the shifts in ini() are their differences on the",
        "logit (eps_alpha) and log (kappa) scales.",
        "Reference as the source reports it: 150 mg/day (the Wald-test reference group of the dose covariate)."
      ),
      source_name = "Dose (150, 300, 600 mg/day)"
    )
  )

  covariatesDataExcluded <- list(
    HCV_GT3 = list(
      description = "HCV genotype-3 indicator (1 = genotype 3).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (genotype 1b)",
      notes = "Not tested as a model covariate. The individual (empirical Bayes) parameters of the 600 mg/day group did not differ significantly between GT1b and GT3 (Figure 5), nor did the day-7 viral decline (Figure 4a, Wilcoxon P = 0.41)."
    ),
    DIS_CIRRHOSIS = list(
      description = "Compensated cirrhosis indicator (1 = compensated cirrhosis).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-cirrhotic)",
      notes = "Not tested as a model covariate. All six cirrhotic participants were in the 600 mg/day group; their day-7 decline (Figure 4b, P = 0.61) and individual parameters (Figure 5) did not differ significantly from non-cirrhotic participants."
    ),
    SEXF = list(
      description = "Sex indicator (1 = female).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Not tested as a model covariate; no significant difference in the 600 mg/day day-7 decline (Figure 4c, P = 0.69) or in individual parameters (Figure 5)."
    )
  )

  paper_specific_parameters <- c("lsf_kdeg_vrna", "lk_assembly_secretion")

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "29-64 years",
    age_median = "41 years",
    sex_female_pct = 40,
    race_ethnicity = "White 100%",
    disease_state = "Adults with chronic HCV infection, genotype 1b (70%), 2 (3%) or 3 (27%); 6 of 30 (20%) with compensated cirrhosis, all in the 600 mg/day group. Median baseline HCV RNA 6.2 log10 IU/mL (range 5.2-7.3); median baseline ALT 48 U/L (range 10-170).",
    dose_range = "Bemnifosbuvir 150 mg (n = 6), 300 mg (n = 6) or 600 mg (n = 18) orally once daily for 7 days (salt form; 600 mg = 553 mg free base).",
    regions = NA_character_,
    notes = "HCV-infected part of the phase 1 multiple-ascending-dose trial NCT03219957 (Table 1). 690 HCV RNA and ALT observations fitted simultaneously in Monolix 2024R1; HCV RNA LLOQ 15 IU/mL."
  )

  ini({
    # Viral-kinetic parameters (Table S6, model M42; days throughout)
    lrbase <- log(10^6.2)
    label("Baseline (pre-treatment) HCV RNA V0 (IU/mL)") # Table S6: V0 = 10^6.2 [10^6.0, 10^6.4] IU/mL
    lkdeath_infected <- log(0.44)
    label("Loss rate of infected cells delta (1/day)") # Table S6: delta = 0.44 [0.36, 0.54] 1/d
    lkel_virus <- log(12.31)
    label("Plasma virion clearance rate c (1/day)") # Table S6: c = 12.31 [10.43, 14.53] 1/d
    ltlag_effect <- log(0.22)
    label("Pharmacological delay tau before the drug effect starts (day)") # Table S6: tau_v = 0.22 [0.20, 0.24] days
    lkprod_vrna <- fixed(log(40))
    label("Maximum intracellular HCV RNA production rate alpha_R; RNA (copies/day)") # Table S6: alpha_R = 40 (Fixed); Methods: 'alpha_R = 40 viral RNA copies/d ... fixed based on previous studies'
    lk_assembly_secretion <- fixed(log(8.18))
    label("Virion assembly and secretion rate rho (1/day)") # Table S6: rho = 8.18 1/d (Fixed)
    lkdeg_vrna <- fixed(log(1))
    label("Baseline intracellular HCV RNA degradation rate mu (1/day)") # Table S6: mu = 1 1/d (Fixed)

    # Modes of action (Table S6 / Table S4 model 42 / Table 2 best-fitting row)
    logitefficacy_rna_production <- logit(0.882)
    label("Drug effectiveness in blocking HCV RNA production eps_alpha, 150 mg/day (fraction)") # Table S6: eps_alpha 150 mg/day = 0.882 [0.675, 0.964]
    cov_dose_bemnifosbuvir_mgd300_efficacy_rna_production <- logit(0.988) - logit(0.882)
    label("Logit-scale shift of eps_alpha for 300 vs 150 mg/day (unitless)") # Table S6: eps_alpha 300 mg/day = 0.988 [0.950, 0.997] (p = 0.012)
    cov_dose_bemnifosbuvir_mgd600_efficacy_rna_production <- logit(0.995) - logit(0.882)
    label("Logit-scale shift of eps_alpha for 600 vs 150 mg/day (unitless)") # Table S6: eps_alpha 600 mg/day = 0.995 [0.989, 0.998] (p = 5.9e-6)
    logitefficacy_assembly_secretion <- logit(0.949)
    label("Drug effectiveness in blocking virion assembly/secretion eps_s, all doses (fraction)") # Table S6: eps_s = 0.949 [0.888, 0.977] (dose-independent)
    lsf_kdeg_vrna <- log(1.050)
    label("Drug-induced enhancement factor kappa of intracellular HCV RNA degradation, 150 mg/day (unitless)") # Table S6: kappa 150 mg/day = 1.050 [1.014, 1.177]
    cov_dose_bemnifosbuvir_mgd300_sf_kdeg_vrna <- log(1.488) - log(1.050)
    label("Log-scale shift of kappa for 300 vs 150 mg/day (unitless)") # Table S6: kappa 300 mg/day = 1.488 [1.212, 2.115] (p = 3.9e-4)
    cov_dose_bemnifosbuvir_mgd600_sf_kdeg_vrna <- log(2.689) - log(1.050)
    label("Log-scale shift of kappa for 600 vs 150 mg/day (unitless)") # Table S6: kappa 600 mg/day = 2.689 [1.935, 4.031] (p = 3.3e-9)
    kdeg_rc_drug <- fixed(0)
    label("Drug-induced replication-template decay rate gamma (1/day)") # Table S4 model 42: gamma = 0 (supplement: 'no drug-induced decay of the replication template (gamma = 0)')

    # ALT sub-model (Table S6)
    lkin_alt <- log(4.33)
    label("Background ALT production rate s (U/L/day)") # Table S6: s = 4.33 [2.12, 8.85]; printed unit '1/d', a rate in U/L per day by Eq. (2)
    lkout_alt <- log(0.37)
    label("ALT clearance rate c_A (1/day)") # Table S6: c_A = 0.37 [0.26, 0.53] 1/d
    lrbase_alt <- log(47.64)
    label("Baseline (pre-treatment) ALT A0 (U/L)") # Table S6: A0 = 47.64 [38.0, 59.74] IU/L

    # Between-subject variability: individual estimates are shown for
    # eps_alpha, eps_s, delta and kappa (Figure 5) and individual baselines
    # for V0 and A0 (Figures 2-3); no variance is reported.
    etalrbase ~ fixed(0)
    etalkdeath_infected ~ fixed(0)
    etalogitefficacy_rna_production ~ fixed(0)
    etalogitefficacy_assembly_secretion ~ fixed(0)
    etalsf_kdeg_vrna ~ fixed(0)
    etalrbase_alt ~ fixed(0)

    # Residual error (Methods): constant error on log10 HCV RNA and
    # proportional error on log ALT; the SDs are not reported.
    addSd_log10_viral_load <- fixed(0)
    label("Additive residual SD on log10 HCV RNA (log10 IU/mL)") # Methods: 'constant ... error model for VL'; SD not reported
    addSd_lnalt <- fixed(0)
    label("Additive residual SD on log ALT (unitless)") # Methods: '... proportional error model for ... ALT' on log ALT; scale ambiguous, SD not reported
    propSd_lnalt <- fixed(0)
    label("Proportional residual SD on log ALT (fraction)") # Methods: 'proportional error model for ... ALT'; SD not reported
  })

  model({
    dose300 <- (DOSE_BEMNIFOSBUVIR_MGD == 300)
    dose600 <- (DOSE_BEMNIFOSBUVIR_MGD == 600)

    v0 <- exp(lrbase + etalrbase)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    kel_virus <- exp(lkel_virus)
    tlag_effect <- exp(ltlag_effect)
    kprod_vrna <- exp(lkprod_vrna)
    k_assembly_secretion <- exp(lk_assembly_secretion)
    kdeg_vrna <- exp(lkdeg_vrna)
    efficacy_rna_production <- expit(logitefficacy_rna_production + cov_dose_bemnifosbuvir_mgd300_efficacy_rna_production * dose300 +
      cov_dose_bemnifosbuvir_mgd600_efficacy_rna_production * dose600 + etalogitefficacy_rna_production)
    efficacy_assembly_secretion <- expit(logitefficacy_assembly_secretion + etalogitefficacy_assembly_secretion)
    sf_kdeg_vrna <- exp(lsf_kdeg_vrna + cov_dose_bemnifosbuvir_mgd300_sf_kdeg_vrna * dose300 +
      cov_dose_bemnifosbuvir_mgd600_sf_kdeg_vrna * dose600 + etalsf_kdeg_vrna)
    kdeg_rc <- kdeg_rc_drug

    kin_alt <- exp(lkin_alt)
    kout_alt <- exp(lkout_alt)
    a0 <- exp(lrbase_alt + etalrbase_alt)

    # Eq. (1) and the definitions under it: N is the pre-treatment
    # steady-state intracellular-RNA scaling, A_R the residual RNA production
    # rate and B the on-treatment intracellular RNA loss rate.
    n_ss <- k_assembly_secretion * (kprod_vrna + kdeath_infected) / (kdeath_infected * (k_assembly_secretion + kdeg_vrna + kdeath_infected))
    a_r <- kprod_vrna * (1 - efficacy_rna_production)
    b_rna <- k_assembly_secretion * (1 - efficacy_assembly_secretion) + sf_kdeg_vrna * kdeg_vrna
    pref <- (1 - efficacy_assembly_secretion) * kel_virus * k_assembly_secretion / n_ss
    term3 <- a_r / ((b_rna - kdeg_rc) * kdeath_infected * (kel_virus - kdeath_infected - kdeg_rc))
    term2 <- (n_ss / k_assembly_secretion - a_r / ((b_rna - kdeg_rc) * kdeath_infected)) / (kel_virus - b_rna - kdeath_infected)
    c3_vl <- pref * term3
    c2_vl <- pref * term2
    c1_vl <- 1 - c2_vl - c3_vl

    # Viral load is V0 until the pharmacological delay has elapsed; the three
    # coefficients sum to 1, so the solution is continuous at t = tau.
    t_eff <- (t - tlag_effect) * (t > tlag_effect)
    vl <- v0 * (c1_vl * exp(-kel_virus * t_eff) + c2_vl * exp(-(b_rna + kdeath_infected) * t_eff) +
      c3_vl * exp(-(kdeg_rc + kdeath_infected) * t_eff))

    # Eq. (3): ALT relaxes from A0 to the uninfected level s / c_A as
    # infected cells are lost. The equation carries no delay term.
    alt_n <- kin_alt / kout_alt
    alt <- alt_n * (1 - (a0 - alt_n) / (alt_n * (kout_alt - kdeath_infected)) *
      (kdeath_infected * exp(-kout_alt * t) - kout_alt * exp(-kdeath_infected * t)))

    log10_viral_load <- log10(vl)
    lnalt <- log(alt)

    log10_viral_load ~ add(addSd_log10_viral_load)
    lnalt ~ add(addSd_lnalt) + prop(propSd_lnalt)
  })
}
