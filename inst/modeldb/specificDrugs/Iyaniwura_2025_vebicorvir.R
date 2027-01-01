Iyaniwura_2025_vebicorvir <- function() {
  description <- "QSP. Multiscale viral-dynamics model of the capsid assembly modulator vebicorvir (ABI-H0731) in adults with chronic hepatitis B (Iyaniwura 2025). Seven ODE states: uninfected hepatocytes, infected hepatocytes, total intracellular encapsidated pgRNA and rcDNA (the age-structured PDE integrated over infection age), serum HBV RNA particles, serum HBV DNA virions and serum ALT. Vebicorvir blocks the production of encapsidated pgRNA with a dose-dependent effectiveness (logit-normal; 100, 200 or 300 mg once daily) held constant for the 28-day treatment period and waning after it as an Emax function of an exponentially washing-out concentration. There is no drug PK. HBeAg status shifts the infection rate, the pgRNA production rate and the infected-cell death rate. All states start at the pre-treatment infected steady state computed from the individual parameters; time 0 is the first dose. Outputs are log10 HBV DNA (IU/mL, 5.82 copies/IU), log10 HBV RNA (copies/mL) and log10 ALT (U/L). Residual error magnitudes are not reported and are held at zero."
  reference <- paste(
    "Iyaniwura SA, Cassidy T, Ribeiro RM, Perelson AS.",
    "A multiscale model of the action of a capsid assembly modulator for the",
    "treatment of chronic hepatitis B.",
    "PLoS Comput Biol. 2025;21(5):e1012322.",
    "doi:10.1371/journal.pcbi.1012322.",
    "Final estimates from Table 2; structure from Eqs 6-13 and the Monolix",
    "model code printed at the end of S1 Text.",
    sep = " "
  )
  vignette <- "Iyaniwura_2025_vebicorvir"
  units <- list(time = "day", dosing = "mg", concentration = "copies/mL")

  # Intracellular encapsidated pgRNA and rcDNA (summed over all infected cells
  # per mL of liver-equivalent volume) and serum HBV RNA particles are states
  # of this multiscale HBV model that no other library model carries.
  paper_specific_compartments <- c("pgrna", "rcdna", "hbv_rna")
  paper_specific_parameters <- c("lalt_ue", "lk_wash", "lk_pgrna_rcdna", "lksec_nucleocapsid", "ttreat")

  covariateData <- list(
    HBEAG_POS = list(
      description = "Baseline hepatitis B e-antigen status, 1 = HBeAg positive, 0 = HBeAg negative",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HBeAg negative)",
      notes = "Categorical covariate on the log10 infection rate beta, the log10 pgRNA production rate alpha and the log infected-cell death rate delta (Table 2; Monolix reference category HBeAg negative). 17 of 29 participants were HBeAg positive.",
      source_name = "HBeAg"
    ),
    DOSE_VEBICORVIR_MG = list(
      description = "Once-daily vebicorvir dose during the 28-day treatment period (mg)",
      units = "mg",
      type = "categorical",
      reference_category = "100",
      notes = "Selects the typical drug effectiveness during treatment: 100 mg -> 0.907, 200 mg -> 0.970, 300 mg -> 0.984 (Table 2). Only 0, 100, 200 and 300 are meaningful: 0 switches the drug effect off (untreated steady state), and any other value gives a typical logit effectiveness of 0 (effectiveness 0.5) and must not be used. Constant within a subject. In a data frame passed to rxSolve() place this column AFTER the event columns, because rxode2 can drop a dose-named covariate that precedes amt.",
      source_name = "Dose"
    )
  )

  compartmentData <- list(
    target = list(analyte = "uninfected hepatocytes", units = "cells/mL", specimen = "tissue", verified = TRUE),
    infected = list(analyte = "HBV-infected hepatocytes", units = "cells/mL", specimen = "tissue", verified = TRUE),
    pgrna = list(
      analyte = "intracellular encapsidated HBV pregenomic RNA",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    rcdna = list(
      analyte = "intracellular encapsidated HBV relaxed-circular DNA",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    hbv_rna = list(analyte = "HBV RNA-containing particles", units = "copies/mL", specimen = "serum", verified = TRUE),
    virus = list(analyte = "HBV DNA-containing virions", units = "copies/mL", specimen = "serum", verified = TRUE),
    alt = list(analyte = "alanine aminotransferase", units = "U/L", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 29L,
    n_studies = 1L,
    disease_state = "Chronic hepatitis B without anti-HBV therapy in the preceding 3 months; 17 HBeAg positive, 12 HBeAg negative.",
    dose_range = "Vebicorvir 100 mg (n = 10), 200 mg (n = 10) or 300 mg (n = 9) orally once daily for 28 days, then 28 days of follow-up off therapy.",
    regions = "Phase 1 multiple ascending dose study NCT02908191 (Yuen et al.).",
    notes = "Iyaniwura 2025 Methods 'Viral load data'. Of 32 enrolled, the 400 mg cohort (n = 2) and one 300 mg participant with a pre-existing Thr109Met CAM-resistance mutation were excluded. 783 HBV DNA, HBV RNA and ALT observations on days 0, 1, 7, 14, 21, 28, 35, 42 and 56. HBV DNA LLoD 0.95 log10 IU/mL; HBV RNA LLoD 2.49 log10 copies/mL; values below the LLoD were left-censored. Age, sex and weight are not reported in this paper."
  )

  ini({
    # Hepatocyte turnover, fixed from the literature (Methods 'Fixed parameters';
    # Monolix code: dT = 0.004, lambda = dT * 13000000).
    lkprod_target <- fixed(log(5.2e4)); label("Production rate of uninfected hepatocytes lambda (cells/mL/day)") # Table 1: lambda = 5.2 x 10^4 cells/mL/day, fixed
    lkdeath_target <- fixed(log(0.004)); label("Death rate of uninfected hepatocytes dT (1/day)") # Table 1: dT = 0.004 /day, fixed

    # Infection rate beta (Monolix beta = 10^beta_exp, normal on the log10 scale).
    lkinfect <- log(4.2e-7); label("Infection rate constant beta, HBeAg negative (mL/copies/day)") # Table 2: beta (HBeAg-negative) = 4.2 x 10^-7 mL/copies/day
    cov_hbeag_pos_lkinfect <- log(1.1e-10 / 4.2e-7); label("HBeAg-positive shift in log beta (unitless)") # Table 2: beta (HBeAg-positive) = 1.1 x 10^-10 mL/copies/day

    # Production rate of encapsidated pgRNA alpha (Monolix alpha = 10^alpha_exp).
    lkprod_pgrna <- log(0.199); label("Production rate of encapsidated pgRNA alpha, HBeAg negative (copies/cell/day)") # Table 2: alpha (HBeAg-negative) = 0.199 copies/cell/day
    cov_hbeag_pos_lkprod_pgrna <- log(390.8 / 0.199); label("HBeAg-positive shift in log alpha (unitless)") # Table 2: alpha (HBeAg-positive) = 390.8 copies/cell/day

    # Death rate of infected hepatocytes delta (log-normal).
    lkdeath_infected <- log(0.070); label("Death rate of infected hepatocytes delta, HBeAg negative (1/day)") # Table 2: delta (HBeAg-negative) = 0.070 /day
    cov_hbeag_pos_lkdeath_infected <- log(0.025 / 0.070); label("HBeAg-positive shift in log delta (unitless)") # Table 2: delta (HBeAg-positive) = 0.025 /day

    lk_pgrna_rcdna <- log(204.6); label("Reverse transcription rate of pgRNA to rcDNA pi (1/day)") # Table 2: pi = 204.6 /day
    lksec_nucleocapsid <- log(2.48); label("Secretion rate of encapsidated pgRNA and rcDNA rho (1/day)") # Table 2: rho = 2.48 /day, no random effect
    lkel_virus <- fixed(log(1)); label("Serum clearance rate of HBV RNA and HBV DNA c (1/day)") # Table 2: c = 1 /day, fixed after a scan of 1-20 /day (S1 Table B)
    kdeg_nucleocapsid <- fixed(0); label("Intracellular decay rate of encapsidated pgRNA and rcDNA mu (1/day)") # Table 2: mu = 0 /day, fixed after a scan of 0-2 /day (S1 Table B)

    # ALT (Monolix A0 and AN are log10 parameters; s = 10^AN * cA).
    lkel_alt <- log(0.057); label("Clearance rate of ALT cA (1/day)") # Table 2: cA = 0.057 /day, no random effect
    lrbase_alt <- log(38.4); label("Pre-treatment ALT A0 (U/L)") # Table 2: A0 = 38.4 U/L
    lalt_ue <- log(22.8); label("ALT in the absence of infection Aue (U/L)") # Table 2: Aue = 22.8 U/L

    # Drug effectiveness during treatment (logit-normal, Eq 15) by dose.
    logitefficacy_100mg <- log(0.907 / (1 - 0.907)); label("Logit drug effectiveness during treatment, 100 mg (unitless)") # Table 2: epsilon_c (100 mg) = 0.907
    logitefficacy_200mg <- log(0.970 / (1 - 0.970)); label("Logit drug effectiveness during treatment, 200 mg (unitless)") # Table 2: epsilon_c (200 mg) = 0.970
    logitefficacy_300mg <- log(0.984 / (1 - 0.984)); label("Logit drug effectiveness during treatment, 300 mg (unitless)") # Table 2: epsilon_c (300 mg) = 0.984

    lk_wash <- log(2.29); label("Post-treatment drug washout rate k (1/day)") # Table 2: k = 2.29 /day (RSE 230%)
    ttreat <- fixed(28); label("Treatment duration tau (day)") # Table 1: tau = 28 days, fixed

    # Random effects. Table 2 SDs for beta, alpha, pi, A0 and Aue are on the
    # log10 scale of the Monolix parameters (beta_exp, alpha_exp, pi_exp, A0, AN)
    # and are multiplied by log(10) here; delta and k are log-normal (natural-log
    # SD); epsilon is logit-normal. Correlation beta-alpha = -0.945 (Results).
    etalkinfect + etalkprod_pgrna ~ c(
      (0.92 * log(10))^2,
      -0.945 * (0.92 * log(10)) * (0.81 * log(10)),
      (0.81 * log(10))^2
    ) # Table 2: omega beta 0.92, omega alpha 0.81 (log10 scale); r = -0.945
    etalkdeath_infected ~ 0.1444 # Table 2: omega delta 0.38 (log-normal), 0.38^2
    etalk_pgrna_rcdna ~ 0.64948 # Table 2: omega pi 0.35 (log10 scale), (0.35 * log(10))^2
    etalrbase_alt ~ 0.47717 # Table 2: omega A0 0.30 (log10 scale), (0.30 * log(10))^2
    etalalt_ue ~ 0.38651 # Table 2: omega Aue 0.27 (log10 scale), (0.27 * log(10))^2
    etalk_wash ~ 0.0576 # Table 2: omega k 0.24 (log-normal), 0.24^2
    etalogitefficacy ~ 1.8496 # Table 2: omega epsilon_c 1.36 (logit scale), 1.36^2

    # Residual error: Methods 'Error model' gives constant error on log10 HBV DNA
    # and log10 HBV RNA and proportional error on log10 ALT, but the estimates
    # a1, a2 and a3 are not reported in the paper or S1 Text.
    addSd_log10_hbv_dna <- fixed(0); label("Additive residual SD on log10 HBV DNA; not reported (log10 IU/mL)") # Methods 'Error model' a1; value not reported
    addSd_log10_hbv_rna <- fixed(0); label("Additive residual SD on log10 HBV RNA; not reported (log10 copies/mL)") # Methods 'Error model' a2; value not reported
    propSd_log10_alt <- fixed(0); label("Proportional residual SD on log10 ALT; not reported (fraction)") # Methods 'Error model' a3; value not reported
  })

  model({
    # Individual parameters
    lambda <- exp(lkprod_target)
    dT <- exp(lkdeath_target)
    beta <- exp(lkinfect + cov_hbeag_pos_lkinfect * HBEAG_POS + etalkinfect)
    alpha <- exp(lkprod_pgrna + cov_hbeag_pos_lkprod_pgrna * HBEAG_POS + etalkprod_pgrna)
    delta <- exp(lkdeath_infected + cov_hbeag_pos_lkdeath_infected * HBEAG_POS + etalkdeath_infected)
    k_pgrna_rcdna <- exp(lk_pgrna_rcdna + etalk_pgrna_rcdna)
    rho <- exp(lksec_nucleocapsid)
    kel_virus <- exp(lkel_virus)
    mu <- kdeg_nucleocapsid
    k_alt <- exp(lkel_alt)
    alt_base <- exp(lrbase_alt + etalrbase_alt)
    alt_ue <- exp(lalt_ue + etalalt_ue)
    k_wash <- exp(lk_wash + etalk_wash)

    # Drug effectiveness: constant during treatment, Emax washout after it (Eq 13)
    logit_eps <- logitefficacy_100mg * (DOSE_VEBICORVIR_MG == 100) +
      logitefficacy_200mg * (DOSE_VEBICORVIR_MG == 200) +
      logitefficacy_300mg * (DOSE_VEBICORVIR_MG == 300) +
      etalogitefficacy
    eps_c <- (DOSE_VEBICORVIR_MG > 0) / (1 + exp(-logit_eps))
    if (t < ttreat) {
      eps <- eps_c
    } else {
      z_wash <- exp(-k_wash * (t - ttreat))
      eps <- eps_c * z_wash / (eps_c * (z_wash - 1) + 1)
    }

    # Pre-treatment infected steady state (Initial conditions; S1 Eq S5-S6)
    psi1 <- mu + delta + k_pgrna_rcdna + rho
    psi2 <- mu + delta + rho
    m_ss <- k_pgrna_rcdna * alpha / (delta * psi1 * psi2)
    target0 <- kel_virus / (rho * beta * m_ss)
    infected0 <- lambda / delta - kel_virus * dT / (beta * delta * rho * m_ss)
    pgrna0 <- alpha / psi1 * infected0
    rcdna0 <- lambda * m_ss - kel_virus * dT / (beta * rho)
    hbv_rna0 <- alpha * rho / (kel_virus * psi1) * infected0
    virus0 <- lambda * rho * m_ss / kel_virus - dT / beta

    # ALT: s = cA * Aue; alphaA from the pre-treatment balance (Methods)
    s_alt <- k_alt * alt_ue
    alpha_alt <- (k_alt * alt_base - s_alt) / (delta * infected0)

    target(0) <- target0
    infected(0) <- infected0
    pgrna(0) <- pgrna0
    rcdna(0) <- rcdna0
    hbv_rna(0) <- hbv_rna0
    virus(0) <- virus0
    alt(0) <- alt_base

    # Treatment model, Eqs 6-12 with rho_r = rho_v, c_r = c_v, mu_r = mu_v
    d/dt(target) <- lambda - dT * target - beta * target * virus
    d/dt(infected) <- beta * target * virus - delta * infected
    d/dt(pgrna) <- alpha * (1 - eps) * infected - psi1 * pgrna
    d/dt(rcdna) <- k_pgrna_rcdna * pgrna - psi2 * rcdna
    d/dt(hbv_rna) <- rho * pgrna - kel_virus * hbv_rna
    d/dt(virus) <- rho * rcdna - kel_virus * virus
    d/dt(alt) <- s_alt + alpha_alt * delta * infected - k_alt * alt

    # Outputs as in the Monolix code (HBV DNA converted at 5.82 copies/IU)
    log10_hbv_dna <- log10(max(1e-7, virus / 5.82))
    log10_hbv_rna <- log10(max(1e-7, hbv_rna))
    log10_alt <- log10(max(1e-7, alt))

    log10_hbv_dna ~ add(addSd_log10_hbv_dna)
    log10_hbv_rna ~ add(addSd_log10_hbv_rna)
    log10_alt ~ prop(propSd_log10_alt)
  })
}
