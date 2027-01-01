Kim_2012_clevudine <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Four-state hepatitis B viral dynamic",
    "model with an immune-effector compartment (modified Neumann model) for",
    "HBeAg-positive chronic hepatitis B during 24 weeks of clevudine therapy",
    "(Kim 2012). States: uninfected target hepatocytes 'target', infected",
    "hepatocytes 'infected', free HBV DNA 'virus' and immune effectors",
    "'immune'. Clevudine blocks virion production with constant efficacy",
    "eps and de novo infection with fixed efficacy eta = 0.5. Immune",
    "effectors clear infected cells at alpha*I*E (cytolytic), a fraction f",
    "of which return to the target pool (noncytolytic cure), and expand with",
    "a Michaelis-Menten birth term B_E*I*E/(I + K_E). The authors fitted",
    "each patient separately by least squares; the parameter values here",
    "are the medians of the 50 individual fits (Table 3) together with the",
    "fixed literature values of Table 1, so the model is a deterministic",
    "typical-patient model without between-subject variability. Time zero",
    "is the start of continuous clevudine therapy, and every state starts at",
    "the untreated (eps = eta = 0) chronic-infection steady state."
  )
  reference <- paste(
    "Kim HY, Kwon HD, Jang TS, Lim J, Lee HS. Mathematical modeling of",
    "triphasic viral dynamics in patients with HBeAg-positive chronic",
    "hepatitis B showing response to 24-week clevudine therapy. PLoS One.",
    "2012;7(11):e50377. doi:10.1371/journal.pone.0050377"
  )
  vignette <- "Kim_2012_clevudine"

  paper_specific_compartments <- c("immune")

  paper_specific_parameters <- c("f_cure", "lkprol_immune", "lkprol_infected")
  units <- list(
    time = "day",
    dosing = "no dosing (clevudine acts through the constant efficacies eps and eta from time zero)",
    concentration = "copies/mL for virus; cells/mL for target and infected hepatocytes; immune effectors in arbitrary units"
  )

  covariateData <- list()

  compartmentData <- list(
    target = list(
      analyte = "uninfected (target) hepatocytes",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "HBV-infected hepatocytes",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "HBV DNA (free virions)",
      units = "copies/mL",
      specimen = "serum",
      verified = TRUE
    ),
    immune = list(
      analyte = "immune effectors with cytolytic and noncytolytic activity",
      units = "arbitrary units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "18-55 years (median 37; Table 2)",
    sex_female_pct = 36,
    race_ethnicity = "Korean (study approved at Seoul National University Hospital; genotype C assumed)",
    disease_state = paste(
      "HBeAg-positive chronic hepatitis B patients from the clevudine arm of a",
      "randomized phase III trial who responded at week 24 (HBV DNA below",
      "10,000 copies/mL and ALT below ULN), showed HBsAg decline, and had no",
      "HBV DNA fluctuation over 1 log10 copies/mL during treatment.",
      "Baseline HBV DNA median 8.526 (range 6.549-9.625) log10 copies/mL,",
      "baseline ALT median 124.5 (43-514) IU/L, baseline HBsAg median 4.044",
      "(3.031-4.805) log10 IU/mL (Table 2)."
    ),
    dose_range = "Clevudine for 24 weeks (regimen of the phase III trial, Yoo 2007; not restated in this paper).",
    regions = "Republic of Korea",
    notes = paste(
      "50 of 182 enrolled patients (110 responders, 62 of whom had HBsAg",
      "decline, 12 excluded for HBV DNA fluctuation). HBV DNA sampled at",
      "baseline, days 8, 15 and 29 and every 4 weeks to week 24. Each",
      "patient was fitted separately in MATLAB by Levenberg-Marquardt least",
      "squares; only medians and ranges of the individual estimates are",
      "reported."
    )
  )

  ini({
    # Table 1: literature values assigned (not fitted) in every patient.
    lkin_target <- fixed(log(5e5))
    label("Production rate of target hepatocytes s (cells/mL/day)") # Table 1: s = 5 x 10^5 cells/mL.d
    lkdeg_target <- fixed(log(0.003))
    label("Death rate of target hepatocytes d_T (1/day)") # Table 1: d_T = 0.003
    imax_infection <- fixed(0.5)
    label("Treatment efficacy of inhibiting de novo infection eta (fraction)") # Table 1: eta = 0.5; Methods: partial blocking chosen
    lbeta_infect <- fixed(log(4e-10))
    label("De novo infection rate constant of target cells b (mL/(copies*day))") # Table 1: b = 4 x 10^-10 mL/(copies.d)
    lkprol_infected <- fixed(log(0.003))
    label("Mitotic production rate of infected hepatocytes m (1/day)") # Table 1: m = 0.003
    lkdeg_infected <- fixed(log(0.043))
    label("Death rate of infected hepatocytes d_I (1/day)") # Table 1: d_I = 0.043
    lprod_virus <- fixed(log(6.24))
    label("Viral production rate per infected cell p (copies/cell/day)") # Table 1: p = 6.24 d^-1
    lkdeg_virus <- fixed(log(0.7))
    label("Clearance rate of free virions c (1/day)") # Table 1: c = 0.7

    # Table 3: medians of the 50 individual least-squares estimates.
    lalpha_immune <- log(7.54e-4)
    label("Immune effector-induced clearance rate of infected cells alpha; per arbitrary effector unit (1/(count*day))") # Table 3: alpha median 7.54E-04 (range 6.25E-05 to 8.74E-04)
    f_cure <- 0.1
    label("Calibration coefficient of alpha for the noncytolytic cure of infected cells back to target cells f (fraction)") # Table 3: f median 1.00E-01 (range 0 to 1.00E-01)
    imax_production <- 0.969
    label("Treatment efficacy of inhibiting viral production eps (fraction)") # Table 3: eps median 0.969 (range 0.966 to 0.982)
    lkin_immune <- log(9.33)
    label("Source (production) rate of immune effectors S_E; arbitrary effector units (count/day)") # Table 3: S_E median 9.33 (range 6.68 to 9.74)
    lkprol_immune <- log(0.52)
    label("Maximum birth rate of immune effectors B_E (1/day)") # Table 3: B_E median 0.52 (range 0.47 to 0.53)
    lkm_immune <- log(4.07e5)
    label("Michaelis-Menten coefficient of immune-effector birth K_E; infected-cell density (cells/mL)") # Table 3: K_E median 4.07E+05 (range 9.25E+04 to 8.18E+05)
    lkdeg_immune <- log(0.50)
    label("Death rate of immune effectors D_E (1/day)") # Table 3: D_E median 0.50 (range 0.49 to 0.53)

    # Methods: individual least-squares fits; no residual error model reported.
    addSd_log10_viral_load <- fixed(0)
    label("Additive residual SD on log10 HBV DNA; not reported (log10 copies/mL)") # Methods: least-squares fits, no error model reported
  })

  model({
    kin_target <- exp(lkin_target)
    kdeg_target <- exp(lkdeg_target)
    beta_infect <- exp(lbeta_infect)
    kprol_infected <- exp(lkprol_infected)
    kdeg_infected <- exp(lkdeg_infected)
    prod_virus <- exp(lprod_virus)
    kdeg_virus <- exp(lkdeg_virus)
    alpha_immune <- exp(lalpha_immune)
    kin_immune <- exp(lkin_immune)
    kprol_immune <- exp(lkprol_immune)
    km_immune <- exp(lkm_immune)
    kdeg_immune <- exp(lkdeg_immune)

    # Methods equations (images e001-e004), with clevudine on from time zero.
    d/dt(target) <- kin_target - kdeg_target * target -
      (1 - imax_infection) * beta_infect * virus * target +
      alpha_immune * f_cure * infected * immune
    d/dt(infected) <- (1 - imax_infection) * beta_infect * virus * target +
      kprol_infected * infected - kdeg_infected * infected -
      alpha_immune * infected * immune
    d/dt(virus) <- (1 - imax_production) * prod_virus * infected -
      kdeg_virus * virus
    d/dt(immune) <- kin_immune +
      kprol_immune * infected * immune / (infected + km_immune) -
      kdeg_immune * immune

    # Initial state: the untreated (eps = eta = 0) chronic-infection steady
    # state (Methods: viral level assumed at steady state before therapy).
    # Setting d/dt = 0 gives V = p*I/c, T = c*(d_I - m + alpha*E)/(b*p) and
    # E = S_E*(I + K_E)/((D_E - B_E)*I + D_E*K_E); substituting into dT/dt = 0
    # leaves a quadratic ss_a2*I^2 + ss_a1*I + ss_a0 = 0 in I.
    ss_k <- kdeg_infected - kprol_infected
    ss_tfac <- kdeg_target * kdeg_virus / (beta_infect * prod_virus)
    ss_d1 <- kdeg_immune - kprol_immune
    ss_d0 <- kdeg_immune * km_immune
    ss_s <- kin_target - ss_tfac * ss_k
    ss_a2 <- -ss_k * ss_d1 - alpha_immune * (1 - f_cure) * kin_immune
    ss_a1 <- ss_s * ss_d1 - ss_tfac * alpha_immune * kin_immune -
      ss_k * ss_d0 - alpha_immune * (1 - f_cure) * kin_immune * km_immune
    ss_a0 <- ss_s * ss_d0 - ss_tfac * alpha_immune * kin_immune * km_immune
    # With ss_a2 < 0 < ss_a0 the roots have opposite signs; this is the
    # positive one.
    infected0 <- (-ss_a1 - sqrt(ss_a1^2 - 4 * ss_a2 * ss_a0)) / (2 * ss_a2)
    immune0 <- kin_immune * (infected0 + km_immune) / (ss_d1 * infected0 + ss_d0)
    target0 <- kdeg_virus * (ss_k + alpha_immune * immune0) / (beta_infect * prod_virus)
    virus0 <- prod_virus * infected0 / kdeg_virus

    target(0) <- target0
    infected(0) <- infected0
    virus(0) <- virus0
    immune(0) <- immune0

    log10_viral_load <- log10(virus)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
