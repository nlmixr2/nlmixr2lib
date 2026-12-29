Theodore_2026_10E8iMab_plwoh <- function() {
  description <- "Two-compartment population PK/PD model of the bispecific broadly neutralizing anti-HIV-1 antibody 10E8.4/iMab (10E8.4 anti-gp41 MPER arm plus the ibalizumab anti-CD4 arm) in adults living without HIV after a single IV infusion or SC injection, with first-order SC absorption, linear clearance and non-stationary Michaelis-Menten (CD4 target-mediated) elimination whose Vmax decays exponentially from Vm,0 to Vm,inf, and a Hill model of CD4 receptor occupancy (Theodore 2026, PLWoH cohort)."
  reference <- "Theodore DA, Huang Y, Mayer BT, et al. Bispecific 10E8.4/iMab broadly neutralizing antibody in people with or without HIV-1: a partially randomized phase 1 trial. Nat Med. 2026;32(7):2533-2545. doi:10.1038/s41591-026-04472-w"
  vignette <- "Theodore_2026_10E8iMab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Considered as a covariate, but the covariate search failed for the non-stationary Michaelis-Menten model in this cohort because the fit did not converge (Methods, 'Population PK/PD modeling'). Body weight enters only through the mg/kg dose."
    ),
    CD4_PCT = list(
      description = "Baseline CD4+ T-lymphocyte percentage of total lymphocytes",
      units = "%",
      type = "continuous",
      notes = "Considered as a covariate but not assessable in this cohort for the same convergence reason (Methods, 'Population PK/PD modeling')."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "10E8.4/iMab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "10E8.4/iMab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "10E8.4/iMab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    age_range = "18-55 years (arm medians 28, 33.5 and 25 years for arms 1, 2 and 4; Table 1, safety population including placebo)",
    weight_range = "47-99 kg (arm medians 75, 82 and 67 kg; Table 1). Participants above 80 kg could not enter the 2.5 and 10 mg/kg SC groups.",
    sex_female_pct = 57.8,
    race_ethnicity = c(White = 55.6, Asian = 17.8, Black = 13.3, Other = 13.3, HispanicLatino = 37.8),
    disease_state = "Healthy adults living without HIV-1 (PLWoH).",
    dose_range = "Single 60-min IV infusion of 0.3, 1, 3, 10 or 30 mg/kg (groups A, C, D, E, F), or single SC injection of 1, 2.5 or 10 mg/kg (groups B, J, K).",
    regions = "United States (two centres: New York and Orlando).",
    notes = "Phase 1 trial ABA-0101 (2019-2021). The model was fitted to the 39 PLWoH who received active product (24 IV, 15 SC), with 10 post-dose observations each; serum concentrations below the 0.2 ug/mL LLoQ were treated as left-censored. Demographic percentages are from Table 1 (arms 1, 2 and 4, n = 45, which include the 6 placebo recipients). Treatment-induced or boosted anti-drug antibodies were detected in 25/39 participants, mostly after concentrations had fallen below the LLoQ; ADA status was not a model covariate. Monolix 2024R1 SAEM; the PD parameters were estimated sequentially with the PK population parameters fixed."
  )

  ini({
    # Theodore 2026 Table 3, column 'PLWoH'. Monolix SAEM; individual parameters
    # log-normal except F (logit-normal, no IIV retained).
    lka <- log(0.25); label("SC absorption rate constant ka (1/day)") # Table 3 ka = 0.25 (RSE 18.09%)
    logitfdepot <- qlogis(0.63); label("Logit of SC bioavailability F (unitless)") # Table 3 F = 0.63 (RSE 16.03%); logit-normal per Methods
    lcl <- log(0.13); label("Linear clearance Cl (L/day)") # Table 3 Cl = 0.13 (RSE 17.91%)
    lvc <- log(2.38); label("Central volume Vc (L)") # Table 3 Vc = 2.38 (RSE 7.50%)
    lq <- log(0.43); label("Intercompartmental clearance Q (L/day)") # Table 3 Q = 0.43 (RSE 33.45%)
    lvp <- log(1.38); label("Peripheral volume Vp (L)") # Table 3 Vp = 1.38 (RSE 14.06%)
    lvmax <- log(104.99); label("Initial maximal Michaelis-Menten elimination velocity Vm,0 (ug/mL/day)") # Table 3 Vm,0 = 104.99 (RSE 70.05%)
    lvmax_exp_kdes <- log(11.49); label("Exponential rate of change of Vm from Vm,0 to Vm,inf, vk (1/day)") # Table 3 vk = 11.49 (RSE 181.23%)
    lvmax_exp_inf <- log(19.95); label("Final maximal Michaelis-Menten elimination velocity Vm,inf (ug/mL/day)") # Table 3 Vm,inf = 19.95 (RSE 9.59%)
    lkm <- fixed(log(0.2)); label("Michaelis-Menten constant Km, set to the LLoQ (ug/mL)") # Table 3 Km = 0.2 fixed (footnote: 'Km was fixed at 0.2 ug/mL, the LLoQ')

    lec50 <- log(0.39); label("Concentration producing half-maximal CD4 receptor occupancy EC50 (ug/mL)") # Table 3 EC50 = 0.39 (RSE 19.02%)
    lhill <- log(0.79); label("Hill coefficient h of CD4 receptor occupancy (unitless)") # Table 3 h = 0.79 (RSE 3.04%)

    # Table 3 reports the random-effect standard deviations omega; variance = omega^2.
    etalvc ~ 0.0529 # Table 3 omega_Vc = 0.23 (SD)
    etalcl ~ 0.0576 # Table 3 omega_Cl = 0.24 (SD)
    etalec50 ~ 0.7225 # Table 3 omega_EC50 = 0.85 (SD)

    propSd <- 0.21; label("Proportional residual error on serum concentration (fraction)") # Table 3 sigma_concentration (proportional) = 0.21 (RSE 9.70%)
    propSd_RO <- 0.50; label("Proportional residual error on logit-transformed CD4 receptor occupancy (fraction)") # Table 3 sigma_CD4RO (proportional) = 0.50 (RSE 4.83%)
  })
  model({
    ka <- exp(lka)
    fdepot <- expit(logitfdepot)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    vmax <- exp(lvmax)
    vmax_exp_kdes <- exp(lvmax_exp_kdes)
    vmax_exp_inf <- exp(lvmax_exp_inf)
    km <- exp(lkm)
    ec50 <- exp(lec50 + etalec50)
    hill <- exp(lhill)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Methods 'PK models': Vm(t) = Vm,inf + (Vm,0 - Vm,inf) * exp(-vk * t), with t the
    # time since the (single) administration.
    vmax_t <- vmax_exp_inf + (vmax - vmax_exp_inf) * exp(-vmax_exp_kdes * time)

    Cc <- central / vc

    # Methods ODEs, written for amounts: Vm is a concentration rate (ug/mL/day), so
    # the saturable loss from the central amount is Vm(t) * Vc * C / (Km + C).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 -
      vmax_t * vc * Cc / (km + Cc)
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    # PD model: CD4RO(t) = C^h / (C^h + EC50^h), reported in percent.
    RO <- 0
    if (Cc > 0) {
      RO <- 100 * Cc^hill / (Cc^hill + ec50^hill)
    }

    Cc ~ prop(propSd)
    # Monolix logit-normal error bounded on (0, 100) with a proportional model:
    # logit(RO / 100) is observed with SD propSd_RO times the transformed prediction.
    RO ~ propT(propSd_RO) + logitNorm(NA, 0, 100)
  })
}
