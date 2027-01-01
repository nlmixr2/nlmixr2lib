Clairon_2023_bnt162b2 <- function() {
  description <- paste(
    "QSP. Mechanistic anti-spike IgG and variant-specific neutralization model",
    "after up to three doses of the Bnt162b2 (Pfizer-BioNTech) COVID-19 mRNA",
    "vaccine in SARS-CoV-2-naive adults (Clairon 2023). Each injection gives a",
    "unit bolus of vaccine-induced antigen that decays exponentially and drives",
    "a rescaled antibody-secreting-cell compartment through a memory fold-change",
    "that grows with the injection number (1, fM2, fM3); secreting cells produce",
    "anti-S IgG (BAU/mL). The neutralization titer (ED50) against each variant",
    "(D614G, Alpha, Beta, Delta, Omicron BA.1, BA.2, BA.5) is a piecewise-",
    "constant multiple of the IgG level that rises after the second dose by a",
    "variant-independent factor and after the third dose by a variant-specific",
    "factor. The injection number is read from the dose count (dosenum()), so",
    "one record per injection into the antigen compartment is all the event",
    "table needs; doses beyond the third keep the third-dose parameters. Eight",
    "log10-scale outputs with additive residual error.",
    sep = " "
  )
  reference <- paste(
    "Clairon Q, Prague M, Planas D, Bruel T, Hocqueloux L, Prazuck T,",
    "Schwartz O, Thiebaut R, Guedj J. Modeling the kinetics of the",
    "neutralizing antibody response against SARS-CoV-2 variants after several",
    "administrations of Bnt162b2. PLoS Comput Biol. 2023;19(8):e1011282.",
    "doi:10.1371/journal.pcbi.1011282.",
    "Structure, fixed constants and full-precision estimates from the authors'",
    "deposited Monolix 2021R2 project (S5 zip 'Neutralization_Data_and_code':",
    "MonolixCode_MechanisticAntibodyModel_and_NeutralizationModel.txt and",
    "MonolixFile_MemoryModel_NeutralizationModel/populationParameters.txt);",
    "the printed Table 2 differs from it for several parameters and does not",
    "reproduce the paper's own reported durations -- see the vignette.",
    sep = " "
  )
  vignette <- "Clairon_2023_bnt162b2"
  units <- list(
    time = "day",
    dosing = "injection (amt = 1 per Bnt162b2 dose; rescaled antigen)",
    concentration = "BAU/mL (anti-S IgG); ED50 neutralization titer (dilution) for the variant outputs"
  )
  dosing <- "antigen"

  # Mechanistic states of the Clairon 2023 Eq 1-2; none has a canonical name.
  paper_specific_compartments <- c("antigen", "plasma_cell", "antibody")
  paper_specific_parameters <- c(
    "lfc_mem2",
    "lfc_mem3",
    "lfneut_alpha",
    "lfneut_ba1",
    "lfneut_ba2",
    "lfneut_ba5",
    "lfneut_beta",
    "lfneut_delta",
    "lfneut_dose2",
    "lfneut_dose3",
    "lgneut_alpha",
    "lgneut_ba1",
    "lgneut_ba2",
    "lgneut_ba5",
    "lgneut_beta",
    "lgneut_delta",
    "lkab_s",
    "lke_ab",
    "lratio_neutralization_igg"
  )

  compartmentData <- list(
    antigen = list(
      analyte = "vaccine-induced SARS-CoV-2 spike antigen (rescaled, V/V0)",
      units = "dimensionless (1 = antigen load just after an injection)",
      specimen = "not applicable",
      verified = TRUE
    ),
    plasma_cell = list(
      analyte = "antibody-secreting cells (rescaled S = S~/(muV0 M1))",
      units = "day",
      specimen = "not applicable",
      verified = TRUE
    ),
    antibody = list(
      analyte = "anti-spike (S) binding IgG",
      units = "BAU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 26L,
    n_studies = 1L,
    age_range = "33-95 years",
    age_median = "59 years",
    sex_female_pct = 46,
    disease_state = paste(
      "SARS-CoV-2-naive adults vaccinated with Bnt162b2 (immunocompromised",
      "subjects excluded); data after a positive PCR were discarded"
    ),
    dose_range = paste(
      "Two or three intramuscular Bnt162b2 injections; second dose a median",
      "22 days (17-60) after the first, third dose (n = 23 per Table 1, 22 per",
      "the text) a median 243 days (175-385) after the first"
    ),
    regions = "Orleans, France (NCT04750720, NCT05315583)",
    notes = paste(
      "Table 1 of Clairon 2023. Follow-up up to 483 days after the first",
      "injection (median 368 days, 14 visits). Anti-S IgG measured in BAU/mL",
      "(LOD 6) and neutralization titers (ED50) against D614G, Alpha, Beta,",
      "Delta and Omicron BA.1, BA.2 and BA.5 at each visit."
    )
  )

  ini({
    # Fixed kinetic constants (profiled likelihood; Statistical model section)
    kdeg_antigen <- fixed(exp(1))
    label("Decline rate of the vaccine-induced antigen, deltaV (1/day)") # Monolix log_delta_Vac_pop = 1 FIXED; Table 2 'delta V' = 2.7 (fixed); text half-life 0.25 days
    kdeath_plasma_cell <- fixed(exp(-4.3))
    label("Death rate of antibody-secreting cells, deltaS (1/day)") # Monolix log_delta_S_pop = -4.3 FIXED; Table 2 'delta S' = 0.01 (fixed); text half-life 51 days

    # Antibody kinetics (Eq 2)
    lkab_s <- 3.08355099666466
    label("Initial acceleration of anti-S IgG production, vartheta; BAU/mL per day^2, BAU being an arbitrary assay unit (1/day^2)") # populationParameters.txt log_theta_muS_M_pop = 3.0836 (21.8); Table 2 'vartheta' = 24.5 [15.8; 38.0]
    lke_ab <- -2.50104167637521
    label("Anti-S IgG degradation rate, deltaAb (1/day)") # populationParameters.txt log_delta_Ab_pop = -2.5010 (0.082); Table 2 'delta Ab' = 0.08 [0.07; 0.09]
    lfc_mem2 <- 1.92443601002923
    label("Fold change of the memory-compartment equilibrium after the second injection, fM2 (unitless)") # populationParameters.txt log_fc_muS_M2_pop = 1.9244 (6.85); Table 2 'fM2' = 7.1 [4.2; 12.0]
    lfc_mem3 <- 2.91137493975486
    label("Fold change of the memory-compartment equilibrium after the third injection, fM3 (unitless)") # populationParameters.txt log_fc_muS_M3_pop = 2.9114 (18.4); Table 2 'fM3' = 18.5 [15.0; 26.0]

    # Neutralization: ED50 = gamma * f_variant * (dose factor) * Ab
    lratio_neutralization_igg <- -1.22614877467533
    label("Neutralization per unit IgG after the first injection against D614G, gamma; ED50 titer per BAU/mL (unitless)") # populationParameters.txt log_gamma_D614G_pop = -1.2261 (0.293); Table 2 'gamma' = 0.3 [0.2; 0.5]
    lfneut_alpha <- 0.27502286926339
    label("Neutralization fold change for Alpha vs D614G, f_Alpha (unitless)") # populationParameters.txt log_gamma_Alpha_pop = 0.2750 (1.32); Table 2 'f Alpha' = 1.3 [1.0; 1.8]
    lfneut_beta <- -2.05241416649007
    label("Neutralization fold change for Beta vs D614G, f_Beta (unitless)") # populationParameters.txt log_gamma_Beta_pop = -2.0524 (0.128); Table 2 'f Beta' = 0.2 [0.1; 0.3]
    lfneut_delta <- -1.09249133217646
    label("Neutralization fold change for Delta vs D614G, f_Delta (unitless)") # populationParameters.txt log_gamma_Delta_pop = -1.0925 (0.335); Table 2 'f Delta' = 0.3 [0.2; 0.4]
    lfneut_ba1 <- -4.97606160685932
    label("Neutralization fold change for Omicron BA.1 vs D614G, f_BA.1 (unitless)") # populationParameters.txt log_gamma_Omicron_pop = -4.9761 (0.0069); Table 2 'f BA.1' = 0.005 [0.003; 0.009]
    lfneut_ba2 <- -4.27095557928099
    label("Neutralization fold change for Omicron BA.2 vs D614G, f_BA.2 (unitless)") # populationParameters.txt log_gamma_BA2_pop = -4.2710 (0.0140); Table 2 'f BA.2' = 0.013 [0.005; 0.029]
    lfneut_ba5 <- -4.11139581949135
    label("Neutralization fold change for Omicron BA.5 vs D614G, f_BA.5 (unitless)") # populationParameters.txt log_gamma_BA5_pop = -4.1114 (0.0164); Table 2 'f BA.5' = 0.016 [0.011; 0.022]
    lfneut_dose2 <- 2.08895862669041
    label("Neutralization fold change after the second vs first injection, all variants, f2 (unitless)") # populationParameters.txt log_diff_gamma_D614G_secondinj_pop = 2.0890 (8.08); variant-specific second-dose terms FIXED at 0; Table 2 'f 2' = 8.2 [4.0; 16.9]
    lfneut_dose3 <- 2.90011766218678
    label("Neutralization fold change after the third vs first injection for D614G, f3 (unitless)") # populationParameters.txt log_diff_gamma_D614G_thirdinj_pop = 2.9001 (18.2); Table 2 'f 3' = 18.8 [10.0; 42.9]
    lgneut_alpha <- 1.75452430518482
    label("Variant-specific third-injection gain for Alpha, g_Alpha (unitless)") # populationParameters.txt log_diff_gamma_Alpha_thirdinj_pop = 1.7545 (5.78); Table 2 'g Alpha' = 5.8 [3.0; 11.8]
    lgneut_beta <- 0.831845913133559
    label("Variant-specific third-injection gain for Beta, g_Beta (unitless)") # populationParameters.txt log_diff_gamma_Beta_thirdinj_pop = 0.8318 (2.30); Table 2 'g Beta' = 2.3 [1.3; 4.2]
    lgneut_delta <- -0.0204805015727609
    label("Variant-specific third-injection gain for Delta, g_Delta (unitless)") # populationParameters.txt log_diff_gamma_Delta_thirdinj_pop = -0.0205 (0.980); Table 2 'g Delta' = 1.1 [0.6; 1.5]
    lgneut_ba1 <- 2.52439983030637
    label("Variant-specific third-injection gain for Omicron BA.1, g_BA.1 (unitless)") # populationParameters.txt log_diff_gamma_Omicron_thirdinj_pop = 2.5244 (12.5); Table 2 'g BA.1' = 13.5 [7.5; 24.3]
    lgneut_ba2 <- 1.63498766995967
    label("Variant-specific third-injection gain for Omicron BA.2, g_BA.2 (unitless)") # populationParameters.txt log_diff_gamma_BA2_thirdinj_pop = 1.6350 (5.13); Table 2 'g BA.2' = 5.4 [2.5; 11.9]
    lgneut_ba5 <- 0.512941441105329
    label("Variant-specific third-injection gain for Omicron BA.5, g_BA.5 (unitless)") # populationParameters.txt log_diff_gamma_BA5_thirdinj_pop = 0.5129 (1.67); Table 2 'g BA.5' = 1.7 [1.2; 2.5]

    # IIV: Monolix reports the SD of the log-normal random effect; variance = SD^2.
    etalkab_s ~ 0.217917 # populationParameters.txt omega_log_theta_muS_M = 0.4668 (SD); Table 2 random effect 'vartheta' = 0.5 [0.3; 0.7]
    etalfc_mem2 ~ 0.769167 # populationParameters.txt omega_log_fc_muS_M2 = 0.8770 (SD); Table 2 random effect 'fM2' = 0.9 [0.8; 1.0]
    etalratio_neutralization_igg ~ 0.556245 # populationParameters.txt omega_log_gamma_D614G = 0.7458 (SD); Table 2 random effect 'gamma' = 0.7 [0.5; 0.9]
    etalke_ab ~ fixed(0.0004) # populationParameters.txt omega_log_delta_Ab = 0.02 (SD), not estimated; not listed in Table 2

    # Residual error: additive on log10 scale (Observation model section)
    addSd_log10_ab <- 0.24028870990189
    label("Additive residual SD of log10 anti-S IgG ; log10 BAU/mL (unitless)") # populationParameters.txt a1 = 0.2403; Table 2 'sigma BAU' = 0.24 [0.23; 0.25]
    addSd_log10_ed50_d614g <- 0.46862011326693
    label("Additive residual SD of log10 ED50 against D614G ; log10 titer (unitless)") # populationParameters.txt a2 = 0.4686; Table 2 'sigma D614G' = 0.47 [0.44; 0.50]
    addSd_log10_ed50_alpha <- 0.583226452632584
    label("Additive residual SD of log10 ED50 against Alpha ; log10 titer (unitless)") # populationParameters.txt a3 = 0.5832; Table 2 'sigma Alpha' = 0.59 [0.53; 0.64]
    addSd_log10_ed50_beta <- 0.459047627333716
    label("Additive residual SD of log10 ED50 against Beta ; log10 titer (unitless)") # populationParameters.txt a4 = 0.4590; Table 2 'sigma Beta' = 0.47 [0.41; 0.53]
    addSd_log10_ed50_delta <- 0.420855341894163
    label("Additive residual SD of log10 ED50 against Delta ; log10 titer (unitless)") # populationParameters.txt a5 = 0.4209; Table 2 'sigma Delta' = 0.42 [0.40; 0.44]
    addSd_log10_ed50_ba1 <- 0.419934247639009
    label("Additive residual SD of log10 ED50 against Omicron BA.1 ; log10 titer (unitless)") # populationParameters.txt a6 = 0.4199; Table 2 'sigma BA.1' = 0.44 [0.36; 0.52]
    addSd_log10_ed50_ba2 <- 0.436228953239866
    label("Additive residual SD of log10 ED50 against Omicron BA.2 ; log10 titer (unitless)") # populationParameters.txt a7 = 0.4362; Table 2 'sigma BA.2' = 0.48 [0.40; 0.56]
    addSd_log10_ed50_ba5 <- 0.322992373220303
    label("Additive residual SD of log10 ED50 against Omicron BA.5 ; log10 titer (unitless)") # populationParameters.txt a8 = 0.3230; Table 2 'sigma BA.5' = 0.34 [0.30; 0.40]
  })

  model({
    # Individual parameters (log-normal IIV on vartheta, fM2 and gamma; Eq 'psi_i')
    kab_s <- exp(lkab_s + etalkab_s)
    ke_ab <- exp(lke_ab + etalke_ab)
    fc_mem2 <- exp(lfc_mem2 + etalfc_mem2)
    fc_mem3 <- exp(lfc_mem3)
    ratio_neutralization_igg <- exp(lratio_neutralization_igg + etalratio_neutralization_igg)

    # Injection number in force: 1 before the second dose, 2 between the
    # second and third, 3 from the third on (later doses keep the third-dose
    # values, the conservative fourth-dose scenario of S1 Appendix E).
    ninj <- dosenum()
    inj2 <- (ninj == 2)
    inj3 <- (ninj >= 3)
    inj1 <- 1 - inj2 - inj3

    # Memory fold change fMk (fM1 = 1 by definition)
    fc_mem <- inj1 + fc_mem2 * inj2 + fc_mem3 * inj3

    # Eq 1-2. Each injection is a unit bolus into antigen (V/V0 = 1), which
    # decays at deltaV; with deltaV = e per day the previous dose's antigen is
    # below 1e-30 by the next injection, so the additive bolus equals the
    # authors' reset exp(-deltaV * (t - tk)).
    d/dt(antigen) <- -kdeg_antigen * antigen
    d/dt(plasma_cell) <- fc_mem * antigen - kdeath_plasma_cell * plasma_cell
    d/dt(antibody) <- kab_s * plasma_cell - ke_ab * antibody
    # Monolix project initial conditions S_0 = 0, A_0 = 0.1 BAU/mL
    antibody(0) <- 0.1

    # Neutralization F(nu, t) = gamma f_nu (1[t<t2] + f2 1[t2<=t<t3] + f3 g_nu 1[t>=t3])
    fneut_dose2 <- exp(lfneut_dose2)
    fneut_dose3 <- exp(lfneut_dose3)
    ed50_d614g <- ratio_neutralization_igg * (inj1 + fneut_dose2 * inj2 + fneut_dose3 * inj3) * antibody
    ed50_alpha <- ratio_neutralization_igg * exp(lfneut_alpha) *
      (inj1 + fneut_dose2 * inj2 + fneut_dose3 * exp(lgneut_alpha) * inj3) * antibody
    ed50_beta <- ratio_neutralization_igg * exp(lfneut_beta) *
      (inj1 + fneut_dose2 * inj2 + fneut_dose3 * exp(lgneut_beta) * inj3) * antibody
    ed50_delta <- ratio_neutralization_igg * exp(lfneut_delta) *
      (inj1 + fneut_dose2 * inj2 + fneut_dose3 * exp(lgneut_delta) * inj3) * antibody
    ed50_ba1 <- ratio_neutralization_igg * exp(lfneut_ba1) *
      (inj1 + fneut_dose2 * inj2 + fneut_dose3 * exp(lgneut_ba1) * inj3) * antibody
    ed50_ba2 <- ratio_neutralization_igg * exp(lfneut_ba2) *
      (inj1 + fneut_dose2 * inj2 + fneut_dose3 * exp(lgneut_ba2) * inj3) * antibody
    ed50_ba5 <- ratio_neutralization_igg * exp(lfneut_ba5) *
      (inj1 + fneut_dose2 * inj2 + fneut_dose3 * exp(lgneut_ba5) * inj3) * antibody

    # Observation model: Y = log10(marker) + e, additive on the log10 scale
    log10_ab <- log10(antibody)
    log10_ed50_d614g <- log10(ed50_d614g)
    log10_ed50_alpha <- log10(ed50_alpha)
    log10_ed50_beta <- log10(ed50_beta)
    log10_ed50_delta <- log10(ed50_delta)
    log10_ed50_ba1 <- log10(ed50_ba1)
    log10_ed50_ba2 <- log10(ed50_ba2)
    log10_ed50_ba5 <- log10(ed50_ba5)

    log10_ab ~ add(addSd_log10_ab)
    log10_ed50_d614g ~ add(addSd_log10_ed50_d614g)
    log10_ed50_alpha ~ add(addSd_log10_ed50_alpha)
    log10_ed50_beta ~ add(addSd_log10_ed50_beta)
    log10_ed50_delta ~ add(addSd_log10_ed50_delta)
    log10_ed50_ba1 ~ add(addSd_log10_ed50_ba1)
    log10_ed50_ba2 ~ add(addSd_log10_ed50_ba2)
    log10_ed50_ba5 ~ add(addSd_log10_ed50_ba5)
  })
}
