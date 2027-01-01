Ke_2018_grazoprevir_subject3_qsp <- function() {
  description <- paste(
    "QSP. Deterministic four-strain within-host hepatitis C virus (HCV) viral-dynamics",
    "model with grazoprevir (MK-5172)-induced cure and superinfection-driven intracellular",
    "competition, fitted to Subject 3 (HCV genotype 1a; grazoprevir 800 mg once daily for",
    "7 days; Merck protocol MK-5172-004, NCT00998985) in Ke et al. (2018) ('full' model,",
    "Equations 5-9, Figure 2C, Supplementary Table S5, 9 ODEs: target hepatocytes plus four",
    "viral strains: Q80K baseline, Q80K+Y56H, Q80K+D168E/Q80K+V55I+D168E, and",
    "Q80K+Y56H+R62K). No dosing events: drug concentration is held constant during days",
    "0-7 and decays exponentially at rate w = 0.49 /day after day 7 (set drug_on = 0 for",
    "untreated pre-treatment equilibrium; set ksuper = 0 for the 'cure' sub-model, which",
    "had a slightly lower single-subject AICc of -47.6 vs -44.5 in Table 1). No",
    "between-subject variability and no residual error. Companion files:",
    "Ke_2018_grazoprevir_subject1_qsp, subject2, subject4, and subject5."
  )
  reference <- paste(
    "Ke R, Li H, Wang S, Ding W, Ribeiro RM, Giorgi EE, Bhattacharya T, Barnard RJO,",
    "Hahn BH, Shaw GM, Perelson AS. Superinfection and cure of infected cells as",
    "mechanisms for hepatitis C virus adaptation and persistence. Proc Natl Acad Sci U S A.",
    "2018;115(30):E7139-E7148. doi:10.1073/pnas.1805267115. PMID 29987026. PMCID PMC6065014.",
    "Structural model: Methods (Equations 5-9). Subject 3 best-fit parameters: SI Appendix",
    "Table S5 (Full Model column), Table S2, and Table S9."
  )
  vignette <- "Ke_2018_grazoprevir_qsp"

  paper_specific_compartments <- c(
    "infected_s1",
    "infected_s2",
    "infected_s3",
    "infected_s4",
    "virus_s1",
    "virus_s2",
    "virus_s3",
    "virus_s4"
  )

  paper_specific_parameters <- c(
    "d_target",
    "drug_on",
    "lkcure",
    "lksuper",
    "log10_i0_s2",
    "log10_i0_s3",
    "log10_i0_s4",
    "log10_ratio_conc_ec50_s1",
    "log10_ratio_conc_ec50_s2",
    "log10_ratio_conc_ec50_s3",
    "log10_ratio_conc_ec50_s4",
    "lfitness_s2",
    "lfitness_s3",
    "lfitness_s4",
    "fitness_s1",
    "t_stop_grazoprevir",
    "tmax_hep",
    "w_drug"
  )
  units <- list(
    time = "day",
    dosing = "no dosing events (exposure enters via constant D/EC50 on days 0-7 followed by exponential washout at rate w = 0.49 /day; Subject 3 received grazoprevir 800 mg orally once daily for 7 days)",
    concentration = "cells/mL for target and infected_s1..s4; copies/mL for virus_s1..s4 and virus_total"
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected target hepatocytes (T)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_s1 = list(
      analyte = "hepatocytes infected with HCV strain 1 (Q80K baseline, black, I1)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_s2 = list(
      analyte = "hepatocytes infected with HCV strain 2 (Q80K+Y56H, light blue, I2)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_s3 = list(
      analyte = "hepatocytes infected with HCV strain 3 (Q80K+D168E / Q80K+V55I+D168E, green, I3)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_s4 = list(
      analyte = "hepatocytes infected with HCV strain 4 (Q80K+Y56H+R62K, dark blue, I4)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_s1 = list(
      analyte = "plasma HCV RNA, strain 1 (Q80K baseline, black, V1)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    virus_s2 = list(
      analyte = "plasma HCV RNA, strain 2 (Q80K+Y56H, light blue, V2)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    virus_s3 = list(
      analyte = "plasma HCV RNA, strain 3 (Q80K+D168E / Q80K+V55I+D168E, green, V3)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    virus_s4 = list(
      analyte = "plasma HCV RNA, strain 4 (Q80K+Y56H+R62K, dark blue, V4)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 1L,
    n_studies = 1L,
    disease_state = "Chronic hepatitis C virus (HCV) genotype 1a infection with baseline Q80K polymorphism (Subject 3 of 5 grazoprevir-treated participants in MK-5172-004, NCT00998985)",
    dose_range = "Grazoprevir (MK-5172) 800 mg orally once daily for 7 days, followed for 8 weeks post-treatment (days 0, 34, and 62 sequenced)",
    regions = "Not specified (multi-institutional Merck Sharp & Dohme study)",
    notes = paste(
      "Individual-subject deterministic least-squares (Nelder-Mead SSR) fit to longitudinal plasma",
      "HCV RNA and single-genome sequencing (107-120 sequences at days 0, 34, and 62; Table S1).",
      "Strain numbering follows Table S5 (1=Q80K black, 2=Q80K+Y56H light blue, 3=Q80K+D168E green,",
      "4=Q80K+Y56H+R62K dark blue), which swaps strains 3 and 4 relative to Table S2.",
      "Subject 3 demographic covariates are not reported in Ke 2018."
    )
  )

  ini({
    # ---- Fixed host, viral-kinetic, and drug-washout constants (SI Table S9) ----
    kgrow_target <- fixed(2.0); label("Target hepatocyte logistic proliferation rate constant, from Rong 2010 (1/day)") # Table S9: rho_T = 2.0 day^-1 (Ref. 8)
    tmax_hep <- fixed(1.3e7); label("Hepatocyte carrying capacity, from Rong 2010 (cells/mL)") # Table S9: Tmax = 1.3e+7 (Ref. 8)
    n_nontarget <- fixed(6.5e6); label("Concentration of non-target liver cells, from Rong 2010 (cells/mL)") # Table S9: N = 6.5e+6 cells ml^-1 (Ref. 8)
    d_target <- fixed(0.01); label("Death rate constant of uninfected target hepatocytes, from Rong 2010 (1/day)") # Table S9: d = 0.01 day^-1 (Ref. 8)
    kinfect <- fixed(8.88e-8); label("HCV infectivity rate constant, from Rong 2010 (mL/(virions*day))") # Table S9: beta = 8.88e-8 mL day^-1 (Ref. 8)
    kdeath_infected <- fixed(0.14); label("Death rate constant of infected hepatocytes, from Neumann 1998 (1/day)") # Table S9: delta = 0.14 day^-1 (Ref. 7); Table S5 Full Model N/A (=0.14)
    w_drug <- fixed(0.49); label("Grazoprevir exponential elimination rate constant post-treatment, from Brainard 2010 (1/day)") # Table S9: w = 0.49 day^-1 (Ref. 10)
    t_stop_grazoprevir <- fixed(7); label("Duration of once-daily grazoprevir monotherapy (day)") # Methods Eqs. 4 & 8: max(t - 7, 0)
    fitness_s1 <- fixed(1); label("Relative replication fitness of baseline Q80K strain 1 (unitless)") # Methods: r1 = 1
    drug_on <- fixed(1); label("Treatment switch; 1 = 7-day grazoprevir regimen, 0 = untreated steady state (unitless)") # Simulation switch

    # ---- Fitted Subject 3 Full Model parameters (SI Table S5, Full Model column) ----
    lprod_virus <- log(33.4); label("Baseline-strain viral production rate per infected cell (1/day)") # Table S5 Full Model: p = 33.4 day^-1
    lkel_virus <- log(9.23); label("Free-virus plasma clearance rate constant (1/day)") # Table S5 Full Model: c = 9.23 day^-1
    lkcure <- log(0.12); label("Rate constant for grazoprevir-induced cure of infected cells (1/day)") # Table S5 Full Model: kcure = 0.12 day^-1
    lksuper <- log(0.03); label("Efficiency constant for superinfection intracellular competition (unitless)") # Table S5 Full Model: ksuper = 0.03

    log10_i0_s2 <- -9.18; label("Pre-treatment log10 ratio of strain 2 Q80K+Y56H to strain 1 infected cells (unitless)") # Table S5 Full Model: Log10(I0,2/I0,1) = -9.18
    log10_i0_s3 <- -14.45; label("Pre-treatment log10 ratio of strain 3 Q80K+D168E to strain 1 infected cells (unitless)") # Table S5 Full Model: Log10(I0,3/I0,1) = -14.45
    log10_i0_s4 <- -14.24; label("Pre-treatment log10 ratio of strain 4 Q80K+Y56H+R62K to strain 1 infected cells (unitless)") # Table S5 Full Model: Log10(I0,4/I0,1) = -14.24

    lfitness_s2 <- log(0.96); label("Relative replication fitness of strain 2 Q80K+Y56H (unitless)") # Table S5 Full Model: r2 (light blue) = 0.96
    lfitness_s3 <- log(1.99); label("Relative replication fitness of strain 3 Q80K+D168E (unitless)") # Table S5 Full Model: r3 (green) = 1.99
    lfitness_s4 <- log(1.97); label("Relative replication fitness of strain 4 Q80K+Y56H+R62K (unitless)") # Table S5 Full Model: r4 (dark blue) = 1.97

    log10_ratio_conc_ec50_s1 <- 3.76; label("On-treatment log10 drug-to-EC50 ratio for strain 1 Q80K baseline (unitless)") # Table S5 Full Model: Log10(1-e1) = 3.76
    log10_ratio_conc_ec50_s2 <- 0.32; label("On-treatment log10 drug-to-EC50 ratio for strain 2 Q80K+Y56H (unitless)") # Table S5 Full Model: Log10(1-e2) = 0.32
    log10_ratio_conc_ec50_s3 <- 1.18; label("On-treatment log10 drug-to-EC50 ratio for strain 3 Q80K+D168E (unitless)") # Table S5 Full Model: Log10(1-e3) = 1.18
    log10_ratio_conc_ec50_s4 <- 1.24; label("On-treatment log10 drug-to-EC50 ratio for strain 4 Q80K+Y56H+R62K (unitless)") # Table S5 Full Model: Log10(1-e4) = 1.24
  })

  model({
    # 1. Back-transformed kinetic and strain parameters
    prod_virus <- exp(lprod_virus)
    kel_virus <- exp(lkel_virus)
    kcure <- exp(lkcure)
    ksuper <- exp(lksuper)

    fitness_s2 <- exp(lfitness_s2)
    fitness_s3 <- exp(lfitness_s3)
    fitness_s4 <- exp(lfitness_s4)

    phi_s1 <- 10^log10_ratio_conc_ec50_s1
    phi_s2 <- 10^log10_ratio_conc_ec50_s2
    phi_s3 <- 10^log10_ratio_conc_ec50_s3
    phi_s4 <- 10^log10_ratio_conc_ec50_s4

    # 2. Pre-treatment chronic steady-state initial conditions
    t0_ss <- kdeath_infected * kel_virus / (kinfect * prod_virus)
    i0_s1 <- (kgrow_target * t0_ss * (1 - (t0_ss + n_nontarget) / tmax_hep) - d_target * t0_ss) /
      (kdeath_infected + kgrow_target * t0_ss / tmax_hep)
    i0_s2 <- i0_s1 * 10^log10_i0_s2
    i0_s3 <- i0_s1 * 10^log10_i0_s3
    i0_s4 <- i0_s1 * 10^log10_i0_s4

    v0_s1 <- fitness_s1 * prod_virus / kel_virus * i0_s1
    v0_s2 <- fitness_s2 * prod_virus / kel_virus * i0_s2
    v0_s3 <- fitness_s3 * prod_virus / kel_virus * i0_s3
    v0_s4 <- fitness_s4 * prod_virus / kel_virus * i0_s4
    v0_total <- v0_s1 + v0_s2 + v0_s3 + v0_s4

    target(0) <- t0_ss
    infected_s1(0) <- i0_s1
    infected_s2(0) <- i0_s2
    infected_s3(0) <- i0_s3
    infected_s4(0) <- i0_s4
    virus_s1(0) <- v0_s1
    virus_s2(0) <- v0_s2
    virus_s3(0) <- v0_s3
    virus_s4(0) <- v0_s4

    # 3. Time-varying grazoprevir efficacy and cure rates (Methods Eq. 8)
    decay <- drug_on * exp(-w_drug * max(t - t_stop_grazoprevir, 0))
    u_s1 <- phi_s1 * decay
    u_s2 <- phi_s2 * decay
    u_s3 <- phi_s3 * decay
    u_s4 <- phi_s4 * decay

    eps_s1 <- u_s1 / (1 + u_s1)
    eps_s2 <- u_s2 / (1 + u_s2)
    eps_s3 <- u_s3 / (1 + u_s3)
    eps_s4 <- u_s4 / (1 + u_s4)

    cure_s1 <- kcure * log10(1 + u_s1)
    cure_s2 <- kcure * log10(1 + u_s2)
    cure_s3 <- kcure * log10(1 + u_s3)
    cure_s4 <- kcure * log10(1 + u_s4)

    # 4. Pairwise superinfection fluxes M_ij (Methods Eq. 9)
    er1 <- (1 - eps_s1) * fitness_s1
    er2 <- (1 - eps_s2) * fitness_s2
    er3 <- (1 - eps_s3) * fitness_s3
    er4 <- (1 - eps_s4) * fitness_s4

    d12 <- er1 - er2
    d13 <- er1 - er3
    d14 <- er1 - er4
    d23 <- er2 - er3
    d24 <- er2 - er4
    d34 <- er3 - er4

    m12 <- kinfect * (max(d12, 0) * infected_s2 * virus_s1 - max(-d12, 0) * infected_s1 * virus_s2)
    m13 <- kinfect * (max(d13, 0) * infected_s3 * virus_s1 - max(-d13, 0) * infected_s1 * virus_s3)
    m14 <- kinfect * (max(d14, 0) * infected_s4 * virus_s1 - max(-d14, 0) * infected_s1 * virus_s4)
    m23 <- kinfect * (max(d23, 0) * infected_s3 * virus_s2 - max(-d23, 0) * infected_s2 * virus_s3)
    m24 <- kinfect * (max(d24, 0) * infected_s4 * virus_s2 - max(-d24, 0) * infected_s2 * virus_s4)
    m34 <- kinfect * (max(d34, 0) * infected_s4 * virus_s3 - max(-d34, 0) * infected_s3 * virus_s4)

    # 5. ODE system (Methods Eqs. 5-7)
    infected_total <- infected_s1 + infected_s2 + infected_s3 + infected_s4
    virus_total <- virus_s1 + virus_s2 + virus_s3 + virus_s4

    d/dt(target) <- kgrow_target * target * (1 - (target + infected_total + n_nontarget) / tmax_hep) -
      d_target * target - kinfect * target * virus_total +
      cure_s1 * infected_s1 + cure_s2 * infected_s2 + cure_s3 * infected_s3 + cure_s4 * infected_s4

    d/dt(infected_s1) <- kinfect * target * virus_s1 - kdeath_infected * infected_s1 +
      ksuper * (m12 + m13 + m14) - cure_s1 * infected_s1
    d/dt(infected_s2) <- kinfect * target * virus_s2 - kdeath_infected * infected_s2 +
      ksuper * (-m12 + m23 + m24) - cure_s2 * infected_s2
    d/dt(infected_s3) <- kinfect * target * virus_s3 - kdeath_infected * infected_s3 +
      ksuper * (-m13 - m23 + m34) - cure_s3 * infected_s3
    d/dt(infected_s4) <- kinfect * target * virus_s4 - kdeath_infected * infected_s4 +
      ksuper * (-m14 - m24 - m34) - cure_s4 * infected_s4

    d/dt(virus_s1) <- er1 * prod_virus * infected_s1 - kel_virus * virus_s1
    d/dt(virus_s2) <- er2 * prod_virus * infected_s2 - kel_virus * virus_s2
    d/dt(virus_s3) <- er3 * prod_virus * infected_s3 - kel_virus * virus_s3
    d/dt(virus_s4) <- er4 * prod_virus * infected_s4 - kel_virus * virus_s4

    # 6. Derived outputs
    log10_viral_load <- log10(max(virus_total, 1e-30))
    rel_log10_viral_load <- log10(max(virus_total, 1e-30) / v0_total)
    freq_s1 <- virus_s1 / virus_total
    freq_s2 <- virus_s2 / virus_total
    freq_s3 <- virus_s3 / virus_total
    freq_s4 <- virus_s4 / virus_total
  })
}
