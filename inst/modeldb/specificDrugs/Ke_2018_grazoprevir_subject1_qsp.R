Ke_2018_grazoprevir_subject1_qsp <- function() {
  description <- paste(
    "QSP. Deterministic five-strain within-host hepatitis C virus (HCV) viral-dynamics",
    "model with grazoprevir (MK-5172)-induced cure and superinfection-driven intracellular",
    "competition, fitted to Subject 1 (HCV genotype 1b; grazoprevir 50 mg once daily for",
    "7 days; Merck protocol MK-5172-004, NCT00998985) in Ke et al. (2018) ('full' model,",
    "Equations 5-9, Supplementary Table S3, 11 ODEs: target hepatocytes plus five viral",
    "strains: wild-type, A156T/V, Y56H+D168N/V, D168T/D168E+F169I/L, and",
    "R155G/R155W+A156G). No dosing events: drug concentration is held constant during",
    "days 0-7 and decays exponentially at rate w = 0.49 /day after day 7 (set drug_on = 0",
    "for the untreated pre-treatment equilibrium; set ksuper = 0 for the 'cure' sub-model).",
    "No between-subject variability and no residual error. CAUTION: the published",
    "Equations 5-9 with Table S3 values reproduce the total viral-load trajectory and",
    "day-14 resistant-mutant emergence, but late post-treatment strain frequencies diverge",
    "from Figure 2A (see the vignette). Companion files for Subjects 2-5:",
    "Ke_2018_grazoprevir_subject2_qsp through Ke_2018_grazoprevir_subject5_qsp."
  )
  reference <- paste(
    "Ke R, Li H, Wang S, Ding W, Ribeiro RM, Giorgi EE, Bhattacharya T, Barnard RJO,",
    "Hahn BH, Shaw GM, Perelson AS. Superinfection and cure of infected cells as",
    "mechanisms for hepatitis C virus adaptation and persistence. Proc Natl Acad Sci U S A.",
    "2018;115(30):E7139-E7148. doi:10.1073/pnas.1805267115. PMID 29987026. PMCID PMC6065014.",
    "Structural model: Methods ('Construction of Models with Cure and Superinfection of",
    "Infected Cells', Equations 5-9). Subject 1 best-fit parameters: SI Appendix Table S3",
    "(Full Model column), Table S2 (in vitro EC50 values from Romano 2012 and Summa 2012),",
    "and Table S9 (literature constants from Neumann 1998, Rong 2010, and Brainard 2010)."
  )
  vignette <- "Ke_2018_grazoprevir_qsp"

  # Multistrain infected-hepatocyte (I1..I5) and plasma free-virion (V1..V5)
  # states have no strain-indexed canonical counterpart in
  # data-raw/registers/compartments/; `target` (uninfected hepatocytes) is
  # canonical.
  paper_specific_compartments <- c(
    "infected_s1",
    "infected_s2",
    "infected_s3",
    "infected_s4",
    "infected_s5",
    "virus_s1",
    "virus_s2",
    "virus_s3",
    "virus_s4",
    "virus_s5"
  )

  paper_specific_parameters <- c(
    "d_target",
    "drug_on",
    "lkcure",
    "lksuper",
    "log10_i0_s2",
    "log10_i0_s3",
    "log10_i0_s4",
    "log10_i0_s5",
    "log10_ratio_conc_ec50_s1",
    "log10_ratio_conc_ec50_s3",
    "log10_ratio_conc_ec50_s4",
    "lfitness_s2",
    "lfitness_s3",
    "lfitness_s4",
    "lfitness_s5",
    "fitness_s1",
    "t_stop_grazoprevir",
    "tmax_hep",
    "w_drug"
  )
  units <- list(
    time = "day",
    dosing = "no dosing events (exposure enters via constant D/EC50 on days 0-7 followed by exponential washout at rate w = 0.49 /day; Subject 1 received grazoprevir 50 mg orally once daily for 7 days)",
    concentration = "cells/mL for target and infected_s1..s5; copies/mL for virus_s1..s5 and virus_total"
  )

  # Verified against Ke 2018 Methods (Eqs. 5-9), SI Appendix Table S2, Table S3, and Table S9.
  compartmentData <- list(
    target = list(
      analyte = "uninfected target hepatocytes (T)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_s1 = list(
      analyte = "hepatocytes infected with HCV strain 1 (wild-type, I1)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_s2 = list(
      analyte = "hepatocytes infected with HCV strain 2 (A156T/V, red, I2)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_s3 = list(
      analyte = "hepatocytes infected with HCV strain 3 (Y56H+D168N/V, blue, I3)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_s4 = list(
      analyte = "hepatocytes infected with HCV strain 4 (D168T / D168E+F169I/L, green, I4)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_s5 = list(
      analyte = "hepatocytes infected with HCV strain 5 (R155G / R155W+A156G, orange, I5)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_s1 = list(
      analyte = "plasma HCV RNA, strain 1 (wild-type, V1)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    virus_s2 = list(
      analyte = "plasma HCV RNA, strain 2 (A156T/V, red, V2)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    virus_s3 = list(
      analyte = "plasma HCV RNA, strain 3 (Y56H+D168N/V, blue, V3)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    virus_s4 = list(
      analyte = "plasma HCV RNA, strain 4 (D168T / D168E+F169I/L, green, V4)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    virus_s5 = list(
      analyte = "plasma HCV RNA, strain 5 (R155G / R155W+A156G, orange, V5)",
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
    disease_state = "Chronic hepatitis C virus (HCV) genotype 1b infection (Subject 1 of 5 grazoprevir-treated and 3 placebo participants analyzed from phase I/IIa trial MK-5172-004, NCT00998985)",
    dose_range = "Grazoprevir (MK-5172) 50 mg orally once daily for 7 days, followed for 7-8 weeks post-treatment (day 56 last sequence sample)",
    regions = "Not specified (multi-institutional study conducted by Merck Sharp & Dohme; specimens analyzed at University of Pennsylvania and Los Alamos National Laboratory)",
    notes = paste(
      "Individual-subject deterministic least-squares (Nelder-Mead SSR) fit to longitudinal plasma",
      "HCV RNA (Roche Cobas TaqMan 2.0, LLOQ 25 IU/mL, LOD 10 IU/mL) and single-genome sequencing",
      "(103-111 NS2-NS3-NS4 sequences at days 0, 14, 27, and 56; SI Appendix Table S1).",
      "Subject 1 demographic covariates (age, sex, weight, race) are not reported in Ke 2018.",
      "Strain numbering follows Table S3 (1=WT, 2=A156T/V red, 3=Y56H+D168N/V blue,",
      "4=D168T/D168E+F169I/L green, 5=R155G/R155W+A156G orange), which reorders strains 3-5",
      "relative to Table S2."
    )
  )

  ini({
    # ---- Fixed host, viral-kinetic, and drug-washout constants (SI Table S9) ----
    kgrow_target <- fixed(2.0); label("Target hepatocyte logistic proliferation rate constant, from Rong 2010 (1/day)") # Table S9: rho_T = 2.0 day^-1 (Ref. 8)
    tmax_hep <- fixed(1.3e7); label("Hepatocyte carrying capacity, from Rong 2010 (cells/mL)") # Table S9: Tmax = 1.3e+7 (Ref. 8; Table S9 prints cells ml^-1 day^-1 with a stray day^-1)
    n_nontarget <- fixed(6.5e6); label("Concentration of non-target liver cells, from Rong 2010 (cells/mL)") # Table S9: N = 6.5e+6 cells ml^-1 (Ref. 8)
    d_target <- fixed(0.01); label("Death rate constant of uninfected target hepatocytes, from Rong 2010 (1/day)") # Table S9: d = 0.01 day^-1 (Ref. 8)
    kinfect <- fixed(8.88e-8); label("HCV infectivity rate constant, from Rong 2010 (mL/(virions*day))") # Table S9: beta = 8.88e-8 mL day^-1 (Ref. 8)
    kdeath_infected <- fixed(0.14); label("Death rate constant of infected hepatocytes, from Neumann 1998 (1/day)") # Table S9: delta = 0.14 day^-1 (Ref. 7); Table S3 Full Model N/A (=0.14)
    w_drug <- fixed(0.49); label("Grazoprevir exponential elimination rate constant post-treatment, from Brainard 2010 (1/day)") # Table S9: w = 0.49 day^-1 (Ref. 10)
    t_stop_grazoprevir <- fixed(7); label("Duration of once-daily grazoprevir monotherapy (day)") # Methods Eqs. 4 & 8: max(t - 7, 0)
    fitness_s1 <- fixed(1); label("Relative replication fitness of baseline wild-type strain 1 (unitless)") # Methods: r1 = 1
    drug_on <- fixed(1); label("Treatment switch; 1 = 7-day grazoprevir regimen, 0 = untreated steady state (unitless)") # Simulation switch for untreated baseline equilibrium

    # ---- In vitro fold-resistance ratios relative to wild-type (SI Table S2) ----
    # SI Methods p. 3-4: EC50,i is computed from fitted EC50,1 and in vitro fold-resistance EC50,i / EC50,1.
    ec50_ratio_s2 <- fixed(140 / 0.5); label("In vitro EC50 fold-resistance of strain 2 A156T/V vs wild-type, from Romano 2012 and Summa 2012 (unitless)") # Table S2: 140 nM / 0.5 nM = 280
    ec50_ratio_s5 <- fixed(1540 / 0.5); label("In vitro EC50 fold-resistance of strain 5 R155G/R155W+A156G vs wild-type, from Romano 2012 and Summa 2012 (unitless)") # Table S2: 1540 nM / 0.5 nM = 3080

    # ---- Fitted Subject 1 Full Model parameters (SI Table S3, Full Model column) ----
    lprod_virus <- log(28.1); label("Wild-type viral production rate per infected cell (1/day)") # Table S3 Full Model: p = 28.1 (95% CI 20.4, 28.1) day^-1
    lkel_virus <- log(7.74); label("Free-virus plasma clearance rate constant (1/day)") # Table S3 Full Model: c = 7.74 (6.7, 9.1) day^-1
    lkcure <- log(0.17); label("Rate constant for grazoprevir-induced cure of infected cells (1/day)") # Table S3 Full Model: kcure = 0.17 (0.13, 0.32) day^-1
    lksuper <- log(3.62); label("Efficiency constant for superinfection intracellular competition (unitless)") # Table S3 Full Model: ksuper = 3.62 (2.5, 4.6)

    # Pre-treatment log10 infected-cell ratios relative to wild-type strain 1 (Table S3)
    log10_i0_s2 <- -2.58; label("Pre-treatment log10 ratio of strain 2 A156T/V to strain 1 infected cells (unitless)") # Table S3 Full Model: Log10(I0,2/I0,1) = -2.58 (-4.2, -1.9)
    log10_i0_s3 <- -10.29; label("Pre-treatment log10 ratio of strain 3 Y56H+D168N/V to strain 1 infected cells (unitless)") # Table S3 Full Model: Log10(I0,3/I0,1) = -10.29 (-12.6, -2.8)
    log10_i0_s4 <- -7.88; label("Pre-treatment log10 ratio of strain 4 D168T/D168E+F169I/L to strain 1 infected cells (unitless)") # Table S3 Full Model: Log10(I0,4/I0,1) = -7.88 (-16.1, -2.9)
    log10_i0_s5 <- -6.17; label("Pre-treatment log10 ratio of strain 5 R155G/R155W+A156G to strain 1 infected cells (unitless)") # Table S3 Full Model: Log10(I0,5/I0,1) = -6.17 (-7.2, -5.1)

    # Relative replication fitness of mutant strains (Table S3)
    lfitness_s2 <- log(0.67); label("Relative replication fitness of strain 2 A156T/V (unitless)") # Table S3 Full Model: r2 (red) = 0.67 (0.51, 0.72)
    lfitness_s3 <- log(0.79); label("Relative replication fitness of strain 3 Y56H+D168N/V (unitless)") # Table S3 Full Model: r3 (blue) = 0.79 (0.68, 0.86)
    lfitness_s4 <- log(0.87); label("Relative replication fitness of strain 4 D168T/D168E+F169I/L (unitless)") # Table S3 Full Model: r4 (green) = 0.87 (0.72, 0.91)
    lfitness_s5 <- log(0.62); label("Relative replication fitness of strain 5 R155G/R155W+A156G (unitless)") # Table S3 Full Model: r5 (orange) = 0.62 (0.51, 0.72)

    # On-treatment log10(D/EC50,i) ratios; tabulated under row label 'Log10 (1-eps_i)**' in Table S3
    log10_ratio_conc_ec50_s1 <- 3.64; label("On-treatment log10 drug-to-EC50 ratio for strain 1 wild-type (unitless)") # Table S3 Full Model: Log10(1-e1) = 3.64 (3.15, 3.76)
    log10_ratio_conc_ec50_s3 <- -0.29; label("On-treatment log10 drug-to-EC50 ratio for strain 3 Y56H+D168N/V (unitless)") # Table S3 Full Model: Log10(1-e3) = -0.29 (-2.0, -0.20)
    log10_ratio_conc_ec50_s4 <- 0.63; label("On-treatment log10 drug-to-EC50 ratio for strain 4 D168T/D168E+F169I/L (unitless)") # Table S3 Full Model: Log10(1-e4) = 0.63 (0.13, 0.70)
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
    fitness_s5 <- exp(lfitness_s5)

    # On-treatment D / EC50,i ratios; strains 2 and 5 scaled from wild-type via Table S2 fold-resistance
    phi_s1 <- 10^log10_ratio_conc_ec50_s1
    phi_s2 <- phi_s1 / ec50_ratio_s2
    phi_s3 <- 10^log10_ratio_conc_ec50_s3
    phi_s4 <- 10^log10_ratio_conc_ec50_s4
    phi_s5 <- phi_s1 / ec50_ratio_s5

    # 2. Pre-treatment chronic steady-state initial conditions (wild-type equilibrium)
    t0_ss <- kdeath_infected * kel_virus / (kinfect * prod_virus)
    i0_s1 <- (kgrow_target * t0_ss * (1 - (t0_ss + n_nontarget) / tmax_hep) - d_target * t0_ss) /
      (kdeath_infected + kgrow_target * t0_ss / tmax_hep)
    i0_s2 <- i0_s1 * 10^log10_i0_s2
    i0_s3 <- i0_s1 * 10^log10_i0_s3
    i0_s4 <- i0_s1 * 10^log10_i0_s4
    i0_s5 <- i0_s1 * 10^log10_i0_s5

    v0_s1 <- fitness_s1 * prod_virus / kel_virus * i0_s1
    v0_s2 <- fitness_s2 * prod_virus / kel_virus * i0_s2
    v0_s3 <- fitness_s3 * prod_virus / kel_virus * i0_s3
    v0_s4 <- fitness_s4 * prod_virus / kel_virus * i0_s4
    v0_s5 <- fitness_s5 * prod_virus / kel_virus * i0_s5
    v0_total <- v0_s1 + v0_s2 + v0_s3 + v0_s4 + v0_s5

    target(0) <- t0_ss
    infected_s1(0) <- i0_s1
    infected_s2(0) <- i0_s2
    infected_s3(0) <- i0_s3
    infected_s4(0) <- i0_s4
    infected_s5(0) <- i0_s5
    virus_s1(0) <- v0_s1
    virus_s2(0) <- v0_s2
    virus_s3(0) <- v0_s3
    virus_s4(0) <- v0_s4
    virus_s5(0) <- v0_s5

    # 3. Time-varying grazoprevir efficacy and cure rates (Methods Eq. 8)
    # Drug concentration is constant for 0 <= t <= 7 days and decays as exp(-w*(t-7)) for t > 7.
    # Note: -log10(1 - eps_i) = log10(1 + phi_i * decay), avoiding cancellation near eps_i = 1.
    decay <- drug_on * exp(-w_drug * max(t - t_stop_grazoprevir, 0))
    u_s1 <- phi_s1 * decay
    u_s2 <- phi_s2 * decay
    u_s3 <- phi_s3 * decay
    u_s4 <- phi_s4 * decay
    u_s5 <- phi_s5 * decay

    eps_s1 <- u_s1 / (1 + u_s1)
    eps_s2 <- u_s2 / (1 + u_s2)
    eps_s3 <- u_s3 / (1 + u_s3)
    eps_s4 <- u_s4 / (1 + u_s4)
    eps_s5 <- u_s5 / (1 + u_s5)

    cure_s1 <- kcure * log10(1 + u_s1)
    cure_s2 <- kcure * log10(1 + u_s2)
    cure_s3 <- kcure * log10(1 + u_s3)
    cure_s4 <- kcure * log10(1 + u_s4)
    cure_s5 <- kcure * log10(1 + u_s5)

    # 4. Pairwise superinfection fluxes M_ij (Methods Eq. 9; antisymmetric M_ji = -M_ij)
    er1 <- (1 - eps_s1) * fitness_s1
    er2 <- (1 - eps_s2) * fitness_s2
    er3 <- (1 - eps_s3) * fitness_s3
    er4 <- (1 - eps_s4) * fitness_s4
    er5 <- (1 - eps_s5) * fitness_s5

    d12 <- er1 - er2
    d13 <- er1 - er3
    d14 <- er1 - er4
    d15 <- er1 - er5
    d23 <- er2 - er3
    d24 <- er2 - er4
    d25 <- er2 - er5
    d34 <- er3 - er4
    d35 <- er3 - er5
    d45 <- er4 - er5

    m12 <- kinfect * (max(d12, 0) * infected_s2 * virus_s1 - max(-d12, 0) * infected_s1 * virus_s2)
    m13 <- kinfect * (max(d13, 0) * infected_s3 * virus_s1 - max(-d13, 0) * infected_s1 * virus_s3)
    m14 <- kinfect * (max(d14, 0) * infected_s4 * virus_s1 - max(-d14, 0) * infected_s1 * virus_s4)
    m15 <- kinfect * (max(d15, 0) * infected_s5 * virus_s1 - max(-d15, 0) * infected_s1 * virus_s5)
    m23 <- kinfect * (max(d23, 0) * infected_s3 * virus_s2 - max(-d23, 0) * infected_s2 * virus_s3)
    m24 <- kinfect * (max(d24, 0) * infected_s4 * virus_s2 - max(-d24, 0) * infected_s2 * virus_s4)
    m25 <- kinfect * (max(d25, 0) * infected_s5 * virus_s2 - max(-d25, 0) * infected_s2 * virus_s5)
    m34 <- kinfect * (max(d34, 0) * infected_s4 * virus_s3 - max(-d34, 0) * infected_s3 * virus_s4)
    m35 <- kinfect * (max(d35, 0) * infected_s5 * virus_s3 - max(-d35, 0) * infected_s3 * virus_s5)
    m45 <- kinfect * (max(d45, 0) * infected_s5 * virus_s4 - max(-d45, 0) * infected_s4 * virus_s5)

    # 5. ODE system (Methods Eqs. 5-7)
    infected_total <- infected_s1 + infected_s2 + infected_s3 + infected_s4 + infected_s5
    virus_total <- virus_s1 + virus_s2 + virus_s3 + virus_s4 + virus_s5

    d/dt(target) <- kgrow_target * target * (1 - (target + infected_total + n_nontarget) / tmax_hep) -
      d_target * target - kinfect * target * virus_total +
      cure_s1 * infected_s1 + cure_s2 * infected_s2 + cure_s3 * infected_s3 +
      cure_s4 * infected_s4 + cure_s5 * infected_s5

    d/dt(infected_s1) <- kinfect * target * virus_s1 - kdeath_infected * infected_s1 +
      ksuper * (m12 + m13 + m14 + m15) - cure_s1 * infected_s1
    d/dt(infected_s2) <- kinfect * target * virus_s2 - kdeath_infected * infected_s2 +
      ksuper * (-m12 + m23 + m24 + m25) - cure_s2 * infected_s2
    d/dt(infected_s3) <- kinfect * target * virus_s3 - kdeath_infected * infected_s3 +
      ksuper * (-m13 - m23 + m34 + m35) - cure_s3 * infected_s3
    d/dt(infected_s4) <- kinfect * target * virus_s4 - kdeath_infected * infected_s4 +
      ksuper * (-m14 - m24 - m34 + m45) - cure_s4 * infected_s4
    d/dt(infected_s5) <- kinfect * target * virus_s5 - kdeath_infected * infected_s5 +
      ksuper * (-m15 - m25 - m35 - m45) - cure_s5 * infected_s5

    d/dt(virus_s1) <- er1 * prod_virus * infected_s1 - kel_virus * virus_s1
    d/dt(virus_s2) <- er2 * prod_virus * infected_s2 - kel_virus * virus_s2
    d/dt(virus_s3) <- er3 * prod_virus * infected_s3 - kel_virus * virus_s3
    d/dt(virus_s4) <- er4 * prod_virus * infected_s4 - kel_virus * virus_s4
    d/dt(virus_s5) <- er5 * prod_virus * infected_s5 - kel_virus * virus_s5

    # 6. Derived outputs (total viral load, relative log10 viral load, and strain frequencies)
    log10_viral_load <- log10(max(virus_total, 1e-30))
    rel_log10_viral_load <- log10(max(virus_total, 1e-30) / v0_total)
    freq_s1 <- virus_s1 / virus_total
    freq_s2 <- virus_s2 / virus_total
    freq_s3 <- virus_s3 / virus_total
    freq_s4 <- virus_s4 / virus_total
    freq_s5 <- virus_s5 / virus_total
  })
}
