Ke_2018_grazoprevir_subject4_qsp <- function() {
  description <- paste(
    "QSP. Deterministic four-strain within-host hepatitis C virus (HCV) viral-dynamics",
    "model with grazoprevir (MK-5172)-induced cure and superinfection-driven intracellular",
    "competition, fitted to Subject 4 (HCV genotype 1a; grazoprevir 800 mg once daily for",
    "7 days; Merck protocol MK-5172-004, NCT00998985) in Ke et al. (2018) ('full' model,",
    "Equations 5-9, Supplementary Table S6, 9 ODEs: target hepatocytes plus four viral",
    "strains: wild-type, A156T/V, Y56H+D168V, and D168E/A/Y / D168E+F169L). No dosing",
    "events: drug concentration is held constant during days 0-7 and decays exponentially",
    "at rate w = 0.49 /day after day 7 (set drug_on = 0 for untreated pre-treatment",
    "equilibrium; set ksuper = 0 for the 'cure' sub-model). No between-subject variability",
    "and no residual error. CAUTION: the published Equations 5-9 with Table S6 values",
    "reproduce the total viral-load trajectory and day-14 A156T/V dominance, but late",
    "post-treatment strain frequencies diverge from Figure 2D (see the vignette). Companion",
    "files: Ke_2018_grazoprevir_subject1_qsp, subject2, subject3, and subject5."
  )
  reference <- paste(
    "Ke R, Li H, Wang S, Ding W, Ribeiro RM, Giorgi EE, Bhattacharya T, Barnard RJO,",
    "Hahn BH, Shaw GM, Perelson AS. Superinfection and cure of infected cells as",
    "mechanisms for hepatitis C virus adaptation and persistence. Proc Natl Acad Sci U S A.",
    "2018;115(30):E7139-E7148. doi:10.1073/pnas.1805267115. PMID 29987026. PMCID PMC6065014.",
    "Structural model: Methods (Equations 5-9). Subject 4 best-fit parameters: SI Appendix",
    "Table S6 (Full Model column), Table S2 (in vitro EC50 values), and Table S9."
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
    dosing = "no dosing events (exposure enters via constant D/EC50 on days 0-7 followed by exponential washout at rate w = 0.49 /day; Subject 4 received grazoprevir 800 mg orally once daily for 7 days)",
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
      analyte = "hepatocytes infected with HCV strain 1 (wild-type, black, I1)",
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
      analyte = "hepatocytes infected with HCV strain 3 (Y56H+D168V, blue, I3)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_s4 = list(
      analyte = "hepatocytes infected with HCV strain 4 (D168E/A/Y / D168E+F169L, green, I4)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_s1 = list(
      analyte = "plasma HCV RNA, strain 1 (wild-type, black, V1)",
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
      analyte = "plasma HCV RNA, strain 3 (Y56H+D168V, blue, V3)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    virus_s4 = list(
      analyte = "plasma HCV RNA, strain 4 (D168E/A/Y / D168E+F169L, green, V4)",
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
    disease_state = "Chronic hepatitis C virus (HCV) genotype 1a infection (Subject 4 of 5 grazoprevir-treated participants in MK-5172-004, NCT00998985; baseline viral load 9,287,191 IU/mL)",
    dose_range = "Grazoprevir (MK-5172) 800 mg orally once daily for 7 days, followed for 8 weeks post-treatment (days 0, 1, 14, 34, and 60 sequenced)",
    regions = "Not specified (multi-institutional Merck Sharp & Dohme study)",
    notes = paste(
      "Individual-subject deterministic least-squares (Nelder-Mead SSR) fit to longitudinal plasma",
      "HCV RNA and single-genome sequencing (43-144 sequences at days 0, 1, 14, 34, and 60; Table S1).",
      "Subject 4 demographic covariates are not reported in Ke 2018."
    )
  )

  ini({
    # ---- Fixed host, viral-kinetic, and drug-washout constants (SI Table S9) ----
    kgrow_target <- fixed(2.0); label("Target hepatocyte logistic proliferation rate constant, from Rong 2010 (1/day)") # Table S9: rho_T = 2.0 day^-1 (Ref. 8)
    tmax_hep <- fixed(1.3e7); label("Hepatocyte carrying capacity, from Rong 2010 (cells/mL)") # Table S9: Tmax = 1.3e+7 (Ref. 8)
    n_nontarget <- fixed(6.5e6); label("Concentration of non-target liver cells, from Rong 2010 (cells/mL)") # Table S9: N = 6.5e+6 cells ml^-1 (Ref. 8)
    d_target <- fixed(0.01); label("Death rate constant of uninfected target hepatocytes, from Rong 2010 (1/day)") # Table S9: d = 0.01 day^-1 (Ref. 8)
    kinfect <- fixed(8.88e-8); label("HCV infectivity rate constant, from Rong 2010 (mL/(virions*day))") # Table S9: beta = 8.88e-8 mL day^-1 (Ref. 8)
    kdeath_infected <- fixed(0.14); label("Death rate constant of infected hepatocytes, from Neumann 1998 (1/day)") # Table S9: delta = 0.14 day^-1 (Ref. 7); Table S6 Full Model N/A (=0.14)
    w_drug <- fixed(0.49); label("Grazoprevir exponential elimination rate constant post-treatment, from Brainard 2010 (1/day)") # Table S9: w = 0.49 day^-1 (Ref. 10)
    t_stop_grazoprevir <- fixed(7); label("Duration of once-daily grazoprevir monotherapy (day)") # Methods Eqs. 4 & 8: max(t - 7, 0)
    fitness_s1 <- fixed(1); label("Relative replication fitness of baseline wild-type strain 1 (unitless)") # Methods: r1 = 1
    drug_on <- fixed(1); label("Treatment switch; 1 = 7-day grazoprevir regimen, 0 = untreated steady state (unitless)") # Simulation switch

    # ---- In vitro fold-resistance ratio relative to wild-type (SI Table S2) ----
    ec50_ratio_s2 <- fixed(108 / 0.35); label("In vitro EC50 fold-resistance of strain 2 A156T/V vs wild-type, from Romano 2012 and Summa 2012 (unitless)") # Table S2: 108 nM / 0.35 nM

    # ---- Fitted Subject 4 Full Model parameters (SI Table S6, Full Model column) ----
    lprod_virus <- log(50.5); label("Wild-type viral production rate per infected cell (1/day)") # Table S6 Full Model: p = 50.5 (41.1, 50.5) day^-1
    lkel_virus <- log(13.89); label("Free-virus plasma clearance rate constant (1/day)") # Table S6 Full Model: c = 13.89 (11.67, 14.1) day^-1
    lkcure <- log(0.28); label("Rate constant for grazoprevir-induced cure of infected cells (1/day)") # Table S6 Full Model: kcure = 0.28 (0.25, 0.29) day^-1
    lksuper <- log(2.25); label("Efficiency constant for superinfection intracellular competition (unitless)") # Table S6 Full Model: ksuper = 2.25 (2.01, 2.31)

    log10_i0_s2 <- -5.14; label("Pre-treatment log10 ratio of strain 2 A156T/V to strain 1 infected cells (unitless)") # Table S6 Full Model: Log10(I0,2/I0,1) = -5.14 (-5.5, -4.7)
    log10_i0_s3 <- -6.79; label("Pre-treatment log10 ratio of strain 3 Y56H+D168V to strain 1 infected cells (unitless)") # Table S6 Full Model: Log10(I0,3/I0,1) = -6.79 (-7.5, -6.2)
    log10_i0_s4 <- -7.96; label("Pre-treatment log10 ratio of strain 4 D168E/A/Y to strain 1 infected cells (unitless)") # Table S6 Full Model: Log10(I0,4/I0,1) = -7.96 (-9.2, -6.7)

    lfitness_s2 <- log(0.74); label("Relative replication fitness of strain 2 A156T/V (unitless)") # Table S6 Full Model: r2 (red) = 0.74 (0.68, 0.76)
    lfitness_s3 <- log(0.80); label("Relative replication fitness of strain 3 Y56H+D168V (unitless)") # Table S6 Full Model: r3 (blue) = 0.80 (0.78, 0.81)
    lfitness_s4 <- log(0.92); label("Relative replication fitness of strain 4 D168E/A/Y (unitless)") # Table S6 Full Model: r4 (green) = 0.92 (0.87, 0.95)

    log10_ratio_conc_ec50_s1 <- 3.12; label("On-treatment log10 drug-to-EC50 ratio for strain 1 wild-type (unitless)") # Table S6 Full Model: Log10(1-e1) = 3.12 (3.0, 3.18)
    log10_ratio_conc_ec50_s3 <- 0.84; label("On-treatment log10 drug-to-EC50 ratio for strain 3 Y56H+D168V (unitless)") # Table S6 Full Model: Log10(1-e3) = 0.84 (0.75, 0.89)
    log10_ratio_conc_ec50_s4 <- 0.94; label("On-treatment log10 drug-to-EC50 ratio for strain 4 D168E/A/Y (unitless)") # Table S6 Full Model: Log10(1-e4) = 0.94 (0.83, 0.98)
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
    phi_s2 <- phi_s1 / ec50_ratio_s2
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
