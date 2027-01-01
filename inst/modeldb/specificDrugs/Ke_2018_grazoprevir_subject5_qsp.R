Ke_2018_grazoprevir_subject5_qsp <- function() {
  description <- paste(
    "QSP. Deterministic two-strain within-host hepatitis C virus (HCV) viral-dynamics",
    "model with grazoprevir (MK-5172)-induced cure and superinfection-driven intracellular",
    "competition, fitted to Subject 5 (HCV genotype 1a; grazoprevir 800 mg once daily for",
    "7 days; Merck protocol MK-5172-004, NCT00998985) in Ke et al. (2018) ('full' model,",
    "Equations 5-9, Figure 2E, Supplementary Table S7, 5 ODEs: target hepatocytes plus two",
    "viral strains: wild-type and D168E). No dosing events: drug concentration is held",
    "constant during days 0-7 and decays exponentially at rate w = 0.49 /day after day 7",
    "(set drug_on = 0 for untreated pre-treatment equilibrium; set ksuper = 0 for the 'cure'",
    "sub-model, which had a slightly lower single-subject AICc of -86.5 vs -83.6 in Table 1",
    "with nearly identical trajectories). No between-subject variability and no residual",
    "error. Companion files: Ke_2018_grazoprevir_subject1_qsp through subject4."
  )
  reference <- paste(
    "Ke R, Li H, Wang S, Ding W, Ribeiro RM, Giorgi EE, Bhattacharya T, Barnard RJO,",
    "Hahn BH, Shaw GM, Perelson AS. Superinfection and cure of infected cells as",
    "mechanisms for hepatitis C virus adaptation and persistence. Proc Natl Acad Sci U S A.",
    "2018;115(30):E7139-E7148. doi:10.1073/pnas.1805267115. PMID 29987026. PMCID PMC6065014.",
    "Structural model: Methods (Equations 5-9). Subject 5 best-fit parameters: SI Appendix",
    "Table S7 (Full Model column), Table S2 (in vitro EC50 values), and Table S9."
  )
  vignette <- "Ke_2018_grazoprevir_qsp"

  paper_specific_compartments <- c(
    "infected_s1",
    "infected_s2",
    "virus_s1",
    "virus_s2"
  )

  paper_specific_parameters <- c(
    "d_target",
    "drug_on",
    "lkcure",
    "lksuper",
    "log10_i0_s2",
    "log10_ratio_conc_ec50_s1",
    "lfitness_s2",
    "fitness_s1",
    "t_stop_grazoprevir",
    "tmax_hep",
    "w_drug"
  )
  units <- list(
    time = "day",
    dosing = "no dosing events (exposure enters via constant D/EC50 on days 0-7 followed by exponential washout at rate w = 0.49 /day; Subject 5 received grazoprevir 800 mg orally once daily for 7 days)",
    concentration = "cells/mL for target and infected_s1..s2; copies/mL for virus_s1..s2 and virus_total"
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
      analyte = "hepatocytes infected with HCV strain 2 (D168E, green, I2)",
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
      analyte = "plasma HCV RNA, strain 2 (D168E, green, V2)",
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
    disease_state = "Chronic hepatitis C virus (HCV) genotype 1a infection (Subject 5 of 5 grazoprevir-treated participants in MK-5172-004, NCT00998985)",
    dose_range = "Grazoprevir (MK-5172) 800 mg orally once daily for 7 days, followed for 8 weeks post-treatment (days 0, 34, and 62 sequenced)",
    regions = "Not specified (multi-institutional Merck Sharp & Dohme study)",
    notes = paste(
      "Individual-subject deterministic least-squares (Nelder-Mead SSR) fit to longitudinal plasma",
      "HCV RNA and single-genome sequencing (99-117 sequences at days 0, 34 [two samplings], and 62;",
      "Table S1). Subject 5 demographic covariates are not reported in Ke 2018."
    )
  )

  ini({
    # ---- Fixed host, viral-kinetic, and drug-washout constants (SI Table S9) ----
    kgrow_target <- fixed(2.0); label("Target hepatocyte logistic proliferation rate constant, from Rong 2010 (1/day)") # Table S9: rho_T = 2.0 day^-1 (Ref. 8)
    tmax_hep <- fixed(1.3e7); label("Hepatocyte carrying capacity, from Rong 2010 (cells/mL)") # Table S9: Tmax = 1.3e+7 (Ref. 8)
    n_nontarget <- fixed(6.5e6); label("Concentration of non-target liver cells, from Rong 2010 (cells/mL)") # Table S9: N = 6.5e+6 cells ml^-1 (Ref. 8)
    d_target <- fixed(0.01); label("Death rate constant of uninfected target hepatocytes, from Rong 2010 (1/day)") # Table S9: d = 0.01 day^-1 (Ref. 8)
    kinfect <- fixed(8.88e-8); label("HCV infectivity rate constant, from Rong 2010 (mL/(virions*day))") # Table S9: beta = 8.88e-8 mL day^-1 (Ref. 8)
    kdeath_infected <- fixed(0.14); label("Death rate constant of infected hepatocytes, from Neumann 1998 (1/day)") # Table S9: delta = 0.14 day^-1 (Ref. 7); Table S7 Full Model N/A (=0.14)
    w_drug <- fixed(0.49); label("Grazoprevir exponential elimination rate constant post-treatment, from Brainard 2010 (1/day)") # Table S9: w = 0.49 day^-1 (Ref. 10)
    t_stop_grazoprevir <- fixed(7); label("Duration of once-daily grazoprevir monotherapy (day)") # Methods Eqs. 4 & 8: max(t - 7, 0)
    fitness_s1 <- fixed(1); label("Relative replication fitness of baseline wild-type strain 1 (unitless)") # Methods: r1 = 1
    drug_on <- fixed(1); label("Treatment switch; 1 = 7-day grazoprevir regimen, 0 = untreated steady state (unitless)") # Simulation switch

    # ---- In vitro fold-resistance ratio relative to wild-type (SI Table S2) ----
    ec50_ratio_s2 <- fixed(1.6 / 0.35); label("In vitro EC50 fold-resistance of strain 2 D168E vs wild-type, from Romano 2012 and Summa 2012 (unitless)") # Table S2: 1.6 nM / 0.35 nM

    # ---- Fitted Subject 5 Full Model parameters (SI Table S7, Full Model column) ----
    lprod_virus <- log(20.8); label("Wild-type viral production rate per infected cell (1/day)") # Table S7 Full Model: p = 20.8 day^-1
    lkel_virus <- log(11.59); label("Free-virus plasma clearance rate constant (1/day)") # Table S7 Full Model: c = 11.59 day^-1
    lkcure <- log(0.14); label("Rate constant for grazoprevir-induced cure of infected cells (1/day)") # Table S7 Full Model: kcure = 0.14 day^-1
    lksuper <- log(4.80); label("Efficiency constant for superinfection intracellular competition (unitless)") # Table S7 Full Model: ksuper = 4.80

    log10_i0_s2 <- -2.95; label("Pre-treatment log10 ratio of strain 2 D168E to strain 1 infected cells (unitless)") # Table S7 Full Model: Log10(I0,2/I0,1) = -2.95
    lfitness_s2 <- log(0.99); label("Relative replication fitness of strain 2 D168E (unitless)") # Table S7 Full Model: r2 (green) = 0.99
    log10_ratio_conc_ec50_s1 <- 3.49; label("On-treatment log10 drug-to-EC50 ratio for strain 1 wild-type (unitless)") # Table S7 Full Model: Log10(1-e1) = 3.49
  })

  model({
    # 1. Back-transformed kinetic and strain parameters
    prod_virus <- exp(lprod_virus)
    kel_virus <- exp(lkel_virus)
    kcure <- exp(lkcure)
    ksuper <- exp(lksuper)
    fitness_s2 <- exp(lfitness_s2)

    phi_s1 <- 10^log10_ratio_conc_ec50_s1
    phi_s2 <- phi_s1 / ec50_ratio_s2

    # 2. Pre-treatment chronic steady-state initial conditions
    t0_ss <- kdeath_infected * kel_virus / (kinfect * prod_virus)
    i0_s1 <- (kgrow_target * t0_ss * (1 - (t0_ss + n_nontarget) / tmax_hep) - d_target * t0_ss) /
      (kdeath_infected + kgrow_target * t0_ss / tmax_hep)
    i0_s2 <- i0_s1 * 10^log10_i0_s2

    v0_s1 <- fitness_s1 * prod_virus / kel_virus * i0_s1
    v0_s2 <- fitness_s2 * prod_virus / kel_virus * i0_s2
    v0_total <- v0_s1 + v0_s2

    target(0) <- t0_ss
    infected_s1(0) <- i0_s1
    infected_s2(0) <- i0_s2
    virus_s1(0) <- v0_s1
    virus_s2(0) <- v0_s2

    # 3. Time-varying grazoprevir efficacy and cure rates (Methods Eq. 8)
    decay <- drug_on * exp(-w_drug * max(t - t_stop_grazoprevir, 0))
    u_s1 <- phi_s1 * decay
    u_s2 <- phi_s2 * decay

    eps_s1 <- u_s1 / (1 + u_s1)
    eps_s2 <- u_s2 / (1 + u_s2)

    cure_s1 <- kcure * log10(1 + u_s1)
    cure_s2 <- kcure * log10(1 + u_s2)

    # 4. Pairwise superinfection flux M_12 (Methods Eq. 9)
    er1 <- (1 - eps_s1) * fitness_s1
    er2 <- (1 - eps_s2) * fitness_s2
    d12 <- er1 - er2
    m12 <- kinfect * (max(d12, 0) * infected_s2 * virus_s1 - max(-d12, 0) * infected_s1 * virus_s2)

    # 5. ODE system (Methods Eqs. 5-7)
    infected_total <- infected_s1 + infected_s2
    virus_total <- virus_s1 + virus_s2

    d/dt(target) <- kgrow_target * target * (1 - (target + infected_total + n_nontarget) / tmax_hep) -
      d_target * target - kinfect * target * virus_total +
      cure_s1 * infected_s1 + cure_s2 * infected_s2

    d/dt(infected_s1) <- kinfect * target * virus_s1 - kdeath_infected * infected_s1 +
      ksuper * m12 - cure_s1 * infected_s1
    d/dt(infected_s2) <- kinfect * target * virus_s2 - kdeath_infected * infected_s2 -
      ksuper * m12 - cure_s2 * infected_s2

    d/dt(virus_s1) <- er1 * prod_virus * infected_s1 - kel_virus * virus_s1
    d/dt(virus_s2) <- er2 * prod_virus * infected_s2 - kel_virus * virus_s2

    # 6. Derived outputs
    log10_viral_load <- log10(max(virus_total, 1e-30))
    rel_log10_viral_load <- log10(max(virus_total, 1e-30) / v0_total)
    freq_s1 <- virus_s1 / virus_total
    freq_s2 <- virus_s2 / virus_total
  })
}
