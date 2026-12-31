Rong_2010_telaprevir_peginterferon <- function() {
  description <- paste(
    "QSP. Two-strain hepatitis C viral dynamics model of combination",
    "telaprevir plus peginterferon-alpha-2a therapy in adults with chronic",
    "hepatitis C (Rong 2010, Eq. S1). Same five-state structure as the",
    "telaprevir-monotherapy model `Rong_2010_telaprevir`: uninfected target",
    "hepatocytes (`target`), cells infected with drug-sensitive (`infected`) or",
    "drug-resistant (`infected_resistant`) virus, and free drug-sensitive",
    "(`virus`) and drug-resistant (`virus_resistant`) virions. Interferon lowers",
    "virion production by a factor (1 - eps_IFN) on top of the telaprevir block,",
    "so the per-strain efficacies here are the combined totals",
    "eps_total = 1 - (1 - eps_drug)(1 - eps_IFN) and the equations are otherwise",
    "identical to Eq. (1). Typical values are the eight-patient means of the",
    "individual Berkeley Madonna fits (Table 3); mu, r, c, d, Tmax, N and s are",
    "fixed to the monotherapy-fit values (Methods). There is no population",
    "variability and no residual-error model in the source. The headline result",
    "is that the resistant-strain efficacy rises from 0.011 under telaprevir",
    "alone to 0.82 under combination therapy: interferon suppresses the",
    "telaprevir-resistant variants."
  )
  reference <- paste(
    "Rong L, Dahari H, Ribeiro RM, Perelson AS. Rapid emergence of protease",
    "inhibitor resistance in hepatitis C virus. Sci Transl Med.",
    "2010;2(30):30ra32. doi:10.1126/scitranslmed.3000544"
  )
  vignette <- "Rong_2010_telaprevir"
  paper_specific_parameters <- c("lbetainf", "r_fit", "s_target", "lf_virus_resistant")
  units <- list(
    time = "day",
    dosing = "not applicable",
    concentration = "virions/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    target = list(
      analyte = "uninfected target hepatocytes",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "hepatocytes infected with drug-sensitive (wild-type) HCV",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected_resistant = list(
      analyte = "hepatocytes infected with telaprevir-resistant HCV",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "drug-sensitive (wild-type) HCV RNA",
      units = "virions/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    virus_resistant = list(
      analyte = "telaprevir-resistant HCV RNA (all single and double mutants lumped)",
      units = "virions/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Chronic hepatitis C with continued antiviral response during 14 days of combination telaprevir plus peginterferon-alpha-2a (patients 1001, 1005, 3007, 3009, 3011, 3013, 3016, 3019).",
    dose_range = "Telaprevir plus peginterferon-alpha-2a for 14 days (regimen of the source trial, Kieffer 2007 / Forestier 2007; both drug effects modelled jointly as a constant combined efficacy, not concentrations).",
    regions = NA_character_,
    notes = "Individual fits of drug-sensitive and drug-resistant viral loads (Figure S2) from the combination arm of a phase 1b trial (Kieffer 2007; Forestier 2007). The typical values are the arithmetic means of the eight individual estimates in Table 3; the per-patient values are reproduced in the vignette. In refs S6/S7 day 1 denoted start of PEG-IFN and day 2 start of telaprevir; here day 0 is treatment initiation."
  )

  ini({
    lkgrow_target <- log(1.25)
    label("Maximum proliferation rate of target hepatocytes rhoT (1/day)") # Table 3, Average row: rhoT = 1.25 +/- 0.60 /day
    lkdeath_infected <- log(0.46)
    label("Loss rate of productively infected cells delta (1/day)") # Table 3, Average row: delta = 0.46 +/- 0.23 /day
    efficacy_sensitive <- 0.99930
    label("Combined telaprevir + interferon efficacy against drug-sensitive virus eps_total_s (fraction)") # Table 3, Average row: eps_total_s = 0.99930 +/- 0.00067
    efficacy_resistant <- 0.82
    label("Combined telaprevir + interferon efficacy against drug-resistant virus eps_total_r (fraction)") # Table 3, Average row: eps_total_r = 0.82 +/- 0.11
    lbetainf <- log(5.49e-8)
    label("Infection rate constant of target cells by free virus beta (mL/virion/day)") # Table 3, Average row: beta = 5.49 +/- 4.26 (x 1e-8 mL/day/virion)
    lprod_virus <- log(45.17)
    label("Production rate of drug-sensitive virions per infected cell ps (virions/cell/day)") # Table 3, Average row: ps = 45.17 +/- 42.79 virions/cell/day

    lf_virus_resistant <- fixed(log(6.14e-6))
    label("Probability that wild-type replication yields drug-resistant virus mu (fraction)") # Methods, Data fitting (combination): 'mu = 6.14x10^-6' fixed from the Table 2 monotherapy fits
    r_fit <- fixed(0.83)
    label("Relative fitness of resistant to sensitive virus r = pr/ps (unitless)") # Methods, Data fitting (combination): 'r = 0.83' fixed from the Table 2 monotherapy fits
    lkel_virus <- fixed(log(6.28))
    label("Virion clearance rate constant c (1/day)") # Methods, Data fitting (combination): 'c = 6.28 day-1'
    lkdeath_target <- fixed(log(0.01))
    label("Death rate of uninfected target hepatocytes d (1/day)") # Methods, Data fitting (combination): 'd = 0.01 day-1'
    ltsmax_hepatocyte <- fixed(log(1.3e7))
    label("Hepatocyte carrying capacity of the liver Tmax (cells/mL)") # Methods, Data fitting (combination): 'Tmax = 1.3x10^7 cells/mL'
    n_nontarget <- fixed(6.5e6)
    label("Constant pool of hepatocytes that are not HCV targets N (cells/mL)") # Methods, Data fitting (combination): 'N = 6.5x10^6 cells/mL'
    s_target <- fixed(0)
    label("Recruitment rate of target hepatocytes s (cells/mL/day)") # Methods, Data fitting (combination): 's = 0'
  })

  model({
    kgrow_target <- exp(lkgrow_target)
    kdeath_infected <- exp(lkdeath_infected)
    f_virus_resistant <- exp(lf_virus_resistant)
    betainf <- exp(lbetainf)
    ps <- exp(lprod_virus)
    pr <- r_fit * ps
    kel_virus <- exp(lkel_virus)
    kdeath_target <- exp(lkdeath_target)
    tsmax_hepatocyte <- exp(ltsmax_hepatocyte)

    # Untreated coexistence steady state (supplement, 'Steady states of Eq. (1)')
    t_ss <- kel_virus * kdeath_infected / ((1 - f_virus_resistant) * betainf * ps)
    vs_ss <- (s_target + kgrow_target * t_ss * (1 - (t_ss + n_nontarget) / tsmax_hepatocyte) - kdeath_target * t_ss) /
      (betainf * t_ss * (1 - r_fit) / (1 - f_virus_resistant - r_fit) * (1 + kgrow_target * t_ss / (kdeath_infected * tsmax_hepatocyte)))
    vr_ss <- f_virus_resistant / (1 - f_virus_resistant - r_fit) * vs_ss
    target(0) <- t_ss
    infected(0) <- betainf / kdeath_infected * vs_ss * t_ss
    infected_resistant(0) <- betainf / kdeath_infected * vr_ss * t_ss
    virus(0) <- vs_ss
    virus_resistant(0) <- vr_ss

    # Eq. (S1); interferon is folded into the constant total efficacies, so the
    # equations are identical to Eq. (1) with eps_s, eps_r read as totals.
    hep_total <- target + infected + infected_resistant + n_nontarget
    d/dt(target) <- s_target + kgrow_target * target * (1 - hep_total / tsmax_hepatocyte) - kdeath_target * target -
      betainf * virus * target - betainf * virus_resistant * target
    d/dt(infected) <- betainf * virus * target - kdeath_infected * infected
    d/dt(infected_resistant) <- betainf * virus_resistant * target - kdeath_infected * infected_resistant
    d/dt(virus) <- (1 - f_virus_resistant) * (1 - efficacy_sensitive) * ps * infected - kel_virus * virus
    d/dt(virus_resistant) <- f_virus_resistant * (1 - efficacy_sensitive) * ps * infected + (1 - efficacy_resistant) * pr * infected_resistant -
      kel_virus * virus_resistant

    viral_load <- virus + virus_resistant
    log10_viral_load <- log10(viral_load)
    frac_resistant <- virus_resistant / viral_load
  })
}
