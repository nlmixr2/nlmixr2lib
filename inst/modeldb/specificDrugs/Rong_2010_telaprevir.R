Rong_2010_telaprevir <- function() {
  description <- paste(
    "QSP. Two-strain hepatitis C viral dynamics model of telaprevir monotherapy",
    "in adults with genotype-1a chronic hepatitis C (Rong 2010, Eq. 1). Five",
    "states: uninfected target hepatocytes (`target`), cells infected with",
    "drug-sensitive (wild-type) virus (`infected`) or drug-resistant virus",
    "(`infected_resistant`), and free drug-sensitive (`virus`) and",
    "drug-resistant (`virus_resistant`) virions. Target cells proliferate",
    "logistically toward a liver carrying capacity Tmax that also counts a",
    "constant pool N of non-target hepatocytes; wild-type replication mutates to",
    "the resistant strain with probability mu; the resistant strain has relative",
    "fitness r = pr/ps. Telaprevir acts as a constant fractional block of virion",
    "production, eps_s on the wild-type and eps_r on the resistant strain, from",
    "time 0. Every state starts at the untreated coexistence steady state",
    "(supplement). Typical values are the four-patient means of the individual",
    "Berkeley Madonna fits (Table 2); there is no population variability and no",
    "residual-error model in the source."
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
    n_subjects = 4L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Chronic hepatitis C, genotype 1a, with viral breakthrough during 14 days of telaprevir monotherapy (patients 1002, 1018, 3006, 3017).",
    dose_range = "Telaprevir monotherapy for 14 days (regimen of the source trial, Kieffer 2007 / Forestier 2007; drug effect modelled as a constant efficacy, not a concentration).",
    regions = NA_character_,
    notes = "Individual fits of drug-sensitive and drug-resistant viral loads (population sequencing, Figure S1) from the telaprevir-alone arm of a phase 1b trial (Kieffer 2007; Forestier 2007). The typical values are the arithmetic means of the four individual estimates in Table 2; the per-patient values are reproduced in the vignette."
  )

  ini({
    lkgrow_target <- log(2.00)
    label("Maximum proliferation rate of target hepatocytes rhoT (1/day)") # Table 2, Average row: rhoT = 2.00 +/- 0.59 /day
    lkdeath_infected <- log(0.44)
    label("Loss rate of productively infected cells delta (1/day)") # Table 2, Average row: delta = 0.44 +/- 0.09 /day
    lf_virus_resistant <- log(6.14e-6)
    label("Probability that wild-type replication yields drug-resistant virus mu (fraction)") # Table 2, Average row: mu = 6.14 +/- 5.46 (x 1e-6)
    efficacy_sensitive <- 0.99860
    label("Telaprevir efficacy in blocking production of drug-sensitive virus eps_s (fraction)") # Table 2, Average row: eps_s = 0.99860 +/- 0.00210
    efficacy_resistant <- 0.011
    label("Telaprevir efficacy in blocking production of drug-resistant virus eps_r (fraction)") # Table 2, Average row: eps_r = 0.011 +/- 0.017
    lbetainf <- log(8.88e-8)
    label("Infection rate constant of target cells by free virus beta (mL/virion/day)") # Table 2, Average row: beta = 8.88 +/- 8.29 (x 1e-8 mL/day/virion)
    lprod_virus <- log(47.05)
    label("Production rate of drug-sensitive virions per infected cell ps (virions/cell/day)") # Table 2, Average row: ps = 47.05 +/- 58.81 virions/cell/day
    r_fit <- 0.83
    label("Relative fitness of resistant to sensitive virus r = pr/ps (unitless)") # Table 2, Average row: r = 0.83 +/- 0.11

    lkel_virus <- fixed(log(6.28))
    label("Virion clearance rate constant c (1/day)") # Methods, Data fitting: 'used the estimate c = 6.28 day-1 for all patients'
    lkdeath_target <- fixed(log(0.01))
    label("Death rate of uninfected target hepatocytes d (1/day)") # Methods, Data fitting: 'we chose d to 0.01 day-1'
    ltsmax_hepatocyte <- fixed(log(1.3e7))
    label("Hepatocyte carrying capacity of the liver Tmax (cells/mL)") # Methods, Data fitting: 'Tmax = 2x10^11/15000 = 1.3x10^7 cells/mL'
    n_nontarget <- fixed(6.5e6)
    label("Constant pool of hepatocytes that are not HCV targets N (cells/mL)") # Methods, Data fitting: 'We fixed N = 6.5x10^6 cells/mL'
    s_target <- fixed(0)
    label("Recruitment rate of target hepatocytes s (cells/mL/day)") # Methods, Data fitting: 'we set s = 0'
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

    # Eq. (1); the drug effect is constant from time 0 (telaprevir start)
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
