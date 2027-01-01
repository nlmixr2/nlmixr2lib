Igler_2021_antimicrobialPeptide_resistance_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic pharmacokinetic/pharmacodynamic model of single- and multi-step",
    "chromosomal bacterial resistance evolution under bactericidal antimicrobial peptide",
    "(AMP) treatment. Drug concentration in the target compartment (expressed in fold-MIC,",
    "xMIC) decays first-order (k = 0.1 /h for repeated Peak PK; setting lkel = -100 disables",
    "decay for Ramp infusion or Constant exposure PK). Six sequential bacterial",
    "subpopulations (bact_m0 wildtype through bact_m5 carrying five chromosomal resistance",
    "mutations) grow logistically toward carrying capacity K = 1e9 CFU from an initial",
    "susceptible inoculum of 1e6 CFU, acquire single-step mutations during replication at",
    "probability u = 1e-6 per cell division, incur multiplicative growth cost (1 - c)^i,",
    "and experience intrinsic death (gamma = 0.01 /h) plus Hill-type antimicrobial killing",
    "gamma_i(a) with MIC_i = MIC * i * b (for i >= 1), steep Hill coefficient kappa = 5, and",
    "minimum net growth rate psi_min = -50 /h. Default mutational benefit b = 4.5 xMIC is the",
    "empirical AMP class mean from Table 1, with correlated fitness cost c = 0.0087 * ln(b) + 0.0565.",
    "Deterministic ODE form of the Materials and Methods equations (simulated stochastically",
    "via Gillespie tau-leaping in the source paper to evaluate extinction probabilities); no",
    "between-subject variability or residual error. Companion conventional-antibiotic model:",
    "modellib('Igler_2021_antibiotic_resistance_qsp').",
    sep = " "
  )
  reference <- paste(
    "Igler C, Rolff J, Regoes R. (2021). Multi-step vs. single-step resistance evolution",
    "under different drugs, pharmacokinetics, and treatment regimens.",
    "eLife 10:e64116. doi:10.7554/eLife.64116.",
    "Deterministic population and PD equations: Materials and methods (pp. 15-17).",
    "Antimicrobial peptide (AMP) class parameter values: Materials and methods (p. 17),",
    "Table 1 (pp. 4-5), Supplementary file 1 (elife-64116-supp1-v2.docx), and",
    "Source code 1 (multistep.resistance R package, multistep.evolution.R and run.diff.pars.R).",
    "Core AMP PD/mutation constants originate from Yu et al. (2018) Proc Biol Sci 285:20172687.",
    sep = " "
  )
  vignette <- "Igler_2021_antimicrobial_resistance_qsp"

  units <- list(
    time = "h",
    dosing = "xMIC",
    concentration = "xMIC",
    bacteria = "CFU"
  )
  dosing <- "central"

  # Six sequential bacterial resistance states (M0 wildtype through M5 with 5
  # mutations, matching the n.subpops = 5 default of Source code 1 run.diff.pars.Rd)
  # follow the registry-wide "^bact_" paper-specific compartment family.
  paper_specific_compartment_pattern <- "^bact_"

  paper_specific_parameters <- c(
    "benefit_mut",
    "cost_int",
    "cost_slope",
    "lbact0",
    "u_mut"
  )

  compartmentData <- list(
    central = list(
      analyte = "antimicrobial peptide (bactericidal AMP class)",
      units = "xMIC",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_m0 = list(
      analyte = "susceptible wildtype bacteria (0 resistance mutations, M0)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_m1 = list(
      analyte = "mutant bacteria carrying 1 chromosomal resistance mutation (M1)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_m2 = list(
      analyte = "mutant bacteria carrying 2 chromosomal resistance mutations (M2)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_m3 = list(
      analyte = "mutant bacteria carrying 3 chromosomal resistance mutations (M3)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_m4 = list(
      analyte = "mutant bacteria carrying 4 chromosomal resistance mutations (M4)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_m5 = list(
      analyte = "mutant bacteria carrying 5 chromosomal resistance mutations (M5)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in silico (generic bacterial pathogen under bactericidal antimicrobial peptide treatment)",
    n_subjects = NA_integer_,
    n_studies = 6L,
    disease_state = "Generic clonal bacterial infection (initial susceptible population 1e6 CFU, carrying capacity 1e9 CFU)",
    dose_range = "0.5 to 100 xMIC (peak q24h, ramp over 48 h, or constant exposure over 200 h)",
    empirical_sources = paste(
      "Table 1 synthesizes mutational benefit and fitness cost estimates from six experimental",
      "evolution studies (Spohn et al. 2019, Melnyk et al. 2015, Chevereau et al. 2015,",
      "Lofton et al. 2013, Kubicek-Sutherland et al. 2017, Makarova et al. 2018) across",
      "E. coli, S. aureus, S. typhimurium, and pathogenic bacteria from Melnyk et al. 2015.",
      sep = " "
    ),
    notes = paste(
      "Theoretical evolutionary PK/PD simulation model; no individual patient data were fitted",
      "and no between-subject variability or residual error is defined. Default parameters",
      "represent the bactericidal antimicrobial peptide (AMP) class (u = 1e-6 /division,",
      "kappa = 5, psi_min = -50 /h; Supplementary file 1 and multistep.evolution.R) with",
      "mutational benefit set to the Table 1 AMP class mean (4.5 xMIC/mutation). Sweep",
      "benefit_mut over 2-100 xMIC to compare single-step vs multi-step regimes.",
      sep = " "
    )
  )

  ini({
    # ---- Drug pharmacokinetics (target-compartment concentration in xMIC) ----
    lkel <- fixed(log(0.1))
    label("First-order antimicrobial concentration decay rate constant, k (1/h)") # Supp file 1: k = 0.1 h-1; extract.vars.R: decay = 0.1

    # ---- Bacterial population growth and mutation kinetics -------------------
    lkgrow <- fixed(log(1))
    label("Wildtype bacterial replication rate constant, r (1/h)") # Methods p. 15, Supp file 1, multistep.evolution.R: r = 1 h-1
    lkdeath <- fixed(log(0.01))
    label("Intrinsic natural bacterial death rate constant, gamma (1/h)") # Supp file 1, multistep.evolution.R: gamma = 0.01 h-1
    lbmax <- fixed(log(1e9))
    label("Bacterial population carrying capacity, K (CFU)") # Supp file 1, multistep.evolution.R: K = 10^9 CFU
    lbact0 <- fixed(log(1e6))
    label("Initial susceptible wildtype bacterial population, M0(0) (CFU)") # multistep.evolution.R line 84: R.init[1] = 10^6
    u_mut <- fixed(1e-6)
    label("Chromosomal resistance mutation probability per cell division for AMP class, u (unitless)") # Methods p. 17, Supp file 1, multistep.evolution.R: u = 10^-6

    # ---- Pharmacodynamic killing curve (Regoes 2004 / Yu 2018) ---------------
    mic <- fixed(1)
    label("Wildtype minimum inhibitory concentration, MIC; normalised to fold-MIC (unitless)") # Methods p. 15, multistep.evolution.R: MIC = 1
    hill <- fixed(5)
    label("Hill steepness coefficient of the PD dose-response curve for AMP class, kappa (unitless)") # Methods p. 17, Supp file 1, multistep.evolution.R: kappa = 5
    kgrow_net_min <- fixed(-50)
    label("Minimum net bacterial growth rate (maximum bactericidal killing) for AMP class, psi_min (1/h)") # Methods p. 17, Supp file 1, multistep.evolution.R: phimin = -50 h-1

    # ---- Mutational benefit and correlated fitness cost ----------------------
    benefit_mut <- fixed(4.5)
    label("Fold-MIC resistance benefit per mutation, b; Table 1 AMP class mean in xMIC (unitless)") # Table 1 p. 5: AMP mean 4.5 (+/-5.3) xMIC/mutation; Supp file 1 range 2-100 xMIC
    cost_slope <- fixed(0.0087)
    label("Linear regression slope of mutational fitness cost on ln(benefit) (unitless)") # Methods p. 16: slope = 0.0087; run.diff.pars.R line 6: log(benefit)*0.0087 + 0.0565
    cost_int <- fixed(0.0565)
    label("Linear regression intercept of mutational fitness cost on ln(benefit) (unitless)") # run.diff.pars.R line 6: cost = log(benefit)*0.0087 + 0.0565
  })

  model({
    # 1. Back-transformed and derived parameters
    kel <- exp(lkel)
    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    bmax <- exp(lbmax)
    bact0 <- exp(lbact0)

    # Correlated fitness cost per mutation (run.diff.pars.R line 6)
    cost_mut <- cost_slope * log(benefit_mut) + cost_int
    fit1 <- 1 - cost_mut
    fit2 <- fit1 * fit1
    fit3 <- fit2 * fit1
    fit4 <- fit3 * fit1
    fit5 <- fit4 * fit1

    # Maximal net growth rate per subpopulation in absence of drug:
    # psi_max,i = r * (1 - c)^i - gamma (Methods p. 16; multistep.evolution.R line 76)
    psi_max0 <- kgrow - kdeath
    psi_max1 <- kgrow * fit1 - kdeath
    psi_max2 <- kgrow * fit2 - kdeath
    psi_max3 <- kgrow * fit3 - kdeath
    psi_max4 <- kgrow * fit4 - kdeath
    psi_max5 <- kgrow * fit5 - kdeath

    # 2. Drug concentration in target compartment (xMIC)
    # Guard against tiny negative ODE excursions before fractional Hill power.
    d/dt(central) <- -kel * central
    Cc <- central
    Cc_pos <- max(central, 0)

    # 3. Drug-induced killing rates gamma_i(a) (Methods p. 16; multistep.evolution.R lines 77-78)
    # Effective MIC_i = MIC * b_i with b_0 = 1 and b_i = i * benefit_mut for i >= 1.
    ratio0 <- (Cc_pos / mic)^hill
    ratio1 <- (Cc_pos / (mic * benefit_mut))^hill
    ratio2 <- (Cc_pos / (mic * 2 * benefit_mut))^hill
    ratio3 <- (Cc_pos / (mic * 3 * benefit_mut))^hill
    ratio4 <- (Cc_pos / (mic * 4 * benefit_mut))^hill
    ratio5 <- (Cc_pos / (mic * 5 * benefit_mut))^hill

    gamma_drug0 <- (psi_max0 - kgrow_net_min) * ratio0 / (ratio0 - kgrow_net_min / psi_max0)
    gamma_drug1 <- (psi_max1 - kgrow_net_min) * ratio1 / (ratio1 - kgrow_net_min / psi_max1)
    gamma_drug2 <- (psi_max2 - kgrow_net_min) * ratio2 / (ratio2 - kgrow_net_min / psi_max2)
    gamma_drug3 <- (psi_max3 - kgrow_net_min) * ratio3 / (ratio3 - kgrow_net_min / psi_max3)
    gamma_drug4 <- (psi_max4 - kgrow_net_min) * ratio4 / (ratio4 - kgrow_net_min / psi_max4)
    gamma_drug5 <- (psi_max5 - kgrow_net_min) * ratio5 / (ratio5 - kgrow_net_min / psi_max5)

    # Instantaneous low-density net growth rates psi_i(a) (Figure 1A, selection coefficients p. 18)
    psi_0 <- psi_max0 - gamma_drug0
    psi_1 <- psi_max1 - gamma_drug1
    psi_2 <- psi_max2 - gamma_drug2
    psi_3 <- psi_max3 - gamma_drug3
    psi_4 <- psi_max4 - gamma_drug4
    psi_5 <- psi_max5 - gamma_drug5

    # 4. Logistic competition and multi-step bacterial ODEs (Methods p. 15)
    bact_total <- bact_m0 + bact_m1 + bact_m2 + bact_m3 + bact_m4 + bact_m5
    cap <- 1 - bact_total / bmax

    d/dt(bact_m0) <- kgrow * (1 - u_mut) * bact_m0 * cap - (kdeath + gamma_drug0) * bact_m0
    d/dt(bact_m1) <- kgrow * u_mut * bact_m0 * cap +
      kgrow * fit1 * (1 - u_mut) * bact_m1 * cap - (kdeath + gamma_drug1) * bact_m1
    d/dt(bact_m2) <- kgrow * fit1 * u_mut * bact_m1 * cap +
      kgrow * fit2 * (1 - u_mut) * bact_m2 * cap - (kdeath + gamma_drug2) * bact_m2
    d/dt(bact_m3) <- kgrow * fit2 * u_mut * bact_m2 * cap +
      kgrow * fit3 * (1 - u_mut) * bact_m3 * cap - (kdeath + gamma_drug3) * bact_m3
    d/dt(bact_m4) <- kgrow * fit3 * u_mut * bact_m3 * cap +
      kgrow * fit4 * (1 - u_mut) * bact_m4 * cap - (kdeath + gamma_drug4) * bact_m4
    d/dt(bact_m5) <- kgrow * fit4 * u_mut * bact_m4 * cap +
      kgrow * fit5 * (1 - u_mut) * bact_m5 * cap - (kdeath + gamma_drug5) * bact_m5

    # Initial condition: clonal susceptible population M0(0) = 1e6 CFU (multistep.evolution.R)
    bact_m0(0) <- bact0

    # 5. Summary bacterial load observable (log10 CFU)
    log10_cfu <- log10(max(bact_total, 1e-30))
  })
}
