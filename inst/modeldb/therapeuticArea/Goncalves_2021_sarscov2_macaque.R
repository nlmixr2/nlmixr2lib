Goncalves_2021_sarscov2_macaque <- function() {
  description <- paste(
    "Preclinical (cynomolgus macaque); QSP (within-host viral dynamics).",
    "Joint two-compartment (nasopharynx and trachea) target-cell-limited",
    "SARS-CoV-2 viral dynamics model with an eclipse phase and explicit",
    "infectious and non-infectious virion pools, fitted by Goncalves et al.",
    "(2021) to 410 nasopharyngeal and tracheal swab viral RNA observations",
    "from 31 cynomolgus macaques experimentally challenged with 10^6 pfu",
    "(90% intratracheal, 10% intranasal). Each upper-respiratory site carries",
    "five ODE states: uninfected target cells (target_*), non-productive",
    "eclipse-phase infected cells (eclipse_*), productively infected cells",
    "(infected_*), infectious virus (virus_*), and non-infectious virus",
    "(virus_ni_*), with no inter-compartment viral migration (g = 0).",
    "Infectivity (beta) and viral production (p) differ between nasopharynx",
    "and trachea with shared subject-level IIV across sites, while the",
    "productively infected cell loss rate (delta) is shared across sites.",
    "Following the published Monolix model code (S2 Text), beta is",
    "parameterized on the base-10 log scale so the Table 1 random-effect SD",
    "of 0.3 corresponds to a natural-log variance of (0.3 * log(10))^2.",
    "The fraction of infectious virus mu is fixed at 10^-4 per Methods,",
    "S3 Text, and S8 Text (reconciling a 10^-3 carry-over typo in Table 1).",
    "Optional prophylactic antiviral efficacies (imax_beta, imax_p, imax_mu)",
    "and inoculum scaling (inoculum_scale) default to untreated 10^6 pfu",
    "baseline values and support direct replication of Figure 6 and S6 Text.",
    sep = " "
  )
  reference <- paste(
    "Goncalves A, Maisonnasse P, Donati F, Albert M, Behillil S, Contreras V,",
    "Naninck T, Marlin R, Solas C, Pizzorno A, Lemaitre J, Kahlaoui N,",
    "Terrier O, Ho Tsong Fang R, Enouf V, Dereuddre-Bosquet N, Brisebarre A,",
    "Touret F, Chapon C, Hoen B, Lina B, Rosa Calatrava M, de Lamballerie X,",
    "Mentre F, Le Grand R, van der Werf S, Guedj J. (2021).",
    "SARS-CoV-2 viral dynamics in non-human primates.",
    "PLoS Comput Biol 17(3):e1008785.",
    "doi:10.1371/journal.pcbi.1008785. PMID: 33730053; PMCID: PMC8007039.",
    sep = " "
  )
  vignette <- "Goncalves_2021_sarscov2_macaque"

  paper_specific_compartments <- c(
    "target_nasopharynx",
    "eclipse_nasopharynx",
    "infected_nasopharynx",
    "virus_nasopharynx",
    "virus_ni_nasopharynx",
    "target_trachea",
    "eclipse_trachea",
    "infected_trachea",
    "virus_trachea",
    "virus_ni_trachea"
  )
  paper_specific_etas <- c("etalkinfect", "etalprod_virus")

  paper_specific_parameters <- c(
    "lV0_nasopharynx",
    "lV0_trachea",
    "lT0_nasopharynx",
    "lT0_trachea",
    "f_virus_infectious",
    "lk_eclipse_infected",
    "lprod_virus_nasopharynx",
    "lprod_virus_trachea"
  )

  units <- list(
    time = "day",
    dosing = "no drug dosing (viral challenge enters via initial viral loads V0_nasopharynx and V0_trachea; prophylactic efficacy via imax_*)",
    concentration = "copies/mL for virions (observed as log10 copies/mL); cells/mL for epithelial target, eclipse, and infected cells"
  )

  covariateData <- list()

  compartmentData <- list(
    target_nasopharynx = list(
      analyte = "uninfected nasopharyngeal epithelial target cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse_nasopharynx = list(
      analyte = "non-productive (eclipse-phase) infected nasopharyngeal epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_nasopharynx = list(
      analyte = "productively infected nasopharyngeal epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_nasopharynx = list(
      analyte = "infectious SARS-CoV-2 virions in nasopharynx",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_ni_nasopharynx = list(
      analyte = "non-infectious SARS-CoV-2 virions in nasopharynx",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    target_trachea = list(
      analyte = "uninfected tracheal epithelial target cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse_trachea = list(
      analyte = "non-productive (eclipse-phase) infected tracheal epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_trachea = list(
      analyte = "productively infected tracheal epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_trachea = list(
      analyte = "infectious SARS-CoV-2 virions in trachea",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_ni_trachea = list(
      analyte = "non-infectious SARS-CoV-2 virions in trachea",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "cynomolgus macaque (Macaca fascicularis)",
    n_subjects = 31L,
    n_observations = 410L,
    n_studies = 1L,
    age_range = "Not reported in Goncalves 2021 (see primary cohort report Maisonnasse et al. 2020, Nature 585:584-587).",
    weight_range = "Not reported in Goncalves 2021.",
    sex_female_pct = 48.4,
    disease_state = paste(
      "Experimental mild SARS-CoV-2 infection (primary isolate",
      "BetaCoV/France/IDF/0372/2020) challenged with 10^6 pfu (10^10 total",
      "RNA copies) in 5 mL: 90% (4.5 mL) intratracheal and 10% (0.5 mL)",
      "intranasal."
    ),
    dose_range = paste(
      "Pooled untreated and hydroxychloroquine (HCQ) +/- azithromycin (AZTH)",
      "animals (8 vehicle placebo, 4 low-dose HCQ at 1 dpi, 4 low-dose HCQ",
      "at 5 dpi, 5 high-dose HCQ at 1 dpi, 5 high-dose HCQ + AZTH at 1 dpi,",
      "5 high-dose HCQ PrEP from -7 dpi). No antiviral effect of HCQ was",
      "detected (S1 Text); all 31 animals were pooled as controls."
    ),
    regions = "France (CEA IDMIT, Fontenay-aux-Roses).",
    notes = paste(
      "Methods ('Experimental procedure') and S1 Data (supplement7.txt): 31",
      "cynomolgus macaques (16 male, 15 female) with longitudinal",
      "nasopharyngeal (n = 205) and tracheal (n = 205) RT-PCR viral RNA swabs",
      "up to 9 dpi in the fitted dataset (protocol sampled through 20 dpi).",
      "LOQ = 8540 copies/mL (3.93 log10 copies/mL; 8514 in S1 Data) and",
      "LOD = 180 copies/mL (2.26 log10 copies/mL; 181 in S1 Data). Fitted",
      "in Monolix 2018R2 (SAEM) handling left-censored observations."
    )
  )

  ini({
    # Estimated structural viral kinetic parameters (Table 1; Eqs. 1-5)
    lkinfect_nasopharynx <- log(1.2e-3)
    label("Viral infectivity rate in nasopharynx beta_N (mL/copies/day)") # Table 1: beta_N = 1.2e-3 (RSE 12%); S3 Text Table B: mL.copies^-1.d^-1
    lkinfect_trachea <- log(1.8e-3)
    label("Viral infectivity rate in trachea beta_T (mL/copies/day)") # Table 1: beta_T = 1.8e-3 (RSE 42%); S3 Text Table C: mL.copies^-1.d^-1
    lprod_virus_nasopharynx <- log(4.8e4)
    label("Viral production rate per productively infected cell in nasopharynx p_N (copies/cell/day)") # Table 1: p_N = 4.8e4 copies/cell/d (RSE 40%)
    lprod_virus_trachea <- log(2.2e4)
    label("Viral production rate per productively infected cell in trachea p_T (copies/cell/day)") # Table 1: p_T = 2.2e4 copies/cell/d (RSE 49%)
    lV0_nasopharynx <- log(1.7e6)
    label("Initial effective total viral load in nasopharynx V_N0 (copies/mL)") # Table 1: V_N,0 = 1.7e6 copies/mL (RSE 9%)
    lV0_trachea <- log(8.0e7)
    label("Initial effective total viral load in trachea V_T0 (copies/mL)") # Table 1: V_T,0 = 8.0e7 copies/mL (RSE 9%)
    lkdeath_infected <- log(1.9)
    label("Loss rate of productively infected cells delta, shared across compartments (1/day)") # Table 1: delta = 1.9 1/d (RSE 9%); S4 Text Table B: delta_N = delta_T

    # Structural parameters held constant (Methods 'Fixed parameters' and Table 1)
    lkel_virus <- fixed(log(10))
    label("Free virus clearance rate c (1/day)") # Table 1 and Methods: c = 10 1/d
    f_virus_infectious <- fixed(1e-4)
    label("Fraction of infectious virions mu (fraction)") # Methods, S3 Text Tables B-C, and S8 Text rebuttal: mu = 10^-4 (Table 1 prints 10^-3 as an un-updated carry-over typo)
    lk_eclipse_infected <- fixed(log(3))
    label("Eclipse-to-productive transition rate k (1/day)") # Table 1 and Methods: k = 3 1/d (8 h eclipse phase)
    lT0_nasopharynx <- fixed(log(1.98e4))
    label("Initial susceptible epithelial target cell density in nasopharynx T_N0 (cells/mL)") # Table 1 and Methods: T_N,0 = 1.98e4 cells/mL (0.1% ACE2+TMPRSS2+)
    lT0_trachea <- fixed(log(1.88e4))
    label("Initial susceptible epithelial target cell density in trachea T_T0 (cells/mL)") # Table 1 and Methods: T_T,0 = 1.88e4 cells/mL (0.1% ACE2+TMPRSS2+)

    # Optional prophylactic simulation modifiers (Methods 'Simulations of a prophylactic treatment', Figure 6, S6 Text)
    imax_beta <- fixed(0)
    label("Prophylactic antiviral efficacy blocking viral entry beta; 0 = untreated (fraction)") # Figure 6: efficacy 0, 0.90, 0.99 on beta
    imax_p <- fixed(0)
    label("Prophylactic antiviral efficacy blocking viral production p; 0 = untreated (fraction)") # S6 Text Figure A: efficacy 0, 0.90, 0.99 on p
    imax_f_infectious <- fixed(0)
    label("Prophylactic antiviral efficacy reducing infectious virion fraction mu; 0 = untreated (fraction)") # S6 Text Figure B: efficacy 0, 0.90, 0.99 on mu
    inoculum_scale <- fixed(1)
    label("Multiplicative inoculum scaling factor relative to 10^6 pfu challenge; 1 = 10^6 pfu (unitless)") # Figure 6: 1 (10^6 pfu), 0.1 (10^5 pfu), 0.01 (10^4 pfu)

    # Inter-individual variability (Table 1; shared across nasopharynx and trachea per Eq. 7 and S2 Text)
    # S2 Text Monolix code parameterizes beta = 10^(bet) on the base-10 log scale,
    # so the Table 1 random-effect SD of 0.3 (RSE 33%) converts to natural-log
    # variance (0.3 * log(10))^2 = 0.4772; p and delta use exp() so their Table 1
    # SDs (1.0 and 0.2) are natural-log SDs squared directly.
    etalkinfect ~ (0.3 * log(10))^2 # Table 1 and S2 Text: shared SD of random effects on beta = 0.3 (RSE 33%) on log10 scale
    etalprod_virus ~ 1.0^2 # Table 1 and S2 Text: shared SD of random effects on p = 1.0 (RSE 27%) on natural-log scale
    etalkdeath_infected ~ 0.2^2 # Table 1 and S2 Text: SD of random effects on delta = 0.2 (RSE 37%) on natural-log scale

    # Additive residual error on log10 total viral load (Table 1, Eq. 6)
    addSd_log10_viral_load_nasopharynx <- 1.19
    label("Additive residual SD on nasopharyngeal log10 viral load sigma_N (log10 copies/mL)") # Table 1: sigma_N = 1.19 (RSE 6%)
    addSd_log10_viral_load_trachea <- 1.06
    label("Additive residual SD on tracheal log10 viral load sigma_T (log10 copies/mL)") # Table 1: sigma_T = 1.06 (RSE 6%)
  })

  model({
    # 1. Individual viral kinetic parameters (Eq. 7 and S2 Text)
    kinfect_nasopharynx <- exp(lkinfect_nasopharynx + etalkinfect)
    kinfect_trachea <- exp(lkinfect_trachea + etalkinfect)
    prod_virus_nasopharynx <- exp(lprod_virus_nasopharynx + etalprod_virus)
    prod_virus_trachea <- exp(lprod_virus_trachea + etalprod_virus)
    V0_nasopharynx <- exp(lV0_nasopharynx) * inoculum_scale
    V0_trachea <- exp(lV0_trachea) * inoculum_scale
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    kel_virus <- exp(lkel_virus)
    k_eclipse_infected <- exp(lk_eclipse_infected)
    T0_nasopharynx <- exp(lT0_nasopharynx)
    T0_trachea <- exp(lT0_trachea)

    # 2. Prophylactic antiviral modifiers (default 0 -> no treatment)
    beta_nasopharynx_eff <- kinfect_nasopharynx * (1 - imax_beta)
    beta_trachea_eff <- kinfect_trachea * (1 - imax_beta)
    p_nasopharynx_eff <- prod_virus_nasopharynx * (1 - imax_p)
    p_trachea_eff <- prod_virus_trachea * (1 - imax_p)
    mu_eff <- f_virus_infectious * (1 - imax_f_infectious)

    # 3. Derived epidemiological summary quantities (Methods, Eqs. before Eq. 1)
    R0_nasopharynx <- beta_nasopharynx_eff * p_nasopharynx_eff * T0_nasopharynx * mu_eff / (kel_virus * kdeath_infected)
    R0_trachea <- beta_trachea_eff * p_trachea_eff * T0_trachea * mu_eff / (kel_virus * kdeath_infected)
    burst_size_nasopharynx <- p_nasopharynx_eff / kdeath_infected
    burst_size_trachea <- p_trachea_eff / kdeath_infected

    # 4. Target-cell-limited ODE system with eclipse phase (Eqs. 1-5; g = 0)
    # Nasopharyngeal compartment
    d/dt(target_nasopharynx) <- -beta_nasopharynx_eff * target_nasopharynx * virus_nasopharynx
    d/dt(eclipse_nasopharynx) <- beta_nasopharynx_eff * target_nasopharynx * virus_nasopharynx - k_eclipse_infected * eclipse_nasopharynx
    d/dt(infected_nasopharynx) <- k_eclipse_infected * eclipse_nasopharynx - kdeath_infected * infected_nasopharynx
    d/dt(virus_nasopharynx) <- p_nasopharynx_eff * infected_nasopharynx * mu_eff - kel_virus * virus_nasopharynx
    d/dt(virus_ni_nasopharynx) <- p_nasopharynx_eff * infected_nasopharynx * (1 - mu_eff) - kel_virus * virus_ni_nasopharynx

    # Tracheal compartment
    d/dt(target_trachea) <- -beta_trachea_eff * target_trachea * virus_trachea
    d/dt(eclipse_trachea) <- beta_trachea_eff * target_trachea * virus_trachea - k_eclipse_infected * eclipse_trachea
    d/dt(infected_trachea) <- k_eclipse_infected * eclipse_trachea - kdeath_infected * infected_trachea
    d/dt(virus_trachea) <- p_trachea_eff * infected_trachea * mu_eff - kel_virus * virus_trachea
    d/dt(virus_ni_trachea) <- p_trachea_eff * infected_trachea * (1 - mu_eff) - kel_virus * virus_ni_trachea

    # 5. Initial conditions at infection (t = 0; Methods and S2 Text)
    target_nasopharynx(0) <- T0_nasopharynx
    eclipse_nasopharynx(0) <- 0
    infected_nasopharynx(0) <- 0
    virus_nasopharynx(0) <- V0_nasopharynx * f_virus_infectious
    virus_ni_nasopharynx(0) <- V0_nasopharynx * (1 - f_virus_infectious)

    target_trachea(0) <- T0_trachea
    eclipse_trachea(0) <- 0
    infected_trachea(0) <- 0
    virus_trachea(0) <- V0_trachea * f_virus_infectious
    virus_ni_trachea(0) <- V0_trachea * (1 - f_virus_infectious)

    # 6. Observations and residual error (Eq. 6 and S2 Text: log10 total viral load floored at -5)
    viral_load_nasopharynx <- virus_nasopharynx + virus_ni_nasopharynx
    viral_load_trachea <- virus_trachea + virus_ni_trachea
    log10_viral_load_nasopharynx <- log10(max(viral_load_nasopharynx, 1e-5))
    log10_viral_load_trachea <- log10(max(viral_load_trachea, 1e-5))

    log10_viral_load_nasopharynx ~ add(addSd_log10_viral_load_nasopharynx)
    log10_viral_load_trachea ~ add(addSd_log10_viral_load_trachea)
  })
}
