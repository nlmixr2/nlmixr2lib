Deshpande_2024_azithromycin_ethambutol_hfs <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of intracellular Mycobacterium avium",
    "complex, HFS-MAC). Two-population bacterial dynamics model for the",
    "azithromycin (500 mg/day) plus ethambutol (15 mg/kg/day) combination at",
    "human-equivalent exposures, fitted by Deshpande 2024 to earlier HFS-MAC data",
    "(Srivastava 2017): a drug-susceptible wild type S and a drug-resistant mutant",
    "R share a logistic carrying capacity 10^log10cfumax CFU/mL; the wild type",
    "grows at kgrow (fixed at the non-treated-control estimate), is killed at",
    "kkill and seeds the mutant at kmut, and the mutant grows at kgrow_res. The",
    "combination is fitted as one treatment, with no per-drug terms. The Day-0",
    "burden is not printed; log10cfu0 = 4.9 was read from Figure 2I. No residual",
    "error was reported, so addSd is fixed at 0. Same ODE structure as",
    "Deshpande_2024_benzylpenicillin_hfs."
  )
  reference <- paste(
    "Deshpande D, Magombedze G, Srivastava S, Gumbo T.",
    "Antibacterial action of penicillin against Mycobacterium avium complex.",
    "IJTLD Open. 2024;1(8):362-368. doi:10.5588/ijtldopen.24.0238.",
    "PMID 39131587. PMCID PMC11308404.",
    "ODEs from Supplementary Methods Eq. 2-3; estimates from Supplementary Table S3;",
    "data from Srivastava S, Deshpande D, Gumbo T. J Antimicrob Chemother.",
    "2017;72(suppl_2):i23. doi:10.1093/jac/dkx303."
  )
  vignette <- "Deshpande_2024_benzylpenicillin"
  units <- list(
    time = "day",
    dosing = "none (drug effect enters through the fitted parameters)",
    concentration = "log10 CFU/mL (log_cfu); CFU/mL (states S and R)"
  )

  compartmentData <- list(
    S = list(
      analyte = "Mycobacterium avium complex, drug-susceptible wild type",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    R = list(
      analyte = "Mycobacterium avium complex, drug-resistant mutant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (hollow fiber system model of intracellular Mycobacterium avium complex, HFS-MAC)",
    n_subjects = 3L,
    n_studies = 1L,
    organism = "Mycobacterium avium complex, intracellular in THP-1 monocytes (earlier HFS-MAC study)",
    system = paste(
      "Three replicate HFS-MAC units given azithromycin and ethambutol at the",
      "concentration-time profiles of 500 mg/day and 15 mg/kg/day in humans;",
      "total burden on agar over 28 days (Figure 2I)."
    ),
    disease_state = "in vitro model of intracellular Mycobacterium avium complex lung disease",
    dose_range = "Azithromycin 500 mg/day plus ethambutol 15 mg/kg/day (human-equivalent exposures)",
    regions = "USA",
    notes = paste(
      "Re-analysis in Deshpande 2024 of published HFS-MAC data (Srivastava 2017)",
      "with the two-population ODEs, by MCMC (R package FME). The paper reads",
      "the resistant population as ethambutol resistance. The non-treated",
      "control fit gave kgrow 0.69 (0.52-0.75) 1/day and Kmax 8.93 (8.17-9.76)",
      "log10 CFU/mL (Supplementary Table S3)."
    )
  )

  ini({
    lkgrow <- fixed(log(0.69)); label("Wild-type (susceptible) growth rate rw (1/day)") # Supplementary Table S3, row 'r w': Control = 0.69 (0.52-0.75); Azithromycin + Ethambutol = Fixed
    lkgrow_res <- log(0.97); label("Resistant-mutant growth rate rm (1/day)") # Supplementary Table S3, row 'r m', Azithromycin + Ethambutol = 0.97 (0.91-0.98)
    lkmut <- log(8.32e-5); label("Rate at which the wild type seeds the resistant mutant, m (1/day)") # Supplementary Table S3, row 'm', Azithromycin + Ethambutol = 8.32e-5 (4.12e-5 to 1.0e-4)
    log10_cfumax <- 8.66; label("Shared growth-limiting capacity Kmax (log10 CFU/mL)") # Supplementary Table S3, row 'K max', Azithromycin + Ethambutol = 8.66 (8.04-9.37)
    lkkill <- log(0.94); label("First-order kill rate of the wild type by the combination, gamma_s (1/day)") # Supplementary Table S3, row 'gamma s', Azithromycin + Ethambutol = 0.94 (0.82-0.99)

    # Day-0 burden: not printed; read from the wild-type curve at time 0 in
    # Figure 2I.
    log10_cfu0 <- fixed(4.9); label("Day-0 wild-type bacterial burden (log10 CFU/mL)") # digitised from Figure 2I (wild-type curve and observed burden at day 0)

    addSd <- fixed(0); label("Additive residual error on log10 CFU/mL; not reported (log10 CFU/mL)") # not reported in the source
  })
  model({
    kgrow <- exp(lkgrow)
    kgrow_res <- exp(lkgrow_res)
    kmut <- exp(lkmut)
    kkill <- exp(lkkill)
    cfumax <- 10^log10_cfumax

    # Supplementary Methods Eq. 2 (wild type) and Eq. 3 (resistant mutant).
    S(0) <- 10^log10_cfu0
    d/dt(S) <- kgrow * S * (1 - (S + R) / cfumax) - kmut * S - kkill * S
    d/dt(R) <- kgrow_res * R * (1 - (S + R) / cfumax) + kmut * S

    log_cfu <- log10(S + R)
    log_cfu ~ add(addSd)
  })
}
