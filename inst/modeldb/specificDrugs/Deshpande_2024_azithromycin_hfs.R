Deshpande_2024_azithromycin_hfs <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of intracellular Mycobacterium avium",
    "complex, HFS-MAC). Two-population bacterial dynamics model for azithromycin",
    "monotherapy at the exposure of 500 mg/day in humans, fitted by Deshpande",
    "2024 to earlier HFS-MAC data (Srivastava 2017): a drug-susceptible wild type",
    "S and an azithromycin-resistant mutant R share a logistic carrying capacity",
    "10^log10cfumax CFU/mL; the wild type grows at kgrow (fixed at the",
    "non-treated-control estimate), is killed at kkill and seeds the mutant at",
    "kmut, and the mutant grows at kgrow_res. The Day-0 burden is not printed;",
    "log10cfu0 = 5.5 was read from Figure 2H. No residual error was reported, so",
    "addSd is fixed at 0. Same ODE structure as",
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
      analyte = "Mycobacterium avium complex, azithromycin-susceptible wild type",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    R = list(
      analyte = "Mycobacterium avium complex, azithromycin-resistant mutant",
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
      "Three replicate HFS-MAC units given azithromycin at the concentration-time",
      "profile of 500 mg/day in humans, plus non-treated controls; total burden",
      "on agar over 28 days (Figure 2H)."
    ),
    disease_state = "in vitro model of intracellular Mycobacterium avium complex lung disease",
    dose_range = "Azithromycin, exposure of 500 mg/day in humans",
    regions = "USA",
    notes = paste(
      "Re-analysis in Deshpande 2024 of published HFS-MAC data (Srivastava 2017)",
      "with the two-population ODEs, by MCMC (R package FME). The non-treated",
      "control fit gave kgrow 0.69 (0.52-0.75) 1/day and Kmax 8.93 (8.17-9.76)",
      "log10 CFU/mL (Supplementary Table S3)."
    )
  )

  ini({
    lkgrow <- fixed(log(0.69)); label("Wild-type (susceptible) growth rate rw (1/day)") # Supplementary Table S3, row 'r w': Control = 0.69 (0.52-0.75); Azithromycin = Fixed
    lkgrow_res <- log(0.68); label("Resistant-mutant growth rate rm (1/day)") # Supplementary Table S3, row 'r m', Azithromycin = 0.68 (0.54-0.74)
    lkmut <- log(0.004); label("Rate at which the wild type seeds the resistant mutant, m (1/day)") # Supplementary Table S3, row 'm', Azithromycin = 0.004 (0.0014-0.017)
    log10_cfumax <- 7.87; label("Shared growth-limiting capacity Kmax (log10 CFU/mL)") # Supplementary Table S3, row 'K max', Azithromycin = 7.87 (7.72-8.02)
    lkkill <- log(0.74); label("First-order kill rate of the wild type by azithromycin, gamma_s (1/day)") # Supplementary Table S3, row 'gamma s', Azithromycin = 0.74 (0.65-0.86)

    # Day-0 burden: not printed; read from the wild-type curve at time 0 in
    # Figure 2H.
    log10_cfu0 <- fixed(5.5); label("Day-0 wild-type bacterial burden (log10 CFU/mL)") # digitised from Figure 2H (wild-type curve and observed burden at day 0)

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
