Deshpande_2024_benzylpenicillin_hfs <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of intracellular Mycobacterium avium",
    "complex, HFS-MAC; M. avium ATCC 700898 in THP-1 monocytes). Two-population",
    "bacterial dynamics model for benzylpenicillin monotherapy (Deshpande 2024):",
    "a drug-susceptible wild type S and a benzylpenicillin-resistant mutant R",
    "share a logistic carrying capacity 10^log10cfumax CFU/mL; the wild type grows",
    "at kgrow, is killed at the first-order rate kkill and seeds the mutant at",
    "kmut, and the mutant grows at kgrow_res. The drug exposure is not an input:",
    "the authors fitted kgrow_res, kmut, log10cfumax and kkill separately to each",
    "of seven regimens (%T>MIC 20-100%) with kgrow fixed at the untreated-control",
    "estimate. The ini() defaults are the Regimen 8 continuous-infusion fit",
    "(%T>MIC 100%); the other regimens' sets are listed in comments and in the",
    "vignette, and are applied through rxSolve(params = ). Wild type starts at",
    "the Day-0 burden 10^5.85 CFU/mL and the mutant at 0. No residual error was",
    "reported, so addSd is fixed at 0. Siblings fitted to earlier HFS-MAC data in",
    "the same paper: Deshpande_2024_azithromycin_hfs and",
    "Deshpande_2024_azithromycin_ethambutol_hfs; the Figure 3 kill-rate",
    "exposure-response: Deshpande_2024_benzylpenicillin_hfs_tmic."
  )
  reference <- paste(
    "Deshpande D, Magombedze G, Srivastava S, Gumbo T.",
    "Antibacterial action of penicillin against Mycobacterium avium complex.",
    "IJTLD Open. 2024;1(8):362-368. doi:10.5588/ijtldopen.24.0238.",
    "PMID 39131587. PMCID PMC11308404.",
    "ODEs from Supplementary Methods Eq. 2-3; estimates from the Table."
  )
  vignette <- "Deshpande_2024_benzylpenicillin"
  units <- list(
    time = "day",
    dosing = "none (drug effect enters through the regimen-specific parameters)",
    concentration = "log10 CFU/mL (log_cfu); CFU/mL (states S and R)"
  )

  compartmentData <- list(
    S = list(
      analyte = "Mycobacterium avium ATCC 700898, benzylpenicillin-susceptible wild type",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    R = list(
      analyte = "Mycobacterium avium ATCC 700898, benzylpenicillin-resistant mutant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (hollow fiber system model of intracellular Mycobacterium avium complex, HFS-MAC)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = paste(
      "Mycobacterium avium ATCC 700898 (benzylpenicillin MIC 2 mg/L with and",
      "without avibactam); intracellular in THP-1 monocytes; proportion of",
      "benzylpenicillin-resistant bacilli in the inoculum 0.068 (on agar with",
      "6 mg/L benzylpenicillin, 3x MIC)"
    ),
    system = paste(
      "Eight HFS-MAC units: non-treated control R1 and seven benzylpenicillin",
      "regimens, once daily (R2), twice daily (R3-R7) or continuous infusion",
      "(R8), for 28 days. Peripheral-compartment bacterial burden on Middlebrook",
      "7H10 agar on days 0, 2, 7, 14, 21 and 28."
    ),
    disease_state = "in vitro model of intracellular Mycobacterium avium complex lung disease",
    dose_range = "Seven benzylpenicillin exposures, %T>MIC 20, 40, 50, 60, 66, 75 and 100% (regimens R2-R8), plus a non-treated control",
    regions = "USA",
    notes = paste(
      "The ODEs were fitted per regimen by MCMC (R package FME, Gaussian",
      "likelihood, 25000 samples; Supplementary Methods). The Day-0 burden B0",
      "was 5.85 log10 CFU/mL. The paper's exposure-response for the kill rate",
      "(a sigmoid Emax of kkill versus %T>MIC; Figure 3) is the sibling model",
      "Deshpande_2024_benzylpenicillin_hfs_tmic."
    )
  )

  ini({
    # Wild-type growth rate: estimated from the non-treated control (R1) and held
    # fixed in every drug-arm fit (Supplementary Methods; Table row 'r w':
    # 0.75 in the first column, 'Fixed' in the others).
    lkgrow <- fixed(log(0.75)); label("Wild-type (susceptible) growth rate rw (1/day)") # Table, row 'r w' = 0.75; Fixed in the regimen fits

    # Regimen-specific estimates. The Table's columns are headed 'Regimen 1' to
    # 'Regimen 7' but hold the seven treated regimens R2-R8 in order of exposure:
    # Figure 3 plots the 'Regimen 1' kill rate 0.003 at %T>MIC 20% (R2) and the
    # 'Regimen 7' value 0.98 at 100% (R8). Defaults = R8 (last column).
    #   regimen  %T>MIC  kgrow_res  kmut     log10cfumax  kkill
    #   R2       20      0.76       0.36     8.34         0.003
    #   R3       40      0.77       0.44     7.96         0.35
    #   R4       50      0.75       0.124    7.94         0.55
    #   R5       60      0.74       0.008    8.49         0.56
    #   R6       66      0.54       0.0064   8.82         0.99
    #   R7       75      0.67       1.6e-3   8.20         0.97
    #   R8       100     0.25       4.4e-5   8.13         0.98
    lkgrow_res <- log(0.25); label("Resistant-mutant growth rate rm (1/day)") # Table, row 'r m', last column (R8) = 0.25 (0.18-0.41)
    lkmut <- log(4.4e-5); label("Rate at which the wild type seeds the resistant mutant, m (1/day)") # Table, row 'm', last column (R8) = 4.4e-5 (1e-6 to 7.4e-5)
    log10_cfumax <- 8.13; label("Shared growth-limiting capacity Kmax (log10 CFU/mL)") # Table, row 'K max', last column (R8) = 8.13 (7.2-9.0)
    lkkill <- log(0.98); label("First-order kill rate of the wild type by benzylpenicillin, gamma_s (1/day)") # Table, row 'gamma s', last column (R8) = 0.98 (0.95-0.99)

    # Day-0 burden; an observed value, not a fitted parameter.
    log10_cfu0 <- fixed(5.85); label("Day-0 wild-type bacterial burden B0 (log10 CFU/mL)") # Results: 'The Day 0 bacterial burden (B0) was 5.85 log10 CFU/mL'

    # Residual error: not reported (Gaussian likelihood, variance not printed).
    addSd <- fixed(0); label("Additive residual error on log10 CFU/mL; not reported (log10 CFU/mL)") # not reported in the source
  })
  model({
    kgrow <- exp(lkgrow)
    kgrow_res <- exp(lkgrow_res)
    kmut <- exp(lkmut)
    kkill <- exp(lkkill)
    cfumax <- 10^log10_cfumax

    # Supplementary Methods Eq. 2 (wild type) and Eq. 3 (resistant mutant):
    # logistic growth on a shared capacity, mutation from S to R, and drug kill
    # of S only. Rates are first-order on the linear CFU/mL scale.
    S(0) <- 10^log10_cfu0
    d/dt(S) <- kgrow * S * (1 - (S + R) / cfumax) - kmut * S - kkill * S
    d/dt(R) <- kgrow_res * R * (1 - (S + R) / cfumax) + kmut * S

    # Total burden on agar (Figure 2 'wild-type + resistant').
    log_cfu <- log10(S + R)
    log_cfu ~ add(addSd)
  })
}
