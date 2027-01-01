Clewe_2020_TB_MTP_invitro <- function() {
  description <- paste(
    "In vitro (M. tuberculosis H37Rv, hypoxic non-disturbed culture).",
    "Multistate Tuberculosis Pharmacometric (MTP) model for 200 days of",
    "drug-free natural growth, fitted jointly to colony-forming-unit (CFU)",
    "counts and to most-probable-number (MPN) counts after resuscitation with",
    "Rpf-containing culture supernatant. Three bacterial states (fast-, slow-",
    "and non-multiplying, F/S/N) with Gompertz growth of F towards a carrying",
    "capacity Bmax and a linearly time-dependent F->S transfer. CFU observes",
    "the culturable F + S states and MPN observes the total F + S + N.",
    "All structural parameters and the F0 interindividual variance are held",
    "at the Clewe 2016 estimates; only the residual error was estimated."
  )
  reference <- paste(
    "Clewe O, Faraj A, Hu Y, Coates ARM, Simonsson USH. (2020).",
    "A model-based analysis identifies differences in phenotypic resistance",
    "between in vitro and in vivo: implications for translational medicine",
    "within tuberculosis. J Pharmacokinet Pharmacodyn 47(5):421.",
    "doi:10.1007/s10928-020-09694-0.",
    "Final model code: Electronic Supplementary Material, S1 NMcode.",
    "Structural parameters from Clewe O, Aulin L, Hu Y, Coates AR,",
    "Simonsson US. (2016). A multistate tuberculosis pharmacometric model:",
    "a framework for studying anti-tubercular drug effects in vitro.",
    "J Antimicrob Chemother 71(4):964-974. doi:10.1093/jac/dkv416."
  )
  vignette <- "Clewe_2020_TB_MTP_phenotypic_resistance"
  units <- list(
    time = "day",
    dosing = "(none; drug-free natural growth)",
    concentration = paste(
      "bacteria/mL; log_cfu and log_total_bacteria are natural logs of CFU/mL and of",
      "the MPN count per mL"
    )
  )

  compartmentData <- list(
    fbugs = list(
      analyte = "M. tuberculosis H37Rv fast-multiplying bacteria",
      units = "bacteria/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    sbugs = list(
      analyte = "M. tuberculosis H37Rv slow-multiplying bacteria",
      units = "bacteria/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    nbugs = list(
      analyte = "M. tuberculosis H37Rv non-multiplying bacteria",
      units = "bacteria/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (M. tuberculosis H37Rv)",
    n_subjects = 15L,
    n_studies = 1L,
    disease_state = paste(
      "M. tuberculosis H37Rv grown without disturbance (no added oxygen or",
      "nutrients) for 200 days in the hypoxia model of Hu and Coates."
    ),
    dose_range = "(no drug)",
    notes = paste(
      "Supplementary dataset S6: 12 replicate cultures quantified by CFU",
      "(11 time points each, days 0-200) and 3 cultures quantified by MPN",
      "after resuscitation with Rpf-containing culture supernatant (8 time",
      "points each, days 14-200). In the source code the F0 interindividual",
      "variability applies to the CFU cultures only; the MPN cultures use",
      "the typical F0."
    )
  )

  paper_specific_parameters <- c(
    "lk_fbugs_nbugs",
    "lk_sbugs_fbugs",
    "lk_sbugs_nbugs",
    "lk_nbugs_sbugs",
    "lk_fbugs_sbugs_time_slope"
  )

  ini({
    # All structural values are carried from Clewe 2016 and held constant in
    # Clewe 2020 (Table 1, natural growth, footnote b). The values below are
    # the S1 NMcode $THETA entries with the code's scaling factors applied.
    lkgrow <- fixed(log(0.206361))
    label("Growth rate of the fast-multiplying state kG (1/day)") # S1 NMcode THETA(1) = 0.206361; Table 1 kG = 0.206

    lk_fbugs_sbugs_time_slope <- fixed(log(0.1657 / 100))
    label("Slope of the time-dependent F->S transfer rate kFSlin (1/day^2)") # S1 NMcode THETA(2) = 0.1657, KFSLIN = THETA(2)/100; Table 1 kFSLin = 0.166 x 10^-2

    lk_fbugs_nbugs <- fixed(log(0.9 / 1e6))
    label("First-order F->N transfer rate kFN (1/day)") # S1 NMcode THETA(3) = 0.9, KFN = THETA(3)/1000000; Table 1 kFN = 0.897 x 10^-6

    lk_sbugs_fbugs <- fixed(log(0.14478 / 10))
    label("First-order S->F transfer rate kSF (1/day)") # S1 NMcode THETA(4) = 0.14478, KSF = THETA(4)/10; Table 1 kSF = 0.0145

    lk_sbugs_nbugs <- fixed(log(0.185568))
    label("First-order S->N transfer rate kSN (1/day)") # S1 NMcode THETA(5) = 0.185568; Table 1 kSN = 0.186

    lk_nbugs_sbugs <- fixed(log(0.1227 / 100))
    label("First-order N->S transfer rate kNS (1/day)") # S1 NMcode THETA(6) = 0.1227, KNS = THETA(6)/100; Table 1 kNS = 0.123 x 10^-2

    lbmax <- fixed(log(241.6170 * 1e6))
    label("System carrying capacity Bmax (cells/mL)") # S1 NMcode THETA(7) = 241.6170, BMAX = THETA(7)*1000000; Table 1 Bmax = 242 x 10^6

    lrbase_fbugs <- fixed(log(4.109880))
    label("Initial fast-multiplying bacterial number F0 (cells/mL)") # S1 NMcode THETA(8) = 4.109880; Table 1 F0 = 4.11

    lrbase <- fixed(log(9770.730))
    label("Initial slow-multiplying bacterial number S0 (cells/mL)") # S1 NMcode THETA(9) = 9770.730; Table 1 S0 = 9770

    etalrbase_fbugs ~ fixed(22.37250) # S1 NMcode OMEGA 22.37250, held constant from Clewe 2016; log-scale variance on F0

    # One additive residual on the natural-log scale is shared by the CFU and
    # MPN observations in the source code (Y = IPRED + EPS(1)). nlmixr2 needs
    # one residual parameter per endpoint, so both carry the same value.
    addSd_log_cfu <- sqrt(0.174579)
    label("Additive residual SD on natural-log CFU, shared with MPN in the source (ln CFU/mL)") # S1 NMcode SIGMA = 0.174579 (variance); sqrt = 0.418 = Table 1 natural-growth epsilon 41.8

    addSd_log_bacteria_total <- sqrt(0.174579)
    label("Additive residual SD on natural-log total bacterial number (MPN), shared with CFU in the source (ln cells/mL)") # S1 NMcode SIGMA = 0.174579 (variance); same EPS(1) as the CFU observations
  })

  model({
    kgrow <- exp(lkgrow)
    k_fbugs_sbugs_time_slope <- exp(lk_fbugs_sbugs_time_slope)
    k_fbugs_nbugs <- exp(lk_fbugs_nbugs)
    k_sbugs_fbugs <- exp(lk_sbugs_fbugs)
    k_sbugs_nbugs <- exp(lk_sbugs_nbugs)
    k_nbugs_sbugs <- exp(lk_nbugs_sbugs)
    bmax <- exp(lbmax)
    rbase_fbugs <- exp(lrbase_fbugs + etalrbase_fbugs)
    s0 <- exp(lrbase)

    fbugs(0) <- rbase_fbugs
    sbugs(0) <- s0
    nbugs(0) <- 0.00001

    # Gompertz growth of the F state, floored at zero once the total
    # population reaches Bmax (S1 NMcode: IF(GROWTHFUNC.LT.0) GROWTHFUNC=0).
    total <- fbugs + sbugs + nbugs
    growthfunc <- max(kgrow * log(bmax / total), 0)

    # Linearly time-dependent F->S transfer (Eq. 1, kFS = kFSLin * t).
    k_fbugs_sbugs <- k_fbugs_sbugs_time_slope * t

    d/dt(fbugs) <- fbugs * growthfunc + k_sbugs_fbugs * sbugs - k_fbugs_sbugs * fbugs - k_fbugs_nbugs * fbugs
    d/dt(sbugs) <- k_fbugs_sbugs * fbugs + k_nbugs_sbugs * nbugs - k_sbugs_nbugs * sbugs - k_sbugs_fbugs * sbugs
    d/dt(nbugs) <- k_sbugs_nbugs * sbugs + k_fbugs_nbugs * fbugs - k_nbugs_sbugs * nbugs

    # Eq. 5: CFU counts see the culturable F + S states; Eq. 4: MPN counts
    # after resuscitation see the total F + S + N.
    log_cfu <- log(fbugs + sbugs)
    log_bacteria_total <- log(fbugs + sbugs + nbugs)
    log_cfu ~ add(addSd_log_cfu)
    log_bacteria_total ~ add(addSd_log_bacteria_total)
  })
}
