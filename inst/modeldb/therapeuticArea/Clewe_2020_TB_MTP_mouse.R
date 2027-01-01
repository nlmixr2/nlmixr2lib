Clewe_2020_TB_MTP_mouse <- function() {
  description <- paste(
    "Preclinical (BALB/c mouse). Multistate Tuberculosis Pharmacometric",
    "(MTP) model for 14 weeks of drug-free natural growth of",
    "M. tuberculosis H37Rv in the lungs, fitted jointly to colony-forming-unit",
    "(CFU) counts and to most-probable-number (MPN) counts after",
    "resuscitation with Rpf-containing culture supernatant. Three bacterial",
    "states (fast-, slow- and non-multiplying, F/S/N); in vivo the F state",
    "grows exponentially (no carrying capacity) and the F->S transfer rises",
    "linearly with time. CFU observes F + S and MPN observes F + S + N. The",
    "transfer rates were re-estimated from the mouse data and differ",
    "markedly from the in vitro values, giving a larger non-multiplying",
    "(persister) fraction in vivo."
  )
  reference <- paste(
    "Clewe O, Faraj A, Hu Y, Coates ARM, Simonsson USH. (2020).",
    "A model-based analysis identifies differences in phenotypic resistance",
    "between in vitro and in vivo: implications for translational medicine",
    "within tuberculosis. J Pharmacokinet Pharmacodyn 47(5):421.",
    "doi:10.1007/s10928-020-09694-0.",
    "Final model code: Electronic Supplementary Material, S3 NMcode;",
    "final estimates: Table 2 (CFU + MPN column)."
  )
  vignette <- "Clewe_2020_TB_MTP_phenotypic_resistance"
  units <- list(
    time = "day",
    dosing = "(none; drug-free natural growth)",
    concentration = paste(
      "bacteria/mL of lung homogenate; log_cfu and log_total_bacteria are natural logs",
      "of the CFU and MPN counts"
    )
  )

  compartmentData <- list(
    fbugs = list(
      analyte = "M. tuberculosis H37Rv fast-multiplying bacteria",
      units = "bacteria/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    sbugs = list(
      analyte = "M. tuberculosis H37Rv slow-multiplying bacteria",
      units = "bacteria/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    nbugs = list(
      analyte = "M. tuberculosis H37Rv non-multiplying bacteria",
      units = "bacteria/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (BALB/c)",
    n_subjects = 76L,
    n_studies = 1L,
    disease_state = paste(
      "BALB/c mice infected with M. tuberculosis H37Rv, untreated, followed",
      "for 14 weeks; lungs homogenised and cultured for CFU and for MPN after",
      "Rpf resuscitation."
    ),
    dose_range = "(no drug)",
    notes = paste(
      "Supplementary dataset S8: 76 mice, one lung homogenate each; 64 CFU",
      "counts (8 mice at each of days 0, 14, 28, 42, 56, 70, 84 and 98) and",
      "12 MPN counts (3 mice at each of days 14, 42, 70 and 84). The Methods",
      "text describes four mice at days 14, 28 and 42 and ten at days 84 and",
      "98; the dataset counts are given here."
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
    lkgrow <- log(2.61529)
    label("Exponential growth rate of the fast-multiplying state kG (1/day)") # S3 NMcode THETA(1) = 2.61529; Table 2 kG (CFU + MPN) = 2.62, RSE 8

    lk_fbugs_sbugs_time_slope <- log(0.316054)
    label("Slope of the time-dependent F->S transfer rate kFSlin (1/day^2)") # S3 NMcode THETA(2) = 0.316054; Table 2 kFSLin (CFU + MPN) = 0.316, RSE 22

    lk_fbugs_nbugs <- log(1.74671)
    label("First-order F->N transfer rate kFN (1/day)") # S3 NMcode THETA(3) = 1.74671; Table 2 kFN (CFU + MPN) = 1.75, RSE 12

    lk_sbugs_fbugs <- fixed(log(1.81892))
    label("First-order S->F transfer rate kSF (1/day)") # S3 NMcode THETA(4) = 1.81892 FIX; Table 2 kSF (CFU + MPN) = 1.82, carried from the CFU-only fit

    lk_sbugs_nbugs <- log(0.183026)
    label("First-order S->N transfer rate kSN (1/day)") # S3 NMcode THETA(5) = 0.183026; Table 2 kSN (CFU + MPN) = 0.183, RSE 18

    lk_nbugs_sbugs <- log(0.490188 / 100)
    label("First-order N->S transfer rate kNS (1/day)") # S3 NMcode THETA(6) = 0.490188, KNS = THETA(6)/100; Table 2 kNS (CFU + MPN) = 0.49 x 10^-2, RSE 16

    lrbase_fbugs <- fixed(log(558.008))
    label("Initial fast-multiplying bacterial number F0 (cells/mL)") # S3 NMcode THETA(7) = 558.008 FIX; Table 2 F0 = 558, footnote c (from the CFU-only fit)

    lrbase <- fixed(log(22528))
    label("Initial slow-multiplying bacterial number S0 (cells/mL)") # S3 NMcode THETA(8) = 22528 FIX; Table 2 S0 = 22,500, footnote c (from the CFU-only fit)

    # The S3 NMcode carries OMEGA 0 on F0, so the model has no
    # interindividual variability. One additive residual on the natural-log
    # scale is shared by the CFU and MPN observations (Y = IPRED + EPS(1));
    # nlmixr2 needs one residual parameter per endpoint, so both carry it.
    addSd_log_cfu <- sqrt(0.136238)
    label("Additive residual SD on natural-log CFU, shared with MPN in the source (ln CFU/mL)") # S3 NMcode SIGMA = 0.136238 (variance); sqrt = 0.369 = Table 2 epsilon (CFU + MPN) 36.9

    addSd_log_bacteria_total <- sqrt(0.136238)
    label("Additive residual SD on natural-log total bacterial number (MPN), shared with CFU in the source (ln cells/mL)") # S3 NMcode SIGMA = 0.136238 (variance); same EPS(1) as the CFU observations
  })

  model({
    kgrow <- exp(lkgrow)
    k_fbugs_sbugs_time_slope <- exp(lk_fbugs_sbugs_time_slope)
    k_fbugs_nbugs <- exp(lk_fbugs_nbugs)
    k_sbugs_fbugs <- exp(lk_sbugs_fbugs)
    k_sbugs_nbugs <- exp(lk_sbugs_nbugs)
    k_nbugs_sbugs <- exp(lk_nbugs_sbugs)
    rbase_fbugs <- exp(lrbase_fbugs)
    s0 <- exp(lrbase)

    fbugs(0) <- rbase_fbugs
    sbugs(0) <- s0
    nbugs(0) <- 0.00001

    # Linearly time-dependent F->S transfer, time in days since infection.
    k_fbugs_sbugs <- k_fbugs_sbugs_time_slope * t

    # Eqs. 9-11 as coded in S3 NMcode: exponential growth of F
    # (GROWTHFUNC = KG); no N->F transfer.
    d/dt(fbugs) <- fbugs * kgrow + k_sbugs_fbugs * sbugs - k_fbugs_sbugs * fbugs - k_fbugs_nbugs * fbugs
    d/dt(sbugs) <- k_fbugs_sbugs * fbugs + k_nbugs_sbugs * nbugs - k_sbugs_nbugs * sbugs - k_sbugs_fbugs * sbugs
    d/dt(nbugs) <- k_sbugs_nbugs * sbugs + k_fbugs_nbugs * fbugs - k_nbugs_sbugs * nbugs

    log_cfu <- log(fbugs + sbugs)
    log_bacteria_total <- log(fbugs + sbugs + nbugs)
    log_cfu ~ add(addSd_log_cfu)
    log_bacteria_total ~ add(addSd_log_bacteria_total)
  })
}
