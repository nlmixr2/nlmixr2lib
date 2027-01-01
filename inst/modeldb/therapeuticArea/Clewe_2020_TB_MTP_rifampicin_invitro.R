Clewe_2020_TB_MTP_rifampicin_invitro <- function() {
  description <- paste(
    "In vitro (M. tuberculosis H37Rv, 100-day stationary-phase culture).",
    "Multistate Tuberculosis Pharmacometric (MTP) model with rifampicin",
    "exposure-response, fitted jointly to colony-forming-unit (CFU) counts",
    "and to most-probable-number (MPN) counts after resuscitation with",
    "Rpf-containing culture supernatant. Cultures grow drug-free for 100",
    "days (Gompertz growth of the fast-multiplying state towards a",
    "stationary-culture carrying capacity) and are then exposed for 5 days",
    "to static rifampicin (12.5, 25 or 50 mg/L). Rifampicin inhibits",
    "fast-multiplying growth linearly and kills the fast-, slow- and",
    "non-multiplying states through Emax functions; the CFU + MPN refit",
    "re-estimated the slow-state Emax and replaced the Clewe 2016 linear",
    "non-multiplying kill with an Emax function. CFU observes F + S and MPN",
    "observes F + S + N."
  )
  reference <- paste(
    "Clewe O, Faraj A, Hu Y, Coates ARM, Simonsson USH. (2020).",
    "A model-based analysis identifies differences in phenotypic resistance",
    "between in vitro and in vivo: implications for translational medicine",
    "within tuberculosis. J Pharmacokinet Pharmacodyn 47(5):421.",
    "doi:10.1007/s10928-020-09694-0.",
    "Final model code: Electronic Supplementary Material, S2 NMcode;",
    "final estimates: Table 1 (CFU + MPN column).",
    "Natural-growth and held-constant drug-effect parameters from Clewe O,",
    "Aulin L, Hu Y, Coates AR, Simonsson US. (2016). J Antimicrob Chemother",
    "71(4):964-974. doi:10.1093/jac/dkv416."
  )
  vignette <- "Clewe_2020_TB_MTP_phenotypic_resistance"
  units <- list(
    time = "day",
    dosing = "(none; rifampicin enters as the static medium concentration CONC_RIFAMPICIN_MGL, mg/L)",
    concentration = paste(
      "bacteria/mL; log_cfu and log_total_bacteria are natural logs of CFU/mL and of",
      "the MPN count per mL"
    )
  )

  paper_specific_parameters <- c(
    "lfd_ec50",
    "lfd_emax",
    "lnd_ec50",
    "lnd_emax",
    "lsd_ec50",
    "lsd_emax",
    "lk_fbugs_nbugs",
    "lk_sbugs_fbugs",
    "lk_sbugs_nbugs",
    "lk_nbugs_sbugs",
    "lk_fbugs_sbugs_time_slope"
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

  covariateData <- list(
    CONC_RIFAMPICIN_MGL = list(
      description = "Rifampicin concentration in the culture medium (mg/L)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "0 before rifampicin is added at day 100 and the nominal 12.5, 25 or",
        "50 mg/L afterwards. The S2 NMcode carries rifampicin in a fourth",
        "compartment dosed with AMT = CONC at day 100 and a degradation rate",
        "KDEG = 0 (held constant), i.e. a constant concentration from the",
        "addition onwards; a time-varying covariate reproduces that exactly."
      ),
      source_name = "CONC / CRIF (S2 NMcode; dataset S7)"
    )
  )

  population <- list(
    species = "in vitro (M. tuberculosis H37Rv)",
    n_subjects = 8L,
    n_studies = 1L,
    disease_state = paste(
      "M. tuberculosis H37Rv grown without disturbance for 100 days into",
      "stationary phase, then exposed to rifampicin for 5 days."
    ),
    dose_range = "Static rifampicin 0 (control), 12.5, 25 and 50 mg/L from day 100 to day 105",
    notes = paste(
      "Supplementary dataset S7: two drug-free control cultures and two",
      "cultures per rifampicin concentration, each assessed at day 105 by",
      "both CFU and MPN counting."
    )
  )

  ini({
    # Natural-growth parameters carried from Clewe 2016 (Table 1 footnote b),
    # with the S2 NMcode scaling factors applied.
    lkgrow <- fixed(log(0.206359))
    label("Growth rate of the fast-multiplying state kG (1/day)") # S2 NMcode THETA(1) = 0.206359; Table 1 kG = 0.206

    lk_fbugs_sbugs_time_slope <- fixed(log(0.165741 / 100))
    label("Slope of the time-dependent F->S transfer rate kFSlin (1/day^2)") # S2 NMcode THETA(2) = 0.165741, /100; Table 1 kFSLin = 0.166 x 10^-2

    lk_fbugs_nbugs <- fixed(log(0.897017 / 1e6))
    label("First-order F->N transfer rate kFN (1/day)") # S2 NMcode THETA(3) = 0.897017, /1000000; Table 1 kFN = 0.897 x 10^-6

    lk_sbugs_fbugs <- fixed(log(0.144782 / 10))
    label("First-order S->F transfer rate kSF (1/day)") # S2 NMcode THETA(4) = 0.144782, /10; Table 1 kSF = 0.0145

    lk_sbugs_nbugs <- fixed(log(0.185543))
    label("First-order S->N transfer rate kSN (1/day)") # S2 NMcode THETA(5) = 0.185543; Table 1 kSN = 0.186

    lk_nbugs_sbugs <- fixed(log(0.122668 / 100))
    label("First-order N->S transfer rate kNS (1/day)") # S2 NMcode THETA(6) = 0.122668, /100; Table 1 kNS = 0.123 x 10^-2

    lrbase_fbugs <- fixed(log(4.1044))
    label("Initial fast-multiplying bacterial number F0 (cells/mL)") # S2 NMcode THETA(7) = 4.1044; Table 1 F0 = 4.11

    lrbase <- fixed(log(9770.73))
    label("Initial slow-multiplying bacterial number S0 (cells/mL)") # S2 NMcode THETA(8) = 9770.73; Table 1 S0 = 9770

    lbmax <- fixed(log(46.03 * 1e6))
    label("Carrying capacity of the stationary-phase cultures Bmax,stationary (cells/mL)") # S2 NMcode THETA(9) = 46.03, *1000000; Table 1 Bmax,stationary (CFU + MPN) = 46 x 10^6

    # Rifampicin exposure-response (Table 1, CFU + MPN column).
    lslope_inhibition_growth_fbugs <- fixed(log(0.017))
    label("Linear rifampicin inhibition of fast-multiplying growth FGk (L/mg)") # Table 1 FGk = 0.017; S2 NMcode THETA(11)

    lfd_emax <- fixed(log(2.15))
    label("Maximal rifampicin kill rate of the fast-multiplying state FDEmax (1/day)") # Table 1 FDEmax = 2.15; S2 NMcode THETA(12)

    lfd_ec50 <- fixed(log(0.52))
    label("Rifampicin concentration at half FDEmax FDEC50 (mg/L)") # Table 1 FDEC50 = 0.52; S2 NMcode THETA(13)

    lsd_emax <- log(2.11)
    label("Maximal rifampicin kill rate of the slow-multiplying state SDEmax (1/day)") # Table 1 SDEmax (CFU + MPN) = 2.11, RSE 6

    lsd_ec50 <- fixed(log(13.4))
    label("Rifampicin concentration at half SDEmax SDEC50 (mg/L)") # Table 1 SDEC50 = 13.4; S2 NMcode THETA(15)

    lnd_emax <- log(2.58)
    label("Maximal rifampicin kill rate of the non-multiplying state NDEmax (1/day)") # Table 1 NDEmax (CFU + MPN) = 2.58, RSE 16.4

    lnd_ec50 <- log(39.42)
    label("Rifampicin concentration at half NDEmax NDEC50 (mg/L)") # Table 1 NDEC50 (CFU + MPN) = 39.42, RSE 34.5

    # The S2 NMcode carries OMEGA 0 on F0, so the model has no
    # interindividual variability. One additive residual on the natural-log
    # scale is shared by the CFU and MPN observations (Y = IPRED + EPS(1));
    # nlmixr2 needs one residual parameter per endpoint, so both carry it.
    addSd_log_cfu <- 0.793
    label("Additive residual SD on natural-log CFU, shared with MPN in the source (ln CFU/mL)") # Table 1 epsilon (CFU + MPN) = 79.3, RSE 22.8, on the SD scale

    addSd_log_bacteria_total <- 0.793
    label("Additive residual SD on natural-log total bacterial number (MPN), shared with CFU in the source (ln cells/mL)") # Table 1 epsilon (CFU + MPN) = 79.3; same EPS(1) as the CFU observations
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
    bmax <- exp(lbmax)
    slope_inhibition_growth_fbugs <- exp(lslope_inhibition_growth_fbugs)
    fd_emax <- exp(lfd_emax)
    fd_ec50 <- exp(lfd_ec50)
    sd_emax <- exp(lsd_emax)
    sd_ec50 <- exp(lsd_ec50)
    nd_emax <- exp(lnd_emax)
    nd_ec50 <- exp(lnd_ec50)

    fbugs(0) <- rbase_fbugs
    sbugs(0) <- s0
    nbugs(0) <- 0.00001

    # Gompertz growth of the F state, floored at zero (S2 NMcode $DES).
    total <- fbugs + sbugs + nbugs
    growthfunc <- max(kgrow * log(bmax / total), 0)
    k_fbugs_sbugs <- k_fbugs_sbugs_time_slope * t

    # Rifampicin effects (Eqs. 6-8 and S2 NMcode $DES): linear inhibition of
    # F growth floored at zero, Emax kill of F, S and N.
    crif <- CONC_RIFAMPICIN_MGL
    efg <- max(1 - slope_inhibition_growth_fbugs * crif, 0)
    efd <- fd_emax * crif / (fd_ec50 + crif)
    esd <- sd_emax * crif / (sd_ec50 + crif)
    end_rif <- nd_emax * crif / (nd_ec50 + crif)

    d/dt(fbugs) <- fbugs * efg * growthfunc + k_sbugs_fbugs * sbugs - k_fbugs_sbugs * fbugs - k_fbugs_nbugs * fbugs - efd * fbugs
    d/dt(sbugs) <- k_fbugs_sbugs * fbugs + k_nbugs_sbugs * nbugs - k_sbugs_nbugs * sbugs - k_sbugs_fbugs * sbugs - esd * sbugs
    d/dt(nbugs) <- k_sbugs_nbugs * sbugs + k_fbugs_nbugs * fbugs - k_nbugs_sbugs * nbugs - end_rif * nbugs

    log_cfu <- log(fbugs + sbugs)
    log_bacteria_total <- log(fbugs + sbugs + nbugs)
    log_cfu ~ add(addSd_log_cfu)
    log_bacteria_total ~ add(addSd_log_bacteria_total)
  })
}
