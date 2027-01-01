Clewe_2016_rifampicin <- function() {
  description <- "Multistate Tuberculosis Pharmacometric (MTP) model for in vitro M. tuberculosis H37Rv natural growth (no drug effect): three bacterial states (fast-multiplying, slow-multiplying, non-multiplying) with Gompertz growth on F and time-varying F->S transfer (Clewe 2016; DDMODEL00000240, scenario 4 -- natural-growth backbone of the framework that the publication then couples with rifampicin exposure-response; the bundled .mod ships only the natural-growth scaffold)"
  reference <- paste(
    "Clewe O, Aulin L, Hu Y, Coates AR, Simonsson US. (2016).",
    "A multistate tuberculosis pharmacometric model: a framework for studying",
    "anti-tubercular drug effects in vitro.",
    "J Antimicrob Chemother 71(4):964-974.",
    "doi:10.1093/jac/dkv416.",
    "DDMORE Foundation Model Repository: DDMODEL00000240 (scenario 4)."
  )
  vignette <- "Clewe_2016_rifampicin"
  units <- list(
    time = "day",
    dosing = "(none; in vitro natural-growth scaffold, no drug effect encoded)",
    concentration = "CFU/mL (colony-forming units per mL of bacterial culture)"
  )
  ddmore_id <- "DDMODEL00000240"
  replicate_of <- NULL

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.

  compartmentData <- list(
    fbugs = list(
      analyte = "M. tuberculosis H37Rv fast-multiplying bacteria",
      units = NA_character_,
      specimen = "bile",
      verified = FALSE
    ),
    sbugs = list(
      analyte = "M. tuberculosis H37Rv slow-multiplying bacteria",
      units = NA_character_,
      specimen = "bile",
      verified = FALSE
    ),
    nbugs = list(
      analyte = "M. tuberculosis H37Rv non-multiplying bacteria",
      units = NA_character_,
      specimen = "bile",
      verified = FALSE
    )
  )

  covariateData <- list()

  population <- list(
    n_subjects = 12,
    n_studies = 1,
    age_range = "(not applicable; in vitro experiment)",
    weight_range = "(not applicable; in vitro experiment)",
    sex_female_pct = NULL,
    disease_state = "(in vitro M. tuberculosis H37Rv culture)",
    dose_range = "(no drug; natural-growth scaffold only)",
    notes = "In vitro time-kill experiments on Mycobacterium tuberculosis H37Rv (St George's University strain). The bundled DDMODEL00000240 .mod fits 12 replicate cultures (per the Output_real_MTP.lst ETABAR N = 12) followed for ~200 days under untreated growth conditions. Initial F (fast-multiplying), S (slow-multiplying) and N (non-multiplying) bacterial counts and the inter-state transfer rate constants are estimated from the CFU/mL trajectory; only IIV on initial F is identifiable. The Clewe 2016 publication then uses this scaffold + a separate rifampicin exposure-response layer (scenario 4 in Model_Accomodations.txt), but the rifampicin layer is NOT shipped in the DDMORE bundle; the model file therefore contains only the natural-growth scaffold."
  )

  paper_specific_parameters <- c(
    "lk_fbugs_nbugs",
    "lk_sbugs_fbugs",
    "lk_sbugs_nbugs",
    "lk_nbugs_sbugs",
    "lk_fbugs_sbugs_time_slope"
  )

  ini({
    # All values are FINAL PARAMETER ESTIMATES from
    # Output_real_MTP.lst lines 386-411 (post `MINIMIZATION SUCCESSFUL`,
    # FOCE; per the DDMORE-source convention final estimates are read from the .lst).
    # The Clewe 2016 publication was not available when this model was
    # built; values therefore have not been cross-checked against the
    # paper's printed tables.

    lkgrow <- log(0.206)
    label("Growth rate of fast-multiplying bacteria (1/day)")
    # Output_real_MTP.lst TH 1 = 2.06E-01; .mod $THETA(1) = 0.206361 (kG).

    lk_fbugs_sbugs_time_slope <- log(0.166 / 100)
    label("Slope of time-varying F->S transfer; kFSLIN, scaled /100 in .mod (1/day^2)")
    # Output_real_MTP.lst TH 2 = 1.66E-01; .mod $THETA(2) = 0.1657 with KFSLIN = THETA(2)/100.

    lk_fbugs_nbugs <- log(0.897 / 1e6)
    label("Transfer rate F->N; kFN, scaled /1e6 in .mod (1/day)")
    # Output_real_MTP.lst TH 3 = 8.97E-01; .mod $THETA(3) = 0.9 with KFN = THETA(3)/1e6.

    lk_sbugs_fbugs <- log(0.145 / 10)
    label("Transfer rate S->F; kSF, scaled /10 in .mod (1/day)")
    # Output_real_MTP.lst TH 4 = 1.45E-01; .mod $THETA(4) = 0.14478 with KSF = THETA(4)/10.

    lk_sbugs_nbugs <- log(0.186)
    label("Transfer rate S->N; kSN (1/day)")
    # Output_real_MTP.lst TH 5 = 1.86E-01; .mod $THETA(5) = 0.185568.

    lk_nbugs_sbugs <- log(0.123 / 100)
    label("Transfer rate N->S; kNS, scaled /100 in .mod (1/day)")
    # Output_real_MTP.lst TH 6 = 1.23E-01; .mod $THETA(6) = 0.1227 with KNS = THETA(6)/100.

    lbmax <- log(242 * 1e6)
    label("System carrying capacity; Bmax, scaled *1e6 in .mod (CFU/mL)")
    # Output_real_MTP.lst TH 7 = 2.42E+02; .mod $THETA(7) = 241.6170 with BMAX = THETA(7)*1e6.

    lrbase_fbugs <- log(4.10)
    label("Typical initial F (fast-multiplying) bacterial count (CFU/mL)")
    # Output_real_MTP.lst TH 8 = 4.10E+00; .mod $THETA(8) = 4.109880.

    lrbase <- log(9770)
    label("Typical initial S (slow-multiplying) bacterial count (CFU/mL)")
    # Output_real_MTP.lst TH 9 = 9.77E+03; .mod $THETA(9) = 9770.730.

    # IIV on log(F0). NONMEM `F0 = TVF0 * EXP(ETA(1))` puts ETA on log scale,
    # so etalf0 ~ var translates the diagonal $OMEGA verbatim.
    etalrbase_fbugs ~ 22.4
    # Output_real_MTP.lst OMEGA ETA1 = 2.24E+01 (variance, log-scale);
    # very wide IIV -- etabar p-value 0.06, 41% etashrink -- see vignette Errata.

    # Residual error: NONMEM `IPRED = LOG(F+S); Y = IPRED + EPS(1)` with
    # SIGMA = 0.160 (variance on log-scale residual), an additive error on
    # log-transformed CFU: log-normal with SD sqrt(0.160) = 0.400.
    expSd <- sqrt(0.160)
    label("Residual SD on the log scale, culturable CFU (F+S) (unitless)")
    # Output_real_MTP.lst SIGMA EPS1 = 1.60E-01 (variance);
    # expSd = sqrt(0.160) = 0.4 on the log scale.
  })

  model({
    # Derived rate constants in absolute units (back out the .mod's
    # /100, /10, /1e6, *1e6 NONMEM-bookkeeping scalings).
    kgrow     <- exp(lkgrow)
    k_fbugs_sbugs_time_slope <- exp(lk_fbugs_sbugs_time_slope)
    k_fbugs_nbugs    <- exp(lk_fbugs_nbugs)
    k_sbugs_fbugs    <- exp(lk_sbugs_fbugs)
    k_sbugs_nbugs    <- exp(lk_sbugs_nbugs)
    k_nbugs_sbugs    <- exp(lk_nbugs_sbugs)
    bmax   <- exp(lbmax)
    rbase_fbugs     <- exp(lrbase_fbugs + etalrbase_fbugs)
    rbase     <- exp(lrbase)

    # Initial bacterial population (CFU/mL).
    fbugs(0) <- rbase_fbugs
    sbugs(0) <- rbase
    nbugs(0) <- 0.00001

    # Gompertz growth of F bacteria; clamp to non-negative when the
    # combined population exceeds Bmax (population at carrying capacity
    # cannot grow further). Matches .mod $DES `IF(GROWTHFUNC.LT.0) GROWTHFUNC=0`.
    total      <- fbugs + sbugs + nbugs
    growthfunc <- kgrow * log(bmax / total)
    growthfunc <- max(growthfunc, 0)

    # Time-varying F->S transfer rate (kFS = kFSLIN * t).
    k_fbugs_sbugs <- k_fbugs_sbugs_time_slope * t

    # Three-state ODE system from .mod $DES.
    d/dt(fbugs) <- fbugs * growthfunc + k_sbugs_fbugs * sbugs - k_fbugs_sbugs * fbugs - k_fbugs_nbugs * fbugs
    d/dt(sbugs) <- k_fbugs_sbugs * fbugs + k_nbugs_sbugs * nbugs - k_sbugs_nbugs * sbugs - k_sbugs_fbugs * sbugs
    d/dt(nbugs) <- k_sbugs_nbugs * sbugs + k_fbugs_nbugs * fbugs - k_nbugs_sbugs * nbugs

    # Observation: culturable CFU = F + S (matches IPRED = LOG(A(1)+A(2))
    # in .mod $ERROR; non-multiplying N bacteria do not form colonies).
    cfu <- fbugs + sbugs
    cfu ~ lnorm(expSd)
  })
}
