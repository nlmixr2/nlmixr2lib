Pertinez_2021_favipiravir <- function() {
  description <- paste(
    "One-compartment first-order-absorption population PK model for oral",
    "favipiravir (Wang 2020, Chinese adults with severe influenza) coupled to",
    "an empirical intracellular favipiravir ribofuranosyl-5'-triphosphate",
    "(FAVI-RTP) model scaled from in vitro MDCK-cell data (Pertinez 2021).",
    "Apparent clearance increases linearly with time since the first dose",
    "(6.14 percent per day, autoinduction). Intracellular FAVI-RTP (uM) is",
    "formed at kin x free plasma favipiravir (uM; fraction unbound 0.46) and",
    "eliminated first-order (kout 0.108 1/h); kin itself declines",
    "log-linearly with the free plasma concentration (kin = 0.088 - 0.012 x",
    "ln(C free)). Typical adult at 70 kg; plasma and intracellular",
    "concentrations in uM. The PK parameters and their between-subject",
    "variances are those of Wang 2020, which Pertinez 2021 used without",
    "refitting; the intracellular parameters have no between-subject",
    "variability."
  )
  reference <- paste(
    "Pertinez H, Rajoli RKR, Khoo SH, Owen A (2021). Pharmacokinetic",
    "modelling to estimate intracellular favipiravir",
    "ribofuranosyl-5'-triphosphate exposure to support posology for",
    "SARS-CoV-2. J Antimicrob Chemother 76(8):2121.",
    "doi:10.1093/jac/dkab135. Plasma PK model from: Wang Y, Zhong W, Salam",
    "A, et al. (2020). Phase 2a, open-label, dose-escalating, multi-center",
    "pharmacokinetic study of favipiravir (T-705) in combination with",
    "oseltamivir in patients with severe influenza. EBioMedicine 62:103125.",
    "doi:10.1016/j.ebiom.2020.103125."
  )
  vignette <- "Pertinez_2021_favipiravir"
  units <- list(time = "h", dosing = "mg", concentration = "uM")

  compartmentData <- list(
    depot = list(analyte = "favipiravir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "favipiravir", units = "mg", specimen = "plasma", verified = TRUE),
    cells_favipiravirtp = list(
      analyte = "favipiravir ribofuranosyl-5'-triphosphate (FAVI-RTP)",
      units = "uM",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Wang 2020 scaled CL/F (exponent 0.75) and V/F (exponent 1) to a",
        "70 kg reference a priori. Pertinez 2021 simulated without a body",
        "weight distribution, i.e. every subject at 70 kg (Methods, 'In vivo",
        "intracellular simulations'), so this model carries the 70 kg",
        "typical values only."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    age_range = "adults; median 63.5 years (IQR 53.5-70.5) in Wang 2020",
    weight_range = "not reported in Wang 2020; the simulation assumes 70 kg",
    sex_female_pct = 28.6,
    race_ethnicity = "Chinese",
    disease_state = "Hospitalised adults with severe influenza and respiratory failure (Wang 2020 PK population); the intracellular layer comes from in vitro Madin-Darby canine kidney (MDCK) cell data",
    dose_range = "Wang 2020: oral favipiravir 1600 mg / 600 mg or 1800 mg / 800 mg twice daily (loading / maintenance), 10 days. Pertinez 2021 simulations: 1600 mg twice daily on day 1, then 800 or 1200 mg twice daily for 9 days",
    regions = "China",
    notes = paste(
      "Pertinez 2021 fitted no human data. The plasma PK model is the",
      "favipiravir part of the Wang 2020 parent-metabolite population model",
      "(35 patients in the PK analysis, Wang 2020 Table 1); the",
      "intracellular FAVI-RTP parameters come from Pertinez 2021 fits to the",
      "MDCK-cell data of Smee et al. (see Pertinez_2021_favipiravir_mdck).",
      "The intracellular compartment represents 'cells of similar",
      "disposition to MDCK cells', not a measured human cell type."
    )
  )

  ini({
    # Plasma PK of favipiravir: Wang 2020 final estimates as quoted in
    # Pertinez 2021 Table 1 and used there without refitting.
    lka <- fixed(log(1.5)); label("Absorption rate constant (1/h)") # Pertinez Table 1 ka = 1.5; Wang 2020 Table 3 / $THETA(2)
    lcl <- fixed(log(2.96)); label("Apparent clearance CL/F at the first dose (L/h)") # Pertinez Table 1 CL/F = 2.96; Wang 2020 Table 3 / $THETA(3)
    lvc <- fixed(log(37.1)); label("Apparent volume of distribution V/F (L)") # Pertinez Table 1 V/F = 37.1; Wang 2020 Table 3 / $THETA(4)
    lfdepot <- fixed(log(1)); label("Relative bioavailability (fraction)") # Pertinez Table 1 F = 1 (fixed); Wang 2020 $THETA(1) '1 FIX'
    cl_time_slope <- fixed(0.0614); label("Fractional increase in CL/F per day since the first dose (1/day)") # Pertinez Table 1 and Eq 5: 6.14 % per day; Wang 2020 $THETA(7) with TIM_COV = TI_COV/24

    # Intracellular FAVI-RTP (Pertinez 2021 in vitro fits, Results).
    lkmet_favipiravirtp <- log(0.088); label("kin at a free favipiravir concentration of 1 uM (1/h)") # Figure 3 annotation 'Intercept (at 1uM) = 0.088'; Eq 6 kin_intercept
    cov_logc_kmet_favipiravirtp <- -0.012; label("Change in kin per unit ln(free favipiravir, uM) (1/h)") # Figure 3 annotation 'Slope = -0.012'; Eq 6 kin_slope
    lkel_favipiravirtp <- log(0.108); label("Intracellular FAVI-RTP elimination rate constant kout (1/h)") # Results: mean of the four Table 2 kout estimates = 0.108 1/h
    fu <- fixed(0.46); label("Fraction of favipiravir unbound in plasma (fraction)") # Methods: 'Fuplasma set at 0.46' (54 % plasma protein binding, ref 10)

    # Between-subject variances: Pertinez Table 1 = Wang 2020 Table 3 / $OMEGA
    etalfdepot ~ fixed(0.0921) # Pertinez Table 1 omega2 F = 0.0921
    etalka + etalvc ~ fixed(c(1.05, 0.23, 0.128)) # Pertinez Table 1 omega2 ka = 1.05, omega2 V/F = 0.128, covariance ka~V/F = 0.23
    etalcl ~ fixed(0.274) # Pertinez Table 1 omega2 CL/F = 0.274

    # Residual error: Wang 2020 favipiravir RUV on the log scale (variance
    # 0.470, $SIGMA 0.47 with Y = LOG(IPRED) + ERR(1)); SD = sqrt(0.470).
    expSd <- fixed(0.6856); label("Log-scale residual SD on plasma favipiravir (unitless)") # Wang 2020 Table 3 RUVFavi = 0.470 (variance); sqrt(0.470) = 0.6856
  })

  model({
    # Favipiravir molecular weight, g/mol (Wang 2020 control stream MOLP = 157.10)
    mw_favipiravir <- 157.10

    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    # Eq 5: CL = CL(day 0) x (1 + 0.0614 x days); continuous time in days as
    # in the Wang 2020 code (TIM_COV = TI_COV / 24)
    cl <- exp(lcl + etalcl) * (1 + cl_time_slope * t / 24)
    kel <- cl / vc

    kel_favipiravirtp <- exp(lkel_favipiravirtp)

    d/dt(depot) <- -ka * depot
    f(depot) <- exp(lfdepot + etalfdepot)
    d/dt(central) <- ka * depot - kel * central

    # Plasma favipiravir, mg/L -> uM
    Cc <- central / vc * 1000 / mw_favipiravir
    Cc_unbound <- fu * Cc

    # Eq 6 with the free plasma concentration in place of the medium
    # concentration: kin = ln(C) x kin_slope + kin_intercept. The formation
    # flux kin x C tends to 0 as C -> 0; the guard avoids log(0) before
    # absorption starts.
    if (Cc_unbound > 0) {
      kmet_favipiravirtp <- exp(lkmet_favipiravirtp) + cov_logc_kmet_favipiravirtp * log(Cc_unbound)
      rtp_formation <- kmet_favipiravirtp * Cc_unbound
    } else {
      kmet_favipiravirtp <- exp(lkmet_favipiravirtp)
      rtp_formation <- 0
    }

    # Eq 4: intracellular FAVI-RTP concentration (uM)
    d/dt(cells_favipiravirtp) <- rtp_formation - kel_favipiravirtp * cells_favipiravirtp
    Ccells_favipiravirtp <- cells_favipiravirtp

    Cc ~ lnorm(expSd)
  })
}
