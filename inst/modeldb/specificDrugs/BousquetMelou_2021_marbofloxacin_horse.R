BousquetMelou_2021_marbofloxacin_horse <- function() {
  description <- paste(
    "Preclinical (horse). Two-compartment linear intravenous population",
    "pharmacokinetic model for marbofloxacin (MBX) in horses, parameterised",
    "per kg body weight with a full 4x4 between-subject covariance matrix and",
    "proportional residual error, developed as a five-site VetCAST",
    "meta-analysis (n = 131 horses, 2 or 10 mg/kg IV) to determine equine",
    "PK/PD cut-off values (Bousquet-Melou 2021)."
  )
  reference <- paste(
    "Bousquet-Melou A, Schneider M, El Garch F, Broussou DC, Ferran AA,",
    "Lallemand EA, Triboulloy C, Damborg P, Toutain P-L. Determination of the",
    "pharmacokinetic-pharmacodynamic cut-off values of marbofloxacin in horses",
    "to support the establishment of a clinical breakpoint for antimicrobial",
    "susceptibility testing. Equine Vet J. 2021;53:1047-1055.",
    "doi:10.1111/evj.13385"
  )
  vignette <- "BousquetMelou_2021_marbofloxacin_horse"
  dosing <- c("central")

  # All structural volumes (L/kg) and clearances (L/kg/h) are parameterised per
  # kilogram of body weight, matching Bousquet-Melou 2021 Table 2. Supplying
  # intravenous doses in mg/kg into `central` yields `Cc = central / vc` directly
  # in mg/L = ug/mL without any unit conversion factor.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte  = "marbofloxacin",
      units    = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte  = "marbofloxacin",
      units    = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  # Section 2.3 (p. 1049-1050): "No covariate was included in the final model,
  # as the computed PK/PD_CO was expected to cover all sources of biological
  # variability across horses."
  covariateData <- list()

  # Covariates screened on plasma clearance (Section 2.3 and Section 3) and
  # excluded from the final covariate-free model used for Monte Carlo PK/PD
  # cut-off simulations.
  covariatesDataExcluded <- list(
    DIS_HEALTHY = list(
      description = "Health status indicator (healthy control/nonclinical vs clinical/treatment)",
      units       = "(binary)",
      type        = "binary",
      notes       = paste(
        "Screened on CL via a fractional model (Equation 3, p. 1050; 60 control/nonclinical",
        "vs 70 clinical/treatment horses, n = 130 recorded in Table 1). Significant (P < 0.05):",
        "clearance was reduced by 23.4% in diseased horses (0.197 vs 0.256 L/kg/h), lowering",
        "BSV on CL from 42% to 21.5%. Intentionally excluded from the final model so the",
        "single VetCAST PK/PD cut-off encompasses the full equine population."
      )
    ),
    WT = list(
      description = "Body weight",
      units       = "kg",
      type        = "continuous",
      notes       = paste(
        "Screened on per-kg CL via a power model scaled to 500 kg (Equation 4, p. 1050;",
        "n = 127 recorded, site means 397-596 kg in Table 1). Not significant by AIC and",
        "excluded from the final model. Whole-animal volumes and clearances are already",
        "proportional to body weight through the per-kg parameterisation."
      )
    ),
    AGE = list(
      description = "Age",
      units       = "years",
      type        = "continuous",
      notes       = paste(
        "Screened on CL via a power model scaled to 7 years (Section 2.3, p. 1050;",
        "n = 97 recorded, site means 8.1-15.8 years in Table 1). Not significant by AIC."
      )
    ),
    SEXF = list(
      description = "Sex (female, gelding, intact male)",
      units       = "(categorical)",
      type        = "categorical",
      notes       = paste(
        "Screened on CL as a three-level categorical covariate using two dummy variables",
        "(Section 2.3, p. 1050; n = 129 recorded: 68 female, 48 gelding, 13 male in Table 1).",
        "Not significant by AIC."
      )
    ),
    DOSE = list(
      description = "Administered intravenous dose level (2 vs 10 mg/kg)",
      units       = "mg/kg",
      type        = "categorical",
      notes       = paste(
        "Screened on CL via a two-level fractional model (2 mg/kg, n = 119 vs 10 mg/kg,",
        "n = 12; Section 2.3, p. 1050). Not significant by AIC, confirming linear disposition",
        "across 2-10 mg/kg."
      )
    ),
    STUDY = list(
      description = "Data collection site (Montreal, Toulouse 1, Utrecht, Vienna, Toulouse 2)",
      units       = "(categorical)",
      type        = "categorical",
      notes       = paste(
        "Screened on CL as a five-level categorical covariate using four dummy variables",
        "(Section 2.3, p. 1050; Table 1). Not significant by AIC."
      )
    )
  )

  population <- list(
    species             = "horse (Equus caballus)",
    n_subjects          = 131L,
    n_studies           = 5L,
    age_mean_by_site    = "8.1-15.8 years across the five sites (n = 97 recorded; Montreal 9.9, Toulouse 1 10.5, Utrecht 13.9, Vienna 8.1, Toulouse 2 15.8 years)",
    weight_mean_by_site = "397-596 kg across the five sites (n = 127 recorded; Montreal 482, Toulouse 1 397, Utrecht 596, Vienna 401, Toulouse 2 564 kg)",
    sex_female_pct      = 52.7,
    sex_breakdown       = "n = 129 recorded: 68 female (52.7%), 48 gelding (37.2%), 13 male (10.1%); 2 missing",
    disease_state       = "Pooled healthy control/nonclinical horses (n = 60 in Table 1; Discussion text notes 61) and clinical/treatment horses given off-label marbofloxacin for curative therapy (e.g., lung or musculoskeletal conditions) or surgical prophylaxis (n = 70); health status recorded for 130 of 131 horses",
    dose_range          = "2 mg/kg IV (n = 119; Marbocyl 10% injectable) or 10 mg/kg IV (n = 12, Toulouse 2; Forcyl 160 mg/mL injectable) into the right jugular vein",
    regions             = "Canada (Montreal, n = 44), France (Toulouse 1, n = 58; Toulouse 2, n = 12), Netherlands (Utrecht, n = 9), Austria (Vienna, n = 8)",
    sampling            = "5-6 venous samples per horse from the left jugular vein: pre-dose and ~1.5, 3, 5, 7, and 19.5 h (2 mg/kg, n = 119); pre-dose and 0.5, 1, 3, 5, 7, and 24 h (10 mg/kg, n = 12). Single-laboratory validated HPLC assay, LOQ = 0.01 ug/mL, no BLQ observations.",
    notes               = "Pooled five-site VetCAST meta-analysis (Table 1, p. 1049; data collected 2001-2013) fitted in Phoenix NLME v8.1 (FOCE ELS). Equine plasma protein binding of marbofloxacin is <5% and was treated as negligible (fu = 1) in fAUC/MIC cut-off computations."
  )

  ini({
    # Structural PK parameters -- Bousquet-Melou 2021 Table 2 (p. 1053)
    # Two-compartment IV model parameterised per kg body weight.
    lvc <- log(1.09);  label("Weight-normalized central volume of distribution V1 (L/kg)")     # Table 2, p. 1053: tvV1 = 1.09 L/kg (CV 4.07%, 95% CI 1.00-1.17)
    lvp <- log(0.554); label("Weight-normalized peripheral volume of distribution V2 (L/kg)")  # Table 2, p. 1053: tvV2 = 0.554 L/kg (CV 3.94%, 95% CI 0.511-0.596)
    lcl <- log(0.226); label("Weight-normalized plasma clearance CL (L/kg/h)")                 # Table 2, p. 1053: tvCl = 0.226 L/kg/h (CV 3.69%, 95% CI 0.210-0.242)
    lq  <- log(0.133); label("Weight-normalized intercompartmental clearance Q (L/kg/h)")      # Table 2, p. 1053: tvQ = 0.133 L/kg/h (CV 9.57%, 95% CI 0.108-0.158)

    # Between-subject variability -- Bousquet-Melou 2021 Table 2 (p. 1053)
    # Full 4x4 OMEGA covariance block in order (nV1, nV2, nCl, nQ).
    # Exponential BSV: CV(%) = 100 * sqrt(exp(omega^2) - 1) gives
    # 25.31%, 26.59%, 41.75%, and 60.25% (Table 2: 25.31, 26.58, 41.76, 60.25%).
    etalvc + etalvp + etalcl + etalq ~ c(
      0.0621,
      0.0425, 0.0683,
      0.0328, 0.0897, 0.1607,
      0.0077, 0.0995, 0.1538, 0.3097
    )  # Table 2, p. 1053: Omega block in order nV1, nV2, nCl, nQ (all shrinkages < 0.26)

    # Residual unexplained variability -- Bousquet-Melou 2021 Table 2 (p. 1053)
    # Multiplicative (proportional) error model; additive term was not
    # significantly different from 0 (Section 2.3, p. 1049).
    propSd <- 0.129; label("Proportional residual error (fraction)")  # Table 2, p. 1053: stdev0 = 0.129 (CV 1.33%, 95% CI 0.126-0.132; Residual error CV 12.900%; prose rounds to 12%)
  })

  model({
    # 1. Individual parameters (exponential BSV, Section 2.3)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    cl <- exp(lcl + etalcl)
    q  <- exp(lq  + etalq)

    # 2. Micro-constants (two-compartment IV model, Figure 1)
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 3. ODE system (amounts in mg/kg; volumes in L/kg; clearances in L/kg/h)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Observation and proportional residual error
    # (mg/kg) / (L/kg) = mg/L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
