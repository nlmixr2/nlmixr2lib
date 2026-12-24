Krohmer_2025_atorvastatin <- function() {
  description <- paste(
    "Two-compartment semi-mechanistic population PK model for atorvastatin",
    "with CYP3A4 enzyme-turnover modulation by short-course ritonavir in",
    "healthy volunteers (Krohmer et al., 2025)."
  )
  reference <- paste(
    "Krohmer E, Rohr BS, Stoll F, et al. (2025) Influence of a Short Course",
    "of Ritonavir Used as Booster in Antiviral Therapies Against SARS-CoV-2",
    "on the Exposure of Atorvastatin and Rosuvastatin.",
    "Cardiovasc Drugs Ther 39(2):325-335.",
    "doi:10.1007/s10557-023-07538-w"
  )
  vignette <- "Krohmer_2025_atorvastatin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    CONMED_RTV = list(
      description        = "Time-varying binary impulse indicator for ritonavir 100 mg twice-daily dosing events",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (no ritonavir dosing event)",
      notes              = paste(
        "Time-varying binary indicator set to 1 during a 1-hour pulse [t_rtv, t_rtv + 1 h)",
        "at each ritonavir 100 mg twice-daily administration and 0 otherwise; solve with",
        "piecewise-constant interpolation (covsInterpolation = 'locf'). In Online Resource 3,",
        "the authors encoded this pulse via a zero-derivative state d/dt(RTV_adminis) = 0.",
        "Zero-order atorvastatin absorption duration (tabs = 1.20 h at baseline; prolonged",
        "by factor RTVeffect,tabs = 1.71 to 2.052 h during ritonavir treatment, Online",
        "Resource Table 1) is supplied in the dosing event table by pulsing the depot state",
        "to +dose/tabs at t_dose and returning it to 0 (-dose/tabs) at t_dose + tabs."
      ),
      source_name        = "RTV_adminis"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte  = "atorvastatin",
      units    = "mg/h",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte  = "atorvastatin",
      units    = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte  = "atorvastatin",
      units    = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    enzyme_liver = list(
      analyte  = "CYP3A4 (hepatic), relative to baseline",
      units    = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_gut = list(
      analyte  = "CYP3A4 (gut wall), relative to baseline",
      units    = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 8L,
    n_studies      = 1L,
    age_range      = "20-58 years",
    age_median     = "25 years",
    bmi_mean_sd    = "24.3 +/- 2.46 kg/m^2",
    sex_female_pct = 87.5,
    race_ethnicity = c(White = 100),
    disease_state  = "healthy volunteers",
    dose_range     = "10 mg oral single dose alone and on day 5 of ritonavir 100 mg twice daily",
    regions        = "Germany (Heidelberg University Hospital)",
    co_medication  = paste(
      "Ritonavir 100 mg twice daily for 5 days; midazolam microdose (30 ug at baseline,",
      "10 ug on ritonavir day 5); levothyroxine (n = 1); oral contraceptives (n = 2)."
    ),
    notes          = paste(
      "Atorvastatin arm (n = 8 healthy White volunteers, 7 females / 1 male) of a",
      "single-center, open-label, two-arm phase I DDI trial (EudraCT 2021-006634-39,",
      "DRKS00027838; Results section Population). The parallel rosuvastatin arm (n = 8)",
      "was analyzed by noncompartmental analysis only and not modeled."
    )
  )

  ini({
    # Structural PK parameters (two-compartment atorvastatin model, baseline estimates)
    lvc     <- log(2507);          label("Apparent central volume of distribution (L)")                  # Online Resource Table 1 row Vc/F = 2507 L
    lcl     <- log(540);           label("Apparent systemic clearance (L/h)")                            # Online Resource Table 1 row CL/F = 540 L/h
    lvp     <- log(4040);          label("Apparent peripheral volume of distribution (L)")               # Online Resource Table 1 row Vt/F = 4040 L
    lq      <- log(2387);          label("Apparent intercompartmental clearance (L/h)")                  # Online Resource Table 1 row CLd/F = 2387 L/h
    lfdepot <- fixed(log(1));      label("Relative bioavailability (fraction)")                          # Online Resource Table 1 row F = 1 (footnote a); Online Resource 3 tf <- fix(log(1))

    # CYP enzyme turnover and ritonavir perpetrator modulation
    lkdeg              <- fixed(log(0.00866)); label("CYP enzyme degradation rate constant; literature value (1/h)")      # Online Resource Table 1 row kdeg = 0.00866 1/h (footnote a, Yadav et al. 2018); Online Resource 3
    e_rtv_enzyme_liver <- fixed(1.00);         label("Ritonavir-induced relative hepatic CYP activity per dose (unitless)") # Online Resource Table 1 row RTVeffect = 1.00 (footnote b); Online Resource 3 tRTVeffect <- fix(log(1))
    e_rtv_enzyme_gut   <- 0.57;                label("Ritonavir-induced relative gut CYP activity per dose (unitless)")     # Online Resource Table 1 row RTVeffect,gut = 0.57 (estimated); Online Resource 3 tRTVeffectgut

    # Inter-individual variability; omega^2 = log(CV^2 + 1)
    etalvc     ~ 0.588356  # Online Resource Table 1 row Vc/F IIV = 89.5% CV; log(0.895^2 + 1) = 0.588356
    etalcl     ~ 0.488847  # Online Resource Table 1 row CL/F IIV = 79.4% CV; log(0.794^2 + 1) = 0.488847
    etalfdepot ~ 0.306603  # Online Resource Table 1 row F IIV = 59.9% CV; log(0.599^2 + 1) = 0.306603

    # Residual error
    propSd <- 0.50; label("Proportional residual error (fraction)")  # Online Resource Table 1 row Proportional error = 0.50
  })

  model({
    # Initial conditions for normalized CYP enzyme pools (Online Resource 2 & 3)
    enzyme_liver(0) <- 1
    enzyme_gut(0)   <- 1

    # Individual PK and turnover parameters
    vc     <- exp(lvc + etalvc)
    cl     <- exp(lcl + etalcl)
    vp     <- exp(lvp)
    q      <- exp(lq)
    fdepot <- exp(lfdepot + etalfdepot)
    kdeg   <- exp(lkdeg)

    # Micro-constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Zero-order absorption rate state (mg/h; Online Resource 3 AaAtor)
    # Pulse depot to +dose/tabs at t_dose and -dose/tabs at t_dose + tabs,
    # with tabs = 1.20 h at baseline and 1.20 * 1.71 = 2.052 h during ritonavir.
    d/dt(depot)       <- 0
    d/dt(central)     <- -kel * enzyme_liver * central + depot * fdepot / enzyme_gut - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # CYP enzyme turnover modulated by 1-hour ritonavir dosing pulses (Online Resource 3)
    d/dt(enzyme_liver) <- kdeg - kdeg * enzyme_liver - (enzyme_liver - enzyme_liver * e_rtv_enzyme_liver^CONMED_RTV)
    d/dt(enzyme_gut)   <- kdeg - kdeg * enzyme_gut   - (enzyme_gut   - enzyme_gut   * e_rtv_enzyme_gut^CONMED_RTV)

    # Central plasma concentration in ng/mL (mg/L * 1000 = ng/mL; Online Resource 3 ATV <- Cc * 1000)
    Cc <- (central / vc) * 1000
    Cc ~ prop(propSd)
  })
}
