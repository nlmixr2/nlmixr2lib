Kovanda_2018_micafungin <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous micafungin in",
    "neonates and young infants (Kovanda 2018), pooled from four paediatric",
    "clinical trials: zero-order infusion into central, first-order",
    "elimination, and asymmetric first-order central-peripheral transfer rate",
    "constants. Clearance is scaled allometrically to body weight with a fixed",
    "exponent of 0.75 and central volume linearly, both normalised to the",
    "population mean weight of 1.8 kg. Non-parametric (Pmetrics NPAG)",
    "population estimates.",
    sep = " "
  )
  reference <- paste(
    "Kovanda LL, Walsh TJ, Benjamin DK, Arrieta A, Kaufman DA, Smith PB,",
    "Manzoni P, Desai AV, Kaibara A, Bonate PL, Hope WW.",
    "Exposure-Response Analysis of Micafungin in Neonatal Candidiasis: Pooled",
    "Analysis of Two Clinical Trials. Pediatr Infect Dis J. 2018;37(6):580-585.",
    "doi:10.1097/INF.0000000000001957.",
    sep = " "
  )
  vignette <- "Kovanda_2018_micafungin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales clearance as (WT/1.8)^0.75 and central volume as WT/1.8",
        "(Kovanda 2018 Equation 1). 1.8 kg is the mean body weight of the 64",
        "infants in the analysis (Results: mean 1.8 kg, SD 1.1, range",
        "0.5-4.8 kg). Whether weight was updated over a course of therapy is",
        "not stated.",
        sep = " "
      ),
      source_name = "weight"
    )
  )

  covariatesDataExcluded <- list(
    PNA = list(
      description = "Postnatal age",
      units = "days",
      type = "continuous",
      notes = paste(
        "Described (Table 1 age ranges; Results mean 35 days, SD 27, range",
        "3-119 days) but not part of the structural model, which scales only",
        "on weight. Gestational age was not available for every trial, so",
        "neither gestational nor post-menstrual age could be examined",
        "(Methods, Study Design).",
        sep = " "
      ),
      source_name = "age"
    )
  )

  compartmentData <- list(
    central = list(analyte = "micafungin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "micafungin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 64,
    n_studies = 4,
    age_range = "3-119 days postnatal (mean 35 days, SD 27)",
    weight_range = "0.5-4.8 kg (mean 1.8 kg, SD 1.1)",
    sex_female_pct = 45,
    disease_state = paste(
      "Neonates and young infants (< 4 months) receiving micafungin: 29 (45%)",
      "with proven invasive candidiasis or candidaemia, the remainder enrolled",
      "in PK / tolerability studies of empirical or prophylactic use.",
      sep = " "
    ),
    dose_range = paste(
      "0.75-10 mg/kg intravenously: single 0.75, 1 or 3 mg/kg over 30 min",
      "(Heresi 2006); 7 or 10 mg/kg/d over 1 h for 4-5 days (Benjamin 2010);",
      "2 mg/kg/d over 1 h, increased to 4 mg/kg/d for therapeutic effect, for",
      "up to 42 days (Queiroz-Telles 2008 / Undre 2012); 10 mg/kg/d over 2 h",
      "for up to 42 days (Benjamin 2015). Treatment duration 1-34 days",
      "(mean 6.8, SD 7.9).",
      sep = " "
    ),
    regions = "Multinational (four sponsor-run paediatric trials)",
    notes = paste(
      "287 plasma micafungin concentrations (HPLC) from 64 infants; 40 infants",
      "had a full 24-h profile (mean 5 samples, range 3-9). 35 males (55%).",
      "Kovanda 2018 Table 1 lists each trial's n, age and weight range, sex",
      "split, dose, infusion duration and treatment length. Fitted with the",
      "non-parametric adaptive grid algorithm of Pmetrics 1.5.1; observations",
      "weighted by the inverse of the estimated assay variance.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Kovanda 2018 Table 2, MEDIAN row. Table 2 prints
    # Mean (range), SD, Median and %CV of the NPAG support-point distribution.
    # The Abstract quotes the means, but re-solving the paper's own Table 3
    # posterior-exposure summaries (median AUCave 62 mg.h/L at 2 mg/kg and 401
    # mg.h/L at 10 mg/kg) with each column gives -2% / -24% with the medians
    # against -17% / -36% with the means, and the Results report a better
    # observed-versus-predicted fit with the median vector (r2 0.945 versus
    # 0.941). The medians are therefore the typical values; see the vignette.
    # CLstd and Vstd are per 1.8 kg (the population mean weight).
    lcl  <- log(0.06); label("Clearance CLstd at 1.8 kg body weight (L/h)")                        # Kovanda 2018 Table 2: CLstd median 0.06 L/h/1.8 kg (mean 0.07, SD 0.05, %CV 68.8)
    lvc  <- log(0.43); label("Central volume Vstd at 1.8 kg body weight (L)")                      # Kovanda 2018 Table 2: Vstd median 0.43 L/1.8 kg (mean 0.61, SD 0.53, %CV 85.9)
    lk12 <- log(0.99); label("Transfer rate constant central to peripheral1, paper's Kcp (1/h)")   # Kovanda 2018 Table 2: Kcp median 0.99 /h (mean 1.74, SD 1.57, %CV 89.9)
    lk21 <- log(2.00); label("Transfer rate constant peripheral1 to central, paper's Kpc (1/h)")   # Kovanda 2018 Table 2: Kpc median 2.00 /h (mean 1.92, SD 1.29, %CV 67.1)

    # Allometric exponents -- Kovanda 2018 Equation 1 fixes 0.75 on clearance
    # and 1 on central volume ("Vstd * weight/1.8"). The Discussion reports a
    # sensitivity analysis with an exponent of 1 on clearance that did not
    # change the clearance or AUCave estimates.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on clearance (unitless)")     # Kovanda 2018 Equation 1: (weight/1.8)^0.75
    cov_wt_vc <- fixed(1);    label("Allometric exponent of body weight on central volume (unitless)") # Kovanda 2018 Equation 1: Vstd * weight/1.8

    # IIV. NPAG publishes a discrete support-point distribution, not an OMEGA
    # matrix. Each variance below is the log-normal match to the printed %CV,
    # omega^2 = log(1 + CV^2). The matrix is diagonal because no covariances
    # are published.
    etalcl  ~ 0.38753   # Kovanda 2018 Table 2: CLstd %CV 68.8 -> log(1 + 0.688^2)
    etalvc  ~ 0.55267   # Kovanda 2018 Table 2: Vstd %CV 85.9 -> log(1 + 0.859^2)
    etalk12 ~ 0.59233   # Kovanda 2018 Table 2: Kcp %CV 89.9 -> log(1 + 0.899^2)
    etalk21 ~ 0.37173   # Kovanda 2018 Table 2: Kpc %CV 67.1 -> log(1 + 0.671^2)

    # Residual error. Kovanda 2018 Methods, PPK Modeling: "The observations
    # were weighted by the inverse of the estimated assay variance." Pmetrics
    # assay variance is the linear polynomial SD = C0 + C1*C, hence
    # combined1(); no coefficient, gamma or lambda is reported and there is no
    # supplement, so both terms are fixed to zero rather than invented.
    addSd  <- fixed(0); label("Additive residual SD on Cc; 0 -- not reported in the source (mg/L)")         # Kovanda 2018 Methods: assay-variance weighting declared, no estimate published
    propSd <- fixed(0); label("Proportional residual SD on Cc; 0 -- not reported in the source (fraction)") # Kovanda 2018 Methods: assay-variance weighting declared, no estimate published
  })

  model({
    # Individual parameters (Kovanda 2018 Equation 1): clearance and central
    # volume normalised to the population mean weight of 1.8 kg.
    cl  <- exp(lcl + etalcl) * (WT / 1.8)^cov_wt_cl
    vc  <- exp(lvc + etalvc) * (WT / 1.8)^cov_wt_vc
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel <- cl / vc

    # Kovanda 2018 Equations 1-2; the infusion R(1) is the dosing record's
    # rate or duration into central.
    d/dt(central)     <- -(k12 + kel) * central + k21 * peripheral1 # Equation 1: dX(1)/dt = R(1) - [Kcp + CLstd*(weight/1.8)^0.75 / (Vstd*weight/1.8)]*X(1) + Kpc*X(2)
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1          # Equation 2: dX(2)/dt = Kcp*X(1) - Kpc*X(2)

    Cc <- central / vc

    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
