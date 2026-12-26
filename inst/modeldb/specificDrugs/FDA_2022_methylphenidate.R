FDA_2022_methylphenidate <- function() {
  description <- paste(
    "One-compartment population PK model with lagged zero-order transdermal",
    "absorption and first-order elimination for methylphenidate following a",
    "single 9 h application of Daytrana 30 mg/9 h transdermal system (82.5 mg",
    "total methylphenidate load per 37.5 cm^2 patch) in healthy adult",
    "volunteers, fitted by FDA Office of Research and Standards (ORS)",
    "reviewers to the first reference treatment of ANDA 206497 Pivotal Study",
    "MPTP-12012. Bioavailability is fixed at 0.36 on the logit scale with",
    "additive logit-scale between-subject variability bounding individual F in",
    "(0, 1), exponential IIV on V and ALAG, no covariates, and combined",
    "proportional plus additive residual error. Dose records enter central",
    "directly with rate = -2 so rxode2 applies dur(central) <- d1."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Generic Drugs (OGD), Office of Research and",
    "Standards (ORS). ANDA 206497 ORIG-1 (Methylphenidate Transdermal System,",
    "1.1, 1.6, 2.2, and 3.3 mg/h; Mylan Technologies Inc.; RLD Daytrana, NDA",
    "021514), Approval Package Review, approval date 2022-03-14. ORS Policy",
    "Guidance Document (Panorama Project ID 173862; review date 2016-03-04;",
    "PDF pp. 727-745; reviewers: Xiaoyan Yang, Vittal Shivva, Nan Zheng,",
    "Lanyan Fang, Liang Zhao), Table 7 (PDF p. 738) and Equations 1-3 (PDF",
    "p. 732); Study MPTP-12012 demographics and NCA in Single-Dose PK Endpoint",
    "Bioequivalence Study Review (PDF pp. 384-390). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2023/206497Orig1s000.pdf"
  )
  vignette <- "FDA_2022_methylphenidate"
  paper_specific_parameters <- c("logitfcentral")
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "central"

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte  = "methylphenidate",
      units    = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 37L,
    n_studies      = 1L,
    studies        = paste(
      "ANDA 206497 Pivotal Study MPTP-12012 (first reference treatment arm:",
      "Daytrana 30 mg/9 h transdermal system, NDA 021514, Lot 58415; 48",
      "enrolled and dosed, 37 completed and included in the PK analysis)."
    ),
    age_range      = "19-45 years",
    age_mean_sd    = "27.4 +/- 6.7 years",
    bmi_range      = "19-30 kg/m^2",
    bmi_mean_sd    = "24.8 +/- 3.3 kg/m^2",
    sex_female_pct = 40.5,
    race_ethnicity = c(Caucasian = 75.7, Black = 18.9, Hispanic = 8.1, Asian = 2.7, Other = 2.7),
    disease_state  = "Healthy adult volunteers (fasting conditions)",
    dose_range     = paste(
      "Single 9 h transdermal application of Daytrana 30 mg/9 h (3.3 mg/h;",
      "37.5 cm^2 patch containing 82.5 mg total methylphenidate base) to",
      "intact skin of the hip"
    ),
    regions        = "Not stated (United States ANDA submission)",
    notes          = paste(
      "Baseline demographics from Single-Dose PK Endpoint Bioequivalence Study",
      "Review Table 7 (PDF p. 384; N = 37 completing subjects, 15 female and",
      "22 male; body weight not tabulated separately from BMI; race/ethnicity",
      "counts sum to 40 across 37 subjects in the source table because Hispanic",
      "ethnicity was tabulated alongside race). Plasma samples collected at 0,",
      "1, 3, 5, 7, 8, 8.5, 9, 9.5, 10, 11, 12, 14, 16, 20, 24, and 30 h",
      "post-application (LOQ 0.5000 ng/mL). Model fitted in NONMEM (FOCE-I)",
      "to the first reference treatment period only (37 subject profiles in",
      "Figure 6, PDF p. 738)."
    )
  )

  ini({
    # Structural PK parameters -- ORS review Table 7 (PDF p. 738)
    lcl           <- log(202);          label("First-order clearance CL (L/h)")                                   # ORS review Table 7 (PDF p. 738): CL = 202 L/h (RSE 6%); prose misprints L/day, verified as L/h from Table 7, t1/2, and AUC
    lvc           <- log(1030);         label("Apparent volume of distribution V (L)")                            # ORS review Table 7 (PDF p. 738): V = 1030 L (RSE 9%)
    ld1           <- log(7.39);         label("Duration of zero-order transdermal input D (h)")                   # ORS review Table 7 (PDF p. 738): D = 7.39 h (RSE 2%)
    ltlag         <- log(2.08);         label("Lag time for zero-order transdermal input ALAG (h)")               # ORS review Table 7 (PDF p. 738): ALAG = 2.08 h (RSE 13%)
    logitfcentral <- fixed(logit(0.36)); label("Logit of fractional transdermal dose input F (fraction)")         # ORS review Table 7 (PDF p. 738) and Eq. 3 (PDF p. 732): F = 0.36 (fixed); 36% of 82.5 mg patch load ~= 29.7 mg delivered

    # Inter-individual variability -- ORS review Table 7 (PDF p. 738), Eq. 2-3 (PDF p. 732)
    etalvc           ~ 0.085626  # ORS review Table 7 (PDF p. 738) and Eq. 2: exponential IIV on V = 29.9% (RSE 40%); log(1 + 0.299^2) = 0.085626
    etaltlag         ~ 0.177005  # ORS review Table 7 (PDF p. 738) and Eq. 2: exponential IIV on ALAG = 44.0% (RSE 79%); log(1 + 0.440^2) = 0.177005
    etalogitfcentral ~ 0.374544  # ORS review Table 7 (PDF p. 738) and Eq. 3: additive logit-scale IIV on F = 61.2% (RSE 30%); 0.612^2 = 0.374544

    # Residual error -- ORS review Table 7 (PDF p. 738) and Eq. 1 (PDF p. 732)
    propSd <- 0.138;  label("Proportional residual error SD (fraction)") # ORS review Table 7 (PDF p. 738): proportional residual error = 13.8% (RSE 16%)
    addSd  <- 0.0676; label("Additive residual error SD (ng/mL)")        # ORS review Table 7 (PDF p. 738): additive residual error = 0.0676 ng/mL (RSE 34%)
  })

  model({
    # 1. Individual parameters (ORS review Eq. 2 & Eq. 3, PDF p. 732)
    cl       <- exp(lcl)
    vc       <- exp(lvc + etalvc)
    d1       <- exp(ld1)
    tlag     <- exp(ltlag + etaltlag)
    fcentral <- expit(logitfcentral + etalogitfcentral)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment ODE with lagged zero-order transdermal input into central.
    # Dose records must pass the total patch methylphenidate load (82.5 mg for
    # the 30 mg/9 h Daytrana patch) with rate = -2 so rxode2 applies dur(central).
    d/dt(central) <- -kel * central
    dur(central)  <- d1
    alag(central) <- tlag
    f(central)    <- fcentral

    # 4. Observation and combined residual error (mg/L * 1000 = ng/mL)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
