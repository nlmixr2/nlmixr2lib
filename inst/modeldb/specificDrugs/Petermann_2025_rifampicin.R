Petermann_2025_rifampicin <- function() {
  description <- paste(
    "One-compartment population PK model for oral standard- and high-dose",
    "rifampicin (10-50 mg/kg once daily) in Tanzanian (KIDH / TuberXpert) and",
    "South African (HIGHRIF1 / HR1) adults with tuberculosis (PAGE 2025",
    "abstract 11625 and poster; Petermann 2025). First-order absorption with",
    "lag time; Michaelis-Menten elimination (Vmax, Km) multiplied by a",
    "time-dependent Emax autoinduction factor 1 + Emax * t / (t50 + t), where",
    "t is the time since the first rifampicin dose. Study effect with separate",
    "Vmax and Emax values per cohort (HR1 vs TuberXpert). Log-normal IIV on",
    "all seven structural parameters with a Vmax-Km correlation, two-occasion",
    "IOV on Tlag, and separate proportional residual error per study."
  )
  reference <- paste(
    "Petermann Y, Said B, Sariko M, Thoma Y, Mpagama S, Csajka C, Guidi M.",
    "Characterization of rifampicin pharmacokinetics in Tanzanian and South",
    "African populations. PAGE 33 (2025) Abstr 11625",
    "[www.page-meeting.org/?abstract=11625]."
  )
  vignette <- "Petermann_2025_rifampicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    STUDY_KIDH = list(
      description = "1 = patient from the Tanzanian Kibong'oto Infectious Diseases Hospital (KIDH / TuberXpert) cohort; 0 = patient from the South African HIGHRIF1 (HR1) study (reference).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIGHRIF1 study, South Africa)",
      notes = paste(
        "Subject-level, time-fixed. Selects the cohort-specific Vmax",
        "(124 mg/h HR1 vs 420 mg/h TuberXpert in Poster Table 2; 419 mg/h in",
        "abstract), Emax (3.31 HR1 vs 0.46 TuberXpert in Poster Table 2; 0.461",
        "in abstract), and proportional residual error (23% HR1 vs 25%",
        "TuberXpert). Reuses the canonical STUDY_KIDH covariate registered by",
        "Petermann_2026_rifampicin."
      ),
      source_name = "study (TuberXpert vs HR1)"
    ),
    OCC = list(
      description = "Integer occasion indicator for the inter-occasion variability on the absorption lag time. Two occasions in the source analysis.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "TuberXpert (KIDH) patients were sampled on days 1-3 (occasion 1) and",
        "days 12-16 (occasion 2); HR1 patients on day 7 (occasion 1) and day 14",
        "(occasion 2) (Abstract Methods; Poster Methods schematic). Decomposed",
        "into oc1 = (OCC == 1) and oc2 = (OCC == 2), which multiplex the two",
        "Tlag IOV etas sharing a single Monolix IOV variance. A record with any",
        "other OCC value carries no IOV."
      ),
      source_name = "OCC (Monolix occasion)"
    )
  )

  covariatesDataExcluded <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      notes = "Reported in Poster Table 1 (TuberXpert median 42.51 kg, range 19.94-50.44 kg; HR1 median 44.09 kg, range 28.50-57.86 kg) but not included as a covariate in the model."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Reported in Poster Table 1 for TuberXpert (median 49 kg, range 31-65 kg; NA for HR1); not included as a covariate in the model."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Reported in Poster Table 1 for TuberXpert (median 44 years, range 25-65 years; NA for HR1); not included as a covariate in the model."
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Reported in Poster Table 1 for TuberXpert (11 female of 42 patients, 26%; poster prints '11 (74)' with the male percentage); NA for HR1; not included as a covariate in the model."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Reported in Poster Table 1 for TuberXpert (median 17.35 kg/m^2, range 12.10-24.70 kg/m^2; NA for HR1); not included as a covariate in the model."
    ),
    HIV_POS = list(
      description = "HIV-positive co-infection status",
      units = "(binary)",
      type = "binary",
      notes = "Reported in Poster Table 1 for TuberXpert (20 of 42 patients, 48%; NA for HR1); not included as a covariate in the model."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 134L,
    n_studies = 2L,
    n_observations = 2223L,
    age_range = "TuberXpert: 25-65 years (median 44); HR1: not reported",
    weight_range = "TuberXpert: 31-65 kg (median 49); HR1: not reported",
    ffm_range = "TuberXpert: 19.94-50.44 kg (median 42.51); HR1: 28.50-57.86 kg (median 44.09)",
    bmi_range = "TuberXpert: 12.10-24.70 kg/m^2 (median 17.35); HR1: not reported",
    sex_female_pct = 26.2,
    race_ethnicity = "Tanzanian (TuberXpert / KIDH) and South African (HIGHRIF1 / HR1)",
    disease_state = paste(
      "Tuberculosis patients receiving oral rifampicin. In TuberXpert (n = 42):",
      "20 (48%) HIV-positive, 6 (14%) diabetes mellitus, and substantial",
      "malnutrition (Poster Table 1). HR1 comorbidities not reported in abstract",
      "or poster."
    ),
    dose_range = paste(
      "Daily oral rifampicin, median 1200 mg (range 450-3000 mg; 10-50 mg/kg).",
      "TuberXpert: 10 mg/kg (n = 38, 90%), 25 mg/kg (n = 1, 2%), 30 mg/kg",
      "(n = 3, 7%). HR1: 10 (n = 8), 20 (n = 15), 25 (n = 15), 30 (n = 15),",
      "35 (n = 14), 40 (n = 15), and 50 mg/kg (n = 10)."
    ),
    regions = "Tanzania (Kibong'oto Infectious Diseases Hospital, TuberXpert, n = 42, 278 samples) and South Africa (HIGHRIF1, n = 92, 1945 samples)",
    notes = paste(
      "Total 2223 plasma concentrations from 134 TB patients analyzed in",
      "MonolixSuite 2024R1. TuberXpert sampled days 1-3 and 12-16 (1-3, 4-6,",
      "9-15, and 24 h post-dose; LOQ 1 mg/L); HR1 sampled days 7 and 14 (0.5,",
      "1, 1.5, 2, 3, 4, 6, 8, 12, and 24 h post-dose; LOQ 0.13 mg/L).",
      "sex_female_pct = 26.2 reflects TuberXpert only (11/42; HR1 sex not",
      "reported; Poster Table 1 prints '11 (74)' using the male percentage).",
      "Source: Abstract Results and Poster Table 1."
    )
  )

  ini({
    # Structural PK parameters (Abstract Results and Poster Table 2)
    ltlag <- log(0.32); label("Absorption lag time Tlag (h)") # Poster Table 2 'Tlag [h]' = 0.32 (RSE 12%); Abstract '0.32 h'
    lka <- log(2.64); label("First-order absorption rate constant ka (1/h)") # Poster Table 2 'ka [h-1]' = 2.64 (RSE 6%); Abstract '2.64 h-1'
    lvc <- log(41); label("Apparent volume of distribution V/F (L)") # Poster Table 2 'V [L]' = 41 (RSE 3%); Abstract '41 L'
    lvmax_hr1 <- log(124); label("Maximal elimination rate Vmax/F in the HR1 study (mg/h)") # Poster Table 2 'Vm-HR1 [mg/h]' = 124 (RSE 13%); Abstract '124 mg/h'
    lvmax_kidh <- log(420); label("Maximal elimination rate Vmax/F in the KIDH (TuberXpert) study (mg/h)") # Poster Table 2 'Vm-TuberXpert [mg/h]' = 420 (RSE 10%); Abstract reports 419 mg/h
    lkm <- log(27.5); label("Concentration at half-maximal elimination rate Km (mg/L)") # Poster Table 2 'Km [mg/L]' = 27.5 (RSE 12%); Abstract '27.5 mg/L'
    cl_time_max_hr1 <- 3.31; label("Maximal fractional increase in elimination from autoinduction Emax in the HR1 study (unitless)") # Poster Table 2 'Emax-HR1' = 3.31 (RSE 15%); Abstract '3.31'
    cl_time_max_kidh <- 0.46; label("Maximal fractional increase in elimination from autoinduction Emax in the KIDH (TuberXpert) study (unitless)") # Poster Table 2 'Emax-TuberXpert' = 0.46 (RSE 16%); Abstract reports 0.461
    lcl_t50 <- log(157); label("Time since first dose at half-maximal autoinduction t50 (h)") # Poster Table 2 't50 [h]' = 157 (RSE 20%); Abstract '157 h'

    # IIV: Monolix log-normal; Poster Table 2 reports CV% = sqrt(exp(omega^2) - 1),
    # so omega^2 = log(CV^2 + 1).
    etaltlag ~ 0.446287 # Poster Table 2 'omega Tlag [CV%]' = 75 (RSE 22%): log(0.75^2 + 1)
    etalka ~ 0.134880 # Poster Table 2 'omega ka [CV%]' = 38 (RSE 12%): log(0.38^2 + 1)
    etalvc ~ 0.031886 # Poster Table 2 'omega Vc [CV%]' = 18 (RSE 12%): log(0.18^2 + 1)
    etalvmax + etalkm ~ c(0.134880, 0.133548, 0.191944) # Poster Table 2 'omega Vm [CV%]' = 38 -> 0.134880, 'omega Km [CV%]' = 46 -> 0.191944, 'Correlation Vm-Km [%]' = 83: 0.83 * sqrt(0.134880 * 0.191944) = 0.133548
    etacl_time_max ~ 0.056002 # Poster Table 2 'omega Emax [CV%]' = 24 (RSE 30%): log(0.24^2 + 1)
    etalcl_t50 ~ 0.352417 # Poster Table 2 'omega t50 [CV%]' = 65 (RSE 23%): log(0.65^2 + 1)

    # IOV on Tlag, one variance shared by the two occasions.
    etaiov_tlag_1 ~ 0.653159 # Poster Table 2 'gamma Tlag [CV%]' = 96 (RSE 17%): log(0.96^2 + 1)
    etaiov_tlag_2 ~ fixed(0.653159) # same shared IOV variance as occasion 1

    # Per-study proportional residual error (Abstract Results and Poster Table 2).
    propSd_Cc_kidh <- 0.25; label("Proportional residual error, KIDH (TuberXpert) study (fraction)") # Poster Table 2 'sigma prop-TuberXpert [%]' = 25 (RSE 10%); Abstract '25% (CV%)'
    propSd_Cc_hr1 <- 0.23; label("Proportional residual error, HR1 study (fraction)") # Poster Table 2 'sigma prop-HR1 [%]' = 23 (RSE 5%); Abstract '23% (CV%)'
  })
  model({
    # Occasion indicators for the Tlag IOV.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_tlag <- oc1 * etaiov_tlag_1 + oc2 * etaiov_tlag_2

    tlag <- exp(ltlag + etaltlag + iov_tlag)
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    vmax <- exp(lvmax_hr1 * (1 - STUDY_KIDH) + lvmax_kidh * STUDY_KIDH + etalvmax)
    km <- exp(lkm + etalkm)
    cl_time_max_i <- (cl_time_max_hr1 * (1 - STUDY_KIDH) + cl_time_max_kidh * STUDY_KIDH) * exp(etacl_time_max)
    cl_t50 <- exp(lcl_t50 + etalcl_t50)

    # Time-dependent Emax autoinduction factor (Poster Figure 1); t is time
    # since the first rifampicin dose, so simulations start at treatment initiation.
    td_cl <- 1 + cl_time_max_i * t / (cl_t50 + t)

    Cc <- central / vc

    # One-compartment oral absorption with lag time and saturable autoinduced
    # Michaelis-Menten elimination (Poster Figure 1).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc) * td_cl
    alag(depot) <- tlag

    propSd <- propSd_Cc_kidh * STUDY_KIDH + propSd_Cc_hr1 * (1 - STUDY_KIDH)
    Cc ~ prop(propSd)
  })
}
