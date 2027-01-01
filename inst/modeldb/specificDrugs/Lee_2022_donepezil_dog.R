Lee_2022_donepezil_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Population PK model for oral donepezil",
    "immediate-release (IR, Aricept 4.562 mg) and sustained-release (SR,",
    "5 mg: SR-1 fast, SR-2 medium, SR-3 slow HPMC matrix) tablets given as",
    "single doses to fasted beagle dogs (Lee 2022), fitted in S-ADAPT.",
    "Undissolved drug in the SR tablet (depot) dissolves by dose-normalised",
    "Michaelis-Menten kinetics with a formulation-specific in vivo maximum",
    "rate; the dissolved amount reaching the gut is multiplied by a",
    "time-dependent absorbable fraction Fabs = 1 - t^gamma / (Tabs^gamma +",
    "t^gamma) (absorption window), and the remainder is lost. The IR tablet",
    "releases instantly into the gut. Gut -> central is first order (ka) into",
    "a two-compartment disposition model. Residual error is not reported and",
    "is a zero placeholder. The extended DoE-IVIVC variant that computes the",
    "in vivo dissolution rate from the tablet composition is",
    "Lee_2022_donepezil_dog_doe_ivivc."
  )
  reference <- paste(
    "Lee DY, Shin S, Kim TH, Shin BS.",
    "Establishment of Level A In Vitro-In Vivo Correlation (IVIVC) via Extended",
    "DoE-IVIVC Model: A Donepezil Case Study.",
    "Pharmaceutics. 2022;14(6):1226. doi:10.3390/pharmaceutics14061226"
  )
  vignette <- "Lee_2022_donepezil"
  paper_specific_parameters <- c("ltime_fabs_max")

  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    FORM_DONEPEZIL_SR1 = list(
      description = "1 = SR-1 (fast-release) donepezil sustained-release tablet, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SR-2 medium-release tablet when FORM_DONEPEZIL_SR1 = FORM_DONEPEZIL_SR3 = 0)",
      notes = paste(
        "Selects the SR-1 in vivo maximum dissolution rate (Table 4) and its",
        "between-subject variability. Mutually exclusive with",
        "FORM_DONEPEZIL_SR3. Irrelevant for the IR tablet, which is dosed",
        "directly into the gut compartment."
      ),
      source_name = "SR-1"
    ),
    FORM_DONEPEZIL_SR3 = list(
      description = "1 = SR-3 (slow-release) donepezil sustained-release tablet, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SR-2 medium-release tablet when FORM_DONEPEZIL_SR1 = FORM_DONEPEZIL_SR3 = 0)",
      notes = "Selects the SR-3 in vivo maximum dissolution rate (Table 4) and its between-subject variability.",
      source_name = "SR-3"
    )
  )

  # SR tablets are dosed into the tablet compartment (depot); the IR tablet,
  # whose release is instantaneous (Methods 2.5.1), is dosed into the gut.
  dosing <- c("depot", "gut")

  compartmentData <- list(
    depot = list(
      analyte = "donepezil (undissolved, in the SR tablet)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    gut = list(
      analyte = "donepezil (dissolved, gut compartment)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "donepezil", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "donepezil", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "11-12 months",
    weight_range = "8.3-12.8 kg",
    sex_female_pct = NA_real_,
    disease_state = "healthy",
    dose_range = paste(
      "Single oral dose after overnight fasting: IR tablet (Aricept) 4.562 mg",
      "donepezil or one of three SR tablets 5 mg donepezil (SR-1, SR-2, SR-3);",
      "n = 3 dogs per formulation (parallel groups)."
    ),
    regions = "Korea (KNOTUS Co., Ltd.)",
    notes = paste(
      "Methods 2.4: 12 beagle dogs randomised to 4 groups of 3. Plasma sampled",
      "at 0, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 8,",
      "12, 24, 36 and 48 h. LC-MS/MS assay, LLOQ 0.05 ng/mL (Methods 2.2.2).",
      "Sex is not reported. Body weight is not used by the model (doses are",
      "flat mg tablets)."
    )
  )

  ini({
    # ---- Systemic disposition (Lee 2022 Table 4) --------------------------
    lcl <- log(388.07); label("Systemic clearance CL (L/h)") # Table 4 CL = 388.07 L/h
    lq <- log(550.90); label("Distribution clearance CLD (L/h)") # Table 4 CLD = 550.90 L/h
    lvc <- log(1124.69); label("Central volume of distribution V1 (L)") # Table 4 V1 = 1124.69 L
    lvp <- log(1850.80); label("Peripheral volume of distribution V2 (L)") # Table 4 V2 = 1850.80 L
    lka <- log(2.21); label("Absorption rate constant from gut to central Ka (1/h)") # Table 4 Ka = 2.21 1/h

    # ---- Time-dependent absorbable fraction Fabs (Eq 5, Table 4) ----------
    ltime_fabs_max <- log(1.87); label("Time associated with the maximal change in Fabs, Tabs (h)") # Table 4 Tabs = 1.87 (unit printed '1/h'; a time, see vignette)
    lhill_fabs <- log(5); label("Hill coefficient of the Fabs decline gamma (unitless)") # Table 4 Hill coefficient gamma = 5

    # ---- In vivo Michaelis-Menten dissolution (Eq 3-4, Table 4) -----------
    # Dose-normalised (Methods 2.5.1): AM50/dose is a fraction of the dose
    # and Vmax/dose is in 1/h.
    lkm_dissolution <- log(0.90); label("Dose-normalised amount in the tablet at half-maximal in vivo dissolution rate AM50,in vivo/dose (fraction)") # Table 4 AM50,in vivo = 0.90
    lvmax <- log(1.417); label("Dose-normalised in vivo maximum dissolution rate, SR-2 tablet Vmax,in vivo,SR-2/dose (1/h)") # Table 4 Vmax,in vivo,SR-2 = 1.417 1/h
    lvmax_sr1 <- log(3.658); label("Dose-normalised in vivo maximum dissolution rate, SR-1 tablet (1/h)") # Table 4 Vmax,in vivo,SR-1 = 3.658 1/h
    lvmax_sr3 <- log(0.476); label("Dose-normalised in vivo maximum dissolution rate, SR-3 tablet (1/h)") # Table 4 Vmax,in vivo,SR-3 = 0.476 1/h

    # ---- Between-subject variability (Table 4 BSV column, %) --------------
    # S-ADAPT exponential model (Methods 2.5.1). BSV% is read as 100 x the SD
    # of the log-scale random effect (S-ADAPT 'apparent CV'), so
    # omega^2 = (BSV/100)^2. AM50 and gamma have no BSV ('NA').
    etalcl ~ 0.16834609 # Table 4 CL BSV 41.03% -> 0.4103^2
    etalq ~ 0.01125721 # Table 4 CLD BSV 10.61% -> 0.1061^2
    etalvc ~ 0.00077284 # Table 4 V1 BSV 2.78% -> 0.0278^2
    etalvp ~ 0.00066564 # Table 4 V2 BSV 2.58% -> 0.0258^2
    etalka ~ 0.00187489 # Table 4 Ka BSV 4.33% -> 0.0433^2
    etaltime_fabs_max ~ 0.39100009 # Table 4 Tabs BSV 62.53% -> 0.6253^2
    etalvmax ~ 0.00179776 # Table 4 Vmax,in vivo,SR-2 BSV 4.24% -> 0.0424^2
    etalvmax_sr1 ~ 0.003364 # Table 4 Vmax,in vivo,SR-1 BSV 5.80% -> 0.0580^2
    etalvmax_sr3 ~ 0.00148996 # Table 4 Vmax,in vivo,SR-3 BSV 3.86% -> 0.0386^2

    # ---- Residual error ---------------------------------------------------
    propSd <- fixed(0); label("Proportional residual error; ZERO - not reported in source (fraction)") # not reported: Table 4 and Methods 2.5.1 give no residual-error model or estimate
  })

  model({
    # Individual disposition and absorption parameters
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)
    tabs <- exp(ltime_fabs_max + etaltime_fabs_max)
    hill_fabs <- exp(lhill_fabs)

    # In vivo dissolution parameters; SR-2 is the reference formulation
    km_dissolution <- exp(lkm_dissolution)
    vmax_sr2 <- exp(lvmax + etalvmax)
    vmax_sr1 <- exp(lvmax_sr1 + etalvmax_sr1)
    vmax_sr3 <- exp(lvmax_sr3 + etalvmax_sr3)
    form_sr2 <- 1 - FORM_DONEPEZIL_SR1 - FORM_DONEPEZIL_SR3
    vmax <- form_sr2 * vmax_sr2 +
      FORM_DONEPEZIL_SR1 * vmax_sr1 +
      FORM_DONEPEZIL_SR3 * vmax_sr3

    # Time-dependent absorbable fraction, Equation (5); 'Time' is the time
    # after the tablet was given.
    tdiss <- tad(depot)
    if (is.na(tdiss)) tdiss <- 0
    fabs <- 1 - tdiss^hill_fabs / (tabs^hill_fabs + tdiss^hill_fabs)

    # Dose-normalised Michaelis-Menten dissolution, Equations (3)-(4):
    # d(X/Dose)/dt = -Vmax/Dose * (X/Dose) / (AM50/Dose + X/Dose), written in
    # amounts. podo(depot) is the tablet dose.
    dose_tab <- podo(depot)
    if (is.na(dose_tab)) dose_tab <- 0
    rdiss <- 0
    if (dose_tab > 0) rdiss <- vmax * depot / (km_dissolution + depot / dose_tab)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # The tablet loses the full dissolution flux; only the fraction Fabs
    # enters the gut (Equations 3 and 4).
    d/dt(depot) <- -rdiss
    d/dt(gut) <- fabs * rdiss - ka * gut
    d/dt(central) <- ka * gut - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL; x 1000 -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
