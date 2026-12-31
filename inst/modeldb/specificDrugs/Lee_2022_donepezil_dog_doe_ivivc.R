Lee_2022_donepezil_dog_doe_ivivc <- function() {
  description <- paste(
    "Preclinical (beagle dog). Extended DoE-IVIVC model for oral donepezil",
    "sustained-release (SR) tablets (Lee 2022). Identical disposition and",
    "absorption to Lee_2022_donepezil_dog (dose-normalised Michaelis-Menten",
    "tablet dissolution feeding a time-dependent absorbable fraction Fabs,",
    "gut -> two-compartment, Table 4 parameters) except that the in vivo",
    "maximum dissolution rate is not a fitted per-formulation value: it is",
    "built from the tablet composition. The three HPMC/lactose fractions",
    "(w/w %) enter a mixture-design-of-experiment (DoE) regression (Equation",
    "8) that returns the reciprocal in vitro maximum dissolution rate, which",
    "is inverted and converted to the in vivo rate through the linear IVIVC",
    "correlation Vmax,in vivo = -0.8658 + 4.1728 * Vmax,in vitro (Equation 9).",
    "This is the model the authors used to predict plasma Cmax and AUC of the",
    "SR tablets from their formulation composition (Figure 7, Table 5). To",
    "predict a new SR tablet, override the composition inputs with",
    "ini(lactose_pct = <x1>, hpmc100_pct = <x2>, hpmc4000_pct = <x3>) in raw",
    "w/w % (the three sum to 95.1% with the fixed 3.91% donepezil",
    "hydrochloride and 0.99% magnesium stearate). The DoE equation was built",
    "on x1 = 50-80, x2 = 0-45.1, x3 = 0-45.1 (Table 1). Residual error is not",
    "reported (zero placeholder)."
  )
  reference <- paste(
    "Lee DY, Shin S, Kim TH, Shin BS.",
    "Establishment of Level A In Vitro-In Vivo Correlation (IVIVC) via Extended",
    "DoE-IVIVC Model: A Donepezil Case Study.",
    "Pharmaceutics. 2022;14(6):1226. doi:10.3390/pharmaceutics14061226"
  )
  vignette <- "Lee_2022_donepezil"
  paper_specific_parameters <- c(
    "ltime_fabs_max",
    "lactose_pct",
    "hpmc100_pct",
    "hpmc4000_pct",
    "doe_x1",
    "doe_x2",
    "doe_x3",
    "doe_x1x2",
    "doe_x1x3",
    "doe_x2x3",
    "doe_x1x2x3",
    "doe_x2x3diff"
  )

  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # No covariate columns: the formulation enters as the three composition
  # ini() inputs below (overridable per tablet), not as data columns.
  covariateData <- list()

  dosing <- "depot"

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
      "Single oral SR tablet 5 mg donepezil after overnight fasting; n = 3 dogs",
      "per formulation (SR-1, SR-2, SR-3)."
    ),
    regions = "Korea (KNOTUS Co., Ltd.)",
    notes = paste(
      "Methods 2.4-2.5: 12 beagle dogs, LC-MS/MS assay, LLOQ 0.05 ng/mL. The",
      "DoE-IVIVC model predicts the SR plasma profile from the HPMC/lactose",
      "composition; the IR tablet is outside its scope (no SR matrix)."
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
    ltime_fabs_max <- log(1.87); label("Time associated with the maximal change in Fabs, Tabs (h)") # Table 4 Tabs = 1.87
    lhill_fabs <- log(5); label("Hill coefficient of the Fabs decline gamma (unitless)") # Table 4 Hill coefficient gamma = 5

    # ---- In vivo Michaelis-Menten dissolution (Eq 3-4, Table 4) -----------
    lkm_dissolution <- log(0.90); label("Dose-normalised amount at half-maximal in vivo dissolution rate AM50,in vivo/dose (fraction)") # Table 4 AM50,in vivo = 0.90

    # ---- Tablet composition inputs (w/w %, Tables 1-2) --------------------
    # Default: the SR-2 (medium) validation tablet (Table 2). Override per
    # tablet to predict a new formulation. These are fixed design inputs, not
    # fitted parameters.
    lactose_pct <- fixed(69.00); label("Lactose fraction x1, w/w (%)") # Table 2 SR-2 lactose = 69.00%
    hpmc100_pct <- fixed(13.90); label("HPMC 2208-100 cps fraction x2, w/w (%)") # Table 2 SR-2 HPMC 100 cps = 13.90%
    hpmc4000_pct <- fixed(12.20); label("HPMC 2208-4000 cps fraction x3, w/w (%)") # Table 2 SR-2 HPMC 4000 cps = 12.20%

    # ---- DoE regression coefficients (Equation 8, coded = raw w/w %) ------
    # Mixture regression of 1/Vmax,in vitro on x1, x2, x3 (Minitab, R2 99.79%).
    doe_x1 <- fixed(-0.0082655); label("DoE coefficient of x1 lactose (h/%)") # Eq 8 x1 coefficient
    doe_x2 <- fixed(-0.0190053); label("DoE coefficient of x2 HPMC 100 cps (h/%)") # Eq 8 x2 coefficient
    doe_x3 <- fixed(0.0080097); label("DoE coefficient of x3 HPMC 4000 cps (h/%)") # Eq 8 x3 coefficient
    doe_x1x2 <- fixed(0.0013596); label("DoE coefficient of x1*x2 (h/%^2)") # Eq 8 x1x2 coefficient
    doe_x1x3 <- fixed(0.0015589); label("DoE coefficient of x1*x3 (h/%^2)") # Eq 8 x1x3 coefficient
    doe_x2x3 <- fixed(-0.0046015); label("DoE coefficient of x2*x3 (h/%^2)") # Eq 8 x2x3 coefficient
    doe_x1x2x3 <- fixed(0.000076); label("DoE coefficient of x1*x2*x3 (h/%^3)") # Eq 8 x1x2x3 coefficient
    doe_x2x3diff <- fixed(-0.0000113); label("DoE coefficient of x2*x3*(x2-x3) (h/%^3)") # Eq 8 x2x3(x2-x3) coefficient

    # ---- IVIVC linear correlation (Equation 9) ---------------------------
    # Vmax,in vivo = ivivc_int + ivivc_slope * Vmax,in vitro (R2 = 0.9863).
    ivivc_int <- fixed(-0.8658); label("IVIVC correlation intercept (1/h)") # Eq 9 intercept -0.8658
    ivivc_slope <- fixed(4.1728); label("IVIVC correlation slope (unitless)") # Eq 9 slope 4.1728

    # ---- Between-subject variability (Table 4 BSV column, %) --------------
    etalcl ~ 0.16834609 # Table 4 CL BSV 41.03% -> 0.4103^2
    etalq ~ 0.01125721 # Table 4 CLD BSV 10.61% -> 0.1061^2
    etalvc ~ 0.00077284 # Table 4 V1 BSV 2.78% -> 0.0278^2
    etalvp ~ 0.00066564 # Table 4 V2 BSV 2.58% -> 0.0258^2
    etalka ~ 0.00187489 # Table 4 Ka BSV 4.33% -> 0.0433^2
    etaltime_fabs_max ~ 0.39100009 # Table 4 Tabs BSV 62.53% -> 0.6253^2

    # ---- Residual error ---------------------------------------------------
    propSd <- fixed(0); label("Proportional residual error; ZERO - not reported in source (fraction)") # not reported: Table 4 and Methods give no residual-error model
  })

  model({
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)
    tabs <- exp(ltime_fabs_max + etaltime_fabs_max)
    hill_fabs <- exp(lhill_fabs)
    km_dissolution <- exp(lkm_dissolution)

    # DoE regression (Equation 8): reciprocal in vitro maximum dissolution
    # rate from the composition (raw w/w %).
    x1 <- lactose_pct
    x2 <- hpmc100_pct
    x3 <- hpmc4000_pct
    inv_vmax_vitro <- doe_x1 * x1 + doe_x2 * x2 + doe_x3 * x3 +
      doe_x1x2 * x1 * x2 + doe_x1x3 * x1 * x3 + doe_x2x3 * x2 * x3 +
      doe_x1x2x3 * x1 * x2 * x3 + doe_x2x3diff * x2 * x3 * (x2 - x3)
    vmax_vitro <- 1 / inv_vmax_vitro

    # IVIVC correlation (Equation 9): in vivo maximum dissolution rate.
    vmax <- ivivc_int + ivivc_slope * vmax_vitro

    # Time-dependent absorbable fraction, Equation (5).
    tdiss <- tad(depot)
    if (is.na(tdiss)) tdiss <- 0
    fabs <- 1 - tdiss^hill_fabs / (tabs^hill_fabs + tdiss^hill_fabs)

    # Dose-normalised Michaelis-Menten dissolution, Equations (3)-(4).
    dose_tab <- podo(depot)
    if (is.na(dose_tab)) dose_tab <- 0
    rdiss <- 0
    if (dose_tab > 0) rdiss <- vmax * depot / (km_dissolution + depot / dose_tab)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -rdiss
    d/dt(gut) <- fabs * rdiss - ka * gut
    d/dt(central) <- ka * gut - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL; x 1000 -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
