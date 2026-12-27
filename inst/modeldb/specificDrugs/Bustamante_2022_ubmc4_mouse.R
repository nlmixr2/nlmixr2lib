Bustamante_2022_ubmc4_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment pharmacokinetic model with first-order",
    "oral absorption and linear elimination for UBMC-4, an investigational",
    "Trypanosoma cruzi AKT-like kinase pleckstrin homology domain inhibitor, in",
    "adult BALB/c mice after a single 200 mg/kg (5 mg per 25 g mouse) oral",
    "dose. Fitted to pooled plasma concentration-time data by maximum",
    "likelihood in ADAPT 5 with a linear combined1 residual error model",
    "(SD = addSd + propSd * Cc; intercept collapsed to 0.2472e-44 ug/mL,",
    "slope 0.1071) and no inter-individual variability.",
    sep = " "
  )
  reference <- paste(
    "Bustamante C, Diez-Mejia AF, Arbelaez N, Soares MJ, Robledo SM,",
    "Ochoa R, Varela-M RE, Marin-Villa M.",
    "In Silico, In Vitro, and Pharmacokinetic Studies of UBMC-4, a Potential",
    "Novel Compound for Treating against Trypanosoma cruzi.",
    "Pathogens. 2022;11(6):616.",
    "doi:10.3390/pathogens11060616.",
    sep = " "
  )
  vignette <- "Bustamante_2022_ubmc4_mouse"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )

  # All doses are administered orally in mg; apparent volumes are in L and
  # apparent clearances in L/h (Table 3), so central / vc has units mg/L,
  # which is numerically identical to the ug/mL used throughout the paper.
  # Absolute bioavailability (F) was not determined because no intravenous
  # arm was studied (Section 2.5, Section 4.11); clearance and volumes are
  # apparent (/F) parameters.

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "UBMC-4",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "UBMC-4",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "UBMC-4",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (BALB/c, male and female)",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "12 weeks",
    weight_median = "25 g (reported average weight)",
    sex_female_pct = 50,
    disease_state = "Healthy, specific-pathogen-free uninfected BALB/c mice (Section 4.10)",
    dose_range = "Single oral dose of 200 mg/kg (5 mg in 200 uL of 60 mM Kolliphor RH40 aqueous solution per 25 g mouse; Section 4.11)",
    regions = "Not applicable (preclinical; Universidad de Antioquia, Medellin, Colombia)",
    notes = paste(
      "A total of 30 twelve-week-old BALB/c mice (15 males, 15 females) were",
      "randomly divided into a UBMC-4 treatment group (n = 15) and a vehicle",
      "control group (n = 15) (Section 4.11). Blood samples were collected via",
      "intracardiac puncture under general anesthesia at 0, 1, 2, 3, 5, 6, 8,",
      "and 24 h post-dose and quantified by reverse-phase HPLC-UV at 300 nm",
      "(linearity 0.5-20 ug/mL, r2 = 0.969; Table 1 and Supplementary Table S2).",
      "A single pooled plasma concentration profile (Table 1) was fitted by",
      "maximum likelihood in ADAPT 5; no inter-individual variability or",
      "covariates were estimated. The paper also evaluated multiple-dose",
      "simulations of 2.5 mg every 12 h and 2.0 mg every 24 h against the in",
      "vitro Trypanosoma cruzi amastigote EC50 of 1.85 +/- 1 uM (0.774 ug/mL;",
      "Section 2.2, Section 2.6, Figure 6).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (Table 3; 200 mg/kg = 5 mg oral single dose in
    # 25 g mice, fitted in ADAPT 5 by maximum likelihood, -LL = -100.874,
    # AIC = -187.749, r2 = 0.968). Bioavailability F was not determined
    # because no IV data were collected; clearances and volumes are apparent.
    lka <- log(0.6213); label("First-order oral absorption rate constant (1/h)")           # Table 3: Ka = 0.6213 h^-1
    lcl <- log(0.0357); label("Apparent total clearance CLt/F (L/h)")                      # Table 3: CLt/F = 0.0357 L/h
    lvc <- log(0.6930); label("Apparent central volume of distribution Vc/F (L)")          # Table 3: Vc/F = 0.6930 L
    lq  <- log(0.2514); label("Apparent intercompartmental clearance CLd/F (L/h)")         # Table 3: CLd/F = 0.2514 L/h
    lvp <- log(0.4360); label("Apparent peripheral volume of distribution Vp/F (L)")       # Table 3: Vp/F = 0.4360 L

    # Residual error (Section 2.5). ADAPT 5 linear-SD variance model:
    # SD(Y) = sigma_intercept + sigma_slope * Y, corresponding to nlmixr2
    # combined1(). The intercept collapsed to 0.2472e-44 ug/mL (effectively
    # zero), leaving proportional error of 10.71%. Together with the 5
    # structural parameters, these 7 estimated parameters reproduce the
    # reported AIC = 2 * 7 + 2 * (-100.874) = -187.748 (Table 2: -187.749).
    addSd  <- 0.2472e-44; label("Additive residual error SD, ADAPT 5 intercept (ug/mL)")   # Section 2.5: SD of the intercept = 0.2472 x 10^-44
    propSd <- 0.1071;     label("Proportional residual error SD, ADAPT 5 slope (fraction)") # Section 2.5: SD of the slope = 0.1071
  })

  model({
    # 1. Structural PK parameters (no covariates or IIV in the naive-pooled
    #    ADAPT 5 fit)
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q  <- exp(lq)
    vp <- exp(lvp)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 3. Two-compartment oral disposition ODE system (Section 2.5, Table 3)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1

    # 4. Observation and ADAPT 5 linear-SD (combined1) residual error
    #    Dose in mg, Vc/F in L -> Cc in mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
