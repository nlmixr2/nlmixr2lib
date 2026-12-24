Li_2024_RBD1016_monkey <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Semi-mechanistic PK model of the GalNAc-conjugated siRNA",
    "RBD1016: first-order subcutaneous absorption into a one-compartment plasma space, linear plasma",
    "clearance, ASGPR receptor binding (zero-order receptor synthesis, first-order degradation,",
    "second-order association and first-order dissociation) with internalisation of the",
    "ASGPR-siRNA complex into a liver compartment and first-order elimination from liver. Same",
    "structure as the mouse PK part, with Kon, Koff and Kint estimated in monkeys. The",
    "between-subject variability and residual-error magnitudes are not reported, so the model is",
    "typical-value only.",
    sep = " "
  )
  reference <- paste(
    "Li Q, Geng T, Li H, Zheng S, Svedlund S, Gan L, Egnell AC, Gao S, Chen R, Hu P.",
    "Analysis of the pharmacokinetics and efficacy of RBD1016 - A GalNAc-siRNA targeting",
    "Hepatitis B Virus X gene using semi-mechanistic PK/PD model. Heliyon. 2024;10(11):e31924.",
    "doi:10.1016/j.heliyon.2024.e31924",
    sep = " "
  )
  vignette <- "Li_2024_RBD1016"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")

  compartmentData <- list(
    depot = list(analyte = "RBD1016", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "RBD1016", units = "nmol", specimen = "plasma", verified = TRUE),
    target = list(
      analyte = "free asialoglycoprotein receptor (ASGPR)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    complex = list(
      analyte = "RBD1016 - ASGPR complex",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    liver = list(analyte = "RBD1016", units = "nmol", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "cynomolgus monkey",
    n_subjects = 12L,
    n_studies = 1L,
    weight_range = "Not reported",
    sex_female_pct = 50,
    disease_state = "Healthy",
    dose_range = "Single SC dose of 1, 3 or 9 mg/kg (4 monkeys per dose)",
    regions = "China (preclinical study)",
    notes = paste(
      "Li 2024 Methods 'PK and HBsAg data collection' and Table S1: serial plasma samples from",
      "pre-dose to day 168 and liver samples by repeated ultrasound-guided percutaneous needle",
      "biopsy at days 2, 14, 28, 56, 84, 112, 140 and 168; 190 plasma and liver concentrations in",
      "the analysis. Individual data were fitted (Phoenix NLME 8.3.1, FOCE-ELS) with exponential",
      "between-subject variability, but neither the variances nor the parameters that carry them",
      "are reported.",
      sep = " "
    )
  )

  ini({
    # PK - Li 2024 Table 1, 'Monkey Estimate (RSE%)' column
    lka <- log(0.315); label("Subcutaneous absorption rate constant Ka (1/h)") # Table 1 'Ka' monkey = 0.315 (RSE 9.9%)
    lcl <- log(1.89); label("Plasma RBD1016 clearance CL (L/h)") # Table 1 'CL' monkey = 1.89 (RSE 9.0%)
    lvc <- log(2.33); label("Central (plasma) volume of distribution V (L)") # Table 1 'V' monkey = 2.33 (RSE 11.7%)
    lv_liver <- fixed(log(63)); label("Liver weight Vliver (g)") # Table 1 'Vliver' monkey = 63 (Fixed), from the paper's ref. 27

    # ASGPR binding and uptake - Li 2024 Table 1, monkey column
    lkon <- log(0.004); label("Association rate constant for GalNAc to ASGPR Kon (1/(nM*h))") # Table 1 'Kon' monkey = 0.004 (RSE 21.4%)
    lkoff <- log(1.56); label("Dissociation rate constant for GalNAc to ASGPR Koff (1/h)") # Table 1 'Koff' monkey = 1.56 (RSE 14.5%)
    lkdeg <- fixed(log(0.044)); label("Degradation rate constant for ASGPR Kdeg (1/h)") # Table 1 'Kdeg' monkey = 0.044 (Fixed), Bon 2017, same as mice
    lkint <- log(0.137); label("Internalisation rate constant for bound ASGPR Kint (1/h)") # Table 1 'Kint' monkey = 0.137 (RSE 16.6%)
    lrbase_target <- fixed(log(339)); label("Baseline ASGPR concentration R0 (nM)") # Table 1 'R0' monkey = 339 (Fixed), Ayyar 2021; Discussion rounds it to 340
    lkel_liver <- log(0.0009); label("First-order elimination rate constant of RBD1016 from liver Ke_liver (1/h)") # Table 1 'Ke_liver' monkey = 0.0009 (RSE 16.6%); Results: liver half-life 32.1 days

    # Residual error: Methods 'Statistical model' gives Cobs = Cpred*(1 + eps1) + eps2, but no sigma
    # value is reported anywhere in the paper or its supplement.
    propSd <- fixed(0); label("Proportional residual error, plasma RBD1016; magnitude not reported (fraction)") # not reported
    addSd <- fixed(0); label("Additive residual error, plasma RBD1016; magnitude not reported (nM)") # not reported
    propSd_Cliver <- fixed(0); label("Proportional residual error, liver RBD1016; magnitude not reported (fraction)") # not reported
    addSd_Cliver <- fixed(0); label("Additive residual error, liver RBD1016; magnitude not reported (nmol/g)") # not reported
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    v_liver <- exp(lv_liver)
    kon <- exp(lkon)
    koff <- exp(lkoff)
    kdeg <- exp(lkdeg)
    kint <- exp(lkint)
    rbase_target <- exp(lrbase_target)
    kel_liver <- exp(lkel_liver)

    # Ksyn = Kdeg x R0 (Methods, below Equation 4)
    ksyn <- kdeg * rbase_target

    # Equations 2-5 are written for concentrations in the plasma volume V (the free receptor R and
    # the complex RC included); the states here are the matching amounts (concentration x V), so
    # binding flux kon*Cc*R*V = kon*Cc*target. Equations 3-4 as printed omit the factor R from the
    # association term; Equation 2 carries it, and only Kon*Cplasma*R is dimensionally a rate.
    Cc <- central / vc
    bind <- kon * Cc * target
    unbind <- koff * complex

    # Equation 1: the dose is entered in nmol (mg/kg x body weight / MW 15479.38 g/mol); F is not
    # reported and is taken as 1.
    d/dt(depot) <- -ka * depot
    # Equation 2 (x V)
    d/dt(central) <- ka * depot - cl * Cc - bind + unbind
    # Equation 3 (x V)
    d/dt(target) <- ksyn * vc - kdeg * target - bind + unbind
    # Equation 4 (x V)
    d/dt(complex) <- bind - unbind - kint * complex
    # Equation 5 (x Vliver): dCliver/dt = Kint*RC*V/Vliver - Ke_liver*Cliver
    d/dt(liver) <- kint * complex - kel_liver * liver

    target(0) <- rbase_target * vc

    # Liver concentration (nmol/g), as in Fig. 6
    Cliver <- liver / v_liver

    Cc ~ add(addSd) + prop(propSd) + combined2()
    Cliver ~ add(addSd_Cliver) + prop(propSd_Cliver) + combined2()
  })
}
