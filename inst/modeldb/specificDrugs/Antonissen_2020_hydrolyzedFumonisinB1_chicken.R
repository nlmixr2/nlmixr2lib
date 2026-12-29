Antonissen_2020_hydrolyzedFumonisinB1_chicken <- function() {
  description <- paste(
    "Preclinical (chicken, broiler). Two-compartment population toxicokinetic",
    "model with first-order elimination for hydrolyzed fumonisin B1 (HFB1)",
    "following a single 1.25 mg/kg intravenous bolus to Ross 308 broiler",
    "chickens fed either a control diet or a fumonisins-contaminated diet for",
    "two weeks (Antonissen 2020). Fitted in Phoenix NLME (QRPEM). Experimental",
    "diet was screened as a categorical covariate on all structural parameters",
    "and was not retained. Volumes and clearances are normalized to body weight",
    "(L/kg and L/kg/h); diagonal exponential IIV on Vc, Vp, Cl and Q;",
    "multiplicative (proportional) residual error structure (magnitude not",
    "reported in source, held at zero)."
  )
  reference <- paste(
    "Antonissen G, De Baere S, Novak B, Schatzmayr D, den Hollander D,",
    "Devreese M, Croubels S. Toxicokinetics of Hydrolyzed Fumonisin B1 after",
    "Single Oral or Intravenous Bolus to Broiler Chickens Fed a Control or a",
    "Fumonisins-Contaminated Diet. Toxins (Basel). 2020;12(6):413.",
    "doi:10.3390/toxins12060413."
  )
  vignette <- "Antonissen_2020_hydrolyzedFumonisinB1_chicken"

  # Every volume and clearance in Table 1 is normalized to body weight
  # (L/kg and L/kg/h) and the IV bolus is 1.25 mg/kg BW, so state amounts
  # are mg/kg. central / vc has units (mg/kg) / (L/kg) = mg/L = ug/mL,
  # and multiplying by 1000 converts to ng/mL (Table 1 and Figure 2).
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    central = list(
      analyte = "hydrolyzed fumonisin B1",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "hydrolyzed fumonisin B1",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  # Prior two-week experimental diet (control vs. fumonisins-contaminated
  # grower diet: 10.8 mg FB1, 3.3 mg FB2 and 1.5 mg FB3/kg feed) was screened
  # by stepwise forward-backward selection (p < 0.01 inclusion, p < 0.001
  # exclusion on -2LL) on Vc, Vp, Cl and Q, and was not retained in the final
  # model (Section 2, Section 4.5, and Table 1 footnote).
  covariatesDataExcluded <- list(
    DIET_FUMONISINS = list(
      description = "Prior two-week dietary fumonisins exposure (1 = FBs-contaminated diet with 10.8 mg FB1, 3.3 mg FB2 and 1.5 mg FB3/kg feed; 0 = mycotoxin-free control diet)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened as a categorical covariate on Vc, Vp, Cl and Q via stepwise forward-backward -2LL selection; did not significantly improve -2LL for any parameter and was not retained in the final model (Results and Table 1 footnote).",
      source_name = "experimental diet (control versus FBs-contaminated)"
    )
  )

  population <- list(
    species = "chicken (Ross 308 broiler)",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "21-24 days (dosed at day 21 and day 24 in a two-way crossover)",
    weight_range = "974 +/- 109 g (control diet, n = 8) and 1036 +/- 110 g (FBs-contaminated diet, n = 8) at day 21 (mean +/- SD, p = 0.820)",
    sex_female_pct = 50,
    disease_state = "Healthy broiler chickens fed either a control diet (n = 8) or a fumonisins-contaminated diet (n = 8) for two weeks prior to dosing",
    dose_range = "1.25 mg/kg BW single IV bolus into the wing vein (vena cutanea ulnaris superficialis); oral 1.25 mg/kg BW crossover arm had too few samples above LOQ (2.5 ng/mL) for toxicokinetic modelling",
    regions = "Belgium (Ghent University, Merelbeke)",
    sampling = "Leg vein (vena metatarsalis plantaris superficialis) at 0, 5, 10, 20, 30, 40, 50 min and 1, 1.5, 2, 3, 4, 6, 9 h post-administration; UPLC-MS/MS, HFB1 LOQ 2.5 ng/mL",
    notes = paste(
      "Sixteen 1-day-old Ross 308 broiler chickens (8 male, 8 female) received",
      "a mycotoxin-free starter diet for week 1 and were randomized into two",
      "groups of 8 (4M/4F) fed either control or FBs-contaminated grower feed",
      "(10.8 mg FB1, 3.3 mg FB2, 1.5 mg FB3/kg feed) from day 8 to day 24.",
      "Two-way crossover (IV and PO HFB1 at 1.25 mg/kg BW) on days 21 and 24",
      "with a 2-day washout; birds were fasted 8 h pre-dose until 3 h",
      "post-dose. Only IV data (n = 16 birds) were modelled (Methods 4.3,",
      "Results Section 2, Table 1)."
    )
  )

  ini({
    # Structural parameters -- Table 1, 'Tvtheta' column (QRPEM in Phoenix NLME).
    # Confirmed by all seven secondary parameters in Table 1:
    #   Vss = Vc + Vp = 8.72 L/kg (Table 1: 8.72),
    #   C0 = 1250 / 3.68 = 339.67 ng/mL (Table 1: 339.59),
    #   AUC0-inf = 1250 / 16.39 = 76.27 ng*h/mL (Table 1: 76.26),
    #   Ke = Cl / Vc = 4.45 1/h (Table 1: 4.45),
    #   MRT = Vss / Cl = 0.532 h (Table 1: 0.53),
    #   T1/2alpha = 0.094 h (Table 1: 0.09), T1/2beta = 0.694 h (Table 1: 0.69).
    lvc <- log(3.68); label("Central volume of distribution Vc (L/kg)") # Table 1, row 'Vc (L/kg)': Tvtheta = 3.68 (RSE/CV = 23.47%)
    lvp <- log(5.04); label("Peripheral volume of distribution Vp (L/kg)") # Table 1, row 'Vp (L/kg)': Tvtheta = 5.04 (RSE/CV = 41.47%)
    lcl <- log(16.39); label("Total body clearance Cl (L/kg/h)") # Table 1, row 'Cl (L/kg*h)': Tvtheta = 16.39 (RSE/CV = 12.67%)
    lq  <- log(8.34); label("Intercompartmental clearance Q (L/kg/h)") # Table 1, row 'Q (L/kg*h)': Tvtheta = 8.34 (RSE/CV = 41.37%)

    # Inter-individual variability -- Table 1, 'omega' column (exponential IIV,
    # Equation 2). Table 1 footnote explicitly defines omega as 'variance of
    # the interindividual variability (only for fixed parameters)', matching
    # Phoenix NLME Omega output and the Figure S1A IPRED range (see vignette
    # Assumptions and deviations).
    etalvc ~ 0.095 # Table 1, row 'Vc (L/kg)': omega variance = 0.095 (~31.6% CV)
    etalvp ~ 0.009 # Table 1, row 'Vp (L/kg)': omega variance = 0.009 (~9.5% CV)
    etalcl ~ 0.126 # Table 1, row 'Cl (L/kg*h)': omega variance = 0.126 (~36.7% CV)
    etalq  ~ 0.391 # Table 1, row 'Q (L/kg*h)': omega variance = 0.391 (~69.2% CV)

    # Residual error -- Methods 4.5 Equation (3) specifies a multiplicative
    # (proportional) residual error model Cobs = Cpred * (1 + eps), but the
    # numerical estimate of sigma is not reported in the main text, Table 1,
    # figures, or Supplementary Materials. Held at 0 so the model encodes the
    # published proportional structure without inventing an unreported variance.
    propSd <- fixed(0); label("Proportional residual error; not published in source (fraction)") # Methods 4.5 Eq. 3 (structure stated; magnitude not reported in Table 1 or supplement)
  })

  model({
    # 1. Individual parameters (exponential IIV, Methods 4.5 Equation 2)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    cl <- exp(lcl + etalcl)
    q  <- exp(lq  + etalq)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment ODE system for IV bolus (Methods 4.5 Equation 1;
    #    printed Equation 1 carries a stray 1/Vc and 1/Vp factor on the LHS
    #    of the amount equations, whereas Table 1 secondary parameters confirm
    #    standard clearance-parameterized amount ODEs).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Observation and residual error (Methods 4.5 Equation 3).
    #    central (mg/kg) / vc (L/kg) = mg/L = ug/mL; x 1000 converts to ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
