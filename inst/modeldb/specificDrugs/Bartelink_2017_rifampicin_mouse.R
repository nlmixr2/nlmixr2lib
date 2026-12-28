Bartelink_2017_rifampicin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c and nude). Quantitative systems-pharmacology",
    "PK/PD model of rifampicin against Mycobacterium tuberculosis (H37Rv) in",
    "mice, from the Bartelink 2017 mouse-to-human translational tuberculosis",
    "model. Mouse rifampicin pharmacokinetics are two-compartment with",
    "saturable (Michaelis-Menten) oral absorption and linear clearance",
    "(Supplement Table S1a); the plasma concentration drives a sigmoidal Emax",
    "enhancement of the bacterial death rate (Eq. 3, Eq. 7) on top of the",
    "capacity-limited growth / immune sub-model (see",
    "Bartelink_2017_tuberculosis_mouse). In treated animals the adaptive-immune",
    "killing is the constant Eq. 2 right-hand term thetaKDOI.0 (immune killing at",
    "average incubation time); the incubation-time-dependent increment thetaKDOI.t",
    "needs the unreported mean incubation time and is omitted pending author",
    "clarification (see the vignette Errata). Doses are in mg/kg and the volumes",
    "and clearances are per kg, so body weight cancels and the concentration is",
    "in mg/L directly."
  )
  reference <- paste(
    "Bartelink IH, Zhang N, Keizer RJ, Strydom N, Converse PJ, Dooley KE,",
    "Nuermberger EL, Savic RM. New Paradigm for Translational Modeling to",
    "Predict Long-term Tuberculosis Treatment Response. Clin Transl Sci.",
    "2017;10(5):366-379. doi:10.1111/cts.12472."
  )
  vignette <- "Bartelink_2017_tuberculosis"
  paper_specific_parameters <- c(
    "ldepot_amount50",
    "kdoi"
  )

  units <- list(time = "day", dosing = "mg/kg", concentration = "mg/L")

  covariateData <- list(
    IMMUNE_STATE = list(
      description = "Host adaptive-immune competence (experimental design factor)",
      units = "(categorical)",
      type = "categorical",
      reference_category = "0",
      notes = paste(
        "For Bartelink 2017, level 2 = immune-competent BALB/c mice and level 0 =",
        "athymic nude mice. In treated animals the immune killing is the constant",
        "thetaKDOI.0 scaled by IMMUNE_STATE / 2, so level 2 applies the full",
        "treated-animal immune killing and level 0 switches it off."
      ),
      source_name = "immune function (Table 1: BALB/c vs nude)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rifampicin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    bacteria = list(
      analyte = "Mycobacterium tuberculosis H37Rv (lung CFU)",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (BALB/c and athymic nude)",
    n_subjects = "2,187 mice (PK and PD pooled across published and unpublished studies); rifampicin PK n = 66 samples",
    n_studies = NA_integer_,
    weight_range = "doses in mg/kg, PK parameters per kg; mice weigh about 20 g",
    disease_state = "Aerosol infection with Mycobacterium tuberculosis H37Rv",
    dose_range = "Rifampicin 2.5-640 mg/kg once daily (PK sampled at 10-40 mg/kg, 5 days/week, steady state after 3 weeks)",
    regions = "United States (Johns Hopkins University); analysis at UCSF",
    notes = paste(
      "Bartelink 2017 Supplement Tables S1a (mouse PK) and S1c (drug effect),",
      "Figures 2a (PK), 3d (dose-response CFU) and Supplement Figure S4a-b.",
      "The rifampicin PK absorption parameters KAmax and KA50 were reported as",
      "absolute amounts for an about-20 g mouse (KAmax 109 ug/h, KA50 221 ug) and",
      "are expressed here per kg (KAmax 109/0.02 = 5.45 mg/kg/h, KA50 221/0.02 =",
      "11.05 mg/kg). Mouse PK time was in hours and is converted to per-day here."
    )
  )

  ini({
    # Mouse rifampicin PK: 2-compartment, linear clearance, saturable
    # (Michaelis-Menten) oral absorption. Bartelink 2017 Supplement Table S1a.
    # Rates converted from per-hour to per-day (x24).
    lcl <- log(0.084 * 24)
    label("Clearance CL (L/day/kg)") # S1a CL = 0.084 L/kg/h [RSE 11%]
    lvc <- log(0.16)
    label("Central volume of distribution V1 (L/kg)") # S1a V1 = 0.16 L/kg [RSE 21%]
    lq <- log(0.00615 * 24)
    label("Intercompartmental clearance Q (L/day/kg)") # S1a Q = 0.00615 L/h/kg [RSE 21%]
    lvp <- log(0.19)
    label("Peripheral volume of distribution V2 (L/kg)") # S1a V2 = 0.19 L/kg [RSE 24%]
    lkamax <- log(5.45 * 24)
    label("Maximum absorption flux KAmax (mg/day/kg)") # S1a KAmax = 109 ug/h = 5.45 mg/kg/h for a 20 g mouse [RSE 28%]
    ldepot_amount50 <- log(11.05)
    label("Depot amount at half-maximal absorption KA50 (mg/kg)") # S1a KA50 = 221 ug = 11.05 mg/kg for a 20 g mouse [RSE 34%]

    # Mouse rifampicin drug effect on bacterial death: sigmoidal Emax (Eq. 7),
    # Supplement Table S1c. Emax was fixed to the maximum dose level.
    lec50 <- log(1.77)
    label("Concentration producing half-maximal effect EC50 (mg/L)") # S1c EC50 = 1.77 mg/L [RSE 20%]
    lemax <- fixed(log(1.64))
    label("Maximum bacterial-killing rate Emax (1/day)") # S1c Emax = 1.64/day (fixed to max dose level)
    hill <- 0.23
    label("Sigmoidicity of the concentration-effect relationship (unitless)") # S1c gamma = 0.23 [RSE 23%]

    # Growth / immune sub-model, shared with Bartelink_2017_tuberculosis_mouse.
    kgrow <- fixed(0.78)
    label("Bacterial growth rate constant Kg (1/day)") # S1b Kgrowth = 0.78/day
    kdeath <- fixed(0.13)
    label("Natural bacterial death rate constant Kd (1/day)") # Methods Eq. 3-5: Kd = Kg - Knet = 0.78 - 0.65
    lbmax <- log(10^7.91)
    label("Maximum (carrying-capacity) bacterial burden Bmax (CFU)") # S1b Bmax = 7.91 log10 CFU
    kdoi <- fixed(0.042)
    label("Treated-animal immune killing at average incubation thetaKDOI.0 (1/day)") # S1b thetaKDOI.0 = 0.042/day
    lbaseline <- log(10^7.5)
    label("Pre-treatment bacterial burden at start of treatment (CFU)") # Fig 3d start approx 7.5 log10 CFU (grown to near carrying capacity)

    # Between-subject / between-study variability. PK: IIV on CL 26% (S1a),
    # omega^2 = ln(1+0.26^2) = 0.0645. PD: Baseline 65% CV, Bmax 172% CV,
    # correlation 74% (S1c), omega^2 = ln(1+CV^2), covariance 0.74*0.593*1.173.
    etalcl ~ 0.0645 # S1a IIV on CL = 26% CV
    etalbaseline + etalbmax ~ c(0.3524, 0.515, 1.376) # S1c Baseline 65% CV, Bmax 172% CV, correlation 74%

    # Residual error. PK proportional 38% (S1a). CFU additive on log10 combining
    # the shared 41% and replicate-specific 77% CV (S1c): 0.342 log10 CFU.
    propSd <- 0.38
    label("Proportional residual error on rifampicin concentration (fraction)") # S1a proportional residual error 38%
    addSd_log_cfu <- 0.342
    label("Additive residual error on log10 CFU (log10 CFU)") # S1c shared 41% + replicate-specific 77% CV, combined
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    kamax <- exp(lkamax)
    ka50 <- exp(ldepot_amount50)
    ec50 <- exp(lec50)
    emax <- exp(lemax)
    bmax <- exp(lbmax + etalbmax)

    # Saturable (Michaelis-Menten) absorption from the oral depot, linear
    # 2-compartment disposition.
    d/dt(depot) <- -kamax * depot / (ka50 + depot)
    d/dt(central) <- kamax * depot / (ka50 + depot) - (cl / vc) * central - (q / vc) * central + (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1
    Cc <- central / vc

    # Sigmoidal Emax enhancement of bacterial death (Eq. 7).
    edrug <- emax * Cc^hill / (ec50^hill + Cc^hill)

    # Treated-animal immune killing (constant at average incubation time).
    immune_competent <- IMMUNE_STATE / 2
    kimmune <- kdoi * immune_competent

    d/dt(bacteria) <- kgrow * (1 - bacteria / bmax) * bacteria - (kdeath + kimmune + edrug) * bacteria
    bacteria(0) <- exp(lbaseline + etalbaseline)

    log_cfu <- log10(bacteria + 1)

    Cc ~ prop(propSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
