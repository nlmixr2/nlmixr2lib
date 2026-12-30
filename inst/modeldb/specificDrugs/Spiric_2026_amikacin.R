Spiric_2026_amikacin <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous amikacin in",
    "critically ill adults with sepsis or septic shock and sepsis-associated",
    "acute kidney injury, before and during continuous veno-venous",
    "hemodiafiltration (CVVHDF) combined with an adsorptive device: either an",
    "ST150 hemofilter with a CytoSorb hemoadsorption cartridge in series, or",
    "an oXiris adsorptive hemofilter. Total clearance is the intrinsic",
    "(patient) clearance plus a configuration-specific extracorporeal",
    "clearance that applies only while the circuit is connected. Intercompartmental",
    "clearance and peripheral volume were estimated under informative NWPRI",
    "priors from Delattre 2010. Correlated exponential IIV on intrinsic",
    "clearance and central volume; combined proportional and additive",
    "residual error. No covariate was retained."
  )
  reference <- paste(
    "Spiric N, Kovacevic P, Kovacevic T, Momcicevic D, Dragic S, Zlojutro B,",
    "Jandric M, Baric G, Miljkovic B, Ostermann M, Vucicevic K. (2026).",
    "Population Pharmacokinetics of Amikacin and",
    "Monte Carlo Simulation Study in Critically Ill Septic Patients",
    "Undergoing Continuous Renal Replacement Therapy with CytoSorb or oXiris.",
    "Pharmaceutics 18(10):1304. doi:10.3390/pharmaceutics18101304"
  )
  vignette <- "Spiric_2026_amikacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "amikacin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "amikacin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    RRT_CRRT_ACTIVE = list(
      description = "Continuous renal replacement therapy circuit (CVVHDF with its adsorptive device) connected: 1 while connected, 0 before connection and after disconnection",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (circuit not connected)",
      notes = paste(
        "Time-varying within subject. Spiric 2026 Methods 2.5: the",
        "extracorporeal clearance CL_CRRT was 'applied only while the",
        "corresponding device was in use', so CL_TOT = CL_int + CL_CRRT while",
        "connected and CL_int otherwise. In the source data each patient",
        "contributed one pre-connection sample and rich samples during one",
        "continuous filter run (Methods 2.4); no sample was taken after",
        "disconnection. The paper's Monte Carlo simulations switch the",
        "circuit on for 10 h (CytoSorb) or 14 h (oXiris) on day 2 (Methods 2.7)."
      ),
      source_name = "filter indicator (time since filter)"
    ),
    HEMOADSORB_ACTIVE = list(
      description = "CytoSorb hemoadsorption cartridge in series in the CRRT circuit (1 = CytoSorb configuration, 0 = no cartridge)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no hemoadsorption cartridge in circuit)",
      notes = paste(
        "Selects the CytoSorb configuration of Spiric 2026 (Prismaflex ST150",
        "AN69ST hemofilter with a CytoSorb cartridge downstream in the venous",
        "return line, Methods 2.3) while RRT_CRRT_ACTIVE = 1. In the source the",
        "cartridge and the CVVHDF run were connected together, so within the",
        "modelled data HEMOADSORB_ACTIVE equals RRT_CRRT_ACTIVE in the 11",
        "CytoSorb patients and is 0 throughout in the 13 oXiris patients. The",
        "extracorporeal clearance it selects is linear (CL_CRRT(CytoSorb) =",
        "1.70 L/h), not the saturable sorbent arm of the Leber 2023 models:",
        "Spiric 2026 Discussion reports that a time-dependent decline in",
        "device-related clearance was not supported by the data."
      ),
      source_name = "device type (CytoSorb)"
    ),
    FILT_ADSORPTIVE = list(
      description = "oXiris adsorptive hemofilter membrane in the CRRT circuit (1 = oXiris configuration, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no oXiris membrane)",
      notes = paste(
        "Subject-level in Spiric 2026: 1 for the 13 patients treated with the",
        "oXiris set (AN69-based, polyethyleneimine-treated, heparin-grafted",
        "membrane used as both the CRRT hemofilter and the adsorber; Methods",
        "2.3), 0 for the 11 CytoSorb-configuration patients. Selects",
        "CL_CRRT(oXiris) = 2.58 L/h while RRT_CRRT_ACTIVE = 1 and",
        "HEMOADSORB_ACTIVE = 0. A CRRT circuit with neither device",
        "(RRT_CRRT_ACTIVE = 1, HEMOADSORB_ACTIVE = 0, FILT_ADSORPTIVE = 0) was",
        "not studied, and the model gives it no extracorporeal clearance."
      ),
      source_name = "device type (oXiris)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the stepwise covariate modelling (Methods 2.5) but not retained (Results 3.2). Median 89.0 kg (IQR 87.8-93.2, range 63-130), Table 1.",
      source_name = "body weight"
    ),
    CRCL = list(
      description = "Estimated creatinine clearance before treatment",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Renal function markers were screened in the SCM but not retained (Results 3.2). Median 31.1 mL/min (IQR 20.5-78.5, range 6.6-211.9), Table 1. The estimating equation is not stated.",
      source_name = "Estimated creatinine clearance"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened but not retained (Results 3.2). Median 278 umol/L (IQR 117-372, range 39-1208), Table 1.",
      source_name = "SCr"
    ),
    BFR = list(
      description = "Extracorporeal blood flow rate",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened but not retained (Results 3.2). Median 120 mL/min (CytoSorb) vs 100 mL/min (oXiris), Results 3.1.",
      source_name = "blood flow"
    )
  )

  population <- list(
    n_subjects = 24L,
    n_studies = 1L,
    species = "human",
    age_range = "27-88 years",
    age_median = "60.5 years",
    weight_range = "63-130 kg",
    weight_median = "89.0 kg",
    sex_female_pct = 29.17,
    race_ethnicity = "Not reported (single centre in Bosnia and Herzegovina)",
    disease_state = paste(
      "Sepsis or septic shock (Sepsis-3) with sepsis-associated acute kidney",
      "injury requiring CVVHDF combined with a CytoSorb cartridge (n = 11) or",
      "an oXiris membrane (n = 13)"
    ),
    dose_range = "500 mg IV as a 0.5 h infusion every 8, 12 or 24 h",
    regions = "University Clinical Centre of the Republic of Srpska, Banja Luka (Bosnia and Herzegovina)",
    renal_function = "Estimated creatinine clearance before treatment median 31.1 mL/min (range 6.6-211.9); serum creatinine median 278 umol/L",
    n_observations = "156 quantifiable concentrations: 22 before connection, 61 during CytoSorb, 73 during oXiris",
    notes = "Baseline characteristics from Spiric 2026 Table 1. Prospective observational study, September 2023 to December 2024. Serum amikacin by Roche Cobas enzyme immunoassay, LLOQ 1.2 mg/L."
  )

  ini({
    # Spiric 2026 Table 2, final-model estimates (NONMEM 7.5.0, FOCE-I).
    lcl <- log(2.79); label("Intrinsic (non-CRRT) clearance CL_int (L/h)") # Table 2: CL_int = 2.79 L/h (RSE 21.4%)
    lvc <- log(19.3); label("Central volume of distribution V1 (L)") # Table 2: V1 = 19.3 L (RSE 12.5%)
    # Q and V2 were estimated under informative NWPRI priors whose means came
    # from Delattre 2010 (Methods 2.5); the values below are the posterior
    # estimates, not the prior means.
    lq <- log(4.70); label("Intercompartmental clearance Q (L/h)") # Table 2: Q = 4.70 L/h (RSE 13.3%, footnote a: NWPRI prior)
    lvp <- log(9.15); label("Peripheral volume of distribution V2 (L)") # Table 2: V2 = 9.15 L (RSE 8.7%, footnote a: NWPRI prior)

    # Configuration-specific extracorporeal clearance, added to CL_int only
    # while the circuit is connected (Methods 2.5: CL_TOT = CL_int + CL_CRRT).
    lcl_crrt_cytosorb <- log(1.70); label("Extracorporeal clearance of the ST150 + CytoSorb configuration CL_CRRT(CytoSorb) (L/h)") # Table 2: CL_CRRT(CytoSorb) = 1.70 L/h (RSE 26.8%)
    lcl_crrt_oxiris <- log(2.58); label("Extracorporeal clearance of the oXiris configuration CL_CRRT(oXiris) (L/h)") # Table 2: CL_CRRT(oXiris) = 2.58 L/h (RSE 21.2%)

    # IIV: Table 2 footnote b gives CV% = sqrt(exp(omega^2) - 1) * 100, so
    # omega^2 = log(CV^2 + 1). The covariance 0.318 is on the same omega
    # scale: 0.318 / sqrt(0.7890 * 0.1846) = 0.83, the correlation printed in
    # footnote c.
    etalcl + etalvc ~ c(0.7890, 0.318, 0.1846) # Table 2: IIV CL 109.6% CV -> log(1.096^2 + 1) = 0.7890; covariance CL-V1 = 0.318 (r = 0.83); IIV V1 45.1% CV -> log(0.451^2 + 1) = 0.1846

    propSd <- 0.186; label("Proportional residual error (fraction)") # Table 2: proportional error 18.6%
    addSd <- 1.57; label("Additive residual error (mg/L)") # Table 2: additive error 1.57 mg/L
  })
  model({
    # Extracorporeal clearance of the connected configuration: CytoSorb
    # cartridge in series (HEMOADSORB_ACTIVE = 1) or oXiris membrane
    # (FILT_ADSORPTIVE = 1, no cartridge).
    cl_crrt <- HEMOADSORB_ACTIVE * exp(lcl_crrt_cytosorb) +
      (1 - HEMOADSORB_ACTIVE) * FILT_ADSORPTIVE * exp(lcl_crrt_oxiris)

    cl <- exp(lcl + etalcl) + RRT_CRRT_ACTIVE * cl_crrt
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: Cc in mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
