Sy_2017_irinotecan_sn38_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Population pharmacokinetic model of the active",
    "metabolite SN-38 (10-hydroxy-7-ethyl camptothecin) after 1-h intravenous",
    "infusion of irinotecan in beagle dogs (Sy 2017, Table S1; N = 14). SN-38",
    "disposition is a two-compartment model with zero-order input: the rapid",
    "SN-38 rise is modelled as a 1-h infusion directly into the central",
    "compartment. Every structural parameter is apparent (CL/F, Q/F, Vc/F,",
    "Vp/F), relative to irinotecan dose. UNIT-LABEL CORRECTION (maintainers,",
    "see the vignette Errata): Table S1 prints the volumes and clearances with",
    "mL/kg and mL/h/kg labels; those labels are dimensionally wrong (they",
    "mis-scale the paper's own Table 2 SN-38 exposures by about 130-fold), and",
    "are corrected to absolute L and L/h per dog, with the printed NUMBERS left",
    "exactly as published and irinotecan dosed as a TOTAL amount in mg (dose in",
    "mg/kg times body weight).",
    sep = " "
  )
  reference <- paste(
    "Sy SKB, Zhang X, Hoch U, Nagapudi K, Eldon MA (2017).",
    "Etirinotecan pegol administration is associated with lower incidences of",
    "neutropenia compared to irinotecan administration.",
    "Cancer Chemother Pharmacol 79(1):57-67.",
    "doi:10.1007/s00280-016-3192-6. PMCID: PMC5225190.",
    "Parameters from supplemental Table S1 with the mL unit labels corrected",
    "to absolute L per dog (see the vignette).",
    sep = " "
  )
  vignette <- "Sy_2017_etirinotecanPegol_neutropenia"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "SN-38", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "SN-38", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "beagle dog (Marshall)",
    n_subjects = 14L,
    n_studies = 1L,
    age_range = "6-7 months",
    sex_female_pct = 50,
    disease_state = "Healthy laboratory beagle dogs in a repeat-dose toxicology study",
    dose_range = paste(
      "Irinotecan 20 or 25 mg/kg by 1-h intravenous infusion once weekly on",
      "Days 1, 8, 15 and 22."
    ),
    notes = paste(
      "SN-38 was quantified by LC-MS/MS; concentrations were below the limit of",
      "quantitation after 48 h post-dose. Model estimated in NONMEM with FOCE-I",
      "and ADVAN6. Baseline body weights were not reported in the paper; the",
      "absolute (per-dog) clearances and volumes imply total-mg dosing (dose in",
      "mg/kg times body weight), so a weight is needed only to build the dose",
      "records, not to use the model."
    )
  )

  ini({
    # Structural parameters are Sy 2017 supplemental Table S1 (final model
    # mean), with the printed mL unit labels corrected to absolute L per the
    # maintainers' dimensional analysis (see the vignette Errata). The printed
    # NUMBERS are used verbatim. Parameters are apparent (CL/F etc.), relative
    # to irinotecan dose.
    lcl <- log(2360)
    label("Apparent SN-38 clearance CL/F relative to irinotecan dose (L/h)") # Table S1 'Apparent clearance (CL)' 2360 (SE 361); printed mL/h/kg corrected to L/h per dog
    lvc <- log(7760)
    label("Apparent SN-38 central volume Vc/F relative to irinotecan dose (L)") # Table S1 'Apparent volume of central compartment (Vc)' 7760 (SE 1070); printed mL/kg corrected to L per dog
    lvp <- log(18200)
    label("Apparent SN-38 peripheral volume Vp/F relative to irinotecan dose (L)") # Table S1 'Apparent volume of peripheral compartment (Vp)' 18200 (SE 4100); printed mL/kg corrected to L per dog
    lq <- log(4030)
    label("Apparent SN-38 intercompartmental clearance Q/F relative to irinotecan dose (L/h)") # Table S1 'Intercompartmental clearance (Q)' 4030 (SE 878); printed mL/h/kg corrected to L/h per dog

    # Between-subject variability. Table S1 reports '%CV' for an exponential
    # model; following the same first author's Sy 2018 convention (tabulated
    # %CV equals sqrt(variance)), the omega variance on the log scale is
    # (CV/100)^2. Methods: 'The BSV was characterized by an exponential model
    # for all parameters except Vp/F' and 'There was no BOV'.
    etalcl ~ 0.309136 # Table S1 IIV '%CV of CL' 55.6 (SE 32); var = 0.556^2
    etalvc ~ 0.056169 # Table S1 IIV '%CV of Vc' 23.7 (SE 21.6); var = 0.237^2
    etalq ~ 0.272484 # Table S1 IIV '%CV of Q' 52.2 (SE 64.7); var = 0.522^2

    propSd <- 0.26
    label("SN-38 proportional residual error (fraction)") # Table S1 'Proportional residual error (%)' 26 (SE 17.3)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Zero-order input: SN-38 is modelled as a 1-h infusion directly into the
    # central compartment (set the infusion duration on the dose record).
    # States hold apparent absolute amounts (dose in total mg), so amount /
    # volume is a concentration in mg/L; * 1000 converts to ng/mL.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
