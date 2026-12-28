Xie_2002_irinotecan <- function() {
  description <- paste(
    "Population PK model of intravenous irinotecan (CPT-11) and its",
    "metabolites SN-38 and SN-38 glucuronide (SN-38G) in adults with solid",
    "tumours (Xie 2002). Irinotecan is three-compartment with every",
    "clearance and volume directly proportional to body surface area. All",
    "irinotecan clearance forms SN-38 and all SN-38 clearance forms SN-38G",
    "(first order); each metabolite is two-compartment with apparent",
    "clearances and volumes (divided by the unidentified formation",
    "fraction) that carry no BSA scaling. Companion exposure-diarrhea",
    "models: Xie_2002_irinotecan_diarrhea_irinotecan and",
    "Xie_2002_irinotecan_diarrhea_sn38g."
  )
  reference <- paste(
    "Xie R, Mathijssen RHJ, Sparreboom A, Verweij J, Karlsson MO. Clinical",
    "pharmacokinetics of irinotecan and its metabolites in relation with",
    "diarrhea. Clin Pharmacol Ther. 2002;72(3):265-275.",
    "doi:10.1067/mcp.2002.126741."
  )
  vignette <- "Xie_2002_irinotecan"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  dosing <- c("central")

  # Metabolite states hold amounts on the apparent (CL/Fm, V/Fm) scale, so a
  # metabolite amount divided by its apparent volume is the measured
  # metabolite concentration. The molar-mass ratios of SN-38 and SN-38G to
  # irinotecan are absorbed into the formation fractions with the same
  # reasoning.
  compartmentData <- list(
    central = list(analyte = "irinotecan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "irinotecan", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "irinotecan", units = "mg", specimen = "tissue", verified = TRUE),
    central_sn38 = list(analyte = "SN-38", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_sn38 = list(analyte = "SN-38", units = "mg", specimen = "tissue", verified = TRUE),
    central_sn38g = list(analyte = "SN-38 glucuronide", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_sn38g = list(analyte = "SN-38 glucuronide", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Direct proportionality on every irinotecan clearance,",
        "intercompartmental clearance and volume (Results: 'including body",
        "surface area as a covariate for all pharmacokinetic parameters",
        "(direct proportionality)'; Table II values are per m^2). The",
        "SN-38 and SN-38G parameters are reported in L/h and L (Table III)",
        "and are not BSA-scaled. Median 1.87 m^2 (range 1.29-2.40, Table I)."
      ),
      source_name = "BSA"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (generalized additive model); 'Sex and age were not significantly correlated to any pharmacokinetic parameter.'",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened; not significantly correlated with any PK parameter.",
      source_name = "Sex"
    ),
    CONMED_CISPLATIN = list(
      description = "Concomitant cisplatin",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened; 'Coadministration with cisplatin was found to have no significant effect on irinotecan pharmacokinetics.' 56 of 109 patients.",
      source_name = "Cisplatin"
    ),
    CONMED_TIPIFARNIB = list(
      description = "Concomitant tipifarnib (R115777)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened; 'the influence of R115777 on irinotecan clearance was less than 15%' and was not retained (not clinically significant). 26 of 109 patients.",
      source_name = "R115777"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 109L,
    n_courses = "153 evaluable courses (44 patients had a second course)",
    age_range = "34-75 years (54, Table I)",
    weight_range = "38-115 kg (74, Table I)",
    bsa_range = "1.29-2.40 m^2 (median 1.87, Table I)",
    sex_female_pct = 100 * 44 / 109,
    disease_state = paste(
      "Adults with histologically or cytologically proven malignant solid",
      "tumours (colorectal 69, (adeno)carcinoma of unknown primary 12,",
      "gastrointestinal 9, lung 6, head or neck 6, miscellaneous 7)."
    ),
    dose_range = paste(
      "Irinotecan 100-350 mg/m^2 (median 300) as a 1.5 h (0.75-2.25 h)",
      "intravenous infusion once every 21 days; alone (27 patients) or with",
      "cisplatin (56) or tipifarnib (R115777, 26)."
    ),
    regions = "Netherlands (Erasmus MC-Daniel den Hoed Cancer Center, Rotterdam), treated 1996-2001.",
    notes = paste(
      "Irinotecan and SN-38 were measured in all 109 patients and SN-38G in",
      "57. Total (lactone + carboxylate) concentrations by HPLC with",
      "fluorescence detection, LLOQ 2.0 ng/mL. Sequential fit: individual",
      "irinotecan parameters were fixed for the SN-38 fit and individual",
      "SN-38 parameters for the SN-38G fit. NONMEM VI, FOCE with",
      "interaction."
    )
  )

  ini({
    # Irinotecan (Table II). Per m^2 of body surface area.
    lcl <- log(16.9); label("Irinotecan clearance per m^2 BSA, CL (L/h/m^2)") # Table II CL = 16.9 L/h/m^2 (RSE 3.5%)
    lvc <- log(36.7); label("Irinotecan central volume per m^2 BSA, V1 (L/m^2)") # Table II V1 = 36.7 L/m^2 (RSE 12%)
    lq <- log(61.0); label("Irinotecan intercompartmental clearance to V2 per m^2 BSA, Q2 (L/h/m^2)") # Table II Q2 = 61.0 L/h/m^2 (RSE 58%)
    lvp <- log(35.9); label("Irinotecan first peripheral volume per m^2 BSA, V2 (L/m^2)") # Table II V2 = 35.9 L/m^2 (RSE 9.9%)
    lq2 <- log(4.75); label("Irinotecan intercompartmental clearance to V3 per m^2 BSA, Q3 (L/h/m^2)") # Table II Q3 = 4.75 L/h/m^2 (RSE 17%)
    lvp2 <- log(67.9); label("Irinotecan second peripheral volume per m^2 BSA, V3 (L/m^2)") # Table II V3 = 67.9 L/m^2 (RSE 13%)

    # SN-38 (Table III). Apparent parameters, divided by the formation fraction.
    lcl_sn38 <- log(712); label("SN-38 apparent clearance, CL/Fm (L/h)") # Table III SN-38 CL/Fm = 712 L/h (RSE 11%)
    lq_sn38 <- log(1530); label("SN-38 apparent intercompartmental clearance, Q2/Fm (L/h)") # Table III SN-38 Q2/Fm = 1,530 L/h (RSE 7.8%)
    lvc_sn38 <- log(408); label("SN-38 apparent central volume, V1/Fm (L)") # Table III SN-38 V1/Fm = 408 L (RSE 9.9%)
    lvp_sn38 <- log(71600); label("SN-38 apparent peripheral volume, V2/Fm (L)") # Table III SN-38 V2/Fm = 71,600 L (RSE 16%)

    # SN-38G (Table III). Apparent parameters.
    lcl_sn38g <- log(66.8); label("SN-38G apparent clearance, CL/Fm (L/h)") # Table III SN-38G CL/Fm = 66.8 L/h (RSE 10%)
    lq_sn38g <- log(23.9); label("SN-38G apparent intercompartmental clearance, Q2/Fm (L/h)") # Table III SN-38G Q2/Fm = 23.9 L/h (RSE 18%)
    lvc_sn38g <- log(37); label("SN-38G apparent central volume, V1/Fm (L)") # Table III SN-38G V1/Fm = 37 L (RSE 10%)
    lvp_sn38g <- log(48.4); label("SN-38G apparent peripheral volume, V2/Fm (L)") # Table III SN-38G V2/Fm = 48.4 L (RSE 14%)

    # IIV: exponential (Methods). Tables II-III report %CV, converted as
    # omega^2 = log(1 + CV^2); the paper does not define its CV.
    etalcl ~ log(1 + 0.32^2) # Table II IIV CL 32%
    etalq ~ log(1 + 0.74^2) # Table II IIV Q2 74%
    etalq2 ~ log(1 + 0.47^2) # Table II IIV Q3 47%
    etalvc ~ log(1 + 0.26^2) # Table II IIV V1 26%
    etalvp ~ log(1 + 0.27^2) # Table II IIV V2 27%
    etalvp2 ~ log(1 + 0.45^2) # Table II IIV V3 45%
    etalcl_sn38 ~ log(1 + 0.58^2) # Table III SN-38 IIV CL/Fm 58%
    etalq_sn38 ~ log(1 + 0.56^2) # Table III SN-38 IIV Q2/Fm 56%
    etalvc_sn38 ~ log(1 + 0.89^2) # Table III SN-38 IIV V1/Fm 89%
    etalvp_sn38 ~ log(1 + 0.59^2) # Table III SN-38 IIV V2/Fm 59%
    etalcl_sn38g ~ log(1 + 0.80^2) # Table III SN-38G IIV CL/Fm 80%
    etalq_sn38g ~ log(1 + 0.97^2) # Table III SN-38G IIV Q2/Fm 97%
    etalvc_sn38g ~ log(1 + 0.75^2) # Table III SN-38G IIV V1/Fm 75%
    etalvp_sn38g ~ log(1 + 0.59^2) # Table III SN-38G IIV V2/Fm 59%

    # Residual error: e1 = SD of the additive and e2 = CV of the
    # proportional component (Table II-III footnotes).
    addSd <- 1.3; label("Additive residual SD, irinotecan (ng/mL)") # Table II e1 = 1.3 ng/mL (RSE 40%)
    propSd <- 0.167; label("Proportional residual SD, irinotecan (fraction)") # Table II e2 = 16.7% (RSE 4.2%)
    addSd_sn38 <- 0.56; label("Additive residual SD, SN-38 (ng/mL)") # Table III SN-38 e1 = 0.56 ng/mL (RSE 26%)
    propSd_sn38 <- 0.268; label("Proportional residual SD, SN-38 (fraction)") # Table III SN-38 e2 = 26.8% (RSE 4.5%)
    addSd_sn38g <- 34.5; label("Additive residual SD, SN-38G (ng/mL)") # Table III SN-38G e1 = 34.5 ng/mL (RSE 12%); no proportional term ('-')
  })
  model({
    # Direct proportionality of all irinotecan parameters to BSA (Results)
    cl <- exp(lcl + etalcl) * BSA
    vc <- exp(lvc + etalvc) * BSA
    q <- exp(lq + etalq) * BSA
    vp <- exp(lvp + etalvp) * BSA
    q2 <- exp(lq2 + etalq2) * BSA
    vp2 <- exp(lvp2 + etalvp2) * BSA

    cl_sn38 <- exp(lcl_sn38 + etalcl_sn38)
    q_sn38 <- exp(lq_sn38 + etalq_sn38)
    vc_sn38 <- exp(lvc_sn38 + etalvc_sn38)
    vp_sn38 <- exp(lvp_sn38 + etalvp_sn38)

    cl_sn38g <- exp(lcl_sn38g + etalcl_sn38g)
    q_sn38g <- exp(lq_sn38g + etalq_sn38g)
    vc_sn38g <- exp(lvc_sn38g + etalvc_sn38g)
    vp_sn38g <- exp(lvp_sn38g + etalvp_sn38g)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    kel_sn38 <- cl_sn38 / vc_sn38
    k12_sn38 <- q_sn38 / vc_sn38
    k21_sn38 <- q_sn38 / vp_sn38
    kel_sn38g <- cl_sn38g / vc_sn38g
    k12_sn38g <- q_sn38g / vc_sn38g
    k21_sn38g <- q_sn38g / vp_sn38g

    # Methods: SN-38 formed from irinotecan and SN-38G from SN-38, both first
    # order; on the apparent scale the whole parent elimination flux enters
    # the metabolite.
    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(central_sn38) <- kel * central - (kel_sn38 + k12_sn38) * central_sn38 + k21_sn38 * peripheral1_sn38
    d/dt(peripheral1_sn38) <- k12_sn38 * central_sn38 - k21_sn38 * peripheral1_sn38
    d/dt(central_sn38g) <- kel_sn38 * central_sn38 - (kel_sn38g + k12_sn38g) * central_sn38g + k21_sn38g * peripheral1_sn38g
    d/dt(peripheral1_sn38g) <- k12_sn38g * central_sn38g - k21_sn38g * peripheral1_sn38g

    # mg/L -> ng/mL
    Cc <- central / vc * 1000
    Cc_sn38 <- central_sn38 / vc_sn38 * 1000
    Cc_sn38g <- central_sn38g / vc_sn38g * 1000

    Cc ~ add(addSd) + prop(propSd)
    Cc_sn38 ~ add(addSd_sn38) + prop(propSd_sn38)
    Cc_sn38g ~ add(addSd_sn38g)
  })
}
