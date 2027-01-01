Minichmayr_2021_irinotecan <- function() {
  description <- paste(
    "Population PK/PD model of intravenous irinotecan (CPT-11), its active",
    "metabolite SN-38 and SN-38 glucuronide (SN-38G), and neutropenia in",
    "adults with solid tumours (Minichmayr 2021), assembled to design a",
    "UGT1A1 pharmacogenomic dosing trial. Irinotecan is three-compartment;",
    "all irinotecan clearance forms SN-38 and all SN-38 clearance forms",
    "SN-38G, each metabolite two-compartment, with metabolite clearances and",
    "volumes apparent (divided by the unidentified formation fraction).",
    "UGT1A1 poor metabolisers (*1/*28 or *28/*28) have a 35.7% lower SN-38",
    "clearance and their own SN-38 intercompartmental clearance. All",
    "clearances and volumes scale linearly with body surface area (reference",
    "1.87 m^2). SN-38 plasma concentration (converted to umol/L) drives a",
    "Friberg myelosuppression chain (proliferating pool, three transit",
    "compartments, circulating neutrophils with feedback) through a linear",
    "inhibition of proliferation."
  )
  reference <- paste(
    "Minichmayr IK, Karlsson MO, Jonsson S. Pharmacometrics-Based",
    "Considerations for the Design of a Pharmacogenomic Clinical Trial",
    "Assessing Irinotecan Safety. Pharm Res. 2021;38(4):593-605.",
    "doi:10.1007/s11095-021-03024-w.",
    "PK structure from Xie R, Mathijssen RHJ, Sparreboom A, Verweij J,",
    "Karlsson MO. Clin Pharmacol Ther. 2002;72(3):265-275",
    "(doi:10.1067/mcp.2002.126741); myelosuppression structure from Friberg",
    "LE et al. J Clin Oncol. 2002;20(24):4713-4721",
    "(doi:10.1200/JCO.2002.02.140); UGT1A1 effect on SN-38 clearance from",
    "Valenzuela Jimenez B et al. Farm Hosp. 2013."
  )
  vignette <- "Minichmayr_2021_irinotecan"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL",
    ANC = "10^9/L"
  )

  dosing <- c("central")

  # Metabolite states hold amounts on the apparent (CL/fm, V/fm) scale of the
  # Xie 2002 model, so a metabolite amount divided by its apparent volume is
  # the measured metabolite concentration in ng/mL (Figure 1; Supplementary
  # Figure S1 reproduces with this convention).
  compartmentData <- list(
    central = list(analyte = "irinotecan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "irinotecan", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "irinotecan", units = "mg", specimen = "tissue", verified = TRUE),
    central_sn38 = list(analyte = "SN-38", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_sn38 = list(analyte = "SN-38", units = "mg", specimen = "tissue", verified = TRUE),
    central_sn38g = list(analyte = "SN-38 glucuronide", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_sn38g = list(analyte = "SN-38 glucuronide", units = "mg", specimen = "tissue", verified = TRUE),
    precursor1 = list(
      analyte = "proliferating neutrophil progenitors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor2 = list(analyte = "maturing neutrophils", units = "10^9/L", specimen = "not applicable", verified = TRUE),
    precursor3 = list(analyte = "maturing neutrophils", units = "10^9/L", specimen = "not applicable", verified = TRUE),
    precursor4 = list(analyte = "maturing neutrophils", units = "10^9/L", specimen = "not applicable", verified = TRUE),
    circ = list(analyte = "circulating neutrophils", units = "10^9/L", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear proportional scaling (BSA / 1.87) of every clearance,",
        "intercompartmental clearance and volume of irinotecan, SN-38 and",
        "SN-38G. The paper states that BSA was added as a covariate on the",
        "distribution and elimination parameters of all three entities and",
        "that the Table I values refer to 1.87 m^2, but prints no BSA",
        "coefficient; proportional scaling is the parameter-free form",
        "consistent with that (see the vignette Assumptions)."
      ),
      source_name = "BSA"
    ),
    SNP_UGT1A1_RS8175347_HET = list(
      description = "UGT1A1*28 heterozygote (*1/*28) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Together with SNP_UGT1A1_RS8175347_HOM forms the paper's 'poor",
        "metaboliser' group (*1/*28 or *28/*28), which carries the lower",
        "SN-38 clearance, its own SN-38 intercompartmental clearance and its",
        "own SN-38 clearance IIV. The fit was a mixture model with the",
        "poor-metaboliser fraction fixed to 0.62 (genotype unobserved); here",
        "the subpopulation is selected by the genotype covariates."
      ),
      source_name = "UGT1A1*28 genotype (*1/*28)"
    ),
    SNP_UGT1A1_RS8175347_HOM = list(
      description = "UGT1A1*28 homozygous-variant (*28/*28) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "See SNP_UGT1A1_RS8175347_HET; the paper pools *1/*28 and *28/*28 into one poor-metaboliser group.",
      source_name = "UGT1A1*28 genotype (*28/*28)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 109L,
    n_studies = 1L,
    bsa_range = "Median 1.87 m^2 (trial simulations: normal, SD 0.25 m^2, truncated 1.3-2.5 m^2)",
    sex_female_pct = 100 * 44 / 109,
    race_ethnicity = "Caucasian (European cohorts)",
    disease_state = "Adults with solid tumours receiving single-agent irinotecan.",
    dose_range = paste(
      "PK data: irinotecan 100-350 mg/m^2 (median 300) as 1.5 h (0.75-2.25 h)",
      "IV infusions every three weeks. Trial simulations: 350 mg/m^2",
      "standard versus 245 mg/m^2 PGx-based dosing as 90 min infusions."
    ),
    regions = "Netherlands (Rotterdam, PK and PD data); Spain (UGT1A1 covariate source).",
    notes = paste(
      "Assembled model. PK: Xie 2002 data, irinotecan and SN-38 in 109",
      "patients and SN-38G in 83 (sex split 65 male / 44 female from the",
      "Xie 2002 abstract). UGT1A1 effect on SN-38 clearance (-35.7%) taken",
      "from a model of 72 Caucasian patients (65-350 mg/m^2 every two",
      "weeks). Myelosuppression: 79 neutrophil counts from 20 of the PK",
      "patients on single-agent irinotecan, re-estimated with SN-38 as the",
      "driver. NONMEM 7.3-7.4, FOCE-I, PsN 4.7.0. Parameter estimates:",
      "Minichmayr 2021 Table I."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Irinotecan (CPT-11). Table I; values at BSA 1.87 m^2.
    # ---------------------------------------------------------------
    lcl <- log(31.6); label("Irinotecan clearance CL_CPT-11 at BSA 1.87 m^2 (L/h)") # Table I CLCPT-11 = 31.6 L/h
    lvc <- log(68.6); label("Irinotecan central volume V1 (L)") # Table I V1 = 68.6 L
    lq <- log(114); label("Irinotecan intercompartmental clearance to V2, Q2 (L/h)") # Table I Q2 = 114 L/h
    lvp <- log(67.2); label("Irinotecan first peripheral volume V2 (L)") # Table I V2 = 67.2 L
    lq2 <- log(9.89); label("Irinotecan intercompartmental clearance to V3, Q3 (L/h)") # Table I Q3 = 9.89 L/h
    lvp2 <- log(127); label("Irinotecan second peripheral volume V3 (L)") # Table I V3 = 127 L

    # ---------------------------------------------------------------
    # SN-38. Apparent parameters (divided by the formation fraction).
    # ---------------------------------------------------------------
    lcl_sn38 <- log(1040); label("SN-38 apparent clearance in UGT1A1 wild type, CL_SN-38_WT (L/h)") # Table I CLSN-38_WT = 1040 L/h
    cov_ugt1a1pm_cl_sn38 <- fixed(-0.357); label("Fractional change in SN-38 clearance in UGT1A1 poor metabolisers (unitless)") # Methods 'CLSN-38 -35.7% for UGT1A1*28/*28 or *1/*28' (ref 17); Table I CLSN-38_PM '(668.7) calc.' = 1040 * (1 - 0.357)
    lq_sn38 <- log(1690); label("SN-38 apparent intercompartmental clearance in wild type, Q5_WT (L/h)") # Table I Q5WT = 1690 L/h
    lq_sn38_pm <- log(1290); label("SN-38 apparent intercompartmental clearance in poor metabolisers, Q5_PM (L/h)") # Table I Q5PM = 1290 L/h
    lvc_sn38 <- log(411); label("SN-38 apparent central volume V4 (L)") # Table I V4 = 411 L
    lvp_sn38 <- log(60000); label("SN-38 apparent peripheral volume V5 (L)") # Table I V5 = 60,000 L

    # ---------------------------------------------------------------
    # SN-38G. Apparent parameters.
    # ---------------------------------------------------------------
    lcl_sn38g <- log(77); label("SN-38G apparent clearance CL_SN-38G (L/h)") # Table I CLSN-38G = 77 L/h
    lvc_sn38g <- log(52.1); label("SN-38G apparent central volume V6 (L)") # Table I V6 = 52.1 L
    lq_sn38g <- log(18); label("SN-38G apparent intercompartmental clearance Q7 (L/h)") # Table I Q7 = 18 L/h
    lvp_sn38g <- log(60.2); label("SN-38G apparent peripheral volume V7 (L)") # Table I V7 = 60.2 L

    # ---------------------------------------------------------------
    # Myelosuppression (Friberg 2002 structure, SN-38 driven). Table I.
    # ---------------------------------------------------------------
    lcirc0 <- log(5.58); label("Baseline circulating neutrophil count Circ0 (10^9/L)") # Table I Circ0 = 5.58 x10^9/L
    lmtt <- log(92.8); label("Mean transit time MTT = 4 / ktr (h)") # Table I MTT = 92.8 h
    lpow_feedback <- log(0.165); label("Feedback exponent gamma on (Circ0 / Circ) (unitless)") # Table I gamma = 0.165
    lslope <- log(26.8); label("Linear SN-38 effect on proliferation, SLO (L/umol)") # Table I SLO = 26.8 uM^-1; Methods 'slope = 26.8 uM-1'

    # ---------------------------------------------------------------
    # IIV. Table I reports %CV; converted as omega^2 = log(CV^2 + 1).
    # V1, V2, V3 and Q5 carry no eta of their own: each is the eta of a
    # clearance scaled by the ratio of SDs ('Scal' rows).
    # ---------------------------------------------------------------
    etalcl ~ 0.100999 # Table I omegaCL_CPT-11 = 32.6 %CV
    etalq ~ 0.554644 # Table I omegaQ2 = 86.1 %CV
    etalq2 ~ 0.219156 # Table I omegaQ3 = 49.5 %CV
    vc_eta_scale <- 0.471; label("Ratio omegaV1 / omegaCL_CPT-11; V1 shares the CL eta (unitless)") # Table I Scal_omega_CLCPT11-V1 = 0.471
    vp_eta_scale <- 0.496; label("Ratio omegaV2 / omegaCL_CPT-11; V2 shares the CL eta (unitless)") # Table I Scal_omega_CLCPT11-V2 = 0.496
    vp2_eta_scale <- 0.893; label("Ratio omegaV3 / omegaQ3; V3 shares the Q3 eta (unitless)") # Table I Scal_omega_Q3CPT11-V3 = 0.893
    etalcl_sn38 ~ 0.412921 # Table I omegaCL_SN-38_WT = 71.5 %CV
    etalcl_sn38_pm ~ 0.130264 # Table I omegaCL_SN-38_PM = 37.3 %CV
    q_sn38_eta_scale <- 0.469; label("Ratio omegaQ5_WT / omegaCL_SN-38_WT; Q5 shares the CL eta in wild type (unitless)") # Table I Scal_omega_CLSN38WT_Q5 = 0.469
    q_sn38_pm_eta_scale <- 1.62; label("Ratio omegaQ5_PM / omegaCL_SN-38_PM; Q5 shares the CL eta in poor metabolisers (unitless)") # Table I Scal_omega_CLSN38PM_Q5 = 1.62
    etalvc_sn38 ~ 0.745125 # Table I omegaV4 = 105.2 %CV
    etalvp_sn38 ~ 0.343306 # Table I omegaV5 = 64.0 %CV
    # Correlation 0.874 -> covariance 0.874 * sqrt(0.639175 * 0.595316) = 0.539132
    etalcl_sn38g + etalvc_sn38g ~ c(0.639175, 0.539132, 0.595316) # Table I omegaCL_SN-38G = 94.6 %CV, omegaV6 = 90.2 %CV, rhoCLSN38G-V6 = 87.4%
    etalq_sn38g ~ 0.623207 # Table I omegaQ7 = 93.0 %CV
    etalvp_sn38g ~ 0.409139 # Table I omegaV7 = 71.1 %CV
    etalcirc0 ~ 0.0818233 # Table I omegaCIRC0 = 29.2 %CV
    etalmtt ~ 0.0468464 # Table I omegaMTT = 21.9 %CV
    etalslope ~ 0.130919 # Table I omegaSLO = 37.4 %CV

    # ---------------------------------------------------------------
    # Residual error. Table I; standard deviations.
    # ---------------------------------------------------------------
    addSd <- 1.3; label("Additive residual SD, irinotecan (ng/mL)") # Table I sigmaCPT-11,add = 1.3 ng/mL
    propSd <- 0.167; label("Proportional residual SD, irinotecan (fraction)") # Table I sigmaCPT-11,prop = 16.7 %CV
    addSd_sn38 <- 0.484; label("Additive residual SD, SN-38 (ng/mL)") # Table I sigmaSN-38,add = 0.484 ng/mL
    propSd_sn38 <- 0.269; label("Proportional residual SD, SN-38 (fraction)") # Table I sigmaSN-38,prop = 26.9 %CV
    addSd_sn38g <- 33.3; label("Additive residual SD, SN-38G (ng/mL)") # Table I sigmaSN-38G,add = 33.3 ng/mL
    addSd_ANC <- fixed(0.434); label("Additive residual SD, neutrophil count (10^9/L)") # Table I sigmaNEU,add = 0.434 x10^9/L; Results: fixed to a previously determined value
    propSd_ANC <- 0.355; label("Proportional residual SD, neutrophil count (fraction)") # Table I sigmaNEU,prop = 35.5 %CV
  })
  model({
    # UGT1A1 poor metaboliser = *1/*28 or *28/*28 (Methods; Figure 1)
    ugt1a1_pm <- SNP_UGT1A1_RS8175347_HET + SNP_UGT1A1_RS8175347_HOM
    # Linear BSA scaling of all distribution and elimination parameters,
    # Table I values referring to BSA 1.87 m^2
    bsa_scale <- BSA / 1.87

    cl <- exp(lcl + etalcl) * bsa_scale
    vc <- exp(lvc + vc_eta_scale * etalcl) * bsa_scale
    q <- exp(lq + etalq) * bsa_scale
    vp <- exp(lvp + vp_eta_scale * etalcl) * bsa_scale
    q2 <- exp(lq2 + etalq2) * bsa_scale
    vp2 <- exp(lvp2 + vp2_eta_scale * etalq2) * bsa_scale

    # Mixture subpopulations: separate SN-38 clearance IIV and Q5 per group
    cl_sn38 <- bsa_scale *
      ((1 - ugt1a1_pm) * exp(lcl_sn38 + etalcl_sn38) +
        ugt1a1_pm * exp(lcl_sn38 + etalcl_sn38_pm) * (1 + cov_ugt1a1pm_cl_sn38))
    q_sn38 <- bsa_scale *
      ((1 - ugt1a1_pm) * exp(lq_sn38 + q_sn38_eta_scale * etalcl_sn38) +
        ugt1a1_pm * exp(lq_sn38_pm + q_sn38_pm_eta_scale * etalcl_sn38_pm))
    vc_sn38 <- exp(lvc_sn38 + etalvc_sn38) * bsa_scale
    vp_sn38 <- exp(lvp_sn38 + etalvp_sn38) * bsa_scale

    cl_sn38g <- exp(lcl_sn38g + etalcl_sn38g) * bsa_scale
    vc_sn38g <- exp(lvc_sn38g + etalvc_sn38g) * bsa_scale
    q_sn38g <- exp(lq_sn38g + etalq_sn38g) * bsa_scale
    vp_sn38g <- exp(lvp_sn38g + etalvp_sn38g) * bsa_scale

    circ0 <- exp(lcirc0 + etalcirc0)
    mtt <- exp(lmtt + etalmtt)
    pow_feedback <- exp(lpow_feedback)
    slope <- exp(lslope + etalslope)
    # kprol = ktr = kcirc; three transit compartments (Figure 1)
    ktr <- 4 / mtt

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

    # Figure 1: k14 = CL_CPT-11 / V1 forms SN-38 and k46 = CL_SN-38 / V4
    # forms SN-38G, both first order, on the apparent-volume scale.
    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(central_sn38) <- kel * central - (kel_sn38 + k12_sn38) * central_sn38 + k21_sn38 * peripheral1_sn38
    d/dt(peripheral1_sn38) <- k12_sn38 * central_sn38 - k21_sn38 * peripheral1_sn38
    d/dt(central_sn38g) <- kel_sn38 * central_sn38 - (kel_sn38g + k12_sn38g) * central_sn38g + k21_sn38g * peripheral1_sn38g
    d/dt(peripheral1_sn38g) <- k12_sn38g * central_sn38g - k21_sn38g * peripheral1_sn38g

    # mg / L -> ng/mL
    Cc <- central / vc * 1000
    Cc_sn38 <- central_sn38 / vc_sn38 * 1000
    Cc_sn38g <- central_sn38g / vc_sn38g * 1000

    # SLO is per uM: SN-38 ng/mL divided by its molar mass 392.4 g/mol
    # (C22H20N2O5) gives umol/L. The molar mass is a physical constant, not
    # a value printed in the paper.
    edrug <- slope * Cc_sn38 / 392.4

    d/dt(precursor1) <- ktr * precursor1 * (1 - edrug) * (circ0 / circ)^pow_feedback - ktr * precursor1
    d/dt(precursor2) <- ktr * precursor1 - ktr * precursor2
    d/dt(precursor3) <- ktr * precursor2 - ktr * precursor3
    d/dt(precursor4) <- ktr * precursor3 - ktr * precursor4
    d/dt(circ) <- ktr * precursor4 - ktr * circ

    precursor1(0) <- circ0
    precursor2(0) <- circ0
    precursor3(0) <- circ0
    precursor4(0) <- circ0
    circ(0) <- circ0

    ANC <- circ

    Cc ~ add(addSd) + prop(propSd)
    Cc_sn38 ~ add(addSd_sn38) + prop(propSd_sn38)
    Cc_sn38g ~ add(addSd_sn38g)
    ANC ~ add(addSd_ANC) + prop(propSd_ANC)
  })
}
