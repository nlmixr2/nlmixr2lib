Fudio_2023_lurbinectedin <- function() {
  description <- paste(
    "Three-compartment population PK model for total lurbinectedin in adults",
    "with cancer, updated with the phase 3 ATLANTIS data (lurbinectedin",
    "2.0 mg/m^2 plus doxorubicin 40 mg/m^2 every 3 weeks in relapsed",
    "small-cell lung cancer; Fudio 2023, n = 1172 from 11 phase 1-3",
    "studies). Serum alpha-1-acid glycoprotein (AAG) lowers CL, V1, V2, V3",
    "and Q3; albumin raises CL; moderate and strong CYP3A inhibitors lower CL",
    "by 14% and 33%; body surface area scales V1 and V2 (linear) and V3 and",
    "Q3 (power); female sex lowers V3 and Q3. Log-normal IIV on CL, V1, V2,",
    "V3 and Q3 (V3-Q3 correlated) and a proportional residual error whose",
    "magnitude carries its own IIV. The model also returns the unbound",
    "fraction fu and unbound concentration Cu from the AAG and albumin",
    "binding equation of Fernandez-Teruel 2022, which converts the total AUC",
    "to the unbound AUC (AUCu) that drives the exposure-response models",
    "(FernandezTeruel_2022_lurbinectedin_orr is the ORR model Fudio 2023",
    "retained)."
  )
  reference <- paste(
    "Fudio S, Perez-Ramos L, Asin-Prieto E, Zeaiter A, Lubomirov R. A model-based",
    "head-to-head comparison of single-agent lurbinectedin in the pivotal",
    "ATLANTIS Study. Front Oncol. 2023;13:1152371.",
    "doi:10.3389/fonc.2023.1152371. PMID 37397388. PMCID PMC10311440.",
    "Final estimates from Supplementary Table S1. Covariate equation forms,",
    "reference covariate values and the unbound-fraction equation from",
    "Fernandez-Teruel C, Fudio S, Lubomirov R. Cancer Chemother Pharmacol.",
    "2022;89(5):585-594 (Eqs. 1-6), doi:10.1007/s00280-021-04366-3."
  )
  vignette <- "Fudio_2023_lurbinectedin_doxorubicin"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    central = list(analyte = "lurbinectedin (total)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lurbinectedin (total)", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "lurbinectedin (total)", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    AAG = list(
      description = "Serum alpha-1-acid glycoprotein concentration at baseline",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Power effects on CL, V1, V2, V3 and Q3",
        "centred at 121 mg/dL (1.21 g/L; AAG / 1.21 in g/L equals the",
        "source's AAG / 121 in mg/dL). Fudio 2023 does not print the",
        "reference value; 121 mg/dL is the one printed in the Fernandez-Teruel",
        "2022 equations of the same model and is also the median implied by",
        "the Fudio 2023 Table 1 AAG mean (SD) of 129.6 (50.3) mg/dL under a",
        "log-normal distribution. The unbound fraction uses AAG as a mass",
        "concentration in ug/L (AAG * 1e6), with the dissociation constant",
        "converted from nM to ug/L through the lurbinectedin molecular weight."
      ),
      source_name = "AAG"
    ),
    ALB = list(
      description = "Serum albumin concentration at baseline",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Power effect on CL centred at 4 g/dL",
        "(40 g/L), the reference printed in Fernandez-Teruel 2022 Eq. 3;",
        "Fudio 2023 reports albumin in g/dL (Table 1). The unbound fraction",
        "uses albumin in ug/L (ALB * 1e6)."
      ),
      source_name = "Albumin"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject; reference 1.76 m^2 (Fernandez-Teruel 2022",
        "Eqs. 2, 4-6). Centred LINEAR on V1 and V2 and POWER on V3 and Q3, the",
        "forms printed for the same covariate set in Fernandez-Teruel 2022.",
        "Also sets the dose (mg/m^2 dosing). BSA formula not stated."
      ),
      source_name = "BSA"
    ),
    SEXF = list(
      description = "Biological sex, female indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Proportional shift (1 + theta * SEXF) on V3 and Q3 (Table S1 'V3-Female', 'Q3-Female').",
      source_name = "Female"
    ),
    CONMED_CYP3A4_INH_MOD = list(
      description = "Concomitant moderate CYP3A inhibitor co-medication",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no moderate CYP3A inhibitor)",
      notes = paste(
        "Proportional shift (1 + theta * CONMED_CYP3A4_INH_MOD) on CL with",
        "theta = -0.14 (Table S1 'CL-Moderate inhibitor'). The source does",
        "not list the agents classed as moderate or state how weak",
        "inhibitors were handled; they are taken as the reference here."
      ),
      source_name = "Moderate inhibitor"
    ),
    CONMED_CYP3A4_INH_STRONG = list(
      description = "Concomitant strong CYP3A inhibitor co-medication",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no strong CYP3A inhibitor)",
      notes = paste(
        "Proportional shift (1 + theta * CONMED_CYP3A4_INH_STRONG) on CL",
        "with theta = -0.33 (Table S1 'CL-Strong inhibitor'). Mutually",
        "exclusive with CONMED_CYP3A4_INH_MOD in the source coding."
      ),
      source_name = "Strong inhibitor"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1172L,
    n_studies = 11L,
    n_observations = 10847L,
    disease_state = paste(
      "Adults with advanced cancer in 11 phase 1-3 lurbinectedin studies,",
      "single agent or in combination, including relapsed small-cell lung",
      "cancer in phase 2 study B-005 (3.2 mg/m^2 every 3 weeks) and the",
      "experimental arm of phase 3 ATLANTIS (2.0 mg/m^2 plus doxorubicin",
      "40 mg/m^2 every 3 weeks)"
    ),
    dose_range = "Approved regimen 3.2 mg/m^2 as a 1-h IV infusion every 3 weeks; 2.0 mg/m^2 in ATLANTIS",
    age_range = "Exposure-response subset: mean (SD) 61.0 (9.6) years in B-005, 63.0 (8.3) in ATLANTIS",
    regions = "Europe and North America (PharmaMar-sponsored trials)",
    notes = paste(
      "The PopPK dataset is described only by its size (10,847",
      "concentrations, 1172 patients, 11 studies). Table 1 summarises the",
      "387 exposure-response patients (B-005 n = 99, ATLANTIS experimental",
      "arm n = 288): BSA 1.8 (0.2) m^2, albumin 4.0 (0.5) and 4.1 (0.4) g/dL,",
      "AAG 129.3 (45.1) and 129.6 (50.3) mg/dL. Doxorubicin co-administration",
      "did not change lurbinectedin CL to a clinically meaningful degree",
      "(4.1% lower, 90% CI -10.5 to 2.4)."
    )
  )

  ini({
    lcl <- log(10.74)
    label("Total clearance CL at AAG 121 mg/dL, albumin 4 g/dL, no CYP3A inhibitor (L/h)") # Table S1 'CL (L/h)' = 10.74 (RSE 1.77%)
    lvc <- log(10.86)
    label("Central volume V1 at AAG 121 mg/dL and BSA 1.76 m^2 (L)") # Table S1 'V1 (L)' = 10.86 (RSE 4.16%)
    lq <- log(32.38)
    label("Intercompartmental clearance to the shallow peripheral compartment Q2 (L/h)") # Table S1 'Q2 (L/h)' = 32.38 (RSE 2.39%)
    lvp <- log(34.1)
    label("Shallow peripheral volume V2 at AAG 121 mg/dL and BSA 1.76 m^2 (L)") # Table S1 'V2 (L)' = 34.1 (RSE 1.85%)
    lq2 <- log(15.96)
    label("Intercompartmental clearance to the deep peripheral compartment Q3 in males at AAG 121 mg/dL and BSA 1.76 m^2 (L/h)") # Table S1 'Q3 (L/h)' = 15.96 (RSE 1.72%)
    lvp2 <- log(462.2)
    label("Deep peripheral volume V3 in males at AAG 121 mg/dL and BSA 1.76 m^2 (L)") # Table S1 'V3 (L)' = 462.2 (RSE 2.28%)

    cov_aag_cl <- -0.68
    label("Power exponent of AAG/121 mg/dL on CL (unitless)") # Table S1 'CL-AAG' = -0.68 (RSE 5.43%)
    cov_alb_cl <- 0.61
    label("Power exponent of albumin/4 g/dL on CL (unitless)") # Table S1 'CL-Albumin' = 0.61 (RSE 21.07%)
    cov_conmed_cyp3a4_inh_mod_cl <- -0.14
    label("Fractional change in CL with a moderate CYP3A inhibitor (unitless)") # Table S1 'CL-Moderate inhibitor' = -0.14 (RSE 25.74%)
    cov_conmed_cyp3a4_inh_strong_cl <- -0.33
    label("Fractional change in CL with a strong CYP3A inhibitor (unitless)") # Table S1 'CL-Strong inhibitor' = -0.33 (RSE 18.23%)
    cov_aag_vc <- -1.18
    label("Power exponent of AAG/121 mg/dL on V1 (unitless)") # Table S1 'V1-AAG' = -1.18 (RSE 7.49%)
    cov_bsa_vc <- 1.03
    label("Linear centred effect of (BSA - 1.76 m^2) on V1 (1/m^2)") # Table S1 'V1-BSA' = 1.03 (RSE 13.66%)
    cov_aag_vp <- -0.63
    label("Power exponent of AAG/121 mg/dL on V2 (unitless)") # Table S1 'V2-AAG' = -0.63 (RSE 6.93%)
    cov_bsa_vp <- 0.49
    label("Linear centred effect of (BSA - 1.76 m^2) on V2 (1/m^2)") # Table S1 'V2-BSA' = 0.49 (RSE 16.39%)
    cov_aag_vp2 <- -0.61
    label("Power exponent of AAG/121 mg/dL on V3 (unitless)") # Table S1 'V3-AAG' = -0.61 (RSE 6.7%)
    cov_bsa_vp2 <- 2.02
    label("Power exponent of BSA/1.76 m^2 on V3 (unitless)") # Table S1 'V3-BSA' = 2.02 (RSE 7.3%)
    cov_sexf_vp2 <- -0.29
    label("Fractional change in V3 in females (unitless)") # Table S1 'V3-Female' = -0.29 (RSE 9.38%)
    cov_aag_q2 <- -0.64
    label("Power exponent of AAG/121 mg/dL on Q3 (unitless)") # Table S1 'Q3-AAG' = -0.64 (RSE 5.11%)
    cov_bsa_q2 <- 1.13
    label("Power exponent of BSA/1.76 m^2 on Q3 (unitless)") # Table S1 'Q3-BSA' = 1.13 (RSE 10.34%)
    cov_sexf_q2 <- -0.25
    label("Fractional change in Q3 in females (unitless)") # Table S1 'Q3-Female' = -0.25 (RSE 8.42%)

    kd_aag <- fixed(83.0)
    label("Lurbinectedin-AAG dissociation constant Kd1 from in-vitro equilibrium dialysis (nM)") # Fernandez-Teruel 2022 Methods, Eq. 1: Kd1 = 83.0 nM (Fudio 2023 Methods cite it for AUCu)
    kd_alb <- fixed(45650)
    label("Lurbinectedin-albumin dissociation constant Kd2 from in-vitro equilibrium dialysis (nM)") # Fernandez-Teruel 2022 Methods, Eq. 1: Kd2 = 45,650 nM (Fudio 2023 Methods cite it for AUCu)

    # Table S1 prints the IIV and the IIV of RV as standard deviations of
    # eta (the bootstrap column gives the matching variances: CL 0.48 -> 0.23,
    # RV 0.66 -> 0.44), so omega^2 = SD^2.
    etalcl ~ 0.2304 # Table S1 IIV 'CL (L/h)' = 0.48 (bootstrap variance 0.23)
    etalvc ~ 0.1849 # Table S1 IIV 'V1 (L)' = 0.43 (bootstrap variance 0.17)
    etalvp ~ 0.0841 # Table S1 IIV 'V2 (L)' = 0.29 (bootstrap variance 0.07)
    # Table S1 'Q3 (L/h)-V3 (L)' correlation 0.66: cov = 0.66 * 0.40 * 0.28
    etalvp2 + etalq2 ~ c(
      0.16,
      0.07392, 0.0784
    ) # Table S1 IIV 'V3 (L)' = 0.4 and 'Q3 (L/h)' = 0.28 (bootstrap 0.15, 0.08; covariance 0.07)

    propSd <- 0.3
    label("Proportional residual error at the median subject (fraction)") # Table S1 residual error 'RV' = 0.3 (RSE 2.14%)
    etapropSd ~ 0.4356 # Table S1 IIV 'RV' = 0.66 (bootstrap variance 0.44), IIV on the residual-error magnitude
  })

  model({
    # Fernandez-Teruel 2022 Eqs. 2-6 forms. AAG is carried in g/L, so
    # AAG / 1.21 is the source's AAG / 121 (mg/dL); ALB is carried in g/L, so
    # ALB / 40 is the source's ALB / 4 (g/dL).
    cl <- exp(lcl + etalcl) * (AAG / 1.21)^cov_aag_cl * (ALB / 40)^cov_alb_cl *
      (1 + cov_conmed_cyp3a4_inh_mod_cl * CONMED_CYP3A4_INH_MOD) *
      (1 + cov_conmed_cyp3a4_inh_strong_cl * CONMED_CYP3A4_INH_STRONG)
    vc <- exp(lvc + etalvc) * (AAG / 1.21)^cov_aag_vc * (1 + cov_bsa_vc * (BSA - 1.76))
    vp <- exp(lvp + etalvp) * (AAG / 1.21)^cov_aag_vp * (1 + cov_bsa_vp * (BSA - 1.76))
    q <- exp(lq)
    vp2 <- exp(lvp2 + etalvp2) * (AAG / 1.21)^cov_aag_vp2 * (BSA / 1.76)^cov_bsa_vp2 *
      (1 + cov_sexf_vp2 * SEXF)
    q2 <- exp(lq2 + etalq2) * (AAG / 1.21)^cov_aag_q2 * (BSA / 1.76)^cov_bsa_q2 *
      (1 + cov_sexf_q2 * SEXF)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1
    d / dt(peripheral2) <- k13 * central - k31 * peripheral2

    # mg/L * 1000 = ug/L (ng/mL)
    Cc <- 1000 * central / vc

    # Fernandez-Teruel 2022 Eq. 1 (cited by Fudio 2023 for AUCu):
    # fu = 1 / (1 + L1 * AAG / Kd1 + L2 * Alb / Kd2). L1 = 0.01869 and
    # L2 = 0.01154 are MW(lurbinectedin) / MW(protein), so L * protein mass
    # concentration is a lurbinectedin-mass-equivalent binding capacity; Kd is
    # put on the same mass scale with MW(lurbinectedin) = 784.881 g/mol
    # (nM * 0.784881 = ug/L). Proteins in ug/L.
    kd_aag_mass <- kd_aag * 0.784881
    kd_alb_mass <- kd_alb * 0.784881
    fu <- 1 / (1 + 0.01869 * AAG * 1e6 / kd_aag_mass + 0.01154 * ALB * 1e6 / kd_alb_mass)
    Cc_unbound <- fu * Cc

    propSdInd <- propSd * exp(etapropSd)
    Cc ~ prop(propSdInd)
  })
}
