FernandezTeruel_2022_lurbinectedin <- function() {
  description <- paste(
    "Three-compartment population PK model for total lurbinectedin in adults",
    "with cancer receiving single-agent lurbinectedin 0.02-6.9 mg/m^2 as an",
    "intravenous infusion (day 1 every 3 weeks, or days 1 and 8 every 3",
    "weeks; Fernandez-Teruel 2022, n = 755 from 10 studies). Serum",
    "alpha-1-acid glycoprotein (AAG) lowers every clearance and volume",
    "except the shallow intercompartmental clearance; albumin raises CL;",
    "CYP3A inhibitor co-medication lowers CL by 40.8%; body surface area",
    "scales V1 and V2 (linear) and V3 and Q3 (power); female sex lowers V3",
    "and Q3. Log-normal IIV on CL, V1, V2, V3 and Q3 (V3-Q3 correlated) and",
    "a proportional residual error whose magnitude carries its own IIV. The",
    "model also returns the unbound fraction fu and unbound concentration Cu",
    "from the paper's Eq. 1 (AAG and albumin binding with in-vitro",
    "dissociation constants), which converts AUCtot to the AUCu that drives",
    "the companion exposure-response models",
    "FernandezTeruel_2022_lurbinectedin_orr,",
    "FernandezTeruel_2022_lurbinectedin_neutropenia_grade4 and",
    "FernandezTeruel_2022_lurbinectedin_plt_decrease (and their AUCtot",
    "variants)."
  )
  reference <- paste(
    "Fernandez-Teruel C, Fudio S, Lubomirov R. Integrated exposure-response",
    "analysis of efficacy and safety of lurbinectedin to support the dose",
    "regimen in small-cell lung cancer. Cancer Chemother Pharmacol.",
    "2022;89(5):585-594. doi:10.1007/s00280-021-04366-3. PMID 34739582.",
    "PMCID PMC9054899. Final estimates from Online Resource Supplementary",
    "Table S2; covariate equations from Eqs. 2-6; unbound fraction from",
    "Eq. 1."
  )
  vignette <- "FernandezTeruel_2022_lurbinectedin"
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
        "Time-fixed per subject. The source reports AAG in mg/dL with",
        "reference 121 mg/dL in Eqs. 2-6; in canonical g/L the reference is",
        "1.21 g/L (mg/dL / 100) and AAG/1.21 equals the paper's AAG/121.",
        "Eq. 1 (unbound fraction) needs AAG as a mass concentration in",
        "ug/L (AAG * 1e6); that unit is the only one that reproduces the",
        "paper's AUCu/AUCtot ratio (see the vignette). AAG was not measured",
        "in study C-004 (CORAIL); the authors estimated a study-level value",
        "(Table S2 'AAG C004' = 260 mg/dL, IIV 54.2% CV) for those subjects.",
        "That imputation belongs to the analysis dataset and is not encoded;",
        "supply a measured AAG."
      ),
      source_name = "AAG"
    ),
    ALB = list(
      description = "Serum albumin concentration at baseline",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. The source reports albumin in g/dL with",
        "reference 4 g/dL in Eq. 3; in canonical g/L the reference is",
        "40 g/L and ALB/40 equals the paper's ALB/4. Eq. 1 (unbound",
        "fraction) uses albumin in ug/L (ALB * 1e6)."
      ),
      source_name = "ALB"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject; reference 1.76 m^2 (Eqs. 2, 4-6). Centred",
        "LINEAR on V1 and V2, POWER on V3 and Q3, per the printed equations.",
        "BSA formula not stated."
      ),
      source_name = "BSA"
    ),
    SEXF = list(
      description = "Biological sex, female indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Proportional shift (1 + theta * SEXF) on V3 and Q3 (Eqs. 4-5).",
      source_name = "SEXF"
    ),
    CONMED_CYP3A4_INH = list(
      description = "Concomitant CYP3A inhibitor co-medication",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no CYP3A inhibitor)",
      notes = paste(
        "Proportional shift (1 + CL_INH * INH) on CL with CL_INH = -0.408",
        "(Eq. 3, Table S2). The paper does not state which inhibitor",
        "strengths were pooled into INH = 1."
      ),
      source_name = "INH"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 755L,
    n_studies = 10L,
    n_observations = 9176L,
    disease_state = paste(
      "Advanced solid tumours (small-cell lung, ovarian, breast, pancreatic,",
      "non-small-cell lung and other selected tumours) and haematological",
      "malignancies (AML/MDS), lurbinectedin monotherapy"
    ),
    dose_range = paste(
      "0.02-6.9 mg/m^2 or 1.0-7.0 mg flat dose; day 1 every 3 weeks or",
      "days 1 and 8 every 3 weeks (and days 1-3 in one haematology study);",
      "approved regimen 3.2 mg/m^2 as a 1-h IV infusion every 3 weeks"
    ),
    regions = "Europe and North America (PharmaMar-sponsored phase I-III trials)",
    notes = paste(
      "Updated PopPK dataset restricted to single-agent lurbinectedin",
      "(Online Resource Table S1: studies A-001, A-002, A-005, B-001 to",
      "B-005 and C-004 CORAIL). Demographic summaries (age, weight, sex",
      "split, AAG and albumin distributions) are not tabulated in the",
      "source. Study B-005 SCLC cohort (n = 99 with PK and response",
      "data, 3.2 mg/m^2 q3wk): median (range) AUCtot 493 (176-1083) ug*h/L",
      "and AUCu 1400 (433-3136) ng*h/L."
    )
  )

  ini({
    lcl <- log(10.6)
    label("Total clearance CL at AAG 121 mg/dL, albumin 4 g/dL, no CYP3A inhibitor (L/h)") # Table S2 'CL (L/h)' = 10.6 (RSE 2.25%)
    lvc <- log(12.8)
    label("Central volume V1 at AAG 121 mg/dL and BSA 1.76 m^2 (L)") # Table S2 'V1 (L)' = 12.8 (RSE 3.80%)
    lq <- log(31.8)
    label("Intercompartmental clearance to the shallow peripheral compartment Q2 (L/h)") # Table S2 'Q2 (L/h)' = 31.8 (RSE 2.38%)
    lvp <- log(37.5)
    label("Shallow peripheral volume V2 at AAG 121 mg/dL and BSA 1.76 m^2 (L)") # Table S2 'V2 (L)' = 37.5 (RSE 2.50%)
    lq2 <- log(16.0)
    label("Intercompartmental clearance to the deep peripheral compartment Q3 in males at AAG 121 mg/dL and BSA 1.76 m^2 (L/h)") # Table S2 'Q3 (L/h)' = 16.0 (RSE 2.05%)
    lvp2 <- log(454)
    label("Deep peripheral volume V3 in males at AAG 121 mg/dL and BSA 1.76 m^2 (L)") # Table S2 'V3 (L)' = 454 (RSE 2.26%)

    cov_aag_cl <- -0.627
    label("Power exponent of AAG/121 mg/dL on CL (unitless)") # Table S2 'CL AAG' = -0.627 (RSE 8.36%); Eq. 3
    cov_alb_cl <- 0.746
    label("Power exponent of albumin/4 g/dL on CL (unitless)") # Table S2 'CL ALB' = 0.746 (RSE 19.6%); Eq. 3
    cov_conmed_cyp3a4_inh_cl <- -0.408
    label("Fractional change in CL with a CYP3A inhibitor (unitless)") # Table S2 'CL INH' = -0.408 (RSE 12.2%); Eq. 3
    cov_aag_vc <- -0.992
    label("Power exponent of AAG/121 mg/dL on V1 (unitless)") # Table S2 'V1, AAG' = -0.992 (RSE 9.78%); Eq. 2
    cov_bsa_vc <- 0.748
    label("Linear centred effect of (BSA - 1.76 m^2) on V1 (1/m^2)") # Table S2 'V1, BSA' = 0.748 (RSE 21.3%); Eq. 2 (printed with the V1,AAG symbol; see vignette)
    cov_aag_vp <- -0.653
    label("Power exponent of AAG/121 mg/dL on V2 (unitless)") # Table S2 'V2, AAG' = -0.653 (RSE 10.6%); Eq. 6
    cov_bsa_vp <- 0.423
    label("Linear centred effect of (BSA - 1.76 m^2) on V2 (1/m^2)") # Table S2 'V2, BSA' = 0.423 (RSE 25.6%); Eq. 6
    cov_aag_vp2 <- -0.517
    label("Power exponent of AAG/121 mg/dL on V3 (unitless)") # Table S2 'V3, AAG' = -0.517 (RSE 11.8%); Eq. 4
    cov_bsa_vp2 <- 1.915
    label("Power exponent of BSA/1.76 m^2 on V3 (unitless)") # Table S2 'V3, BSA' = 1.915 (RSE 8.70%); Eq. 4 (printed with the V3,AAG symbol; see vignette)
    cov_sexf_vp2 <- -0.244
    label("Fractional change in V3 in females (unitless)") # Table S2 'V3, SEXF' = -0.244 (RSE 13.1%); Eq. 4
    cov_aag_q2 <- -0.578
    label("Power exponent of AAG/121 mg/dL on Q3 (unitless)") # Table S2 'Q3, AAG' = -0.578 (RSE 8.57%); Eq. 5
    cov_bsa_q2 <- 0.990
    label("Power exponent of BSA/1.76 m^2 on Q3 (unitless)") # Table S2 'Q3, BSA' = 0.990 (RSE 14.2%); Eq. 5
    cov_sexf_q2 <- -0.195
    label("Fractional change in Q3 in females (unitless)") # Table S2 'Q3, SEXF' = -0.195 (RSE 14.4%); Eq. 5

    kd_aag <- fixed(83.0)
    label("Lurbinectedin-AAG dissociation constant Kd1 from in-vitro equilibrium dialysis (nM)") # Methods, Eq. 1: Kd1 = 83.0 nM, fixed
    kd_alb <- fixed(45650)
    label("Lurbinectedin-albumin dissociation constant Kd2 from in-vitro equilibrium dialysis (nM)") # Methods, Eq. 1: Kd2 = 45,650 nM, fixed

    # IIV reported as CV%; omega^2 = log(CV^2 + 1).
    etalcl ~ 0.22234 # Table S2 'eta CL' = 49.9% CV
    etalvc ~ 0.11308 # Table S2 'eta V1' = 34.6% CV
    etalvp ~ 0.10576 # Table S2 'eta V2' = 33.4% CV
    # Table S2 'eta Q3 - eta V3' correlation 77.0%: cov = 0.770 * sqrt(0.14226 * 0.07138)
    etalvp2 + etalq2 ~ c(
      0.14226,
      0.07759, 0.07138
    ) # Table S2 'eta V3' = 39.1% CV and 'eta Q3' = 27.2% CV

    propSd <- 0.317
    label("Proportional residual error at the median subject (fraction)") # Table S2 'RV' = 31.7% CV (RSE 2.52%)
    etapropSd ~ 0.30045 # Table S2 'eta RV' = 59.2% CV, IIV on the residual-error magnitude
  })

  model({
    # Eqs. 2-6. AAG is carried in g/L, so AAG / 1.21 is the paper's AAG / 121
    # (mg/dL); ALB is carried in g/L, so ALB / 40 is the paper's ALB / 4 (g/dL).
    cl <- exp(lcl + etalcl) * (AAG / 1.21)^cov_aag_cl * (ALB / 40)^cov_alb_cl *
      (1 + cov_conmed_cyp3a4_inh_cl * CONMED_CYP3A4_INH)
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

    # Eq. 1: AUCu = AUCtot * Kd1 * Kd2 / (L1 * AAG * Kd2 + L2 * Alb * Kd1 + Kd1 * Kd2),
    # i.e. fu = 1 / (1 + L1 * AAG / Kd1 + L2 * Alb / Kd2), with L1 = 0.01869 and
    # L2 = 0.01154 (molecular-weight ratios) and the proteins in ug/L.
    fu <- 1 / (1 + 0.01869 * AAG * 1e6 / kd_aag + 0.01154 * ALB * 1e6 / kd_alb)
    Cc_unbound <- fu * Cc

    propSdInd <- propSd * exp(etapropSd)
    Cc ~ prop(propSdInd)
  })
}
