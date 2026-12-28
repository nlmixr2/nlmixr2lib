Drevin_2022_daunorubicin <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for IV daunorubicin and its",
    "active metabolite daunorubicinol in adults with acute myeloid leukaemia",
    "(Drevin 2022, BIG-1 trial PK ancillary study). Three-compartment",
    "daunorubicin disposition with no parent elimination other than",
    "metabolism, two-compartment daunorubicinol disposition sharing the",
    "parent central volume, and two first-order formation routes (parent",
    "central to metabolite central, and parent deep peripheral to metabolite",
    "peripheral). Uncentred exponential effects of body surface area on the",
    "daunorubicinol peripheral volume and clearance, and of plasma creatinine",
    "on the daunorubicinol clearance."
  )
  reference <- "Drevin G, Briet M, Bazzoli C, Gyan E, Schmidt A, Dombret H, Orvain C, Giltat A, Recher C, Ifrah N, Guardiola P, Hunault-Berger M, Abbara C. Daunorubicin and Its Active Metabolite Pharmacokinetic Profiles in Acute Myeloid Leukaemia Patients: A Pharmacokinetic Ancillary Study of the BIG-1 Trial. Pharmaceutics. 2022;14(4):792. doi:10.3390/pharmaceutics14040792"
  vignette <- "Drevin_2022_daunorubicin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    BSA = list(
      description = "Body surface area at diagnosis",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline (time-fixed). Enters UNCENTRED and linearly in the exponent: ln(V5) = ln(79.2) + 0.98 * BSA and ln(Clm) = ln(35.8) - 0.027 * creatinine + 1.04 * BSA (Results section 3.3). Cohort median 1.9 m^2 (range 1.3-2.5; Table 1).",
      source_name = "BSA"
    ),
    CREAT = list(
      description = "Plasma creatinine at diagnosis",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline (time-fixed), in umol/L. Enters UNCENTRED and linearly in the exponent of the daunorubicinol clearance (Results section 3.3). Cohort median 70 umol/L (range 56-115; Table 1).",
      source_name = "creatinine"
    )
  )

  compartmentData <- list(
    central = list(analyte = "daunorubicin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "daunorubicin", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "daunorubicin", units = "mg", specimen = "tissue", verified = TRUE),
    central_dol = list(analyte = "daunorubicinol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_dol = list(analyte = "daunorubicinol", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 14,
    n_studies = 1,
    age_range = "32-60 years",
    age_median = "48 years",
    weight_range = "Not reported (BSA 1.3-2.5 m^2, median 1.9 m^2)",
    sex_female_pct = 35.7,
    race_ethnicity = "Not reported (French multicentre cohort)",
    disease_state = "Newly diagnosed acute myeloid leukaemia (excluding AML-M3), adults aged 18-60 years, induction phase of the BIG-1 trial (NCT02416388). Cytogenetic risk favourable 1, intermediate 9, adverse 4.",
    dose_range = "Daunorubicin 90 mg/m^2/day as a 30-min IV infusion on days 1-3 (median 177 mg/day, range 131-232 mg/day), with cytarabine 200 mg/m^2/day continuous infusion days 1-7. PK sampled on day 1 only.",
    regions = "France",
    creatinine_range = "56-115 umol/L (median 70)",
    notes = "Table 1 and supplementary Table S3 (per-patient BSA, creatinine). 132 concentrations (daunorubicin + daunorubicinol) from 14 patients; samples pre-dose and at 5 min, 0.25, 0.5, 0.75, 1, 2, 4, 6, 12 and 24 h after the end of the first infusion. 16 daunorubicin samples below the 10 ng/mL LLOQ (censored by the Beal M3-type method in Monolix 2019R2 SAEM)."
  )

  ini({
    # Final model, Table 2 'Value (RSE%) Final Model' column. Structure and
    # parameter roles from Appendix A (Mlxtran) and Figure 2.
    lvc <- log(22.37); label("Daunorubicin central volume V1, also the daunorubicinol central volume V4 (L)") # Table 2 V1 = 22.37 L (RSE 18.1%)
    lvp <- log(1393); label("Daunorubicin first peripheral volume V2 (L)") # Table 2 V2 = 1393 L (RSE 14.4%)
    lvp2 <- log(330); label("Daunorubicin second peripheral volume V3 (L)") # Table 2 V3 = 330 L (RSE 16.6%)
    lq <- log(75.1); label("Daunorubicin intercompartmental clearance central-peripheral1, Q1 (L/h)") # Table 2 Q1 = 75.1 L/h (RSE 15.5%)
    lq2 <- log(135); label("Daunorubicin intercompartmental clearance central-peripheral2, Q2 (L/h)") # Table 2 Q2 = 135 L/h (RSE 16.4%)

    lk_dol_form <- log(3.9); label("Formation rate constant, daunorubicin central to daunorubicinol central, kp1m (1/h)") # Table 2 Kp1m = 3.9 1/h (RSE 15.7%)
    lk_peripheral1_dol_form <- log(0.26); label("Formation rate constant, daunorubicin second peripheral to daunorubicinol peripheral, kp3m (1/h)") # Table 2 Kp3m = 0.26 1/h (RSE 6.47%)

    lq_dol <- log(573); label("Daunorubicinol intercompartmental clearance Q3 (L/h)") # Table 2 Q3 = 573 L/h (RSE 22.7%)
    lvp_dol <- log(79.2); label("Daunorubicinol peripheral volume V5 at BSA = 0, uncentred intercept (L)") # Table 2 V5 = 79.2 L (RSE 35.7%); Results equation ln(V5i) = ln(79.2) + 0.98 x BSAi
    lcl_dol <- log(35.8); label("Daunorubicinol clearance Clm at BSA = 0 and creatinine = 0, uncentred intercept (L/h)") # Table 2 Clm = 35.8 L/h (RSE 55.6%); Results equation ln(Clmi) = ln(35.8) - 0.027 x creatininei + 1.04 x BSAi

    cov_bsa_vp_dol <- 0.98; label("Coefficient of BSA in ln(V5) (1/m^2)") # Table 2 'beta BSA (m2) on V5' = 0.98 (RSE 18.3%)
    cov_creat_cl_dol <- -0.027; label("Coefficient of plasma creatinine in ln(Clm) (L/umol)") # Table 2 'beta creatinine (umol/L) on Clm' = -0.027 (RSE 23.3%)
    cov_bsa_cl_dol <- 1.04; label("Coefficient of BSA in ln(Clm) (1/m^2)") # Table 2 'beta BSA (m2) on Clm' = 1.04 (RSE 25.5%)

    # Table 2 reports the correlation between the Q1 and Q2 random effects as
    # 1 (RSE 0.690%). A correlation of 1 makes the 2 x 2 omega block singular,
    # so the Q2 random effect is the Q1 random effect scaled by the ratio of
    # their standard deviations (0.43 / 0.33); the implied SD on Q2 is 0.43.
    q2_eta_scale <- fixed(1.30303); label("Scaling of the Q1 random effect onto Q2, correlation 1 (unitless)") # derived: Table 2 omega Q2 43% / omega Q1 33%; 'Corr. Q2 Q1' = 1

    # Inter-individual variability. Monolix reports omega as the SD of the
    # normal random effect on the log scale; Table 2 prints it as a percent,
    # so variance = (percent / 100)^2. No IIV on V2 or kp3m (Results 3.3).
    etalvc ~ 0.1296 # Table 2 omega V1 = 36% -> 0.36^2
    etalvp2 ~ 0.2809 # Table 2 omega V3 = 53% -> 0.53^2
    etalq ~ 0.1089 # Table 2 omega Q1 = 33% -> 0.33^2
    etalq_dol ~ 0.4096 # Table 2 omega Q3 = 64% -> 0.64^2
    etalk_dol_form ~ 0.1764 # Table 2 omega Kp1m = 42% -> 0.42^2
    etalcl_dol ~ 0.09 # Table 2 omega Clm = 30% -> 0.30^2
    etalvp_dol ~ 0.0441 # Table 2 omega V5 = 21% -> 0.21^2

    # Residual error: proportional for both analytes (Results 3.3).
    propSd <- 0.16; label("Proportional residual error, daunorubicin (fraction)") # Table 2 'sigma daunorubicin, b1' = 16% (RSE 8.76%)
    propSd_dol <- 0.11; label("Proportional residual error, daunorubicinol (fraction)") # Table 2 'sigma daunorubicinol, b2' = 11% (RSE 9.22%)
  })
  model({
    # Individual parameters. Q2 shares the Q1 random effect (correlation 1).
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    vp2 <- exp(lvp2 + etalvp2)
    q <- exp(lq + etalq)
    q2 <- exp(lq2 + q2_eta_scale * etalq)
    k_dol_form <- exp(lk_dol_form + etalk_dol_form)
    k_peripheral1_dol_form <- exp(lk_peripheral1_dol_form)
    q_dol <- exp(lq_dol + etalq_dol)
    vp_dol <- exp(lvp_dol + cov_bsa_vp_dol * BSA + etalvp_dol)
    cl_dol <- exp(lcl_dol + cov_creat_cl_dol * CREAT + cov_bsa_cl_dol * BSA + etalcl_dol)

    # Appendix A: the daunorubicinol central compartment uses volume V1
    # ('V1 = V4'), and k45 = Q3/V1, kem = Clm/V1.
    vc_dol <- vc

    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    kel_dol <- cl_dol / vc_dol
    k12_dol <- q_dol / vc_dol
    k21_dol <- q_dol / vp_dol

    # Daunorubicin is lost only by conversion to daunorubicinol: no parent
    # elimination term (Results 3.3, estimate < 0.001 and unidentifiable).
    # Amount is transferred mass-for-mass, as in the Mlxtran transfer() macros.
    d/dt(central) <- -(k12 + k13 + k_dol_form) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - (k31 + k_peripheral1_dol_form) * peripheral2
    d/dt(central_dol) <- k_dol_form * central - (kel_dol + k12_dol) * central_dol + k21_dol * peripheral1_dol
    d/dt(peripheral1_dol) <- k_peripheral1_dol_form * peripheral2 + k12_dol * central_dol - k21_dol * peripheral1_dol

    # mg / L x 1000 = ng/mL
    Cc <- central / vc * 1000
    Cc_dol <- central_dol / vc_dol * 1000

    Cc ~ prop(propSd)
    Cc_dol ~ prop(propSd_dol)
  })
}
