vanDoorn_2021_paclitaxel <- function() {
  description <- paste(
    "Three-compartment population PK model of paclitaxel (Cremophor EL",
    "formulation, total plasma concentration) in adults with esophageal",
    "cancer (van Doorn 2021, n = 184): saturable Michaelis-Menten",
    "elimination from the central compartment, saturable transport from",
    "the central to the first peripheral compartment with first-order",
    "return, and linear distribution to a second peripheral compartment.",
    "The maximal elimination rate VMEL carries power effects of body",
    "surface area, age and total bilirubin (centred on the cohort medians)",
    "and a multiplicative male effect. Log-normal IIV on VMEL, the central",
    "volume and the intercompartmental clearance; proportional residual",
    "error."
  )
  reference <- paste(
    "van Doorn L, Crombag MRBS, Rier HN, van Vugt JLA, van Kesteren C,",
    "Bins S, Mathijssen RHJ, Levin MD, Koolen SLW. The Influence of Body",
    "Composition on the Systemic Exposure of Paclitaxel in Esophageal",
    "Cancer Patients. Pharmaceuticals (Basel). 2021;14(1):47.",
    "doi:10.3390/ph14010047. The structural model and the four-covariate",
    "VMEL model are those of Crombag et al. Pharm Res. 2019;36(2):33",
    "(doi:10.1007/s11095-018-2563-6); the fixed second peripheral volume",
    "and bilirubin exponent were taken from Joerger et al. Clin",
    "Pharmacokinet. 2012;51(9):607-617 (doi:10.1007/BF03261934)."
  )
  vignette <- "vanDoorn_2021_paclitaxel"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")
  dosing <- "central"

  covariateData <- list(
    BSA = list(
      description = "Body surface area (Mosteller)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (BSA / 1.98)^1.25 on VMEL (Equation 1 with BI = BSA; Table 2 'Body composition on VMEL' for the BSA covariate model). 1.98 m^2 is the cohort median (Table 1, range 1.42-2.76); Methods 4.4 state all continuous covariates were centred on the population median. Calculated on the PK day by the Mosteller formula (Methods 4.2).",
      source_name = "BSA"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "female (SEXF = 1)",
      notes = "Equation 1 applies Theta3^GENDER on VMEL without printing the GENDER coding. GENDER is taken as 1 = male (so GENDER = 1 - SEXF) and the printed factor 1.07 is applied as 1.07^(1 - SEXF). Evidence: (i) the model descends from Joerger et al. 2006, whose code (as transcribed for Salem_2023_paclitaxel) codes SEX = 1 for male with a male factor > 1 on VMEL; (ii) in Table 2 the gender factor rises from 1.07 to 1.20-1.30 when the sex-dependent BSA is replaced by SMI, VAT or SMD, which is the direction expected only if the factor belongs to males. 147 of 184 patients (80%) were male (Table 1).",
      source_name = "GENDER"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (AGE / 64)^-0.30 on VMEL (Equation 1; Table 2 'Age on VMEL'). 64 years is the cohort median (Table 1, range 40-83).",
      source_name = "AGE"
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (TBILI / 7)^-0.17 on VMEL (Equation 1; Table 2 'Bilirubin on VMEL', fixed to the previously reported value). 7 umol/L is the cohort median (Table 1, IQR 5-9).",
      source_name = "BILI"
    )
  )

  covariatesDataExcluded <- list(
    SMI = list(
      description = "Skeletal muscle index: L3 cross-sectional skeletal muscle area on the pre-treatment staging CT divided by height squared",
      units = "cm^2/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a replacement for BSA in Equation 1 (Table 2 'Covariate model SMI': VMEL 32.4 umol/h, exponent 0.34, dOFV +29 vs the BSA model, IIV on VMEL 28.6% vs 24.3%) and as an addition to the BSA model (dOFV -0.1, not significant at p < 0.001). Not retained. Cohort median 48.5 (range 30.9-83.4) cm^2/m^2 (Table 1). Kept under the paper's abbreviation because it never enters model()."
    ),
    VISCERAL_ABDOMINAL_FAT = list(
      description = "Visceral adipose tissue area at the third lumbar vertebra on the pre-treatment staging CT (FatSeg)",
      units = "cm^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a replacement for BSA in Equation 1 (Table 2 'Covariate model VAT': VMEL 31.9 umol/h, exponent 0.09, dOFV +34, IIV on VMEL 27.4%) and as an addition to the BSA model (dOFV -0.1). Not retained. Cohort median 165 (range 0.67-502) cm^2 (Table 1).",
      source_name = "VAT"
    ),
    SMD = list(
      description = "Skeletal muscle density: mean attenuation of L3 skeletal muscle between -29 and +150 HU on the pre-treatment staging CT",
      units = "HU",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a replacement for BSA in Equation 1 (Table 2 'Covariate model SMD': VMEL 31.6 umol/h, exponent 0.03, dOFV +25, IIV on VMEL 29.8%) and as an addition to the BSA model (dOFV +3.4). Not retained. Cohort median 37 (range 14-56) HU (Table 1). Kept under the paper's abbreviation because it never enters model()."
    )
  )

  compartmentData <- list(
    central = list(analyte = "paclitaxel", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "paclitaxel", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "paclitaxel", units = "umol", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 184L,
    n_studies = 1L,
    n_observations = "550 total paclitaxel plasma concentrations (median 3, range 2-4 per patient), sampled up to about 5 h after the infusion with a limited sampling strategy",
    age_range = "40-83 years (median 64)",
    sex_female_pct = 20.1,
    disease_state = "Esophageal cancer: neoadjuvant chemoradiotherapy (paclitaxel 50 mg/m^2 weekly, 72%) or induction / palliative treatment (100 mg/m^2 weekly, 24%; 175 mg/m^2 every 3 weeks, 4%)",
    dose_range = "50-175 mg/m^2 by intravenous infusion over 0.3-1.5 h (median 0.9 h)",
    regions = "The Netherlands (Erasmus MC Cancer Institute, Rotterdam)",
    bsa_range = "1.42-2.76 m^2 (median 1.98)",
    renal_function = "Not reported",
    hepatic_function = "Total bilirubin median 7 (IQR 5-9) umol/L",
    notes = "Prospective institutional cohort (NL2187 / NTR2311), May 2004 to January 2014. PK sampled in the first or a later course of one treatment cycle. Paclitaxel measured by HPLC-MS/MS, LLOQ 2 ng/mL (below-LLOQ values not reported). CT body composition (SMI, VAT, SMD) measured at L3 within 8-10 weeks before treatment. Table 1."
  )

  ini({
    # Table 2, 'Covariate model BSA' column (final model). Concentrations in
    # umol/L and amounts in umol, so doses in mg are divided by the paclitaxel
    # molecular weight (853.9 g/mol) before entering the model.
    lvmax <- log(31.6); label("Maximal elimination rate VMEL for a woman at the cohort median BSA, age and bilirubin (umol/h)") # Table 2 VMEL = 31.6 umol/h (95% CI 26.7-37.4)
    lkm <- log(0.40); label("Concentration at half VMEL, KMEL (umol/L)") # Table 2 KMEL = 0.40 umol/L (0.29-0.52)
    lvc <- log(24.0); label("Central volume V1 (L)") # Table 2 V1 = 24.0 L (20.8-27.6)
    lvp2 <- fixed(log(267)); label("Second peripheral volume V3 (L)") # Table 2 V3 = 267 L, CI 'NA'; Results: fixed to the previously reported value
    lvmax_peripheral1 <- log(179); label("Maximal transport rate VMTR, central to first peripheral (umol/h)") # Table 2 VMTR = 179 umol/h (138-225)
    lkm_peripheral1 <- log(1.91); label("Concentration at half VMTR, KMTR (umol/L)") # Table 2 KMTR = 1.91 umol/L (1.37-2.67)
    lk21 <- log(2.34); label("First-order return rate K21, first peripheral to central (1/h)") # Table 2 K21 = 2.34 1/h (1.85-2.96)
    lq2 <- log(20.7); label("Intercompartmental clearance Q, central to second peripheral (L/h)") # Table 2 Q = 20.7 L/h (18.0-23.3)

    cov_bsa_vmax <- 1.25; label("Power exponent of (BSA / 1.98 m^2) on VMEL (unitless)") # Table 2 'Body composition on VMEL' = 1.25 (1.03-1.51), BSA model
    cov_age_vmax <- -0.30; label("Power exponent of (AGE / 64 years) on VMEL (unitless)") # Table 2 'Age on VMEL' = -0.30
    cov_sexm_vmax <- 1.07; label("Multiplicative male factor on VMEL, applied as cov_sexm_vmax^(1 - SEXF) (unitless)") # Table 2 'Gender on VMEL' = 1.07 (0.96-1.19)
    cov_tbili_vmax <- fixed(-0.17); label("Power exponent of (TBILI / 7 umol/L) on VMEL (unitless)") # Table 2 'Bilirubin on VMEL' = -0.17, CI 'NA'; Results: fixed to the previously reported value

    # Table 2 reports IIV as %; converted with omega^2 = log(1 + CV^2).
    etalvmax ~ log(1 + 0.243^2) # Table 2 IIV VMEL 24.3%
    etalvc ~ log(1 + 0.391^2) # Table 2 IIV V1 39.1%
    etalq2 ~ log(1 + 0.620^2) # Table 2 IIV Q 62.0%

    propSd <- 0.225; label("Proportional residual error (fraction)") # Table 2 sigma_prop = 22.5%
  })

  model({
    # Equation 1 with BI = BSA; covariates centred on the Table 1 medians.
    # GENDER = 1 for male, so GENDER = 1 - SEXF.
    vmax <- exp(lvmax + etalvmax) * (BSA / 1.98)^cov_bsa_vmax *
      cov_sexm_vmax^(1 - SEXF) * (AGE / 64)^cov_age_vmax * (TBILI / 7)^cov_tbili_vmax
    km <- exp(lkm)
    vc <- exp(lvc + etalvc)
    vp2 <- exp(lvp2)
    vmax_peripheral1 <- exp(lvmax_peripheral1)
    km_peripheral1 <- exp(lkm_peripheral1)
    k21 <- exp(lk21)
    q2 <- exp(lq2 + etalq2)

    Cc <- central / vc

    # Saturable elimination from the central compartment; saturable transport
    # central -> first peripheral (amount-based, no volume) with first-order
    # return K21; linear exchange with the second peripheral volume V3.
    elim <- vmax * Cc / (km + Cc)
    transfer <- vmax_peripheral1 * Cc / (km_peripheral1 + Cc)

    d/dt(central) <- -elim - transfer + k21 * peripheral1 -
      q2 / vc * central + q2 / vp2 * peripheral2
    d/dt(peripheral1) <- transfer - k21 * peripheral1
    d/dt(peripheral2) <- q2 / vc * central - q2 / vp2 * peripheral2

    Cc ~ prop(propSd)
  })
}
