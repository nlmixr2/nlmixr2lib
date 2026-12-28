vanGelder_2021_iohexol_goat_pig <- function() {
  description <- paste(
    "Preclinical (goat and pig).",
    "Three-compartment intravenous population PK model for iohexol in healthy",
    "and chronic kidney disease (CKD) goats and pigs, developed as the",
    "nonlinear mixed-effects reference model to derive a simplified",
    "three-sample glomerular filtration rate (GFR) estimation formula.",
    "Linear elimination from the central compartment with fixed allometric",
    "body-weight scaling (70 kg reference; exponents 0.75 on clearances and 1",
    "on volumes), multiplicative effects of impaired kidney function (CKD) and",
    "species (goat vs pig) on clearance, log-normal inter-occasion variability",
    "on clearance (6 occasion slots), log-normal inter-individual variability",
    "on the first peripheral volume, and combined proportional plus negligible",
    "additive residual error (van Gelder 2021).",
    sep = " "
  )
  reference <- paste(
    "van Gelder MK, Stevens J, Pieters TT, Vaessen KRD, Joles JA, Verhaar MC,",
    "Gerritsen KGF. Simplified Iohexol-Based Method for Measurement of",
    "Glomerular Filtration Rate in Goats and Pigs. Biology (Basel).",
    "2021;10(6):461. doi:10.3390/biology10060461. PMID:34071069.",
    "PMCID:PMC8224736.",
    sep = " "
  )
  vignette <- "vanGelder_2021_iohexol_goat_pig"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-varying across occasions; animals grew over the study",
        "(goats 48-84 kg, pigs 34-80 kg; Section 2.1). Enters via fixed",
        "allometric scaling referenced to 70 kg ((WT/70)^0.75 on CL, Q2, Q3;",
        "(WT/70)^1 on V1, V2, V3; Section 3.1.2, consistent with the 70 kg",
        "standardized BSA reference in Section 2.4.2).",
        sep = " "
      ),
      source_name        = "bodyweight"
    ),
    RENALIMP = list(
      description        = "Impaired kidney function (chronic kidney disease) indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (healthy / normal kidney function before renal artery embolization)",
      notes              = paste(
        "Time-varying within animal across study occasions: 0 = healthy",
        "baseline before renal artery embolization, 1 = uremic / CKD after",
        "~80% unilateral plus complete contralateral renal artery",
        "embolization (Sections 2.2 and 2.4.1). Enters multiplicatively on",
        "CL via cov_renalimp_cl^RENALIMP = (1.67 / 2.92)^RENALIMP, reproducing",
        "Supplement Table S1 CLhealthy pig = 2.92 L/h (RENALIMP = 0) and",
        "CLCKD pig = 1.67 L/h (RENALIMP = 1).",
        sep = " "
      ),
      source_name        = "impaired kidney function"
    ),
    SPECIES_GOAT = list(
      description        = "Domestic goat species indicator (vs pig reference)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (pig, Topigs Norsvin)",
      notes              = paste(
        "Time-fixed per animal: 0 = pig (reference species in Table S1),",
        "1 = goat (Capra aegagrus hircus). Multiplies both CLhealthy and",
        "CLCKD by SPEC = 0.568 (Supplement Table S1 footnote).",
        sep = " "
      ),
      source_name        = "SPEC (goat)"
    ),
    OCC = list(
      description        = "Study occasion index for inter-occasion variability on clearance",
      units              = "(count)",
      type               = "categorical",
      reference_category = NULL,
      notes              = paste(
        "Integer occasion index (1-6) selecting one of six shared-variance",
        "IOV random-effect slots on log-CL (32.9% CV, Supplement Table S1).",
        "Decomposed into mutually exclusive indicators oc1-oc6 inside model()",
        "so single-occasion (OCC = 1) and multi-occasion simulations both",
        "draw independent per-animal-per-occasion random effects. Values",
        "outside 1-6 switch the IOV term off (typical-occasion clearance).",
        sep = " "
      ),
      source_name        = "study occasion"
    )
  )

  compartmentData <- list(
    central     = list(analyte = "iohexol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "iohexol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "iohexol", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species        = "goat (Capra aegagrus hircus) + pig (Topigs Norsvin)",
    n_subjects     = 8L,
    n_studies      = 1L,
    age_range      = "goats: 6-24 months; pigs: 3-8 months",
    weight_range   = "goats: 48-84 kg; pigs: 34-80 kg",
    disease_state  = "Healthy (pre-embolization) and chronic kidney disease / uremia (post renal artery embolization)",
    dose_range     = "1500 mg single IV bolus (5 mL Omnipaque 300 mg/mL) per occasion",
    regions        = "The Netherlands (UMC Utrecht, Utrecht University, UMC Groningen)",
    notes          = paste(
      "Sections 2.1, 2.2, and 3.1.1: n = 3 white adult goats (13 measurements:",
      "2 healthy in n = 2 goats, 11 CKD in n = 3 goats; 2 measurements",
      "excluded due to suspected extravasation) and n = 5 female Topigs",
      "Norsvin pigs (23 measurements: 10 healthy in n = 4 pigs, 13 CKD in",
      "n = 5 pigs; note Section 3.1.1 text prints n = 4 pigs while Abstract,",
      "Sections 2.1, 2.2, and Figure 2 state n = 5 pigs). Total 34 analyzed",
      "clearance occasions; 14 BLQ samples (3% of 469) and 1 extreme outlier",
      "(11,317 mg/L) were excluded.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters for a healthy 70 kg pig (Supplement Table S1)
    lcl  <- log(2.92);  label("Iohexol plasma clearance in a healthy 70 kg pig (L/h)")                   # Supplement Table S1: CLhealthy pig = 2.92 L/h (RSE 9.69%)
    lvc  <- log(2.57);  label("Central volume of distribution at 70 kg (L)")                             # Supplement Table S1: V1 = 2.57 L (RSE 6.07%)
    lq   <- log(0.136); label("Intercompartmental clearance to peripheral compartment 1 at 70 kg (L/h)") # Supplement Table S1: Q2 = 0.136 (printed /h, footnote intercompartmental clearance; L/h verified vs Fig. 1 and Eq. 6; RSE 4.56%)
    lvp  <- log(0.251); label("First peripheral volume of distribution at 70 kg (L)")                    # Supplement Table S1: V2 = 0.251 L (RSE 13.5%)
    lq2  <- log(8.48);  label("Intercompartmental clearance to peripheral compartment 2 at 70 kg (L/h)") # Supplement Table S1: Q3 = 8.48 (printed /h, footnote intercompartmental clearance; L/h verified vs Fig. 1 and Eq. 6; RSE 9.84%)
    lvp2 <- log(3.11);  label("Second peripheral volume of distribution at 70 kg (L)")                   # Supplement Table S1: V3 = 3.11 L (RSE 8.09%)

    # Allometric body-weight exponents (Section 3.1.2: fixed power coefficients; 70 kg reference)
    cov_wt_cl  <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # Section 3.1.2: bodyweight as allometric scaling with fixed power coefficients
    cov_wt_q   <- fixed(0.75); label("Allometric exponent of body weight on Q2 (unitless)") # Section 3.1.2: bodyweight as allometric scaling with fixed power coefficients
    cov_wt_q2  <- fixed(0.75); label("Allometric exponent of body weight on Q3 (unitless)") # Section 3.1.2: bodyweight as allometric scaling with fixed power coefficients
    cov_wt_vc  <- fixed(1);    label("Allometric exponent of body weight on V1 (unitless)") # Section 3.1.2: bodyweight as allometric scaling with fixed power coefficients
    cov_wt_vp  <- fixed(1);    label("Allometric exponent of body weight on V2 (unitless)") # Section 3.1.2: bodyweight as allometric scaling with fixed power coefficients
    cov_wt_vp2 <- fixed(1);    label("Allometric exponent of body weight on V3 (unitless)") # Section 3.1.2: bodyweight as allometric scaling with fixed power coefficients

    # Discrete covariate effects on clearance (Section 2.4.1 and Supplement Table S1)
    cov_renalimp_cl     <- 1.67 / 2.92; label("Multiplicative CKD effect on clearance; CLCKD/CLhealthy = 1.67/2.92 (unitless)") # Supplement Table S1: CLCKD pig = 1.67 L/h (RSE 10.5%) vs CLhealthy pig = 2.92 L/h (RSE 9.69%)
    cov_species_goat_cl <- 0.568;       label("Multiplicative goat vs pig species effect on clearance (unitless)")              # Supplement Table S1: SPEC (goat) = 0.568 (RSE 12.1%)

    # Inter-individual variability (Supplement Table S1; log-normal omega^2 = log(1 + CV^2))
    etalvp ~ log(1 + 1.60^2) # Supplement Table S1: 'omega^2 IIV V2' = 160% CV (shrinkage 22.1%); log(1 + 1.60^2) = 1.2698

    # Inter-occasion variability on CL across up to 6 occasions (Supplement Table S1)
    etaiov_lcl_1 ~ log(1 + 0.329^2)        # Supplement Table S1: 'omega^2 IOV CL' = 32.9% CV (shrinkage 22-44%); log(1 + 0.329^2) = 0.1028
    etaiov_lcl_2 ~ fixed(log(1 + 0.329^2)) # Supplement Table S1: shared IOV CL variance, occasion 2
    etaiov_lcl_3 ~ fixed(log(1 + 0.329^2)) # Supplement Table S1: shared IOV CL variance, occasion 3
    etaiov_lcl_4 ~ fixed(log(1 + 0.329^2)) # Supplement Table S1: shared IOV CL variance, occasion 4
    etaiov_lcl_5 ~ fixed(log(1 + 0.329^2)) # Supplement Table S1: shared IOV CL variance, occasion 5
    etaiov_lcl_6 ~ fixed(log(1 + 0.329^2)) # Supplement Table S1: shared IOV CL variance, occasion 6

    # Residual unexplained variability (Supplement Table S1: NONMEM SIGMA variances)
    propSd <- sqrt(0.036);           label("Proportional residual error SD (fraction)") # Supplement Table S1: sigma^2 prop error = 0.036 (shrinkage 4.53%); SD = sqrt(0.036) = 0.1897
    addSd  <- fixed(sqrt(0.000001)); label("Additive residual error SD (mg/L)")        # Supplement Table S1: sigma^2 add error = 0.000001* (fixed, shrinkage 5.67%); SD = 0.001 mg/L
  })

  model({
    # 1. Occasion indicators for IOV on clearance
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    iov_cl <- oc1 * etaiov_lcl_1 +
      oc2 * etaiov_lcl_2 +
      oc3 * etaiov_lcl_3 +
      oc4 * etaiov_lcl_4 +
      oc5 * etaiov_lcl_5 +
      oc6 * etaiov_lcl_6

    # 2. Individual PK parameters
    cl <- exp(lcl + iov_cl) *
      (WT / 70)^cov_wt_cl *
      cov_renalimp_cl^RENALIMP *
      cov_species_goat_cl^SPECIES_GOAT
    vc  <- exp(lvc) * (WT / 70)^cov_wt_vc
    q   <- exp(lq) * (WT / 70)^cov_wt_q
    vp  <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp
    q2  <- exp(lq2) * (WT / 70)^cov_wt_q2
    vp2 <- exp(lvp2) * (WT / 70)^cov_wt_vp2

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 4. Three-compartment ODE system (Section 3.1.2)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # 5. Observation and residual error
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
