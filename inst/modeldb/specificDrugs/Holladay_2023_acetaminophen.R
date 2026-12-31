Holladay_2023_acetaminophen <- function() {
  description <- "Two-compartment population PK model for intravenous acetaminophen (paracetamol) in children aged 2-6 years with cyanotic or acyanotic congenital heart disease after cardiac surgery with cardiopulmonary bypass (Holladay 2023). First-order elimination from the central compartment; clearances scale allometrically with total body weight (exponent 3/4) and volumes linearly (exponent 1), standardised to 70 kg. A cyanosis factor on clearance and volume was tested and not retained. Combined additive + proportional residual error."
  reference <- "Holladay G, Rodriguez A, Kim JA, Martin LD, Anderson BJ, Tobias JD. Acetaminophen pharmacokinetics in infants and children with congenital heart disease. Paediatr Anaesth. 2023;33(1):46-52. doi:10.1111/pan.14579"
  vignette <- "Holladay_2023_acetaminophen"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Theory-based allometry standardised to 70 kg (Holladay 2023 Eq. 1): (WT/70)^0.75 on CL and Q, (WT/70)^1 on V1 and V2. Appendix S1 FSZ_CL and FSZ_V.",
      source_name = "WTKG"
    )
  )

  covariatesDataExcluded <- list(
    CYAN = list(
      description = "Cyanotic congenital heart disease (Fontan palliation) indicator, 1 = cyanotic, 0 = acyanotic (two-ventricle repair)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (acyanotic)",
      notes = "Tested as a multiplicative factor on CL (F_CYAN_CL) and on V1 (F_CYAN_V) in Appendix S1, but not retained: Table 3 OBJ falls by at most 2.211 relative to the allometric model when both factors are added, below the significance threshold (Results). The Appendix S1 $THETA values 0.886 and 0.945 are initial estimates of the rejected covariate model, not final estimates.",
      source_name = "CYAN"
    )
  )

  compartmentData <- list(
    central = list(analyte = "acetaminophen", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "acetaminophen", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    n_observations = 208L,
    age_range = "2.06-6.31 years",
    age_median = "3.59 years",
    weight_range = "8.9-22.7 kg",
    weight_median = "14 kg",
    height_range = "80-120.9 cm",
    height_median = "97.4 cm",
    sex_female_pct = 46.7,
    disease_state = "Congenital heart disease undergoing median sternotomy with cardiopulmonary bypass: 15 cyanotic (Fontan palliation) and 15 acyanotic (two-ventricle repair). Median CPB time 73.5 min.",
    dose_range = "Single 15 mg/kg intravenous dose over 15-20 min at the start of sternal closure, after separation from cardiopulmonary bypass and modified ultrafiltration.",
    regions = "United States (Nationwide Children's Hospital, Columbus, OH)",
    notes = "Prospective single-centre study (NCT04278625). Demographics from Holladay 2023 Table 1 (16 male / 14 female). Seven plasma samples per child between 15 min and 6 h; LLOQ 0.50 mg/L."
  )

  ini({
    # Structural parameters standardised to a 70 kg individual
    lcl <- log(15.3); label("Clearance CL for a 70 kg individual (L/h)") # Table 2 CL = 15.3 L/h/70 kg
    lvc <- log(33.5); label("Central volume V1 for a 70 kg individual (L)") # Table 2 V1 = 33.5 L/70 kg
    lq <- log(45.4); label("Intercompartmental clearance Q2 for a 70 kg individual (L/h)") # Table 2 Q2 = 45.4 L/h/70 kg
    lvp <- log(32.1); label("Peripheral volume V2 for a 70 kg individual (L)") # Table 2 V2 = 32.1 L/70 kg

    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL and Q (unitless)") # Methods Eq. 1, exponent fixed at 3/4 for clearances; Appendix S1 FSZ_CL
    cov_wt_vc <- fixed(1); label("Allometric exponent on V1 and V2 (unitless)") # Methods Eq. 1, exponent fixed at 1 for volumes; Appendix S1 FSZ_V

    # IIV: Methods state CV% = sqrt(omega^2), so omega^2 = (PPV%/100)^2.
    # Table 2 reports no covariances (diagonal; see vignette).
    etalcl ~ 0.049284 # Table 2 CL PPV 22.2% -> 0.222^2
    etalvc ~ 0.053824 # Table 2 V1 PPV 23.2% -> 0.232^2
    etalq ~ 0.050176 # Table 2 Q2 PPV 22.4% -> 0.224^2
    etalvp ~ 0.047089 # Table 2 V2 PPV 21.7% -> 0.217^2

    # Residual error (Eq. 4; Appendix S1 $ERROR SD = sqrt(PROP^2 + ADD^2))
    addSd <- 0.152; label("Additive residual SD (mg/L)") # Table 2 RUVADD = 0.152 mg/L
    propSd <- 0.071; label("Proportional residual SD (fraction)") # Table 2 RUVPROP = 7.1%
  })

  model({
    # Appendix S1 $PK: FSZ_CL = (WTKG/70)^(3/4), FSZ_V = WTKG/70
    fsz_cl <- (WT / 70)^cov_wt_cl
    fsz_v <- (WT / 70)^cov_wt_vc

    cl <- exp(lcl + etalcl) * fsz_cl
    vc <- exp(lvc + etalvc) * fsz_v
    q <- exp(lq + etalq) * fsz_cl
    vp <- exp(lvp + etalvp) * fsz_v

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Appendix S1 $DES
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # Appendix S1 $ERROR: SD = sqrt((Cc * RUV_CV)^2 + RUV_SD^2); the eta on
    # the residual SD was fixed to 0 in the final model and is omitted.
    Cc ~ add(addSd) + prop(propSd)
  })
}
