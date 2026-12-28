Zwart_2021_iohexol <- function() {
  description <- "Two-compartment intravenous population PK model for iohexol in adult renal transplant recipients and living renal transplant donor candidates, developed so that individual iohexol plasma clearance -- the measured glomerular filtration rate (GFR) -- can be estimated by maximum a posteriori Bayesian estimation from three to four samples drawn within 3-4 h of dosing. All flow and volume parameters are scaled allometrically to fat-free mass (FFM, Janmahasatian, computed in the model from WT, HT and SEXF) referenced to 57.18 kg with fixed exponents 0.75 (CL, Q) and 1 (Vc, Vp); donor candidates have 48.3% higher CL and 34.2% higher Vc than transplant recipients. Exponential between-subject variability on CL, Vc, Q (correlated block) and Vp, proportional residual error. Zwart 2021, development cohort n = 72 (45 recipients, 27 donor candidates), 394 plasma concentrations from 5 min to 4 h."
  reference <- "Zwart TC, de Vries APJ, Engbers AGJ, Dam RE, van der Boog PJM, Swen JJ, Keizer RJ, Dalton RN, Guchelaar HJ, de Fijter JW, Moes DJAR. Model-Based Estimation of Iohexol Plasma Clearance for Pragmatic Renal Function Determination in the Renal Transplantation Setting. Clin Pharmacokinet. 2021;60(9):1201-1215. doi:10.1007/s40262-021-00998-z. PMC8417017."
  vignette <- "Zwart_2021_iohexol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Single intravenous injection of Omnipaque 240 or 300 into the central
  # compartment; total plasma iohexol by HPLC-UV (LUMC) or HPLC-MS/MS
  # (Evelina London Children's Hospital) (Methods, 'Pharmacokinetic Data'
  # and 'Bioanalytics').
  compartmentData <- list(
    central = list(analyte = "iohexol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "iohexol", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the model only through fat-free mass, computed inside model() with the Janmahasatian equation exactly as in the ESM NONMEM code for the final model: FFM = WHSMAX * HT_m^2 * WT / (WHS50 * HT_m^2 + WT), with WHSMAX = 42.92 and WHS50 = 30.93 for men and 37.99 and 35.98 for women (Methods cite standard equations, ref 20). Development-cohort weight median 72.8 kg, range 45.0-124 kg (Table 1).",
      source_name = "WEIGHT"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Used only in the Janmahasatian FFM equation; the ESM code converts it to metres (HGT = HEIGHT/100). Development-cohort height median 171 cm, range 148-204 cm (Table 1).",
      source_name = "HEIGHT"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (male)",
      notes = "Selects the sex-specific Janmahasatian FFM constants and has no other effect. The ESM NONMEM code codes SEX = 0 for men ('; MEN') and SEX = 1 for women ('; WOMEN'), which is the SEXF coding with no transformation. 40 of the 72 development-cohort subjects were female (Table 1).",
      source_name = "SEX"
    ),
    DIS_HEALTHY = list(
      description = "Patient type: 1 = living renal transplant donor candidate, 0 = renal transplant recipient",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (renal transplant recipient)",
      notes = "The ESM NONMEM code's TX column: 'IF(TX.EQ.0) CLTX = 1 ; Most common' and 'IF(TX.EQ.1) CLTX = (1 + THETA(7))', likewise for V1. TX = 0 is the more common group in the development cohort (45 recipients vs 27 donor candidates, Table 1), and the positive coefficients give the donor candidates -- who have the higher renal function -- the higher clearance, so TX = 1 is the donor candidate. Stored as DIS_HEALTHY because living donor candidates are, by eligibility, healthy individuals (Discussion: 'living renal transplant donor candidates are mostly healthy individuals across the adult age range'); the complement (DIS_HEALTHY = 0) is specifically the renal transplant recipient.",
      source_name = "TX"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 72L,
    n_studies = 3L,
    n_observations = 394L,
    age_range = "19.9-78.3 years (median 58.0)",
    weight_range = "45.0-124 kg (median 72.8)",
    height_range = "148-204 cm (median 171)",
    sex_female_pct = 55.6,
    race_ethnicity = "Not reported",
    disease_state = "Adult renal transplant recipients (n = 45; REPAIR trial ISRCTN30083294 and phase I study NCT00734396 participants treated at Leiden University Medical Center) and living renal transplant donor candidates undergoing routine eligibility screening (n = 27).",
    renal_function = "Measured GFR (iohexol slope-intercept with Brochner-Mortensen correction) median 67.0, range 27.0-117 mL/min/1.73 m^2 in the development cohort (Table 1). The authors caution that the model is not validated below 30 mL/min.",
    dose_range = "Single IV injection of Omnipaque 240 (2590 mg iohexol) or Omnipaque 300 (3235 mg iohexol).",
    regions = "The Netherlands (Leiden University Medical Center)",
    sampling = "Recipients: 5 min, 2, 3 and 4 h (REPAIR) or 5 min, 1, 2, 3 and 4 h (NCT00734396); donor candidates: 5 min, 30 min, 1, 2, 2.5, 3, 3.5 and 4 h (Methods).",
    notes = "The 108 LUMC subjects were split 2:1 by block randomisation into the development cohort (n = 72) and an internal validation cohort (n = 36; 22 recipients, 14 donor candidates, 193 concentrations); external validation used 268 REPAIR recipients from other centres (1040 concentrations) and 24-h curves from 11 Oslo patients with GFR < 40 mL/min. The parameters here are the development-cohort final-model estimates (Table 2, which the ESM NONMEM code matches)."
  )

  ini({
    # Structural parameters for a renal transplant recipient with FFM =
    # 57.18 kg: Table 2 'Final model' development-cohort column, matching the
    # ESM 'NONMEM code for the final model' $THETA(1)-(4).
    lcl <- log(4.07); label("Iohexol clearance (= GFR) for a recipient at FFM 57.18 kg (L/h)") # Table 2 CL 4.07 (RSE 5%); ESM $THETA(1) 4.07
    lvc <- log(8.36); label("Central volume for a recipient at FFM 57.18 kg (L)") # Table 2 Vc 8.36 (RSE 9%); ESM $THETA(2) 8.36
    lq <- log(7.71); label("Intercompartmental clearance at FFM 57.18 kg (L/h)") # Table 2 Q 7.71 (RSE 9%); ESM $THETA(3) 7.71
    lvp <- log(6.88); label("Peripheral volume at FFM 57.18 kg (L)") # Table 2 Vp 6.88 (RSE 5%); ESM $THETA(4) 6.88

    # Allometric exponents: theory-based, stated in Methods ('All flow
    # parameters in this model were exponentiated by 0.75, whereas linear
    # proportionality was assumed for volume parameters'); not estimated.
    cov_ffm_cl <- fixed(0.75); label("Allometric FFM exponent on CL and Q (unitless)") # ESM $PK ALLOCL=(FFM/57.18)**0.75
    cov_ffm_vc <- fixed(1); label("Allometric FFM exponent on Vc and Vp (unitless)") # ESM $PK ALLOV=(FFM/57.18)

    # Patient-type effects, linear form (1 + theta) for donor candidates.
    cov_dis_healthy_cl <- 0.483; label("Fractional increase in CL for donor candidates vs recipients (unitless)") # Table 2 'Patient type on CL' 0.483 (RSE 21%); ESM $THETA(7)
    cov_dis_healthy_vc <- 0.342; label("Fractional increase in Vc for donor candidates vs recipients (unitless)") # Table 2 'Patient type on Vc' 0.342 (RSE 38%); ESM $THETA(8)

    # Between-subject variability: ESM $OMEGA BLOCK(3) in the order CL, V1, Q
    # (variances; Table 2 CV% = sqrt(variance): 29.8, 40.4, 61.7) and a
    # separate diagonal $OMEGA for V2 (Table 2 23.5%).
    etalcl + etalvc + etalq ~ c(0.0891, 0.038, 0.163, 0.0642, -0.0706, 0.381) # ESM $OMEGA BLOCK(3) 0.0891; 0.038 0.163; 0.0642 -0.0706 0.381
    etalvp ~ 0.0554 # ESM $OMEGA 0.0554 (Table 2 Vp 23.5% CV)

    # Residual error: W = SQRT(THETA(5)**2*IPRED**2 + THETA(6)**2) with
    # $SIGMA 1 FIX and THETA(6) (additive SD) fixed to 0, so the model is
    # purely proportional.
    propSd <- 0.0523; label("Proportional residual error (fraction)") # Table 2 proportional error 5.23% (RSE 14%); ESM $THETA(5) 0.0523
  })

  model({
    # Fat-free mass (kg), Janmahasatian, as in the ESM $PK block.
    whsmax <- 42.92 * (1 - SEXF) + 37.99 * SEXF
    whs50 <- 30.93 * (1 - SEXF) + 35.98 * SEXF
    ht_m <- HT / 100
    ffm <- whsmax * ht_m^2 * WT / (whs50 * ht_m^2 + WT)

    # Reference FFM 57.18 kg: 1.80 m, 70 kg man (Methods, 'Model Development').
    allom_cl <- (ffm / 57.18)^cov_ffm_cl
    allom_v <- (ffm / 57.18)^cov_ffm_vc

    cl <- exp(lcl + etalcl) * allom_cl * (1 + cov_dis_healthy_cl * DIS_HEALTHY)
    vc <- exp(lvc + etalvc) * allom_v * (1 + cov_dis_healthy_vc * DIS_HEALTHY)
    q <- exp(lq + etalq) * allom_cl
    vp <- exp(lvp + etalvp) * allom_v

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma iohexol (mg/L); individual iohexol clearance is the measured GFR.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
