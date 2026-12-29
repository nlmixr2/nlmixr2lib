Francke_2022_tacrolimus <- function() {
  description <- "Two-compartment population PK model with first-order absorption and an absorption lag time for twice-daily oral immediate-release tacrolimus (Prograft) in adult kidney transplant recipients during the first 3 weeks post-transplantation (Francke 2022 final model). The model refits the Andrews 2019 final model to 46 patients with bio-impedance spectroscopy (BIS) body composition: body surface area on CL/F and lean bodyweight on V1/F are removed, the immunoassay residual error is dropped (all samples LC-MS/MS), every other structural and covariate parameter is fixed to the Andrews 2019 value, and the BIS phase angle is added on CL/F as a power term (exponent 1.22, centred at 4.8 degrees). CL/F (26.1 L/h) also carries CYP3A5 expresser status (1.63 multiplier), CYP3A4*22 carriage (0.8 multiplier), and power terms for age (-0.43, centred at 56 years), albumin (0.43, 42 g/L), creatinine (-0.14, 135 umol/L) and haematocrit (-0.76, 34 percent). Bioavailability was fixed to 1, so all disposition parameters are apparent. Inter-individual variability on CL/F, V1/F, V2/F and Q/F, inter-occasion variability on CL/F (an occasion is one pre-dose concentration), and a proportional residual error."
  reference <- "Francke MI, Visser WJ, Severs D, de Mik-van Egmond AME, Hesselink DA, De Winter BCM. Body composition is associated with tacrolimus pharmacokinetics in kidney transplant recipients. Eur J Clin Pharmacol. 2022;78(8):1273-1287. doi:10.1007/s00228-022-03323-0"
  vignette <- "Francke_2022_tacrolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    AGE = list(
      description = "Recipient age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL/F as (AGE/56)^-0.43. Exponent fixed to the Andrews 2019 value; the centring value 56 years is the one printed in the Francke 2022 CL/F equation and hardcoded in the Supplementary Data S1 control stream ('CLAGE = ((AGE/56)**THETA(9))'). Table 1 median 65.0 years (IQR 57.5-72.0).",
      source_name = "AGE"
    ),
    ALB = list(
      description = "Plasma albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying over the first 3 weeks post-transplant (bromocresol green method). Enters CL/F as (ALB/42)^0.43, exponent fixed to the Andrews 2019 value; centring value from the CL/F equation and Data S1 ('CLALB = (ALB/42)**THETA(10)').",
      source_name = "ALB"
    ),
    CREAT = list(
      description = "Plasma creatinine concentration",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying over the first 3 weeks post-transplant. Enters CL/F as (CREAT/135)^-0.14, exponent fixed to the Andrews 2019 value; centring value from the CL/F equation and Data S1 ('CLCREA = ((CREA/135)**THETA(11))'). Multiply mg/dL by 88.4 to obtain umol/L.",
      source_name = "CREA"
    ),
    HCT = list(
      description = "Haematocrit, packed red blood cell volume fraction",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. Francke 2022 records haematocrit as a fraction in L/L and centres at 0.34 L/L ('CLHCT = ((HCT/0.34)**THETA(12))'); this implementation uses the canonical percent scale, so both the column and the centring value are multiplied by 100 (reference 34 percent), following Andrews_2019_tacrolimus.R. Enters CL/F as (HCT/34)^-0.76, exponent fixed to the Andrews 2019 value. Supplying the column as a fraction would misscale CL/F by 100^-0.76, about 33-fold.",
      source_name = "HCT"
    ),
    CYP3A5_EXPR = list(
      description = "CYP3A5 expresser indicator: 1 if at least one CYP3A5*1 allele (*1/*1 or *1/*3), 0 if a non-expresser (*3/*3) or genotype unknown.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP3A5*3/*3 non-expresser, or genotype unknown)",
      notes = "Data S1 column NEXP: 'IF(NEXP.EQ.1) CLNEXP = THETA(13)' (1.63, fixed), with NEXP = 0 and the missing code 999 both mapped to 1. The 5 patients with unknown genotype (10.9%) were assigned the most common genotype (CYP3A5*3/*3 plus CYP3A4*1/*1); code them 0. Table 1: 10 expressers (21.7%), 31 non-expressers (67.4%).",
      source_name = "NEXP"
    ),
    SNP_CYP3A4_RS35599367 = list(
      description = "CYP3A4*22 carrier indicator (rs35599367): 1 if at least one *22 allele, 0 if non-carrier or genotype unknown.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP3A4*22 non-carrier, or genotype unknown)",
      notes = "Data S1 column AVIER: 'IF(AVIER.EQ.1) CLAVIER = THETA(14)' (0.8, fixed), with AVIER = 0 and the missing code 999 both mapped to 1, matching the CL/F equation's '1.0, if CYP3A4*1 or unknown'. Table 1: 5 carriers (10.9%), 36 non-carriers (78.3%), 5 unknown (10.9%).",
      source_name = "AVIER"
    ),
    PHASE_ANGLE = list(
      description = "Bio-impedance phase angle, arctan(reactance / resistance)",
      units = "deg",
      type = "continuous",
      reference_category = NULL,
      notes = "Measured once per patient by bio-impedance spectroscopy (Fresenius Body Composition Monitor, 50 frequencies between 5 and 1000 kHz) within 24 h before to 3 days after transplantation, and used as time-fixed. Enters CL/F as (PHASE_ANGLE/4.8)^1.22; Data S1 'CLFH= (FH/4.8)**THETA(15)'. Table 1 median 4.8 degrees (IQR 4.1-5.3, range 3.0-6.9). Higher phase angle gives higher apparent clearance (Results, Figure 2A).",
      source_name = "FH"
    ),
    OCC = list(
      description = "Occasion index for inter-occasion variability on CL/F",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Francke 2022 Methods: 'An occasion was defined as the measurement of a tacrolimus pre-dose concentration.' Data S1 implements it with FLAG 1-10 and ten SAME-blocked IOV etas, so OCC increments with each pre-dose concentration. Consumed by the ini() nesting 'etaiov_lcl ~ ... | OCC', not by a model() expression. rxode2 draws per-occasion effects only when at least one subject in the event table has two or more OCC levels.",
      source_name = "FLAG"
    )
  )

  covariatesDataExcluded <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "On CL/F in the Andrews 2019 final model (exponent 0.88); removed from the Francke 2022 base model so body-composition parameters could be evaluated in its place, and not significant on CL/F (dOFV -1.72), V1/F or V2/F when retested (Table 3)."
    ),
    LBM = list(
      description = "Lean bodyweight (James formula)",
      units = "kg",
      type = "continuous",
      notes = "On V1/F in the Andrews 2019 final model (exponent 1.52); removed from the Francke 2022 base model. The estimated lean tissue mass was not significant on CL/F, V1/F or V2/F (Table 3)."
    ),
    LTM_BIS = list(
      description = "BIS-derived lean tissue mass",
      units = "kg",
      type = "continuous",
      notes = "Significant on CL/F in forward inclusion (theta 0.577, dOFV -6.247) but removed in backward elimination once phase angle was in the model (Table 3; Discussion)."
    ),
    LTI_BIS = list(
      description = "BIS-derived lean tissue index (lean tissue mass / height^2)",
      units = "kg/m^2",
      type = "continuous",
      notes = "Significant on CL/F in forward inclusion (theta 0.691, dOFV -5.448) but removed in backward elimination (Table 3)."
    ),
    OTHER_BODY_COMPOSITION = list(
      description = "Other body-composition covariates screened on CL/F, V1/F and V2/F",
      units = "various",
      type = "continuous",
      notes = "BIS-derived adipose tissue mass, fat tissue index and over-hydration; estimated BMI, ideal body weight, lean tissue mass for kidney transplant recipients and adipose tissue mass. None reached dOFV < -3.84 on any parameter (Table 3)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 1L,
    n_observations = 284L,
    age_range = "IQR 57.5-72.0 years",
    age_median = "65.0 years",
    weight_range = "46.0-119.5 kg",
    weight_median = "82.1 kg",
    sex_female_pct = 48,
    disease_state = "Adult kidney transplant recipients in the first 3 weeks after transplantation, treated with oral twice-daily immediate-release tacrolimus (Prograft), prednisolone and mycophenolate mofetil.",
    dose_range = "Oral twice-daily tacrolimus titrated by therapeutic drug monitoring (target pre-dose concentration 7.5-12.5 ng/mL).",
    regions = "The Netherlands (Erasmus MC, Rotterdam).",
    phase_angle = "4.8 degrees median (IQR 4.1-5.3, range 3.0-6.9)",
    genotypes = "CYP3A5 expressers 10 (21.7%), CYP3A4*22 carriers 5 (10.9%), genotype unknown 5 (10.9%)",
    sampling = "284 whole-blood pre-dose tacrolimus concentrations measured by LC-MS/MS (validated range 1.0-35.0 ng/mL) in the first 3 weeks post-transplant; no AUC sampling.",
    notes = "Post hoc analysis of a prospective body-composition study (Table 1). The small sample and trough-only sampling are why every parameter except CL/F, its IIV and IOV, the phase-angle exponent and the residual error was fixed to the Andrews 2019 final model (n = 337), whose population is compared in Supplementary Table S1."
  )

  ini({
    # Francke 2022 Table 2, 'Final model' column. Every value marked (f) is
    # fixed to the Andrews 2019 final model; the Supplementary Data S1 control
    # stream marks the same THETAs FIX. Data S1 $THETA carries initial values
    # only (CL/F 23, PA exponent 0.01, residual 0.245), so estimated values come
    # from Table 2. Reference subject: CYP3A5 non-expresser, CYP3A4*22
    # non-carrier, age 56 years, albumin 42 g/L, creatinine 135 umol/L,
    # haematocrit 34 percent, phase angle 4.8 degrees.
    ltlag <- fixed(log(0.38)); label("Absorption lag time tlag (h)") # Table 2 tlag = 0.38 h (f); Data S1 THETA(8) 0.38 FIX
    lka <- fixed(log(3.58)); label("Absorption rate constant ka (1/h)") # Table 2 Ka = 3.58 (f), printed with units 'l h-1' which is a typo for 1/h; Data S1 THETA(3) 3.58 FIX
    lcl <- log(26.1); label("Apparent oral clearance CL/F at the reference subject (L/h)") # Table 2 final model CL/F = 26.1 L/h (bootstrap 23.5-28.9); leading coefficient of the Results CL/F equation
    lvc <- fixed(log(692)); label("Apparent central volume V1/F (L)") # Table 2 V1/F = 692 L (f); Data S1 THETA(4) 692 FIX
    lq <- fixed(log(11.6)); label("Apparent inter-compartmental clearance Q/F (L/h)") # Table 2 Q/F = 11.6 L/h (f); Data S1 THETA(7) 11.6 FIX
    lvp <- fixed(log(5340)); label("Apparent peripheral volume V2/F (L)") # Table 2 V2/F = 5340 L (f); Data S1 THETA(6) 5340 FIX

    cov_cyp3a5_expr_cl <- fixed(1.63); label("CYP3A5 expresser multiplier on CL/F (unitless)") # Table 2 CYP3A5*1 = 1.63 (f); Data S1 THETA(13) 1.63 FIX; the Results equation prints 1.631
    cov_cyp3a4_22_cl <- fixed(0.8); label("CYP3A4*22 carrier multiplier on CL/F (unitless)") # Table 2 CYP3A4*22 = 0.8 (f); Data S1 THETA(14) 0.8 FIX
    cov_age_cl <- fixed(-0.43); label("Age power exponent on CL/F, centred at 56 years (unitless)") # Table 2 Age = -0.43 (f); Data S1 THETA(9) -0.43 FIX
    cov_alb_cl <- fixed(0.43); label("Albumin power exponent on CL/F, centred at 42 g/L (unitless)") # Table 2 Albumin = 0.43 (f); Data S1 THETA(10) 0.43 FIX
    cov_creat_cl <- fixed(-0.14); label("Creatinine power exponent on CL/F, centred at 135 umol/L (unitless)") # Table 2 Creatinine = -0.14 (f); Data S1 THETA(11) -0.14 FIX
    cov_hct_cl <- fixed(-0.76); label("Haematocrit power exponent on CL/F, centred at 34 percent (unitless)") # Table 2 Hematocrit = -0.76 (f); Data S1 THETA(12) -0.76 FIX
    cov_phase_angle_cl <- 1.22; label("Phase angle power exponent on CL/F, centred at 4.8 degrees (unitless)") # Table 2 final model Phase angle = 1.22 (bootstrap 1.18, 0.45-2.15); Table 3 dOFV -13.406

    # IIV and IOV. This research group reports IIV % as 100 * sqrt(omega^2):
    # Data S1 fixes the V1/F, V2/F and Q/F variances at 0.242, 0.281 and 0.619
    # = 0.492^2, 0.530^2 and 0.787^2 for the Table 2 values 49.2, 53.0 and
    # 78.7%, and its initial CL/F values 0.149 and 0.0185 are 0.386^2 and
    # 0.136^2 (the Andrews 2019 38.6% and 13.6%). The same scale reproduces the
    # Results' '32.8%' decrease in CL/F IIV from 41.7% to 34.2%:
    # 1 - 0.342^2 / 0.417^2 = 0.327. So the estimated variances are squares.
    etalcl ~ 0.116964 # Table 2 final model IIV CL/F 34.2% -> 0.342^2 [15.2% shrinkage]
    etalvc ~ fixed(0.242) # Table 2 IIV V1/F 49.2% (f); Data S1 $OMEGA 0.242 FIX
    etalvp ~ fixed(0.281) # Table 2 IIV V2/F 53.0% (f); Data S1 $OMEGA 0.281 FIX
    etalq ~ fixed(0.619) # Table 2 IIV Q/F 78.7% (f); Data S1 $OMEGA 0.619 FIX
    etaiov_lcl ~ 0.012996 | OCC # Table 2 final model IOV CL/F 11.4% -> 0.114^2 [63.7% shrinkage]; one occasion per pre-dose concentration

    # Data S1 $ERROR: Y = F + F*EPS(1)*THETA(1) with $SIGMA 1 FIX, so THETA(1)
    # is the proportional SD directly.
    propSd <- 0.163; label("Proportional residual error (fraction)") # Table 2 final model residual variability LC-MS/MS proportional 16.3%
  })

  model({
    # CYP3A5 and CYP3A4*22 multipliers: Data S1 sets CLNEXP = THETA(13) and
    # CLAVIER = THETA(14) for carriers and 1 otherwise (including unknown, 999).
    f_cyp3a5 <- 1 + (cov_cyp3a5_expr_cl - 1) * CYP3A5_EXPR
    f_cyp3a4 <- 1 + (cov_cyp3a4_22_cl - 1) * SNP_CYP3A4_RS35599367

    # Continuous covariate power terms, centred as in the Results CL/F
    # equation and Data S1. HCT is in percent, so its centre is 0.34 L/L * 100.
    f_age <- (AGE / 56)^cov_age_cl
    f_alb <- (ALB / 42)^cov_alb_cl
    f_creat <- (CREAT / 135)^cov_creat_cl
    f_hct <- (HCT / 34)^cov_hct_cl
    f_phase_angle <- (PHASE_ANGLE / 4.8)^cov_phase_angle_cl

    tlag <- exp(ltlag)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl + etaiov_lcl) * f_cyp3a5 * f_cyp3a4 * f_age * f_alb * f_creat * f_hct * f_phase_angle
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    # NONMEM ADVAN4 TRANS4 (the control stream's V2 is the central volume and
    # V3 the peripheral one).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; Data S1 scales by S2 = V2 / 1000
    # to report ng/mL.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
