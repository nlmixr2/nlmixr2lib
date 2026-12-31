Chen_2025b_remimazolam <- function() {
  description <- paste(
    "Joint population PK/PD model for remimazolam and the bispectral index",
    "(BIS) in 20 Chinese adult patients undergoing thoracoscopic resection of",
    "lung cancer under general anesthesia (Chen 2025b). Remimazolam arterial",
    "plasma pharmacokinetics are described by a three-compartment model with",
    "first-order elimination and fixed theory-based allometric body-weight",
    "scaling (exponents 0.75 on clearances and 1 on volumes, referenced to",
    "60 kg). Anesthetic depth is described by a massless effect compartment",
    "equilibrating with remimazolam arterial plasma concentration (ke0) and",
    "driving an inhibitory sigmoid Imax model on BIS. No additional covariates",
    "survived stepwise selection on either the PK or the PD parameters.",
    "Distinguished from modellib('Chen_2025_remimazolam') (Chen J et al. 2025,",
    "ICU sedation) by the year-letter suffix.",
    sep = " "
  )
  reference <- paste(
    "Chen Y, Zhang ZJ, Zhang XF, Peng Y, Jiao Z, Wu JX (2025).",
    "Model-Informed Precision Dosing of Remimazolam in General Anesthesia",
    "Patients. Drug Design, Development and Therapy 19:5099-5109.",
    "doi:10.2147/DDDT.S495604.",
    sep = " "
  )
  vignette <- "Chen_2025b_remimazolam"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")

  # Issue #482: what each ODE state holds, in what units, and in what
  # biological matrix. Verified against Chen 2025b Methods (intensive arterial
  # blood sampling for remimazolam by UPLC-MS/MS; Figure 2 schematic of V1, V2,
  # V3, and effect compartment V4). The effect state carries effect-site
  # concentration in ng/mL via dCe/dt = ke0 * (Cc - Ce).
  compartmentData <- list(
    central = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "remimazolam", units = "ng/mL", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight at baseline.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Theory-based allometric scaling applied to all six PK disposition",
        "parameters with fixed exponents of 0.75 on clearances (CL, Q2, Q3)",
        "and 1 on volumes (V1, V2, V3), referenced to 60 kg per Chen 2025b",
        "Equation (6) and the cohort median of 60 kg (range 53-71 kg, Table 2).",
        "Note that the Discussion refers casually to '1.33 L/min/70 kg' when",
        "comparing with literature studies, whereas Equation (6) explicitly",
        "normalizes by 60 kg; Equation (6) is followed here.",
        sep = " "
      ),
      source_name = "WT"
    )
  )

  # Screened by stepwise forward inclusion (p < 0.05) and backward elimination
  # (dOFV > 6.63, p < 0.01) on both the PK and the PD parameters, but none was
  # retained ('no covariates were found to affect remimazolam PK'; 'No
  # significant covariates were identified within the PD model', Results).
  # Table 2 reports cohort medians and ranges without explicit laboratory units
  # for serum chemistry; standard Chinese clinical SI units consistent with the
  # numerical magnitudes are recorded below.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age.",
      units = "years",
      type = "continuous",
      notes = "Screened on PK and PD parameters (Methods); not retained. Cohort median 53 years (range 27-69, Table 2)."
    ),
    SEXF = list(
      description = "Female sex indicator.",
      units = "(binary)",
      type = "binary",
      notes = "Screened as gender on PK and PD parameters (Methods); not retained. Cohort comprised 17 females and 3 males (85% female, Table 2)."
    ),
    ALB = list(
      description = "Serum albumin.",
      units = "g/L",
      type = "continuous",
      notes = "Screened on PK and PD parameters (Methods); not retained. Cohort median 44 (range 34-46, Table 2; unit not printed, magnitudes consistent with g/L)."
    ),
    TPRO = list(
      description = "Total serum protein.",
      units = "g/L",
      type = "continuous",
      notes = "Screened on PK and PD parameters (Methods, 'total protein' / TP); not retained. Cohort median 71 (range 61-80, Table 2; unit not printed, magnitudes consistent with g/L)."
    ),
    ALT = list(
      description = "Alanine aminotransferase.",
      units = "U/L",
      type = "continuous",
      notes = "Screened on PK and PD parameters (Methods); not retained. Cohort median 17 (range 10-36, Table 2; unit not printed, magnitudes consistent with U/L)."
    ),
    ALP = list(
      description = "Alkaline phosphatase.",
      units = "U/L",
      type = "continuous",
      notes = "Screened on PK and PD parameters (Methods); not retained. Cohort median 77 (range 50-120, Table 2; unit not printed, magnitudes consistent with U/L)."
    ),
    AST = list(
      description = "Aspartate aminotransferase.",
      units = "U/L",
      type = "continuous",
      notes = "Screened on PK and PD parameters (Methods); not retained. Cohort median 21 (range 16-43, Table 2; unit not printed, magnitudes consistent with U/L)."
    ),
    GGT = list(
      description = "Gamma-glutamyltransferase.",
      units = "U/L",
      type = "continuous",
      notes = "Screened on PK and PD parameters (Methods, 'glutamyl transferase' / GGT); not retained. Cohort median 17 (range 11-63, Table 2; unit not printed, magnitudes consistent with U/L)."
    ),
    TBILI = list(
      description = "Total serum bilirubin.",
      units = "umol/L",
      type = "continuous",
      notes = "Screened on PK and PD parameters (Methods, TBIL); not retained. Cohort median 9.3 (range 4.4-18.3, Table 2; unit not printed, magnitudes consistent with umol/L)."
    ),
    DBIL = list(
      description = "Direct (conjugated) serum bilirubin.",
      units = "umol/L",
      type = "continuous",
      notes = "Screened on PK and PD parameters (Methods, DBIL); not retained. Cohort median 1.5 (range 0.4-4, Table 2; unit not printed, magnitudes consistent with umol/L)."
    ),
    CREAT = list(
      description = "Serum creatinine.",
      units = "umol/L",
      type = "continuous",
      notes = "Screened on PK and PD parameters (Methods, SCR); not retained. Cohort median 54 (range 39-109, Table 2; unit not printed, magnitudes consistent with umol/L)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "27-69 years",
    age_median = "53 years",
    weight_range = "53-71 kg",
    weight_median = "60 kg",
    sex_female_pct = 85,
    race_ethnicity = c(Asian = 100),
    disease_state = paste(
      "Adults undergoing elective thoracoscopic resection of lung cancer in",
      "the lateral decubitus position under general anesthesia (ASA physical",
      "status I-II, BMI 18-30 kg/m^2, normal hepatic, renal, and coagulation",
      "function, expected operative duration 1-3 h).",
      sep = " "
    ),
    dose_range = paste(
      "Part I (n = 10): single IV bolus of 0.2 mg/kg remimazolam for induction",
      "(maintained with target-controlled propofol at 2 ug/mL).",
      "Part II (n = 10): IV bolus of 0.25 mg/kg remimazolam for induction",
      "followed by continuous IV infusion of 1.2 mg/kg/h for surgery duration.",
      sep = " "
    ),
    regions = "China (single centre; Shanghai Chest Hospital, Shanghai Jiao Tong University School of Medicine)",
    co_medication = paste(
      "All 20 patients received sufentanil and rocuronium at induction and",
      "intraoperative remifentanil infusion (0.1-0.2 ug/kg/min); Part I",
      "patients were maintained with propofol (target-controlled 2 ug/mL).",
      "No drug-drug interaction terms are included in the model.",
      sep = " "
    ),
    n_observations = paste(
      "190 arterial plasma remimazolam concentrations (UPLC-MS/MS range",
      "2.5-2000 ng/mL) and 531 BIS values (BIS EEG VISTA, monitored up to",
      "4 h post-dosing).",
      sep = " "
    ),
    biomarkers = "Bispectral Index (BIS), a processed-EEG index of anesthesia depth on a 0-100 scale (surgical target 40-60).",
    notes = paste(
      "Prospective clinical study approved by Shanghai Chest Hospital Ethics",
      "Committee (IS2152). Baseline demographics reproduced from Table 2",
      "(Total column, N = 20; 3 males, 17 females); study design from Table 1.",
      "PK and PD models were developed sequentially (empirical Bayes PK",
      "estimates into PD) and then estimated jointly in NONMEM 7.5 (FOCE-I)",
      "after covariate screening (Methods; final estimates in Table 3).",
      sep = " "
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Structural PK parameters -- typical values at 60 kg (Chen 2025b
    # Table 3, 'Typical value' block, and Equation 6).
    # -----------------------------------------------------------------
    lcl <- log(1.33)
    label("Remimazolam elimination clearance at 60 kg, CL (L/min)") # Chen 2025b Table 3: CL = 1.33 L/min (RSE 4%; bootstrap median 1.34, 95% CI 1.20-1.45)
    lvc <- log(6.35)
    label("Remimazolam central volume of distribution at 60 kg, V1 (L)") # Chen 2025b Table 3: V1 = 6.35 L (RSE 17%; bootstrap median 6.8, 95% CI 3.74-8.95)
    lvp <- log(28.2)
    label("Remimazolam first peripheral volume of distribution at 60 kg, V2 (L)") # Chen 2025b Table 3: V2 = 28.2 L (RSE 12%; bootstrap median 28.7, 95% CI 20.44-35.89)
    lq <- log(0.293)
    label("Remimazolam intercompartmental clearance to peripheral1 at 60 kg, Q2 (L/min)") # Chen 2025b Table 3: Q2 = 0.293 L/min (RSE 16%; bootstrap median 0.298, 95% CI 0.19-0.39)
    lvp2 <- log(10.9)
    label("Remimazolam second peripheral volume of distribution at 60 kg, V3 (L)") # Chen 2025b Table 3: V3 = 10.9 L (RSE 7%; bootstrap median 11.14, 95% CI 8.86-12.87)
    lq2 <- log(1.09)
    label("Remimazolam intercompartmental clearance to peripheral2 at 60 kg, Q3 (L/min)") # Chen 2025b Table 3: Q3 = 1.09 L/min (RSE 17%; bootstrap median 1.09, 95% CI 0.46-1.71)

    # -----------------------------------------------------------------
    # Allometric scaling on body weight, Chen 2025b Equation (6):
    #   T_i = T_hat * (WT_i / 60)^theta2
    # with theta2 set to 0.75 for clearance and 1 for volume (not
    # estimated, no RSE in Table 3).
    # -----------------------------------------------------------------
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric exponent on body weight for all clearance terms (unitless)") # Chen 2025b Eq. 6: exponent set to 0.75 for clearance
    cov_wt_vc_vp <- fixed(1)
    label("Allometric exponent on body weight for all volume terms (unitless)") # Chen 2025b Eq. 6: exponent set to 1 for volume

    # -----------------------------------------------------------------
    # Structural PD parameters -- effect compartment + inhibitory
    # sigmoid Imax model on BIS (Chen 2025b Table 3 and Equation 7).
    # Hill coefficient is encoded on its natural scale (bare hill)
    # because the paper reports the natural-scale estimate (1.65) with
    # exponential BSV (Eq. 1) rather than a log-scale fixed effect.
    # -----------------------------------------------------------------
    lrbase <- log(91.9)
    label("Baseline bispectral index prior to remimazolam, BIS_baseline; BIS units (unitless)") # Chen 2025b Table 3: BIS_baseline = 91.9 (RSE 1%; bootstrap median 91.5, 95% CI 88.9-94.7)
    limax <- log(80.7)
    label("Maximum reduction in bispectral index, Imax; BIS units (unitless)") # Chen 2025b Table 3: Imax = 80.7 (RSE 4%; bootstrap median 74.93, 95% CI 61.30-100)
    lec50 <- log(809)
    label("Effect-compartment concentration producing half-maximal BIS reduction, IC50 (ng/mL)") # Chen 2025b Table 3: IC50 = 809 ng/mL (RSE 7%; bootstrap median 744, 95% CI 561-1056)
    lke0 <- log(0.13)
    label("Effect-compartment equilibration rate constant, ke0 (1/min)") # Chen 2025b Table 3: ke0 = 0.13 1/min (RSE 7%; bootstrap median 0.13, 95% CI 0.11-0.15)
    hill <- 1.65
    label("Hill coefficient of the inhibitory sigmoid Imax model (unitless)") # Chen 2025b Table 3: Hill coefficient = 1.65 (RSE 16%; bootstrap median 1.74, 95% CI 1.08-2.22); natural scale per Eq. 1

    # -----------------------------------------------------------------
    # Inter-individual variability (Chen 2025b Table 3, IIV block).
    # Exponential BSV (Equation 1) reported as CV%; converted to
    # log-scale variance via omega^2 = log(CV^2 + 1). No IIV is
    # reported for V3, BIS_baseline, or Imax.
    # -----------------------------------------------------------------
    etalcl ~ 0.0252778 # Chen 2025b Table 3: IIV_CL = 16% (RSE 18%; bootstrap median 15%, 95% CI 7.6-21.2%); log(0.16^2 + 1)
    etalvc ~ 0.4091391 # Chen 2025b Table 3: IIV_V1 = 71.1% (RSE 19%; bootstrap median 64.7%, 95% CI 43.9-90.5%); log(0.711^2 + 1)
    etalq ~ 0.3207943 # Chen 2025b Table 3: IIV_Q2 = 61.5% (RSE 18%; bootstrap median 60.9%, 95% CI 32.3-80.7%); log(0.615^2 + 1)
    etalvp ~ 0.1525799 # Chen 2025b Table 3: IIV_V2 = 40.6% (RSE 24%; bootstrap median 40.2%, 95% CI 14-55.7%); log(0.406^2 + 1)
    etalq2 ~ 0.2710726 # Chen 2025b Table 3: IIV_Q3 = 55.8% (RSE 30%; bootstrap median 55%, 95% CI 0-83.6%); log(0.558^2 + 1)

    etalec50 ~ 0.0222506 # Chen 2025b Table 3: IIV_IC50 = 15% (RSE 31%; bootstrap median 15%, 95% CI 0-23%); log(0.15^2 + 1)
    etalke0 ~ 0.0147743 # Chen 2025b Table 3: IIV_ke0 = 12.2% (RSE 81%; bootstrap median 15.4%, 95% CI 0-26%); log(0.122^2 + 1)
    etahill ~ 0.2011264 # Chen 2025b Table 3: IIV_HILL = 47.2% (RSE 24%; bootstrap median 45.3%, 95% CI 26.2-61%); log(0.472^2 + 1)

    # -----------------------------------------------------------------
    # Residual unexplained variability (Chen 2025b Table 3, RUV block).
    # Table 3 prints two rows both labelled 'prop RUV (%)' with decimal
    # SD fractions 0.161 (PK) and 0.09 (PD/BIS), matching the PK-then-PD
    # ordering of every section in Table 3 and confirmed against Figures
    # 3A, 3B, and 4B (where baseline BIS has no IIV and the 5th-95th
    # simulated band spans ~78-105, matching 91.9 +/- 1.645 * 0.09 * 91.9).
    # The RSE of 0% for propSd_BIS reflects integer rounding; the
    # bootstrap median (0.089) and 95% CI (0.071-0.11) confirm it was
    # estimated rather than held constant.
    # -----------------------------------------------------------------
    propSd <- 0.161
    label("Proportional residual error on remimazolam plasma concentration (fraction)") # Chen 2025b Table 3: first 'prop RUV (%)' row = 0.161 (RSE 1%; bootstrap median 0.162, 95% CI 0.133-0.184)
    propSd_BIS <- 0.09
    label("Proportional residual error on BIS (fraction)") # Chen 2025b Table 3: second 'prop RUV (%)' row = 0.09 (RSE 0%, integer-rounded; bootstrap median 0.089, 95% CI 0.071-0.11)
  })

  model({
    # Allometric reference body weight from Chen 2025b Equation (6) and
    # Table 2 cohort median (60 kg).
    ref_wt <- 60

    # Doses are in mg and volumes in L (mg/L); concentrations (assay range
    # 2.5-2000 ng/mL, IC50 = 809 ng/mL) are in ng/mL (1 mg/L = 1000 ng/mL).
    mgL_to_ngmL <- 1000

    # Allometric weight scaling multipliers (Equation 6).
    wt_cl <- (WT / ref_wt)^cov_wt_cl_q
    wt_v <- (WT / ref_wt)^cov_wt_vc_vp

    # Individual PK disposition parameters (Equations 1 and 6; Table 3).
    cl <- exp(lcl + etalcl) * wt_cl
    vc <- exp(lvc + etalvc) * wt_v
    vp <- exp(lvp + etalvp) * wt_v
    q <- exp(lq + etalq) * wt_cl
    vp2 <- exp(lvp2) * wt_v
    q2 <- exp(lq2 + etalq2) * wt_cl

    # Individual PD parameters (Equations 1 and 7; Table 3).
    rbase <- exp(lrbase)
    imax <- exp(limax)
    ec50 <- exp(lec50 + etalec50)
    ke0 <- exp(lke0 + etalke0)
    hill_i <- hill * exp(etahill)

    # Micro-constants.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Three-compartment linear disposition with IV input into central
    # (Chen 2025b Figure 2).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Arterial plasma remimazolam concentration (ng/mL).
    Cc <- central / vc * mgL_to_ngmL

    # Massless effect compartment (Chen 2025b Figure 2 and Methods):
    # dCe/dt = ke0 * (Cc - Ce). State holds concentration in ng/mL.
    d/dt(effect) <- ke0 * (Cc - effect)

    # Inhibitory sigmoid Imax model on BIS (Chen 2025b Equation 7).
    # The printed Equation (7) denominator reads 'IC50^Hill x CE^Hill' (a
    # typesetting error for '+', as CE^Hill would cancel identically); the
    # standard summed denominator is implemented here. max(effect, 0) guards
    # against tiny negative numerical undershoot during washout before
    # raising to the non-integer Hill power.
    effect_pos <- max(effect, 0)
    BIS <- rbase - imax * effect_pos^hill_i / (ec50^hill_i + effect_pos^hill_i)

    # Proportional residual error models (Equation 2; Results; Table 3).
    Cc ~ prop(propSd)
    BIS ~ prop(propSd_BIS)
  })
}
