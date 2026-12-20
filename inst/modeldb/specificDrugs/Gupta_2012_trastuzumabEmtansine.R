Gupta_2012_trastuzumabEmtansine <- function() {
  description <- "Linear two-compartment population PK model for trastuzumab emtansine (T-DM1) in adult patients with HER2-positive locally advanced or metastatic breast cancer (Gupta 2012)"
  reference <- "Gupta M, LoRusso PM, Wang B, Yi J-H, Burris HA III, Beeram M, Modi S, Chu Y-W, Agresta S, Klencke B, Joshi A, Girish S. Clinical implications of pathophysiological and demographic covariates on the population pharmacokinetics of trastuzumab emtansine, a HER2-targeted antibody-drug conjugate, in patients with HER2-positive metastatic breast cancer. J Clin Pharmacol. 2012;52(5):691-703. doi:10.1177/0091270011403742"
  vignette <- "Gupta_2012_trastuzumabEmtansine"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central     = list(analyte = "trastuzumab emtansine", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "trastuzumab emtansine", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Baseline body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed baseline value. Power covariate on CL (exponent 0.44) and Vc (exponent 0.54), normalized to 70 kg (Gupta 2012 Results p. 697 and Table III).",
      source_name        = "weight"
    ),
    ALB = list(
      description        = "Baseline serum albumin concentration",
      units              = "g/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed baseline value in SI units (g/L). Power covariate on CL (exponent -0.46), normalized to 40 g/L (Gupta 2012 Results p. 697 and Table III).",
      source_name        = "albumin"
    ),
    TUM_SLD = list(
      description        = "Baseline tumor burden (sum of longest diameters of target lesions)",
      units              = "mm",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed baseline value. Source paper reports tumor burden in cm with reference 8 cm (Gupta 2012 Table II, Results p. 697); convert values to canonical mm on ingestion (TUM_SLD_mm = tumor_burden_cm * 10) so the normalized ratio (TUM_SLD / 80)^0.06 is invariant.",
      source_name        = "tumor burden"
    ),
    AST = list(
      description        = "Baseline serum aspartate aminotransferase activity",
      units              = "U/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-fixed baseline value; source paper reports IU/L (numerically identical to canonical U/L). Power covariate on CL (exponent 0.10), normalized to 31 U/L (Gupta 2012 Results p. 697 and Table III).",
      source_name        = "AST"
    )
  )

  population <- list(
    species           = "human",
    n_subjects        = 273L,
    n_studies         = 3L,
    n_observations    = 5337L,
    studies           = "TDM3569g (phase I, n = 53 enrolled / 52 PK), TDM4258g (phase II, n = 112 enrolled / 111 PK), TDM4374g (phase II, n = 110 enrolled / 110 PK)",
    age_mean_sd       = "54 +/- 10 years",
    weight_mean_sd    = "72.1 +/- 17.7 kg",
    weight_p05_p95    = "48-103 kg (Figure 4)",
    height_mean_sd    = "163 +/- 7 cm",
    bmi_mean_sd       = "27.1 +/- 6.2 kg/m^2",
    sex_female_pct    = NA_real_,
    disease_state     = "HER2-positive locally advanced or metastatic breast cancer (heavily pretreated)",
    dose_range        = "0.3-4.8 mg/kg IV q3w and 1.2-2.9 mg/kg IV q1w (90-min infusion in phase II); 237/273 patients received 3.6 mg/kg IV q3w",
    baseline_labs     = "Albumin 39 +/- 5 g/L (5th-95th pct 31-46 g/L); AST 39 +/- 28 U/L (5th-95th pct 17-73 U/L); tumor burden SLD 93 +/- 72 mm (9.3 +/- 7.2 cm; 5th-95th pct 19-206 mm); CrCl 96 +/- 34 mL/min; ALT 31 +/- 21 U/L; total bilirubin 8.1 +/- 5.3 umol/L; serum HER2 ECD 84.4 +/- 125.8 ng/mL; baseline trastuzumab 10.7 +/- 19.7 ug/mL",
    reference_subject = "70 kg weight, 40 g/L albumin, 31 U/L AST, 80 mm (8 cm) baseline tumor burden SLD",
    notes             = "Baseline demographics in Gupta 2012 Table II cover n = 275 enrolled patients; 273 patients contributed 5337 serum T-DM1 observations to the final analysis (from 5587 original records). Screened covariates excluded from the final model: age, race/ethnicity, BSA, BMI, height, total protein, total bilirubin, ALT, CrCl, serum HER2 ECD, baseline trastuzumab, number of metastatic sites, and clinical lots of T-DM1."
  )

  ini({
    # Structural PK parameters at reference covariates (Gupta 2012 Table III, p. 696; Results, p. 697)
    lcl <- log(0.70); label("Clearance at reference covariates (L/day)")                       # Gupta 2012 Table III: CL = 0.70 L/d (1.7% CV RSE; 95% CI 0.67-0.72)
    lvc <- log(3.33); label("Central volume of distribution at reference weight (L)")          # Gupta 2012 Table III: Vc = 3.33 L (1.1% CV RSE; 95% CI 3.26-3.40)
    lvp <- log(0.89); label("Peripheral volume of distribution (L)")                           # Gupta 2012 Table III: Vp = 0.89 L (6.9% CV RSE; 95% CI 0.77-1.01)
    lq  <- log(0.78); label("Intercompartmental clearance (L/day)")                            # Gupta 2012 Table III: Q = 0.78 L/d (13.5% CV RSE; 95% CI 0.58-0.98)

    # Covariate-effect power exponents (Gupta 2012 Table III, p. 696; equations, p. 697)
    e_wt_cl      <-  0.44; label("Power exponent of body weight on CL (unitless)")             # Gupta 2012 Table III: Influence of weight on CL = 0.44 (14.6% CV RSE)
    e_alb_cl     <- -0.46; label("Power exponent of serum albumin on CL (unitless)")           # Gupta 2012 Table III: Influence of albumin on CL = -0.46 (23.3% CV RSE)
    e_tum_sld_cl <-  0.06; label("Power exponent of baseline tumor burden SLD on CL (unitless)") # Gupta 2012 Table III: Influence of tumor burden on CL = 0.06 (26.5% CV RSE)
    e_ast_cl     <-  0.10; label("Power exponent of AST on CL (unitless)")                     # Gupta 2012 Table III: Influence of AST on CL = 0.10 (26.7% CV RSE)
    e_wt_vc      <-  0.54; label("Power exponent of body weight on Vc (unitless)")             # Gupta 2012 Table III: Influence of body weight on Vc = 0.54 (7.6% CV RSE)

    # Interindividual variability on log-normal scale: omega^2 = log(CV^2 + 1).
    # Note: Methods (p. 695) and Results (p. 696) state that a nondiagonal
    # OMEGA BLOCK was implemented to estimate correlation between random
    # effects, but no off-diagonal covariance or correlation estimate is
    # reported anywhere in Table III or the text; diagonal variances are
    # encoded without inventing unreported off-diagonal terms. IIV on Q was
    # not estimated (Table III: NA).
    etalcl ~ 0.043155  # Gupta 2012 Table III: CL IIV 21.0% CV (12.8% RSE), log(0.210^2 + 1) = 0.043155
    etalvc ~ 0.017274  # Gupta 2012 Table III: Vc IIV 13.2% CV (13.6% RSE), log(0.132^2 + 1) = 0.017274
    etalvp ~ 0.22635   # Gupta 2012 Table III: Vp IIV 50.4% CV (29.3% RSE), log(0.504^2 + 1) = 0.22635

    # Combined proportional and additive residual error (Gupta 2012 Table III, p. 696)
    propSd <- 0.227; label("Proportional residual error (fraction)")                           # Gupta 2012 Table III: Proportional residual error = 22.70% (6.4% CV RSE)
    addSd  <- 0.51;  label("Additive residual error (ug/mL)")                                  # Gupta 2012 Table III: Additive residual error = 0.51 ug/mL (14.3% CV RSE)
  })

  model({
    # Individual PK parameters with median-normalized power covariates
    # (Gupta 2012 Methods p. 695 and Results p. 697).
    # Reference subject: WT = 70 kg, ALB = 40 g/L, TUM_SLD = 80 mm (8 cm), AST = 31 U/L.
    cl <- exp(lcl + etalcl) *
      (WT / 70)^e_wt_cl *
      (ALB / 40)^e_alb_cl *
      (TUM_SLD / 80)^e_tum_sld_cl *
      (AST / 31)^e_ast_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^e_wt_vc
    vp <- exp(lvp + etalvp)
    q  <- exp(lq)

    # Micro-constants (Gupta 2012 Figure 1C, p. 692)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment linear IV model (Gupta 2012 Figure 1C, p. 692)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                   k12 * central - k21 * peripheral1

    # Serum T-DM1 concentration: dose in mg, volume in L -> mg/L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
