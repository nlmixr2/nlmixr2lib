Yang_2023_contezolid <- function() {
  description <- paste(
    "Two-compartment population PK model for contezolid in plasma after",
    "intravenous infusion of the prodrug contezolid acefosamil (500-2000 mg",
    "single doses; 2000 mg loading then 1000 mg every 12 h) in 36 healthy",
    "Chinese adults (Yang 2023). The prodrug dose (mg) enters the contezolid",
    "central compartment directly, so clearance and volumes are apparent",
    "values referenced to the contezolid acefosamil dose. Linear",
    "elimination; power effect of body weight on clearance; exponential",
    "between-subject variability on central volume, peripheral volume and",
    "clearance; combined additive and proportional residual error. Fitted",
    "in Phoenix NLME. The printed parameters reproduce the observed",
    "contezolid AUC but not its Cmax, Tmax or terminal half-life (see the",
    "vignette)."
  )
  reference <- paste(
    "Yang H, Jin Y, Wang H, Yuan H, Wang J, Li S, Hu Y, Yang H, Li X,",
    "Liang H, Wu J, Cao G, Zhang J. A phase I study of the safety,",
    "tolerability, and pharmacokinetics of contezolid acefosamil after",
    "intravenous and oral administration in healthy Chinese subjects.",
    "Antimicrob Agents Chemother. 2023;67(11):e00796-23.",
    "doi:10.1128/aac.00796-23"
  )
  vignette <- "Yang_2023_contezolid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "contezolid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "contezolid", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on clearance, CL = 14.83 x exp(eta CL) x",
        "(WT / median(WT))^0.86 (main text formula 3; Table S3 'CLWT' =",
        "0.86). The dataset median weight is not printed. The reference is",
        "taken as 60 kg: the pooled mean of the 36 actively dosed IV",
        "subjects in Table 1 is 61.3 kg, and the authors' own weight",
        "sensitivity simulation used a 60 kg median. (61.3/60)^0.86 =",
        "1.019, so the choice moves typical clearance by under 2%."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (forward selection / backward elimination) but not retained in the final model.",
      source_name = "age"
    ),
    SEXF = list(
      description = "Sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened as 'gender' but not retained in the final model.",
      source_name = "gender"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened but not retained in the final model.",
      source_name = "BMI"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened but not retained in the final model. Hemoglobin, platelet",
        "count, albumin, total protein, hematocrit, ALT, ALP, AST, total and",
        "direct bilirubin and creatinine were also screened and not retained."
      ),
      source_name = "height"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 36L,
    n_studies = 1L,
    n_observations = "990 contezolid plasma concentrations",
    age_range = "18-45 years (inclusion criterion); cohort means 28.5-31.4 years",
    weight_range = "inclusion > 50 kg (men) and > 45 kg (women); cohort means 58.1-65.1 kg",
    weight_median = "not reported (pooled mean of the dosed IV cohorts 61.3 kg)",
    bmi_range = "19-26 kg/m^2 (inclusion criterion)",
    sex_female_pct = 100 * 17 / 36,
    race_ethnicity = c(Asian = 100),
    disease_state = "Healthy adult volunteers",
    dose_range = paste(
      "Contezolid acefosamil IV: single doses of 500, 1000 and 1500 mg",
      "infused over 60 min and 2000 mg over 90 min (6, 6, 6 and 8",
      "subjects); multiple-dose cohort (10 subjects) 2000 mg loading dose",
      "over 60 min then 1000 mg every 12 h to day 11."
    ),
    regions = "China (single centre, Shanghai).",
    notes = paste(
      "Phase I randomised, double-blind, placebo-controlled trial. The",
      "popPK analysis used all actively dosed IV subjects; the oral cohorts",
      "were not modelled. Demographics from Table 1, sampling schedule from",
      "Table S5. Female percentage is the actively dosed IV subjects",
      "(3+2+3+4+5 women of 36)."
    )
  )

  ini({
    # Structural parameters: Table S3 'Final Model Estimate' and main-text
    # formulas 1-4. Volumes and clearances are referenced to the contezolid
    # acefosamil dose in mg.
    lvc <- log(8.45); label("Apparent central volume of distribution (L)") # Table S3 'V' = 8.45 L (RSE 16.27%); formula 1 V = 8.45 x Exp(eta V)
    lvp <- log(5.95); label("Apparent peripheral volume of distribution (L)") # Table S3 'V2' = 5.95 L (RSE 5.69%); formula 2 V2 = 5.95 x Exp(eta V2)
    lcl <- log(14.83); label("Apparent clearance at the reference weight (L/h)") # Table S3 'CL' = 14.83 L/hr (RSE 0.48%); formula 3
    lq <- log(1.39); label("Apparent intercompartmental clearance (L/h)") # Table S3 'Q' = 1.39 L/hr (RSE 16.63%); formula 4 Q = 1.39 x Exp(eta Q)
    cov_wt_cl <- 0.86; label("Power exponent of body weight on clearance (unitless)") # Table S3 'CLWT' = 0.86 (RSE 2.95%); formula 3 (WT/median(WT))^0.86

    # Between-subject variability, exponential model; Phoenix Omega
    # (variances) from Table S3.
    etalvc ~ 0.21 # Table S3 'V' Omega = 0.21
    etalvp ~ 0.08 # Table S3 'V2' Omega = 0.08
    etalcl ~ 0.05 # Table S3 'CL' Omega = 0.05
    # Formula 4 carries eta Q but Table S3 reports Omega 'NA' for Q; held at
    # zero variance.
    etalq ~ fixed(0)

    # Residual error, mixed additive + proportional (Table S3). The
    # additive SD is printed in ng/mL (the units of the GOF and VPC axes,
    # Fig. S1-S2) and is converted to mg/L here.
    propSd <- 0.17; label("Proportional residual SD (fraction)") # Table S3 'PROP' = 0.17 (RSE 1.63%)
    addSd <- 0.25195; label("Additive residual SD (mg/L)") # Table S3 'add' = 251.95 ng/mL (RSE 5.67%); 251.95 / 1000 = 0.25195 mg/L
  })
  model({
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    cl <- exp(lcl + etalcl) * (WT / 60)^cov_wt_cl
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
