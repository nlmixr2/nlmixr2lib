Zahr_2021_hydroxychloroquine <- function() {
  description <- paste0(
    "Steady-state population PK and logistic concentration-effect model for ",
    "whole-blood hydroxychloroquine in children with childhood-onset systemic ",
    "lupus erythematosus (Zahr 2021; n = 55, 147 retained concentrations, 623 ",
    "SLEDAI scores). The PK model is algebraic, mean C = (daily dose / 24) / ",
    "(CL/F), with the daily dose supplied as the DOSE_HYDROXYCHLOROQUINE_MGD ",
    "covariate, because the time of dosing relative to sampling was not ",
    "recorded and no volume or absorption parameter was estimated. CL/F ",
    "scales allometrically with body weight (exponent fixed to 0.75) and ",
    "falls with platelet count (power -0.648), with exponential IIV and a ",
    "proportional residual error. The probability of active disease ",
    "(SLEDAI > 6) is a logistic function of log10 of the individual predicted ",
    "blood concentration in ng/mL, with a normally distributed random ",
    "intercept."
  )
  reference <- paste(
    "Zahr N, Urien S, Funck-Brentano C, Vantomme H, Garcelon N,",
    "Melki I, Boistault M, Boyer O, Bader-Meunier B.",
    "Evaluation of Hydroxychloroquine Blood Concentrations and Effects in",
    "Childhood-Onset Systemic Lupus Erythematosus. Pharmaceuticals (Basel).",
    "2021;14(3):273. doi:10.3390/ph14030273"
  )
  vignette <- "Zahr_2021_hydroxychloroquine"
  units <- list(
    time = "n/a (steady-state algebraic model; no time dimension)",
    dosing = "mg/day of hydroxychloroquine sulfate, supplied as the DOSE_HYDROXYCHLOROQUINE_MGD covariate (no dose events)",
    concentration = "ng/mL (whole blood); prob_active_sle is a probability (0-1)"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power on CL/F, (WT/70)^0.75 with the exponent fixed (Section 2.1, Eq. 1; Table 2). Table 1: mean 51 +/- 18 kg, range 18.8-120 kg. Recorded at the time of each HCQ sample.",
      source_name = "WT"
    ),
    PLT = list(
      description = "Platelet count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F, (PLT/250)^-0.648 (Eq. 1; Table 2). The paper prints the normaliser as 250,000 (platelets per uL), the same value as 250 x 10^9/L, the unit of Table 1 (mean 267 +/- 75, range 76-674). Recorded at the time of each HCQ sample.",
      source_name = "PLAT"
    ),
    DOSE_HYDROXYCHLOROQUINE_MGD = list(
      description = "Total daily oral hydroxychloroquine sulfate dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "The dose rate of Eq. 3, C x CL/F = Rate, Rate = dose / interdose interval; divided by 24 to give mg/h. Labelled Plaquenil milligrams of hydroxychloroquine SULFATE: the Figure 4 plateau (about 980 ng/mL) is reproduced only with the labelled sulfate dose (see vignette). Most children took 400 mg once daily; Table 1 mean 5.7 +/- 2.1 mg/kg/day, range 2-15.7.",
      source_name = "Rate (dose / interdose interval)"
    )
  )

  covariatesDataExcluded <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      notes = "Tested on CL/F; not a better descriptor than total body weight (Section 2.1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on CL/F (Section 4.2); not retained."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Tested on CL/F (Section 4.2); not retained. 151 of 168 samples were from girls (Table 1)."
    ),
    MENARCHE = list(
      description = "Post-menarche status in girls (1 = after menarche)",
      units = "(binary)",
      type = "binary",
      notes = "Tested on CL/F; no significant effect (Section 2.1). 72% of the girls had experienced menarche (Section 2)."
    ),
    CRCL = list(
      description = "Glomerular filtration rate estimated with the Schwartz equation",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Tested on CL/F (Section 4.2); not retained. Table 1 mean 116 +/- 26, range 34-201."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Tested on CL/F (Section 4.2); not retained. Table 1 mean 38 +/- 6 g/L."
    ),
    T_TRT = list(
      description = "Duration of hydroxychloroquine treatment",
      units = "years",
      type = "continuous",
      notes = "Tested in the logistic disease-activity model; not retained because it increased the BIC (Section 2.2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 55L,
    n_studies = 1L,
    n_observations = "168 whole-blood HCQ concentrations (15 BLQ and 6 outliers removed, leaving 147) and 623 SLEDAI scores",
    age_range = "5.5-18 years (mean 15 +/- 2)",
    weight_range = "18.8-120 kg (mean 51 +/- 18)",
    sex_female_pct = 94,
    race_ethnicity = "Not reported (French paediatric cohort)",
    disease_state = paste0(
      "Childhood-onset systemic lupus erythematosus (ACR criteria, diagnosed ",
      "before 16 years) on oral hydroxychloroquine; mean SLEDAI 4.4 +/- 3.9, ",
      "135 of 623 scores (21.7%) above 6. 136/168 samples on corticosteroids ",
      "and 104/168 on immunosuppressants."
    ),
    dose_range = "Mostly 400 mg once daily; 5.7 +/- 2.1 mg/kg/day (range 2-15.7) of hydroxychloroquine sulfate (Plaquenil)",
    regions = "France (two national reference centres for paediatric rare autoimmune diseases, October 2009 - November 2018)",
    assay = "Whole-blood U-HPLC with fluorometric detection",
    notes = paste0(
      "Retrospective therapeutic-drug-monitoring data; the time of the last ",
      "dose relative to sampling was not recorded. Monolix 2019R2. ",
      "Concentrations below the LOQ (suspected non-adherence) and values more ",
      "than 3-fold from the individual prediction were removed."
    )
  )

  ini({
    # Table 2 'Population parameter estimates', Monolix 2019R2. Eq. 1:
    # CL/F (L/h) = 19.6 x (WT/70)^0.75 x (PLAT/250,000)^-0.648.
    lcl <- log(19.6); label("Apparent whole-blood clearance CL/F for a 70 kg patient with 250 x 10^9/L platelets (L/h)") # Table 2 'Blood Clearance CL/FPOP' = 19.6 L/h (RSE 5.35%)
    e_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table 2 'Weight effect on CL/F' = 0.75 fixed
    e_plt_cl <- -0.648; label("Power exponent of platelet count on CL/F (unitless)") # Table 2 'Platelet effect on CL/F' = -0.648 (RSE 25%)

    # Eq. 2 and Table 2 footnote ##: logit(P(active disease)) = intercept +
    # bHCQ * log10(CHCQ, ng/mL), with CHCQ the individual predicted
    # concentration (Section 4.2).
    logit_ref <- 5.55; label("Logit of the probability of active disease (SLEDAI > 6) at a blood concentration of 1 ng/mL (unitless logit)") # Table 2 'intercept' = 5.55 (RSE 30%)
    e_log10cc_logit <- -2.41; label("Change in the logit of active disease per unit log10 of the blood concentration in ng/mL (unitless logit)") # Table 2 'bHCQ, slope for log10(HCQ concentration) effect' = -2.41 (RSE 24%)

    # Monolix reports omega as a standard deviation. omega_CL = 0.263 is
    # confirmed as an SD by the Figure 4 plateau (vignette); the intercept is
    # a logit-scale parameter, so its random effect is additive normal.
    etalcl ~ 0.069169 # Table 2 'omega CL' = 0.263 (SD; RSE 22%) -> 0.263^2
    etalogit_ref ~ 3.5344 # Table 2 'omega intercept' = 1.88 (SD; RSE 18%) -> 1.88^2

    propSd <- 0.385; label("Proportional residual error on the blood concentration (fraction)") # Table 2 'sigma, proportional' = 0.385 (RSE 8%)

    # The source likelihood for disease status is Bernoulli; this placeholder
    # residual only lets nlmixr2 accept the endpoint.
    addSd_prob_active_sle <- fixed(0.001); label("Placeholder additive residual SD on prob_active_sle; not from the source (unitless)")
  })

  model({
    # Eq. 1 / Table 2 footnote #: individual CL/F.
    cl <- exp(lcl + etalcl) * (WT / 70)^e_wt_cl * (PLT / 250)^e_plt_cl

    # Eq. 3: C x CL/F = Rate, Rate = daily dose / 24 h. mg/h divided by L/h
    # gives mg/L; x 1000 gives ng/mL, the unit of the logistic model.
    Cc <- 1000 * (DOSE_HYDROXYCHLOROQUINE_MGD / 24) / cl

    # Eq. 2: logit(P(SLEDAI > 6)) = 5.55 - 2.41 x log10(CHCQ). Cc here is the
    # individual prediction without residual error, as in Section 4.2.
    logit_active_sle <- logit_ref + etalogit_ref + e_log10cc_logit * log10(Cc)
    prob_active_sle <- expit(logit_active_sle)

    Cc ~ prop(propSd)
    prob_active_sle ~ add(addSd_prob_active_sle)
  })
}
