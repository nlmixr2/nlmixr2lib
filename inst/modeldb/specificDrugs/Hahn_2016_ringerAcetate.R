Hahn_2016_ringerAcetate <- function() {
  description <- "Two-volume population volume-kinetic model for intravenously infused Ringer's acetate in healthy adult volunteers (Hahn 2016): infused fluid expands a central space (plasma, read from haemoglobin dilution) and distributes to a peripheral space, with first-order irreversible elimination to urine and a second first-order non-urinary loss, sex effects on the central volume, redistribution and urinary elimination rate constants, and an infusion-rate-per-kg effect on the central volume"
  reference <- "Hahn RG. The elimination half-life of crystalloid fluid is shorter in female than in male volunteers: a retrospective population kinetic analysis. Biol Sex Differ. 2016;7:54. doi:10.1186/s13293-016-0105-7"
  vignette <- "Hahn_2016_ringerAcetate"
  units <- list(time = "min", dosing = "mL", concentration = "fraction")

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "Female (SEXF = 1) is the reference subject of the typical values; the paper's male-indicator effects are applied as exp(cov_sexf_<param> * (1 - SEXF))",
      notes = "Source dataset column 'Gender' coded female = 1, male = 2; the paper's covariate equations use female = 0, male = 1 (Results, covariate equations). The published coefficients are kept verbatim and applied to the male indicator (1 - SEXF), as in Bajaj_2017_nivolumab and Wada_2023_sparsentan, so the typical values tvVc, tvk21 and tvk10 remain those of a woman. Additional file 2 labels the three gender rows 'Female gender'; that label contradicts the main-text equations, Figure 2 (men have the larger Vc and k21 and the smaller k10) and the reported half-lives (ln 2 / tvk10 = 24.6 min matches the 24 min given for women), so the main-text orientation is used.",
      source_name = "Gender"
    ),
    DOSE_RINGERACETATE_MLKGMIN = list(
      description = "Infusion rate of Ringer's acetate per kilogram of body weight for the infusion experiment",
      units = "mL/kg/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-infusion (per-experiment) design covariate: the infusion rate in mL/min divided by body weight. Enters the central volume as a power term normalised to the cohort mean 0.82 mL/min/kg: Vc = tvVc * (DOSE_RINGERACETATE_MLKGMIN / 0.82)^0.385. Studied range 0.31-1.66 mL/kg/min (Table 1). Set it to the rate of the infusion being simulated; a subject receiving several infusions on separate days takes a separate value per infusion.",
      source_name = "Dose (ml/kg/min)"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "Ringer's acetate (infused fluid volume)",
      units = "mL",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "Ringer's acetate (infused fluid volume)",
      units = "mL",
      specimen = "tissue",
      verified = TRUE
    ),
    urine = list(
      analyte = "Ringer's acetate (infused fluid volume)",
      units = "mL",
      specimen = "urine",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 70L,
    n_studies = 7L,
    n_infusions = 111L,
    n_observations = 2592L,
    age_range = "18-46 years (study means 22-32 years)",
    weight_range = "52-101 kg (study means 61-84 kg)",
    sex_female_pct = 25.7,
    disease_state = "healthy volunteers with normal serum creatinine",
    dose_range = "Ringer's acetate 5-25 mL/kg intravenously over 15-80 min (0.31-1.66 mL/kg/min); 41 infusions in 18 women and 70 in 52 men (Table 1 and Additional file 1; the abstract's 44 / 67 split does not match either)",
    weight_mean = "63 kg (women), 82 kg (men)",
    regions = "Sweden (Karolinska University Hospital Huddinge, Soder Hospital Stockholm, University Hospital Linkoping)",
    notes = "Seven single-sex series (Table 1): studies 2 and 6 enrolled women (10 and 8 volunteers), studies 1, 3, 4, 5 and 7 men (52 volunteers). Studies 4 and 5 gave each man two infusions and study 6 gave six women three to six infusions each. Venous haemoglobin every 5 min during infusion and for at least 30 min afterwards, then every 10-15 min, for 90-310 min; urine collected over the study."
  )

  ini({
    # Typical values for a woman infused at the cohort-mean rate 0.82 mL/kg/min.
    # Values are the Phoenix NLME final-model output printed in Additional file 2
    # (image of the parameter table), which carries the precision Table 2 rounds.
    lvc <- log(2521.64); label("Central (plasma) fluid space at baseline, tvVc (mL)") # Additional file 2 Phoenix output row 'tvV' = 2521.64; Table 2 tvVc 2521 mL
    lk12 <- log(0.0839873); label("Distribution rate constant central to peripheral, tvk12 (1/min)") # Additional file 2 row 'tvK12' = 0.0839873; Table 2 tvk12 84.0 x 10^-3 1/min
    lk21 <- log(0.0548265); label("Redistribution rate constant peripheral to central, tvk21 (1/min)") # Additional file 2 row 'tvK21' = 0.0548265; Table 2 tvk21 54.8 x 10^-3 1/min
    lkel_renal <- log(0.0282096); label("Irreversible (urinary) elimination rate constant, tvk10 (1/min)") # Additional file 2 row 'tvKe' = 0.0282096; Table 2 tvk10 28.2 x 10^-3 1/min
    lkel_nonren <- log(0.00897557); label("Non-urinary (reversible) elimination rate constant, tvkb (1/min)") # Additional file 2 row 'tvkb' = 0.00897557; Table 2 tvkb 9.0 x 10^-3 1/min

    # Covariate effects (exponential, male indicator; female reference)
    cov_dose_vc <- 0.385322; label("Power exponent of infusion rate per kg (normalised to 0.82 mL/kg/min) on Vc (unitless)") # Additional file 2 row 'dVdDosemlkgmi' = 0.385322; Table 2 'tvVc Dose/min/kg' 0.39
    cov_sexf_vc <- 0.506813; label("Log-scale effect of male sex on Vc, applied to (1 - SEXF) (unitless)") # Additional file 2 row 'dVdGender1' = 0.506813; Table 2 'tvVc Male gender' 0.51
    cov_sexf_k21 <- 0.50077; label("Log-scale effect of male sex on k21, applied to (1 - SEXF) (unitless)") # Additional file 2 row 'dK21dGender1' = 0.50077; Table 2 'tvk21 Male gender' 0.50
    cov_sexf_kel_renal <- -0.449572; label("Log-scale effect of male sex on k10, applied to (1 - SEXF) (unitless)") # Additional file 2 row 'dKedGender1' = -0.449572; Table 2 'tvk10 Male gender' -0.44

    # Residual error (additive, one per dependent variable)
    addSd <- 0.0229295; label("Additive residual error SD of the plasma dilution Cc (fraction)") # Additional file 2 row 'stdev0' = 0.0229295; Methods 'additive error model'
    addSd_urine <- 235.59; label("Additive residual error SD of the cumulative urine volume (mL)") # Additional file 2 row 'stdev1' = 235.59
  })

  model({
    # Male indicator: the paper's covariate equations use female = 0, male = 1.
    male <- 1 - SEXF

    # Individual parameters (Results, covariate equations; mean rate 0.82 mL/min/kg)
    vc <- exp(lvc + cov_sexf_vc * male) * (DOSE_RINGERACETATE_MLKGMIN / 0.82)^cov_dose_vc
    k12 <- exp(lk12)
    k21 <- exp(lk21 + cov_sexf_k21 * male)
    kel_renal <- exp(lkel_renal + cov_sexf_kel_renal * male)
    kel_nonren <- exp(lkel_nonren)

    # States are volume EXPANSIONS above baseline (vc - Vc and vt - Vt, mL);
    # the infusion (mL) is dosed into central. Urine collects the k10 flow only;
    # the kb flow leaves the system and is not recovered as urine.
    d/dt(central) <- -(kel_renal + kel_nonren + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(urine) <- kel_renal * central

    # Cc is the fractional plasma dilution (vc - Vc) / Vc read from haemoglobin,
    # not a drug concentration: mL of infused fluid per mL of baseline central volume.
    Cc <- central / vc
    Cc ~ add(addSd)
    urine ~ add(addSd_urine)
  })
}
