Storset_2014_tacrolimus_hematocrit <- function() {
  description <- "Two-compartment population pharmacokinetic model for oral tacrolimus in adult kidney-transplant recipients (Storset 2014, Eur J Clin Pharmacol), with first-order absorption and a lag time. Predictions are made for a concentration standardised to a hematocrit of 45% and converted to the measured whole-blood concentration by multiplying by HCT/45. Clearances and volumes scale allometrically on fat-free mass (exponents 3/4 and 1). Relative oral bioavailability depends on CYP3A5 expresser status, a sex-specific sigmoid function of age, and two sigmoid functions of time after transplantation. Between-occasion variability is on bioavailability and the absorption rate constant."
  reference <- "Storset E, Holford N, Midtvedt K, Bremer S, Bergan S, Asberg A. Importance of hematocrit for a tacrolimus target concentration strategy. Eur J Clin Pharmacol. 2014;70(1):65-77. doi:10.1007/s00228-013-1584-7"
  vignette <- "Storset_2014_tacrolimus_hematocrit"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "tacrolimus", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    FFM = list(
      description = "Predicted fat-free mass (Janmahasatian 2005, from total body weight, height and sex)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling on CL/F and Q/F (exponent 3/4) and on V1/F and V2/F (exponent 1), referenced to 60 kg (Storset 2014 Methods 'Covariate model'; Table 3 footnote). Cohort mean 59 kg, 95% observation interval 40-82 kg (Table 2).",
      source_name = "FFM"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. Enters only the observation: the whole-blood concentration is the hematocrit-standardised concentration times HCT/45 (Storset 2014 Eq. 5 with R removed, Results 'Covariate model'). Cohort mean 36%, 95% observation interval 29-43% (Table 2); population course 29.7% on day 1 rising to 37.4% (half-way on day 19).",
      source_name = "Hct"
    ),
    CYP3A5_EXPR = list(
      description = "CYP3A5 expresser (at least one CYP3A5*1 allele, rs776746)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP3A5*3/*3 non-expresser)",
      notes = "Multiplies bioavailability by 0.51 in expressers (Storset 2014 Table 3). The CYP3A5 effect on CL was removed in model reduction. Cohort 0/10/59 for *1/*1, *1/*3, *3/*3 (Table 2).",
      source_name = "CYP3A5 genotype"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Selects the low-age asymptote of the age effect on bioavailability (Fmin_age 0.44 female, 0.68 male; Storset 2014 Eq. 7, Table 3). Cohort 19 of 69 female (Table 2).",
      source_name = "Sex"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Sigmoid effect on bioavailability, Storset 2014 Eq. 7; F_age tends to 1 at high age (the male > 60 years reference of Figure 3a). Cohort mean 43 years, 95% observation interval 22-73 years (Table 2).",
      source_name = "Age"
    ),
    POD = list(
      description = "Days since kidney transplantation (0 on the day of transplant)",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. Storset 2014 counts the day of transplant as day 1, so the model computes the paper's TXT as POD + 1 before applying the two sigmoids of Eq. 8. Bioavailability is 1 (the reference Fn) near TXT = 5.",
      source_name = "TXT"
    ),
    STUDY_AMUNDSEN2009 = list(
      description = "Record from sub-study 2 (Amundsen 2009, rimonabant interaction study; LC-MS/MS assay)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sub-studies 1, 3 and 4)",
      notes = "Selects the study-2 absorption rate constant and lag time and scales the proportional residual SD by 0.57 (Storset 2014 Table 3). Set to 0 when simulating a new population.",
      source_name = "Study 2"
    ),
    STUDY_MIDTVEDT2011 = list(
      description = "Record from sub-study 3 (Midtvedt 2011, conversion to once-daily tacrolimus)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sub-studies 1, 2 and 4)",
      notes = "Scales the proportional residual SD by 0.73 (Storset 2014 Table 3). Residual error only; set to 0 when simulating a new population.",
      source_name = "Study 3"
    ),
    OCC = list(
      description = "Occasion index for between-occasion variability on bioavailability and ka",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- nesting level of the between-occasion random effects",
      notes = "Storset 2014: one hospital visit is one occasion in the intensive group; in the TDM group a new occasion starts at each dose change. Consumed by the ini() nesting syntax '| OCC'.",
      source_name = "OCC"
    )
  )

  population <- list(
    n_subjects = 69L,
    n_studies = 4L,
    age_range = "22-73 years (95% observation interval)",
    age_median = "43 years (mean)",
    weight_range = "51-131 kg total body weight; 40-82 kg predicted fat-free mass (95% observation intervals)",
    weight_median = "81 kg total body weight; 59 kg fat-free mass (means)",
    sex_female_pct = 27.5,
    race_ethnicity = "Not reported (single Norwegian centre)",
    disease_state = "Adult kidney-transplant recipients on oral tacrolimus (Prograf) with mycophenolate mofetil, basiliximab induction and tapering prednisolone",
    dose_range = "Initial 0.04 mg/kg twice daily (0.05 mg/kg for high-risk patients), adjusted to whole-blood troughs of 3-7 ug/L (standard risk) or 8-12 ug/L (high risk)",
    regions = "Norway (Oslo University Hospital, Rikshospitalet)",
    cyp3a5_distribution = "*1/*1 0, *1/*3 10, *3/*3 59 (Table 2)",
    hematocrit_distribution = "Mean 36%, 95% observation interval 29-43%; 31% on day 1 and 38% on day 70 post-transplant (Table 2)",
    sampling_design = "1546 whole-blood concentrations: 514 from 44 twelve-hour profiles in 29 stable patients (sub-studies 1-3, 26 days to 18 years post-transplant) and 1032 routine troughs from 44 patients over the first 70 days (sub-study 4)",
    notes = "Concentrations by CMIA (80%), MEIA (9%) and LC-MS/MS (11%); LC-MS/MS values converted to CMIA equivalents with CM = (LC - 0.19)/0.80 (Eq. 1), so model concentrations are on the CMIA scale. Demographics from Storset 2014 Table 2."
  )

  ini({
    # Structural parameters: Storset 2014 Table 3 'Original data estimate'
    # column, standardised to FFM 60 kg, hematocrit 45%, CYP3A5 non-expresser,
    # at the bioavailability nadir (Fn, day 5 post-transplant).
    lka <- log(1.14); label("Absorption rate constant, sub-studies 1, 3 and 4 (1/h)") # Table 3 ka = 1.14 1/h (bootstrap 1.18)
    lka_amundsen2009 <- log(0.37); label("Absorption rate constant, sub-study 2 (1/h)") # Table 3 'ka, study 2' = 0.37 1/h (bootstrap 0.38)
    ltlag <- log(0.21); label("Absorption lag time, sub-studies 1, 3 and 4 (h)") # Table 3 Lag time = 0.21 h (bootstrap 0.22)
    ltlag_amundsen2009 <- log(0.82); label("Absorption lag time, sub-study 2 (h)") # Table 3 'Lag time study 2' = 0.82 h (bootstrap 0.81)
    lcl <- log(20.5); label("Apparent clearance CL/Fn at FFM 60 kg (L/h)") # Table 3 CL/Fn = 20.5 L/h (bootstrap 20.5)
    lvc <- log(105); label("Apparent central volume V1/Fn at FFM 60 kg (L)") # Table 3 V1/Fn = 105 L (bootstrap 107)
    lq <- log(35.8); label("Apparent intercompartmental clearance Q/Fn at FFM 60 kg (L/h)") # Table 3 Q/Fn = 35.8 L/h (bootstrap 37.3)
    lvp <- log(450); label("Apparent peripheral volume V2/Fn at FFM 60 kg (L)") # Table 3 V2/Fn = 450 L (bootstrap 424)

    # Theory-based allometric exponents on fat-free mass (Methods 'Covariate model').
    cov_ffm_cl <- fixed(0.75); label("Allometric exponent of FFM/60 on CL/F and Q/F (unitless)") # Methods: theory-based 3/4 for clearances
    cov_ffm_vc <- fixed(1); label("Allometric exponent of FFM/60 on V1/F and V2/F (unitless)") # Methods: theory-based 1 for volumes

    # Population bioavailability is defined as 1 (Methods 'Structural model');
    # subgroup and occasion values are relative to it.
    lfdepot <- fixed(log(1)); label("Population relative bioavailability at the day-5 nadir (fraction)") # Methods: 'The population value of bioavailability (F) was defined as 1'

    # Bioavailability covariates (Table 3 'Covariates on F'; Eqs. 7 and 8).
    cov_cyp3a5_expr_fdepot <- 0.51; label("Bioavailability factor for CYP3A5 expressers (unitless)") # Table 3 'CYP3A5 *1/*3' factor = 0.51 (bootstrap 0.51)
    fdepot_agemin_female <- 0.44; label("Low-age asymptote of relative bioavailability, females (fraction)") # Table 3 'Fmin age, females' = 0.44 (bootstrap 0.43)
    fdepot_agemin_male <- 0.68; label("Low-age asymptote of relative bioavailability, males (fraction)") # Table 3 'Fmin age, males' = 0.68 (bootstrap 0.66)
    age50_fdepot <- 44; label("Age at half of the age effect on bioavailability (year)") # Table 3 Fage50 = 44 years (bootstrap 47)
    hill_age_fdepot <- 12.2; label("Hill coefficient of the age effect on bioavailability (unitless)") # Table 3 HillFage = 12.2 (bootstrap 14.0)
    fdepot_time_max_early <- 1.87; label("Bioavailability immediately after transplantation relative to Fn (fraction)") # Table 3 Fmax early = 1.87 (bootstrap 2.04)
    fdepot_t50_early <- 2.6; label("Day of half of the early post-transplant bioavailability change (day)") # Table 3 Fearly50 = 2.6 days (bootstrap 2.5)
    fdepot_time_hill_early <- 10.0; label("Hill coefficient of the early post-transplant bioavailability change (unitless)") # Table 3 HillFearly = 10.0, at its upper bound (footnote c); bootstrap 9.4
    fdepot_time_max_late <- 0.27; label("Late fractional increase in bioavailability relative to Fn (fraction)") # Table 3 Fmax late = 0.27 (bootstrap 0.28)
    fdepot_t50_late <- 30; label("Day of half of the late post-transplant bioavailability change (day)") # Table 3 Flate50 = 30 days (bootstrap 31)
    fdepot_time_hill_late <- 2.3; label("Hill coefficient of the late post-transplant bioavailability change (unitless)") # Table 3 HillFlate = 2.3 (bootstrap 2.5)

    # Between-subject variability, omega^2 = log(1 + CV^2) from the Table 3 CV%.
    # Only the CL/F ~ Q/F correlation was retained (Results 'Model reduction').
    # cov = 0.75 * sqrt(log(1 + 0.33^2) * log(1 + 0.91^2)) = 0.18729
    etalcl + etalq ~ c(0.10337, 0.18729, 0.60329) # Table 3 BSV CL/Fn 33%, Q/Fn 91%, correlation 0.75
    etalvc ~ 0.019411 # Table 3 BSV V1/Fn 14%: log(1 + 0.14^2)
    etalvp ~ 0.23934 # Table 3 BSV V2/Fn 52%: log(1 + 0.52^2)
    # Table 3 lists this 117% under 'Hill Flate'; Eq. 8 and the Results text put it on Fmax late.
    etafdepot_time_max_late ~ 0.86241 # Table 3 BSV 117%: log(1 + 1.17^2)

    # Between-occasion variability (Table 3 BOV).
    etalfdepot ~ 0.025278 | OCC # Table 3 BOV Fn 16%: log(1 + 0.16^2)
    etalka ~ 0.33425 | OCC # Table 3 BOV ka 63%: log(1 + 0.63^2)

    # Residual error: proportional, scaled per sub-study (Eq. 3; Table 3).
    propSd <- 0.167; label("Proportional residual SD, sub-studies 1 and 4 (fraction)") # Table 3 proportional error 16.7%
    cov_amundsen2009_propsd <- 0.57; label("Factor on the proportional residual SD, sub-study 2 (unitless)") # Table 3 'Study 2' factor = 0.57 (bootstrap 0.56)
    cov_midtvedt2011_propsd <- 0.73; label("Factor on the proportional residual SD, sub-study 3 (unitless)") # Table 3 'Study 3' factor = 0.73 (bootstrap 0.72)
  })

  model({
    # Time after transplant in the paper's convention (transplant day = day 1).
    txt <- POD + 1

    # Absorption: sub-study 2 has its own ka and lag time.
    ka <- exp(lka * (1 - STUDY_AMUNDSEN2009) + lka_amundsen2009 * STUDY_AMUNDSEN2009 + etalka)
    tlag <- exp(ltlag * (1 - STUDY_AMUNDSEN2009) + ltlag_amundsen2009 * STUDY_AMUNDSEN2009)

    # Disposition, allometric on fat-free mass (reference 60 kg).
    cl <- exp(lcl + etalcl) * (FFM / 60)^cov_ffm_cl
    vc <- exp(lvc + etalvc) * (FFM / 60)^cov_ffm_vc
    q <- exp(lq + etalq) * (FFM / 60)^cov_ffm_cl
    vp <- exp(lvp + etalvp) * (FFM / 60)^cov_ffm_vc

    # Relative bioavailability (population value 1 at the day-5 nadir).
    # Eq. 7: sex-specific sigmoid in age, tending to 1 at high age.
    fmin_age <- fdepot_agemin_female * SEXF + fdepot_agemin_male * (1 - SEXF)
    f_age <- fmin_age + (1 - fmin_age) / (1 + (AGE / age50_fdepot)^(-hill_age_fdepot))
    # Eq. 8: early decline from Fmax_early to 1, then a late rise to 1 + Fmax_late.
    f_early <- fdepot_time_max_early + (1 - fdepot_time_max_early) / (1 + (txt / fdepot_t50_early)^(-fdepot_time_hill_early))
    fdepot_time_max_late_i <- fdepot_time_max_late * exp(etafdepot_time_max_late)
    f_late <- 1 + fdepot_time_max_late_i / (1 + (txt / fdepot_t50_late)^(-fdepot_time_hill_late))
    f_cyp <- cov_cyp3a5_expr_fdepot^CYP3A5_EXPR
    fdepot <- f_early * f_late * f_age * f_cyp * exp(lfdepot + etalfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag

    # Hematocrit-standardised concentration (ug/L; dose mg, volume L), then
    # the whole-blood concentration at the actual hematocrit (Eq. 5, R = 1).
    Cstd <- 1000 * central / vc
    Cc <- Cstd * HCT / 45

    propSd_study <- propSd * cov_amundsen2009_propsd^STUDY_AMUNDSEN2009 * cov_midtvedt2011_propsd^STUDY_MIDTVEDT2011
    Cc ~ prop(propSd_study)
  })
}
