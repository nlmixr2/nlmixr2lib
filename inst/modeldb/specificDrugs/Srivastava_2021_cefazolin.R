Srivastava_2021_cefazolin <- function() {
  description <- paste(
    "Two-compartment population PK model with zero-order (30-min) intravenous",
    "infusion and linear elimination for cefazolin in children (Srivastava",
    "2021). This is the PK prior the authors entered into ADAPT 5 for Monte",
    "Carlo dose finding in three age groups (under 3 years, 3-5 years and",
    "12-15 years): clearance, intercompartmental clearance and both volumes are",
    "per kilogram of body weight, with an age-group-specific typical value and",
    "log-normal between-subject variability. Parameters are undefined for ages",
    "6 to under 12 years and 16 years or older, which the paper did not",
    "simulate; the model returns NaN there. Predicts total serum cefazolin; the",
    "concentration-dependent protein binding and lung penetration the authors",
    "applied afterwards are not encoded. Companion models",
    "Srivastava_2021_cefazolin_hfs, Srivastava_2021_cefazolin_static and",
    "Srivastava_2021_cefazolin_avibactam_static carry the in-vitro",
    "exposure-response fits."
  )
  reference <- paste(
    "Srivastava S, Gumbo T, Thomas T. Repurposing cefazolin-avibactam for",
    "the treatment of drug",
    "resistant Mycobacterium tuberculosis. Front Pharmacol. 2021;12:776969.",
    "doi:10.3389/fphar.2021.776969. PK parameters from Table 1."
  )
  vignette <- "Srivastava_2021_cefazolin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "cefazolin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "cefazolin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Srivastava 2021 Table 1 gives CL, Q, Vc and Vp per kilogram (L/hr/kg, L/kg); each is multiplied by WT, with no reference weight. Doses are per kilogram (100 or 200 mg/kg), so the dose record must carry amt = mg/kg * WT.",
      source_name = "weight (Table 1 units 'L/hr/kg', 'L/kg')"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      default_value = 1,
      notes = "Selects the Table 1 age group: AGE < 3 = 'Children <3 years (disseminated TB)' (the reference group), 3 <= AGE < 6 = 'Children >3-5 years', 12 <= AGE < 16 = 'Children teenagers' (12-15 years in Figure 5E). Ages 6 to < 12 and >= 16 were not simulated and give NaN.",
      source_name = "age group (Table 1 row groups)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30000L,
    n_studies = NA_integer_,
    age_range = "under 3 years, 3-5 years and 12-15 years (three separate virtual cohorts)",
    disease_state = "Virtual children with tuberculosis: disseminated or predominantly intracellular pulmonary TB under 3 years; adult-like pulmonary and cavitary TB in preschoolers and teenagers",
    dose_range = "Cefazolin 100 or 200 mg/kg as a 30-min intravenous infusion once or twice daily for 7 days",
    notes = paste(
      "Not a fitted cohort. Srivastava 2021 assembled these parameters as the",
      "domain of input of subroutine PRIOR of ADAPT 5 for Monte Carlo",
      "experiments in 10,000 virtual children per age group, from two",
      "published paediatric cefazolin population PK analyses (De Cock 2017,",
      "doi:10.1093/jac/dkw496; Salvador 2021, doi:10.1016/j.cmi.2020.04.022).",
      "Table 1 leaves several input medians blank (all four for 3-5 years,",
      "Vc and Vp for teenagers); those come from the 'Observed in 10,000",
      "subject simulations' columns, which reproduce every printed input",
      "median exactly. The paper states that the prior's covariance was",
      "entered but does not print it, so the variabilities are independent.",
      "No weight distribution is reported for any age group."
    )
  )

  ini({
    # Srivastava 2021 Table 1, 'Children <3 years (disseminated TB)', column
    # 'In domain of input, Median parameter estimate' (reference age group).
    lcl <- log(0.25)
    label("Clearance per kg, children under 3 years (L/h/kg)") # Table 1, <3 years, 'Clearance L/hr/kg' input median 0.25
    lq <- log(0.87)
    label("Intercompartmental clearance per kg, children under 3 years (L/h/kg)") # Table 1, <3 years, 'Intercompartmental clearance L/hr/kg' input median 0.87
    lvc <- log(0.31)
    label("Central volume per kg, children under 3 years (L/kg)") # Table 1, <3 years, 'Central volume L/kg' input median 0.31
    lvp <- log(0.38)
    label("Peripheral volume per kg, children under 3 years (L/kg)") # Table 1, <3 years, 'Peripheral Volume L/kg' input median 0.38

    # Age-group typical values as log ratios to the under-3 group. Table 1
    # leaves the 3-5-year input medians blank; the numerators are the
    # 'Observed in 10,000 subject simulations' medians.
    cov_age_3to5y_cl <- log(0.23 / 0.25)
    label("Log ratio of 3-5-year to under-3-year clearance per kg (unitless)") # Table 1, >3-5 years, CL observed median 0.23 (input blank) / 0.25
    cov_age_3to5y_q <- log(0.81 / 0.87)
    label("Log ratio of 3-5-year to under-3-year intercompartmental clearance per kg (unitless)") # Table 1, >3-5 years, Q observed median 0.81 (input blank) / 0.87
    cov_age_3to5y_vc <- log(0.29 / 0.31)
    label("Log ratio of 3-5-year to under-3-year central volume per kg (unitless)") # Table 1, >3-5 years, Vc observed median 0.29 (input blank) / 0.31
    cov_age_3to5y_vp <- log(0.35 / 0.38)
    label("Log ratio of 3-5-year to under-3-year peripheral volume per kg (unitless)") # Table 1, >3-5 years, Vp observed median 0.35 (input blank) / 0.38
    cov_age_12to15y_cl <- log(0.14 / 0.25)
    label("Log ratio of teenage to under-3-year clearance per kg (unitless)") # Table 1, teenagers, CL input median 0.14 / 0.25
    cov_age_12to15y_q <- log(0.47 / 0.87)
    label("Log ratio of teenage to under-3-year intercompartmental clearance per kg (unitless)") # Table 1, teenagers, Q input median 0.47 / 0.87
    cov_age_12to15y_vc <- log(0.17 / 0.31)
    label("Log ratio of teenage to under-3-year central volume per kg (unitless)") # Table 1, teenagers, Vc observed median 0.17 (input blank) / 0.31
    cov_age_12to15y_vp <- log(0.21 / 0.38)
    label("Log ratio of teenage to under-3-year peripheral volume per kg (unitless)") # Table 1, teenagers, Vp observed median 0.21 (input blank) / 0.38

    # Between-subject variability: Table 1 input %CV read as the CV of a
    # log-normal distribution, omega^2 = log(1 + CV^2). The CVs are the same
    # in every age group except Q, printed 36.6% for 3-5 years and teenagers;
    # the simulated Q CVs are 33.56% and 33.13% there (33.09% under 3 years),
    # so the 33.5% value is used for all groups (see the vignette).
    etalcl ~ 0.10636 # Table 1, CL input %CV 33.50 (all groups): log(1 + 0.335^2) = 0.10636
    etalq ~ 0.10636 # Table 1, Q input %CV 33.50 (<3 years); simulated 33.09/33.56/33.13 in the three groups: log(1 + 0.335^2) = 0.10636
    etalvc ~ 0.09633 # Table 1, Vc input %CV 31.80 (all groups): log(1 + 0.318^2) = 0.09633
    etalvp ~ 0.20890 # Table 1, Vp input %CV 48.20 (all groups): log(1 + 0.482^2) = 0.20890

    # The Monte Carlo experiments simulate true concentrations; no residual
    # error was reported, so it is held at zero.
    propSd <- fixed(0)
    label("Proportional residual SD; 0; not reported (fraction)") # Srivastava 2021 reports no residual error for the Monte Carlo PK prior
  })

  model({
    # Table 1 age groups. The gap (6 to < 12 years) and ages >= 16 belong to
    # no group; age_ok is then 0/0 = NaN, so every parameter is NaN there.
    is_3to5y <- (AGE >= 3) * (AGE < 6)
    is_12to15y <- (AGE >= 12) * (AGE < 16)
    in_group <- (AGE < 3) + is_3to5y + is_12to15y
    age_ok <- in_group / in_group

    cl <- exp(lcl + cov_age_3to5y_cl * is_3to5y + cov_age_12to15y_cl * is_12to15y + etalcl) * WT * age_ok
    q <- exp(lq + cov_age_3to5y_q * is_3to5y + cov_age_12to15y_q * is_12to15y + etalq) * WT * age_ok
    vc <- exp(lvc + cov_age_3to5y_vc * is_3to5y + cov_age_12to15y_vc * is_12to15y + etalvc) * WT * age_ok
    vp <- exp(lvp + cov_age_3to5y_vp * is_3to5y + cov_age_12to15y_vp * is_12to15y + etalvp) * WT * age_ok

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = mg/L, total (bound + unbound) serum cefazolin.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
