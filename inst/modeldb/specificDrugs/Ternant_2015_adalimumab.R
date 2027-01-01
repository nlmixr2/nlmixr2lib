Ternant_2015_adalimumab <- function() {
  description <- "One-compartment population PK model with first-order subcutaneous absorption and linear elimination for adalimumab in adults with Crohn's disease, with a categorical anti-adalimumab-antibody effect on apparent clearance (Ternant 2015)"
  reference <- "Ternant D, Karmiris K, Vermeire S, Desvignes C, Azzopardi N, Bejan-Angoulvant T, van Assche G, Paintaud G. Pharmacokinetics of adalimumab in Crohn's disease. Eur J Clin Pharmacol. 2015;71(9):1155-1157. doi:10.1007/s00228-015-1892-1"
  vignette <- "Ternant_2015_adalimumab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "adalimumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "adalimumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    ADA_POS = list(
      description = "Anti-adalimumab antibody (AAA) positivity",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (AAA-negative)",
      notes = "Categorical effect on CL/F: CL/F is 5.5-fold higher in AAA-positive patients (95% CI 2.3-13.5). AAA were measured by a double-antigen ELISA that could not detect antibodies in the presence of adalimumab concentrations above 2 mg/L; 9 of 65 patients were AAA-positive. The letter does not state whether AAA status was coded per patient or per sample; Figure 1 splits patients (not samples) by AAA status.",
      source_name = "AAA"
    )
  )

  population <- list(
    n_subjects = 65L,
    n_studies = 1L,
    n_observations = 341L,
    age_range = "17-61 years",
    age_median = "37 years",
    weight_range = "43-109 kg",
    weight_median = "68 kg",
    sex_female_pct = 75,
    race_ethnicity = "Not reported.",
    disease_state = "Crohn's disease",
    dose_range = "Subcutaneous induction 160/80 mg or 80/40 mg at weeks 0/2, then 40 mg every 2 weeks; dosing was increased to 40 mg every week in 30 of 65 patients.",
    regions = "Belgium (Inflammatory Bowel Disease unit, University Hospital of Leuven); assays performed at Tours University Hospital, France.",
    aaa_positive_n = 9L,
    follow_up = "Median 20 months",
    notes = "Post hoc analysis of a prospective observational cohort; patients with at least four adalimumab concentrations. Adalimumab measured by ELISA. Estimation in MONOLIX 4.3.2."
  )

  ini({
    lka <- log(0.15); label("First-order SC absorption rate constant ka (1/day)") # Ternant 2015 p.1 'ka = 0.15 day-1' (no RSE printed)
    lcl <- log(0.42); label("Apparent clearance CL/F in AAA-negative patients (L/day)") # Ternant 2015 p.1 'CL/F = 0.42 L/day (9 %)'
    lvc <- log(13.5); label("Apparent volume of distribution V/F (L)") # Ternant 2015 p.1 'V/F = 13.5 L (10 %)'

    cov_ada_cl <- log(5.5); label("Log of the CL/F ratio AAA-positive vs AAA-negative (unitless)") # Ternant 2015 p.2 'Apparent clearance was 5.5 times higher in presence of AAA (95 % confidence interval = [2.3-13.5])'

    # Monolix reports omega as the SD of the normally distributed eta; the
    # variance passed to nlmixr2 is its square. IIV on ka was fixed to 0
    # (shrinkage 94%) and is not encoded.
    etalcl ~ 0.4225 # Ternant 2015 p.2 'omegaCL/V = 65 % (10 %)' (typo for CL/F); 0.65^2
    etalvc ~ 0.2304 # Ternant 2015 p.2 'omegaV/F = 48 % (19 %)'; 0.48^2

    addSd <- 1.8; label("Additive residual error (mg/L)") # Ternant 2015 p.2 'sigma_add = 1.8 mg/L (8 %)'
    propSd <- 0.15; label("Proportional residual error (fraction)") # Ternant 2015 p.2 'sigma_prop = 0.15 (16 %)'
  })

  model({
    ka <- exp(lka)
    # Monolix categorical covariate on a log-normal parameter: the AAA effect
    # enters the log of CL/F, so CL/F(AAA+) = 5.5 * CL/F(AAA-).
    cl <- exp(lcl + etalcl + cov_ada_cl * ADA_POS)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, V/F in L -> mg/L
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
