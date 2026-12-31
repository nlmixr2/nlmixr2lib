FDA_2009_zidovudine_reviewer <- function() {
  description <- paste(
    "FDA reviewer postnatal-age maturation model for oral zidovudine",
    "apparent clearance in infants under one year of age, from the FDA",
    "Office of Clinical Pharmacology pediatric review of NDA 19-910 SE5-035",
    "(Retrovir syrup, 2009). The reviewer refitted the sponsor's hyperbolic",
    "Emax function, CL/F per kg = E0 + Emax * age / (EC50 + age), by",
    "nonlinear least squares in R to the sponsor's 82 infant data points",
    "augmented with 119 post hoc CL/F estimates from PACTG152 subjects",
    "younger than one year, and simulated with an assumed 30% between-subject",
    "variability in clearance to predict CL/F and daily AUC at 4, 5 and 6",
    "weeks of age. There are no compartments and no dosing: the rxode2 time",
    "axis IS postnatal age in days, and the model predicts individual",
    "weight-normalised CL/F (mL/min/kg). The sponsor's own fit is packaged",
    "as FDA_2009_zidovudine_sponsor."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology",
    "(Krudys KM, Lu SK, Jadhav PR, Reynolds KS). Office of Clinical",
    "Pharmacology Review: NDA 19-910 SE5-035 (Retrovir / zidovudine syrup,",
    "50 mg/5 mL; GlaxoSmithKline), submission date 2009-05-07, signed",
    "2009-10-15. Pediatric Clinical Pharmacology Review posted under",
    "Drugs@FDA NDA019910 (original approval 1989-09-28). Section 4.3",
    "'Reviewer's Analysis', Table 7 (p. 9) and Table 3 (p. 6). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/019910%20zidovudine%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2009_zidovudine"
  units <- list(
    time = "day (postnatal age, PNA)",
    dosing = "n/a (no dosing; clearance-maturation regression)",
    concentration = "mL/min/kg (body-weight-normalised apparent oral clearance, CL/F)"
  )

  # No covariateData: postnatal age is the model's time axis rather than a
  # covariate column, following Kata_2025_ganciclovir_maturation.R. Body
  # weight enters only through the per-kg normalisation of the endpoint.

  population <- list(
    species = "human",
    n_subjects = 201L,
    n_studies = 5L,
    age_range = "1 day to <1 year",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = paste(
      "Full-term infants born to HIV-1-infected mothers receiving zidovudine",
      "prophylaxis (sponsor's four studies, 1 day to 3 months), plus",
      "symptomatic HIV-1-infected infants aged 3 months to <1 year from",
      "PACTG152."
    ),
    dose_range = paste(
      "Sponsor studies: oral 2 mg/kg q6h to 4 mg/kg q12h. PACTG152: oral",
      "180 mg/m^2 q6h alone or 120 mg/m^2 q6h with didanosine."
    ),
    regions = "not reported",
    notes = paste(
      "Section 4.3.1.3: 'Data from 119 subjects less than one year of age",
      "from PACTG152 were combined with the 82 data points from the sponsor's",
      "database.' PACTG152 CL/F values are post hoc estimates from a",
      "population PK analysis of sparse data (Table 6). Fitted by nonlinear",
      "least squares in R (Section 4.3.1.2; reviewer script make.clvsage.R)."
    )
  )

  ini({
    # Review Table 7 (p. 9): 'Comparison of sponsor's and reviewer's Emax
    # model parameters', Reviewer's model columns. Same parameterisation as
    # the sponsor's model (Section 4.3.1.3: 'The same Emax model used by the
    # sponsor was applied to the augmented database'); age in weeks
    # (Figure 2 axis 'Age (weeks)').
    lcl_pna0 <- log(5.00)
    label("Weight-normalised CL/F at birth, E0 (mL/min/kg)") # Table 7, Reviewer's model: 'E0' = 5.00 (SE 2.25, %CV 45.0%)
    lcl_matspan <- log(48.3)
    label("Weight-normalised CL/F gained between birth and full maturation, Emax (mL/min/kg)") # Table 7, Reviewer's model: 'Emax' = 48.3 (SE 2.06, %CV 4.27%)
    lpna50 <- log(3.94 * 7)
    label("Postnatal age at half of the CL/F maturation span, EC50 (day)") # Table 7, Reviewer's model: 'EC50' = 3.94 weeks (SE 1.05, %CV 26.7%); x 7 days/week

    # Section 4.3.1.3: 'Between-subject variability in clearance was assumed
    # to be 30%, as estimated from a previous population pharmacokinetic
    # analysis' (Jadhav review, NDA 19-910 SE2-033). Assumed, not estimated
    # here, so fixed. Log-normal variance log(1 + 0.30^2) = 0.08618.
    etalcl ~ fixed(0.08618)

    # Nonlinear least-squares fit; no residual variance reported; fixed at zero.
    propSd <- fixed(0)
    label("Proportional residual SD on weight-normalised CL/F; not reported (fraction)") # not reported in the review; see vignette Assumptions and deviations
  })

  model({
    # The rxode2 time variable IS postnatal age in days.
    pna_d <- time

    cl_pna0 <- exp(lcl_pna0)
    cl_matspan <- exp(lcl_matspan)
    pna50 <- exp(lpna50)

    # Hyperbolic Emax on age (Section 4.2 / 4.3.1.3), with the reviewer's
    # assumed log-normal between-subject variability on clearance applied
    # multiplicatively to the typical weight-normalised CL/F.
    CL_wt <- (cl_pna0 + cl_matspan * pna_d / (pna50 + pna_d)) * exp(etalcl)

    CL_wt ~ prop(propSd)
  })
}
