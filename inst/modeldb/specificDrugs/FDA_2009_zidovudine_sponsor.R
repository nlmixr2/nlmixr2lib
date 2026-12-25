FDA_2009_zidovudine_sponsor <- function() {
  description <- paste(
    "Sponsor (GlaxoSmithKline) postnatal-age maturation model for oral",
    "zidovudine apparent clearance in full-term infants aged 1 day to 3",
    "months, as reviewed in the FDA Office of Clinical Pharmacology",
    "pediatric review of NDA 19-910 SE5-035 (Retrovir syrup, 2009).",
    "Individual body-weight-normalised CL/F values pooled from four published",
    "studies (Boucher 1993, Moodley 1998, Moodley 2001, Thaithumyanon 1999)",
    "were regressed on age with a hyperbolic Emax function,",
    "CL/F per kg = E0 + Emax * age / (EC50 + age). There are no compartments",
    "and no dosing: the rxode2 time axis IS postnatal age in days, and the",
    "model predicts the typical weight-normalised CL/F (mL/min/kg). No",
    "between-subject or residual variability was reported for this fit.",
    "The FDA reviewer's refit on an augmented data set is packaged as",
    "FDA_2009_zidovudine_reviewer."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology",
    "(Krudys KM, Lu SK, Jadhav PR, Reynolds KS). Office of Clinical",
    "Pharmacology Review: NDA 19-910 SE5-035 (Retrovir / zidovudine syrup,",
    "50 mg/5 mL; GlaxoSmithKline), submission date 2009-05-07, signed",
    "2009-10-15. Pediatric Clinical Pharmacology Review posted under",
    "Drugs@FDA NDA019910 (original approval 1989-09-28). Section 4.2",
    "'Results of Sponsor's Analysis', Table 4 (p. 7), citing sponsor Module",
    "2.5 Clinical Overview, Table 4, p. 9. URL:",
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
    n_subjects = 82L,
    n_studies = 4L,
    age_range = "1 day to 3 months (1 to 99 days)",
    weight_range = "not reported (ZDVB1003 neonates median 3.2 kg)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = paste(
      "Full-term infants born to HIV-1-infected mothers receiving zidovudine",
      "as prophylaxis (PACTG049 born at >34 weeks gestational age)."
    ),
    dose_range = paste(
      "Oral zidovudine 2 mg/kg q6h to 4 mg/kg q12h (PACTG049 also 2-4 mg/kg",
      "single oral doses); NUCB2018, ZDVB1003 and COL10015 co-administered",
      "lamivudine."
    ),
    regions = "not reported",
    notes = paste(
      "Review Section 1.3: 'published zidovudine pharmacokinetic data from",
      "four studies in a total of 82 pediatric patients ranging from one day",
      "to three months of age'; Section 4.3.1.3 calls the same set '82 data",
      "points'. PACTG049 (Boucher 1993) contributed 38 dose-normalised oral",
      "AUCs from 25 patients digitised by the sponsor from the publication;",
      "NUCB2018 (Moodley 1998, n = 10) and ZDVB1003 (Moodley 2001, n = 16)",
      "contributed individual CL/F; COL10015 (Thaithumyanon 1999, n = 14)",
      "contributed only geometric means (Table 1, Figure 1). CL/F was",
      "derived as dose / AUC per subject; the Emax function was then fitted",
      "to individual CL/F versus age."
    )
  )

  ini({
    # Review Table 4 (p. 7; sponsor Module 2.5 Table 4): 'Emax Model
    # Parameter Estimates'. Section 4.2 defines E0 as the body-weight-adjusted
    # CL/F (mL/min/kg) at birth, EC50 as the age at which CL/F is at 50% of
    # its maximum and Emax as the maximum. Age is in weeks (Figure 1 axis
    # 'Patient Age (Weeks)'). Table 7 (p. 9) reprints the same fit rounded
    # (45.7 / 3.79 / 5.52).
    lcl_pna0 <- log(5.520398)
    label("Weight-normalised CL/F at birth, E0 (mL/min/kg)") # Table 4: 'E0' = 5.520398 (SE 2.020120, CV 36.59%)
    lcl_matspan <- log(45.733738)
    label("Weight-normalised CL/F gained between birth and full maturation, Emax (mL/min/kg)") # Table 4: 'Emax' = 45.733738 (SE 5.334996, CV 11.67%)
    lpna50 <- log(3.786437 * 7)
    label("Postnatal age at half of the CL/F maturation span, EC50 (day)") # Table 4: 'EC50' = 3.786437 weeks (SE 1.561586, CV 41.24%); x 7 days/week

    # The sponsor fitted the function to individual CL/F by regression and
    # reported no residual or between-subject variance; fixed at zero.
    propSd <- fixed(0)
    label("Proportional residual SD on weight-normalised CL/F; not reported (fraction)") # not reported in the review; see vignette Assumptions and deviations
  })

  model({
    # The rxode2 time variable IS postnatal age in days.
    pna_d <- time

    cl_pna0 <- exp(lcl_pna0)
    cl_matspan <- exp(lcl_matspan)
    pna50 <- exp(lpna50)

    # Hyperbolic Emax on age (review Section 4.2). Additive form: E0 at birth,
    # asymptote E0 + Emax. This is the form that reproduces the sponsor's
    # Table 5 predictions and the reviewer's 33.5 mL/min/kg at 6 weeks
    # (Section 4.2 Reviewer's Comments); see vignette.
    CL_wt <- cl_pna0 + cl_matspan * pna_d / (pna50 + pna_d)

    CL_wt ~ prop(propSd)
  })
}
