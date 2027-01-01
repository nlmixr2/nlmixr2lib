Hwang_2022_eslicarbazepine <- function() {
  description <- "Two-compartment population PK model with first-order absorption and first-order elimination for eslicarbazepine, the active metabolite of oral eslicarbazepine acetate, in healthy adult Korean and Caucasian volunteers (Hwang 2022 PAGE poster). Disposition parameters are apparent (CL/F, Vc/F, Vp/F, Q/F), with F combining the bioavailability of eslicarbazepine acetate and the fraction converted to eslicarbazepine. IIV on KA, CL/F and Vc/F; combined proportional and additive residual error. Ethnicity (Korean vs Caucasian), age, height, weight and BMI were screened and none was retained."
  reference <- "Hwang S, Lee S, Kim E, Hwang I, Cho JY, Chung JY, Jang IJ, Oh J. Population pharmacokinetic analysis to investigate the effect of ethnicity for extrapolating data from Caucasians to Koreans in eslicarbazepine acetate therapy. PAGE 30 (2022) Abstr 10090 [www.page-meeting.org/?abstract=10090]."
  vignette <- "Hwang_2022_eslicarbazepine"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    depot = list(analyte = "eslicarbazepine acetate", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "eslicarbazepine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "eslicarbazepine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    RACE_KOREAN = list(
      description = "Ethnicity indicator, 1 = Korean, 0 = Caucasian",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Caucasian)",
      notes = "Screened by forward addition / backward elimination; no significant effect on any PK parameter, so not retained (Hwang 2022 abstract Results; poster Results). The study enrolled only Korean and Caucasian subjects.",
      source_name = "ethnicity"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not significant and not retained (Hwang 2022 abstract Methods and Results).",
      source_name = "age"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not significant and not retained (Hwang 2022 abstract Methods and Results).",
      source_name = "height"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not significant and not retained (Hwang 2022 abstract Methods and Results).",
      source_name = "weight"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not significant and not retained (Hwang 2022 abstract Methods and Results).",
      source_name = "body mass index (BMI)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    n_observations = "1331 eslicarbazepine plasma concentrations",
    race_ethnicity = "Korean and Caucasian (numbers per group not reported)",
    disease_state = "Healthy adult volunteers",
    dose_range = "Eslicarbazepine acetate 400, 800 or 1600 mg orally once daily (Koreans) or 400 or 1600 mg once daily (Caucasians): a single dose, then once-daily multiple doses for 7 days",
    regions = "Republic of Korea (Seoul National University Hospital)",
    notes = "Phase I randomised, double-blind, placebo-controlled, single and multiple dose-escalation study (Hwang 2022 abstract Methods; poster Study Data). Age, weight, height, BMI and sex distributions are not reported in the abstract or poster. The modelled analyte is eslicarbazepine, the major active metabolite formed by extensive (>90%) hydrolysis of eslicarbazepine acetate; the parent prodrug is not modelled."
  )

  ini({
    # Final-model estimates from poster Table 1 ('Final model Estimate (RSE, %)').
    # The abstract prints an earlier set of estimates; see the vignette Errata.
    lka <- log(0.96); label("First-order absorption rate constant KA (1/h)") # Poster Table 1: KA 0.96 1/h (RSE 16.0%); abstract: 0.65 1/h
    lcl <- log(2.61); label("Apparent clearance of eslicarbazepine CL/F (L/h)") # Poster Table 1: CL/F 2.61 L/h (RSE 2.3%); abstract: 2.78 L/h
    lvc <- log(50.6); label("Apparent central volume of distribution Vc/F (L)") # Poster Table 1: Vc/F 50.6 L (RSE 8.5%); abstract: 45.5 L
    lvp <- log(9.45); label("Apparent peripheral volume of distribution Vp/F (L)") # Poster Table 1: Vp/F 9.45 L (RSE 45.8%); abstract: 11 L
    lq <- log(4.93); label("Apparent inter-compartmental clearance Q/F (L/h)") # Poster Table 1: Q/F 4.93 L/h (RSE 51.5%); abstract: 4.74 L/h

    # Exponential IIV reported as CV%; omega^2 = log(1 + CV^2).
    etalka ~ 0.5814019 # Poster Table 1: omega KA 88.8% CV (RSE 14.2%); log(1 + 0.888^2)
    etalcl ~ 0.0133663 # Poster Table 1: omega CL/F 11.6% CV (RSE 14.2%); log(1 + 0.116^2)
    etalvc ~ 0.0160003 # Poster Table 1: omega Vc/F 12.7% CV (RSE 26.8%); log(1 + 0.127^2)

    # Combined proportional and additive residual error (poster Results).
    propSd <- 0.196; label("Proportional residual error (fraction)") # Poster Table 1: proportional error 19.6% (RSE 9.8%)
    addSd <- 0.27; label("Additive residual error (mg/L)") # Poster Table 1: 'Additional error (%)' 27.0 (RSE 25.3%); read as 0.270 mg/L, see vignette Errata
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Dose (mg eslicarbazepine acetate) enters the depot; F is absorbed into
    # the apparent parameters (poster Figure 1), so no bioavailability term.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = mg/L (poster Figure 3 y-axis unit)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
