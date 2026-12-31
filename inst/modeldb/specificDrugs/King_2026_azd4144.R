King_2026_azd4144 <- function() {
  description <- paste(
    "Two-compartment linear population PK model for intravenous AZD4144",
    "(small-molecule NLRP3 inflammasome inhibitor) in healthy adult",
    "participants from Phase 1 single ascending dose (50, 125, 300 mg) and",
    "multiple ascending dose (30, 90, 200 mg) 1-h IV infusion studies",
    "(King 2026, PAGE 34 Abstr 12001). Between-subject variability on CL and",
    "VC and residual unexplained variability were not reported in the",
    "conference abstract and are encoded as fixed(0). An empirical simulation",
    "factor reducing CL linearly with eGFR for acute kidney injury (AKI)",
    "sensitivity analyses (1-fold to 2-fold decrease in CL) was not estimated",
    "from clinical data and has no published functional form or coefficient;",
    "it is documented in covariatesDataExcluded and omitted from model()."
  )
  reference <- "King J, Egeland EJ, Bhattacharya C, Melin J, Parkinson J. Use of a population pharmacokinetic model to support dose selection for Phase 2a study with AZD4144 IV treatment in participants with acute kidney injury. PAGE 34 (2026) Abstr 12001 [www.page-meeting.org/?abstract=12001]."
  vignette <- "King_2026_azd4144"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "AZD4144",
      units = "mg",
      specimen = "plasma",
      verified = FALSE
    ),
    peripheral1 = list(
      analyte = "AZD4144",
      units = "mg",
      specimen = "plasma",
      verified = FALSE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate (eGFR)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Not estimated from the Phase 1 healthy-volunteer dataset. King 2026",
        "PAGE 34 Abstr 12001 describes an empirical simulation factor assuming",
        "renal impairment reduces CL linearly with eGFR, evaluated in a",
        "sensitivity analysis spanning a 1-fold (no effect) to 2-fold decrease",
        "in CL compared to healthy participants. Neither the functional form,",
        "reference eGFR, nor slope coefficient is reported in the abstract, so",
        "the factor is omitted from model(). See vignette Errata."
      ),
      source_name = "eGFR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "not reported in abstract",
    weight_range = "not reported in abstract",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract",
    disease_state = "Healthy volunteers (Phase 1 SAD and MAD cohorts); model used to simulate exposure in participants with acute kidney injury (AKI) / renal impairment to support Phase 2a dose selection",
    dose_range = "SAD: 50, 125, and 300 mg single 1-h IV infusion on Day 1; MAD: 30, 90, and 200 mg 1-h IV infusion on Day 1 followed by daily dosing on Days 4-12",
    regions = "not reported in abstract",
    notes = paste(
      "Pooled Phase 1 healthy-volunteer PK dataset analysed in NONMEM 7.6",
      "(King 2026 PAGE 34 Abstr 12001). Sample size and baseline demographics",
      "are not reported in the conference abstract. SAD sampling: pre-infusion,",
      "0.5, 1 (end-of-infusion), 1.25, 1.5, 2, 3, 4, 5, 6, 8, 12, 16, 24, 36,",
      "38, 58, and 72 h post start of infusion. MAD sampling: Days 1-3 and",
      "Days 10-12 at pre-infusion, 20 min, 40 min, 1, 1.5, 2, 2.5, 3, 4, 5, 6,",
      "8, 10, 12, 18, 24, 30, 36, 40, and 48 h post-dose, plus pre-infusion",
      "samples on Days 5-11."
    )
  )

  ini({
    # Typical structural PK parameter estimates from King 2026 PAGE 34 Abstr 12001 Results
    lcl <- log(4.25); label("Clearance (L/h)") # Results: CL = 4.25 L/h (RSE 3.6%)
    lvc <- log(35.0); label("Central volume of distribution (L)") # Results: VC = 35.0 L (RSE 1.3%)
    lq <- log(9.21); label("Inter-compartmental clearance (L/h)") # Results: Q = 9.21 L/h (RSE 4.3%)
    lvp <- log(61.3); label("Peripheral volume of distribution (L)") # Results: VP = 61.3 L (RSE 1.0%)

    # Between-subject variability (BSV) was included on CL and VC in the model,
    # but magnitudes were not reported in the abstract; encoded as fixed(0)
    # rather than substituting class-typical placeholders.
    etalcl ~ fixed(0) # Results: BSV included for CL; value not reported in abstract
    etalvc ~ fixed(0) # Results: BSV included for VC; value not reported in abstract

    # Residual unexplained variability structure and magnitude were not
    # reported in the abstract; encoded as fixed(0).
    propSd <- fixed(0); label("Proportional residual error; not reported in abstract (fraction)") # Residual error not reported in abstract
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
