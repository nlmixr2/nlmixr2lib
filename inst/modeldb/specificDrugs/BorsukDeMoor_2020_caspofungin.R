BorsukDeMoor_2020_caspofungin <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous caspofungin in critically ill adults",
    "in the intensive care unit (Borsuk-De Moor 2020), many on ECMO and/or CRRT. The PK is",
    "nonstationary: clearance and central volume take a separate typical value on each of the",
    "three once-daily dosing occasions (days 1, 2 and 3), selected by the occasion column OCC.",
    "No covariates were retained. Log-normal IIV on CL, V1 and V2 with a CL-V1 correlation, and",
    "a proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Borsuk-De Moor A, Sysiak-Slawecka J, Rypulak E, Borys M, Piwowarczyk P, Raszewski G,",
    "Onichimowski D, Czuczwar M, Wiczling P. Nonstationary pharmacokinetics of caspofungin in",
    "ICU patients. Antimicrob Agents Chemother. 2020;64(9):e00345-20.",
    "doi:10.1128/AAC.00345-20. PMCID: PMC7449161.",
    sep = " "
  )
  vignette <- "BorsukDeMoor_2020_caspofungin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "caspofungin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "caspofungin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    OCC = list(
      description = "Dosing occasion: 1 = day 1 (first dose), 2 = day 2, 3 = day 3 (third dose)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Selects the occasion-specific typical CL and V1 (Results: 'three separate typical",
        "values of CL and V1 (different typical values for each occasion)'). Each occasion is",
        "the 24-h interval after one of the three once-daily doses; a record carries the",
        "occasion of the dose that opened its interval. The study sampled only three occasions;",
        "model() maps OCC >= 3 to the day-3 values and OCC <= 1 to the day-1 values.",
        sep = " "
      ),
      source_name = "occasion (dose 1, 2, 3)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened graphically against the ETAs (Fig 5A) and tested; not retained. Cohort median 53 (28-76) years (Table 1)."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Allometric scaling on CL (exponent 0.75) and volumes (exponent 1), centred at 70 kg (Methods equation 1), was tested and did not improve the fit. Cohort median 74 (40-150) kg (Table 1)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened (Fig 5A); not retained. Cohort median 171 (156-185) cm (Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female)",
      units = "(binary)",
      type = "categorical",
      notes = "Screened as a categorical covariate (Fig 5D); not retained. 14 of 30 female (Table 1)."
    ),
    ECMO_STATUS = list(
      description = "Extracorporeal membrane oxygenation",
      units = "(binary)",
      type = "categorical",
      notes = "Screened (Fig 5D) and reported as having no significant effect; 10 of 30 on ECMO (Table 1)."
    ),
    RRT_CRRT_STATUS = list(
      description = "Continuous renal replacement therapy",
      units = "(binary)",
      type = "categorical",
      notes = "Screened (Fig 5D) and reported as having no significant effect; 21 of 30 on CRRT (Table 1). Dialysis dose and ultrafiltration rate (median values per patient) were also screened (Fig 5B)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Median per-patient value screened (Fig 5C) and reported as having no significant effect. Cohort median 2.00 (0.80-3.30) g/dL (Table 1)."
    ),
    HEPIMP = list(
      description = "Liver failure (any hepatic impairment indicator)",
      units = "(binary)",
      type = "categorical",
      notes = "Screened (Fig 5D); only 3 of 30 patients (who received the reduced 50/35 mg regimen), so the effect could not be assessed formally (Discussion)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    n_observations = 481L,
    age_range = "28-76 years",
    age_median = "53 years",
    weight_range = "40-150 kg",
    weight_median = "74 kg",
    height_median = "171 cm (156-185)",
    sex_female_pct = 46.7,
    race_ethnicity = "Not reported (single centre in Poland)",
    disease_state = paste(
      "Adult ICU patients with severe sepsis and a high risk of invasive fungal infection,",
      "on empirical caspofungin. 21 of 30 on CRRT, 10 of 30 on ECMO, 3 of 30 with liver",
      "failure; median SOFA score 11 (2-19); median albumin 2.00 g/dL; 13 of 30 survived.",
      sep = " "
    ),
    dose_range = paste(
      "Intravenous caspofungin once daily for three days: 70 mg on day 1 then 50 mg; the",
      "three patients with liver failure received 50 mg then 35 mg.",
      sep = " "
    ),
    regions = "Poland (ethics approval: Medical University of Lublin)",
    notes = paste(
      "Prospective observational study NCT03399032. Samples at 0.5, 2, 4, 8, 12 and 24 h after",
      "each of three doses (481 concentrations; 6 below the 0.18 mg/L LOQ discarded). Serum",
      "caspofungin by HPLC-UV.",
      sep = " "
    )
  )

  ini({
    # Final model (Table 2). CL and V1 take one typical value per dosing occasion. They are
    # encoded here as the day-1 value plus day-2 / day-1 and day-3 / day-1 ratios, written
    # from the published estimates so the three typical values are reproduced exactly.
    lcl <- log(0.563); label("Clearance on dosing occasion 1, day 1 (L/h)") # Table 2 'theta CL day 1' 0.563 L/h (RSE 6.7%)
    cov_occ2_cl <- 0.737 / 0.563; label("Ratio of day-2 to day-1 typical clearance (unitless)") # Table 2 'theta CL day 2' 0.737 L/h (RSE 6.1%) over day 1 0.563
    cov_occ3_cl <- 1.01 / 0.563; label("Ratio of day-3 to day-1 typical clearance (unitless)") # Table 2 'theta CL day 3' 1.01 L/h (RSE 9.1%) over day 1 0.563
    lvc <- log(6.04); label("Central volume on dosing occasion 1, day 1 (L)") # Table 2 'theta V1 day 1' 6.04 L (RSE 7.0%)
    cov_occ2_vc <- 7.32 / 6.04; label("Ratio of day-2 to day-1 typical central volume (unitless)") # Table 2 'theta V1 day 2' 7.32 L (RSE 5.3%) over day 1 6.04
    cov_occ3_vc <- 7.70 / 6.04; label("Ratio of day-3 to day-1 typical central volume (unitless)") # Table 2 'theta V1 day 3' 7.70 L (RSE 5.3%) over day 1 6.04
    lq <- log(1.31); label("Intercompartmental clearance (L/h)") # Table 2 'theta Q' 1.31 L/h (RSE 15.7%)
    lvp <- log(5.13); label("Peripheral volume (L)") # Table 2 'theta V2' 5.13 L (RSE 13.7%)

    # IIV: Table 2 reports each omega^2 as %CV without stating the conversion; read as
    # CV = sqrt(exp(omega^2) - 1), so omega^2 = log(1 + CV^2). IIV on Q fixed to 0 (Table 2
    # '0 FIX') and therefore omitted. CL-V1 covariance from the Table 2 correlation 0.868.
    etalcl + etalvc ~ c(
      log(1 + 0.247^2),
      0.868 * sqrt(log(1 + 0.247^2) * log(1 + 0.282^2)),
      log(1 + 0.282^2)
    ) # Table 2 'omega2 CL' 24.7 %CV, 'omega2 V1' 28.2 %CV, 'cor CL-V1' 0.868
    etalvp ~ log(1 + 0.494^2) # Table 2 'omega2 V2' 49.4 %CV

    propSd <- 0.199; label("Proportional residual error (fraction)") # Table 2 'sigma2 prop' 19.9 %CV (bootstrap median 0.195)
  })
  model({
    # Occasion indicators: OCC <= 1 -> day 1, OCC == 2 -> day 2, OCC >= 3 -> day 3.
    occ2 <- (OCC == 2)
    occ3 <- (OCC >= 3)

    cl <- exp(lcl + etalcl) * cov_occ2_cl^occ2 * cov_occ3_cl^occ3
    vc <- exp(lvc + etalvc) * cov_occ2_vc^occ2 * cov_occ3_vc^occ3
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
