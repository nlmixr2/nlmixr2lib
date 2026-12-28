Erameh_2026_favipiravir <- function() {
  description <- "One-compartment population PK model with first-order absorption, absorption lag time and linear elimination for high-dose oral favipiravir in hospitalised Nigerian adults with mild-to-moderate Lassa fever (SAFARI phase 2 trial), with a power effect of body weight on apparent clearance, inter-individual variability on clearance and lag time, and inter-occasion variability on the absorption rate constant and bioavailability"
  reference <- "Erameh C, Okwaraeke K, Kleist C, Edeawe O, et al. Favipiravir for Lassa fever: an open-label, randomized controlled phase 2 trial. Nat Med. 2026;32(7):2522-2532. doi:10.1038/s41591-026-04402-w"
  vignette <- "Erameh_2026_lassa_fever"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on apparent clearance normalised to 62.5 kg (Extended Data Table 1: CL = THETA_CL * (WT/62.5)^COV_WT). Favipiravir-arm median 63 kg (IQR 56-72; Table 1).",
      source_name = "WT"
    ),
    OCC = list(
      description = "Dosing occasion for inter-occasion variability on ka and F",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a",
      notes = "The paper reports inter-occasion variability on ka and F but does not define an occasion. This model gives one occasion per treatment day of the 10-day course (OCC = 1 for every dose and observation of day 1, ..., OCC = 10 for day 10), all sharing one variance. OCC = 0 (or any value outside 1-10) switches the inter-occasion terms off.",
      source_name = "OCC (not printed in the source)"
    )
  )

  covariatesDataExcluded <- list(
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Tested in the stepwise covariate search (Methods, Statistical analysis) but not retained."
    ),
    IBW = list(
      description = "Ideal body weight (McCarron and Devine equations)",
      units = "kg",
      type = "continuous",
      notes = "Tested in the stepwise covariate search but not retained."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Tested in the stepwise covariate search but not retained."
    ),
    BILI = list(
      description = "Serum bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Tested in the stepwise covariate search but not retained."
    ),
    URIC_ACID = list(
      description = "Serum uric acid",
      units = "mg/dL",
      type = "continuous",
      notes = "Tested in the stepwise covariate search but not retained."
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Tested in the stepwise covariate search but not retained for favipiravir (it was retained for ribavirin; see Erameh_2026_ribavirin)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "favipiravir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "favipiravir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "20-70 years (favipiravir arm median 40, IQR 25-51)",
    weight_range = "favipiravir arm median 63 kg (IQR 56-72)",
    sex_female_pct = 55,
    race_ethnicity = "100% Black/African",
    disease_state = "Hospitalised adults with mild-to-moderate RT-PCR-confirmed Lassa fever",
    dose_range = "Oral favipiravir (200 mg tablets): 2400 mg at 0 h, 2400 mg at 8 h and 1200 mg at 16 h on day 1, then 1200 mg twice daily on days 2-10",
    regions = "Nigeria (Irrua Specialist Teaching Hospital, Edo; Federal Medical Center Owo, Ondo)",
    notes = "SAFARI open-label randomised phase 2 trial (NCT04907682), August 2021 to October 2022. Per-protocol pharmacometric population; one favipiravir participant was withdrawn on day 2. Plasma sampled before dosing and on days 1, 2, 4, 6, 7, 8 and 10, with serial samples 0.5-12 h after the first dose and 1 and 4 h after the day-7 dose. NONMEM 7.5, FOCE-I; 1500-sample nonparametric bootstrap."
  )

  ini({
    lcl <- log(2.42)
    label("Apparent clearance CL/F at 62.5 kg (L/h)") # Extended Data Table 1 favipiravir 'Theta CL' = 2.42 L/h (95% CI 1.94-2.81)
    lvc <- log(41.5)
    label("Apparent volume of distribution V/F (L)") # Extended Data Table 1 favipiravir 'Theta V' = 41.5 L (95% CI 35.1-49.9)
    lka <- log(1.65)
    label("First-order absorption rate constant (1/h)") # Extended Data Table 1 favipiravir 'Theta ka' = 1.65 1/h (95% CI 1.05-3.24)
    ltlag <- log(0.316)
    label("Absorption lag time (h)") # Extended Data Table 1 favipiravir 'Theta ALAG' = 0.316 h (95% CI 0.176-0.446)
    lfdepot <- fixed(log(1))
    label("Bioavailability, typical value (unitless)") # Extended Data Table 1 'F = Theta F' prints no estimate, only IOV on F; fixed at 1 (apparent CL/F and V/F)
    cov_wt_cl <- 1.18
    label("Power exponent of body weight on CL/F (unitless)") # Extended Data Table 1 favipiravir 'COV WT' = 1.18 (95% CI 0.170-1.99)

    # IIV and IOV are reported as %CV = sqrt(exp(omega^2) - 1) (Extended Data
    # Table 1 footnote), so omega^2 = log(1 + CV^2). No covariances reported.
    etalcl ~ log(1 + 0.408^2) # Extended Data Table 1 favipiravir 'omega IIV CL' = 40.8 %CV
    etaltlag ~ log(1 + 0.383^2) # Extended Data Table 1 favipiravir 'omega IIV ALAG' = 38.3 %CV

    # IOV: one occasion per treatment day (occasion not defined in the source);
    # occasions 2-10 share occasion 1's variances.
    etaiov_lka_1 ~ log(1 + 2.077^2) # Extended Data Table 1 favipiravir 'omega IOV ka' = 207.7 %CV
    etaiov_lka_2 ~ fixed(log(1 + 2.077^2))
    etaiov_lka_3 ~ fixed(log(1 + 2.077^2))
    etaiov_lka_4 ~ fixed(log(1 + 2.077^2))
    etaiov_lka_5 ~ fixed(log(1 + 2.077^2))
    etaiov_lka_6 ~ fixed(log(1 + 2.077^2))
    etaiov_lka_7 ~ fixed(log(1 + 2.077^2))
    etaiov_lka_8 ~ fixed(log(1 + 2.077^2))
    etaiov_lka_9 ~ fixed(log(1 + 2.077^2))
    etaiov_lka_10 ~ fixed(log(1 + 2.077^2))
    etaiov_lfdepot_1 ~ log(1 + 0.328^2) # Extended Data Table 1 favipiravir 'omega IOV F' = 32.8 %CV
    etaiov_lfdepot_2 ~ fixed(log(1 + 0.328^2))
    etaiov_lfdepot_3 ~ fixed(log(1 + 0.328^2))
    etaiov_lfdepot_4 ~ fixed(log(1 + 0.328^2))
    etaiov_lfdepot_5 ~ fixed(log(1 + 0.328^2))
    etaiov_lfdepot_6 ~ fixed(log(1 + 0.328^2))
    etaiov_lfdepot_7 ~ fixed(log(1 + 0.328^2))
    etaiov_lfdepot_8 ~ fixed(log(1 + 0.328^2))
    etaiov_lfdepot_9 ~ fixed(log(1 + 0.328^2))
    etaiov_lfdepot_10 ~ fixed(log(1 + 0.328^2))

    propSd <- 0.302
    label("Proportional residual error (fraction)") # Extended Data Table 1 favipiravir 'sigma proportional' = 30.2 %CV (95% CI 26.8-33.7)
  })

  model({
    # Occasion indicators: one occasion per treatment day; OCC outside 1-10
    # leaves every indicator at zero (no IOV).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    oc7 <- (OCC == 7)
    oc8 <- (OCC == 8)
    oc9 <- (OCC == 9)
    oc10 <- (OCC == 10)
    iovlka <- oc1 * etaiov_lka_1 + oc2 * etaiov_lka_2 + oc3 * etaiov_lka_3 +
      oc4 * etaiov_lka_4 + oc5 * etaiov_lka_5 + oc6 * etaiov_lka_6 +
      oc7 * etaiov_lka_7 + oc8 * etaiov_lka_8 + oc9 * etaiov_lka_9 +
      oc10 * etaiov_lka_10
    iovlfdepot <- oc1 * etaiov_lfdepot_1 + oc2 * etaiov_lfdepot_2 +
      oc3 * etaiov_lfdepot_3 + oc4 * etaiov_lfdepot_4 +
      oc5 * etaiov_lfdepot_5 + oc6 * etaiov_lfdepot_6 +
      oc7 * etaiov_lfdepot_7 + oc8 * etaiov_lfdepot_8 +
      oc9 * etaiov_lfdepot_9 + oc10 * etaiov_lfdepot_10

    # Extended Data Table 1: CL = THETA_CL * (WT/62.5)^COV_WT
    cl <- exp(lcl + etalcl) * (WT / 62.5)^cov_wt_cl
    vc <- exp(lvc)
    ka <- exp(lka + iovlka)
    tlag <- exp(ltlag + etaltlag)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- tlag
    f(depot) <- exp(lfdepot + iovlfdepot)

    # mg / L
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
