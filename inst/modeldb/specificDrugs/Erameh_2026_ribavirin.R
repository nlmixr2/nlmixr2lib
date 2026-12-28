Erameh_2026_ribavirin <- function() {
  description <- "Three-compartment population PK model with linear elimination for intravenous ribavirin (Irrua regimen) in hospitalised Nigerian adults with mild-to-moderate Lassa fever (SAFARI phase 2 trial control arm), with a fractional effect of female sex on clearance and inter-individual variability on clearance, central volume and the first inter-compartmental clearance"
  reference <- "Erameh C, Okwaraeke K, Kleist C, Edeawe O, et al. Favipiravir for Lassa fever: an open-label, randomized controlled phase 2 trial. Nat Med. 2026;32(7):2522-2532. doi:10.1038/s41591-026-04402-w"
  vignette <- "Erameh_2026_lassa_fever"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Fractional effect on clearance (Extended Data Table 1: CL = THETA_CL * (1 + COV_SEX), COV_SEX = -0.366 if female), i.e. 36.6% lower clearance in women. Ribavirin arm 38% female (Table 1).",
      source_name = "SEX"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested (including allometric scaling) in the stepwise covariate search (Methods, Statistical analysis) but not retained for ribavirin. Body weight still sets the mg/kg dose."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Tested in the stepwise covariate search but not retained."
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
    )
  )

  compartmentData <- list(
    central = list(analyte = "ribavirin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ribavirin", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "ribavirin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "ribavirin arm median 36 years (IQR 27-46)",
    weight_range = "ribavirin arm median 64 kg (IQR 59-69)",
    sex_female_pct = 38,
    race_ethnicity = "100% Black/African",
    disease_state = "Hospitalised adults with mild-to-moderate RT-PCR-confirmed Lassa fever",
    dose_range = "Intravenous ribavirin, Irrua regimen: 100 mg/kg on day 1 (two thirds at 0 h, one third 8 h later, at most 7 g on day 1), 25 mg/kg once daily on days 2-7 and 12.5 mg/kg once daily on days 8-10",
    regions = "Nigeria (Irrua Specialist Teaching Hospital, Edo; Federal Medical Center Owo, Ondo)",
    notes = "SAFARI open-label randomised phase 2 trial (NCT04907682) control arm. 21 participants were randomised to ribavirin; one screening failure was discontinued at once, leaving 20 in the per-protocol pharmacometric population (three were discharged early on days 5-7). Plasma sampled before dosing and on days 1, 2, 4, 6, 7, 8 and 10, with serial samples 0.5-12 h after the first dose and 1 and 4 h after the day-7 dose. NONMEM 7.5, FOCE-I; 1500-sample nonparametric bootstrap."
  )

  ini({
    lcl <- log(10.9)
    label("Clearance in males (L/h)") # Extended Data Table 1 ribavirin 'Theta CL' = 10.9 L/h (95% CI 7.06-12.8)
    lvc <- log(34.4)
    label("Central volume V1 (L)") # Extended Data Table 1 ribavirin 'Theta V1' = 34.4 L (95% CI 15.7-55.1)
    lvp <- log(929)
    label("First peripheral volume V2 (L)") # Extended Data Table 1 ribavirin 'Theta V2' = 929 L (95% CI 560-2194)
    lvp2 <- log(96.8)
    label("Second peripheral volume V3 (L)") # Extended Data Table 1 ribavirin 'Theta V3' = 96.8 L (95% CI 17.1-153)
    lq <- log(14.6)
    label("Inter-compartmental clearance central-V2, Q2 (L/h)") # Extended Data Table 1 ribavirin 'Theta Q2' = 14.6 L/h (95% CI 11.4-22.0)
    lq2 <- log(23.0)
    label("Inter-compartmental clearance central-V3, Q3 (L/h)") # Extended Data Table 1 ribavirin 'Theta Q3' = 23.0 L/h (95% CI 7.51-31.2)
    cov_sexf_cl <- -0.366
    label("Fractional change in clearance for females (unitless)") # Extended Data Table 1 ribavirin 'COV SEX (if female)' = -0.366 (95% CI -0.593 to -0.137)

    # IIV reported as %CV = sqrt(exp(omega^2) - 1) (Extended Data Table 1
    # footnote), so omega^2 = log(1 + CV^2). No covariances reported.
    etalcl ~ log(1 + 0.307^2) # Extended Data Table 1 ribavirin 'omega IIV CL' = 30.7 %CV
    etalvc ~ log(1 + 0.441^2) # Extended Data Table 1 ribavirin 'omega IIV V1' = 44.1 %CV
    etalq ~ log(1 + 0.415^2) # Extended Data Table 1 ribavirin 'omega IIV Q2' = 41.5 %CV

    propSd <- 0.264
    label("Proportional residual error (fraction)") # Extended Data Table 1 ribavirin 'sigma proportional' = 26.4 %CV (95% CI 17.0-32.1)
  })

  model({
    # Extended Data Table 1: CL = THETA_CL * (1 + COV_SEX)
    cl <- exp(lcl + etalcl) * (1 + cov_sexf_cl * SEXF)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    vp2 <- exp(lvp2)
    q <- exp(lq + etalq)
    q2 <- exp(lq2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # mg / L
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
