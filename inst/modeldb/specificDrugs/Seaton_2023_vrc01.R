Seaton_2023_vrc01 <- function() {
  description <- "Two-compartment population PK model for the broadly neutralizing anti-HIV-1 IgG1 monoclonal antibody VRC01 given as 10 or 30 mg/kg IV infusions every 8 weeks to HIV-uninfected adults in the AMP trials (HVTN 704/HPTN 085 and HVTN 703/HPTN 081), with a body-weight power effect on CL and trial effects on CL and Vp (Seaton 2023)"
  reference <- paste(
    "Seaton KE, Huang Y, Karuna S, Heptinstall JR, Brackett C, Chiong K,",
    "Zhang L, Yates NL, Sampson M, Rudnicki E, Juraska M, deCamp AC,",
    "Edlefsen PT, Mullins JI, Williamson C, Rossenkhan R, Giorgi EE,",
    "Kenny A, Angier H, Randhawa A, Weiner JA, Rojas M, Sarzotti-Kelsoe M,",
    "Zhang L, Sawant S, Ackerman ME, McDermott AB, Mascola JR, Hural J,",
    "McElrath MJ, Andrew P, Hidalgo JA, Clark J, Laher F, Orrell C,",
    "Frank I, Gonzales P, Edupuganti S, Mgodi N, Corey L, Morris L,",
    "Montefiori D, Cohen MS, Gilbert PB, Tomaras GD.",
    "Pharmacokinetic serum concentrations of VRC01 correlate with",
    "prevention of HIV-1 acquisition. EBioMedicine. 2023;93:104590.",
    "doi:10.1016/j.ebiom.2023.104590.",
    sep = " "
  )
  vignette <- "Seaton_2023_vrc01"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "vrc01", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "vrc01", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL with exponent 0.331 (Seaton 2023 Supplemental Figure S4, 'Body weight influence on CL'), applied as (WT / 70)^0.331. The source does not print the centring weight; 70 kg is used as the reference (see the vignette, Assumptions and deviations). The fit used total body weight; body mass index was screened and dropped for collinearity with weight (Seaton 2023 Methods, Population PK modelling).",
      source_name = "body weight"
    ),
    STUDY_HVTN704 = list(
      description = "AMP trial indicator: 1 = HVTN 704/HPTN 085, 0 = HVTN 703/HPTN 081",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HVTN 703/HPTN 081)",
      notes = "Time-fixed per subject. Exponential (log-scale) effect on CL (0.111) and Vp (0.165), Seaton 2023 Supplemental Figure S4 'Study influence on CL' / 'Study influence on Vp'. The Results state both parameters are higher in HVTN 704/HPTN 085 than in HVTN 703/HPTN 081, which fixes HVTN 703/HPTN 081 as the reference level.",
      source_name = "study"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 195L,
    n_studies = 2L,
    age_range = "Adults (AMP trial eligibility; ages not tabulated in Seaton 2023)",
    weight_range = "Not reported for the PK cohort in Seaton 2023",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not tabulated in Seaton 2023; HVTN 703/HPTN 081 enrolled women in sub-Saharan Africa and HVTN 704/HPTN 085 enrolled men and transgender persons in the Americas and Switzerland",
    disease_state = "HIV-1-uninfected adults at risk of HIV-1 acquisition receiving VRC01 for prevention; the cohort includes VRC01 recipients who later acquired HIV-1",
    dose_range = "VRC01 10 mg/kg or 30 mg/kg IV every 8 weeks, ten infusions over 72 weeks",
    regions = "Sub-Saharan Africa (HVTN 703/HPTN 081); South America, USA and Switzerland (HVTN 704/HPTN 085)",
    case_control = "107 VRC01 recipients who acquired HIV-1 by week 80 (60 low dose, 47 high dose), 82 sampled VRC01 recipients without HIV-1 (40 low dose, 42 high dose) and 6 further recipients without HIV-1 whose last visit was before week 88",
    sampling = "Serum VRC01 at baseline, 5 days after the second infusion, every 4 weeks through week 80 and at week 88 (PK binding antibody multiplex assay, LLOQ 0.07 ug/mL)",
    notes = "Seaton 2023 Methods (Case-control sampling) and Fig. 1 (n = 104 in HVTN 704/HPTN 085 and n = 91 in HVTN 703/HPTN 081, 195 in total); the Supplemental Figure 5 captions give n = 189, the case-control participants without the six extra recipients."
  )

  ini({
    # Fixed effects: Seaton 2023 Supplemental Figure S4 (final popPK model,
    # Monolix SAEM). Typical values are for HVTN 703/HPTN 081 (STUDY_HVTN704 = 0)
    # at the covariate reference weight (70 kg, see covariateData$WT).
    lcl <- log(0.575); label("Clearance from the central compartment (L/day)") # Suppl. Fig. S4: CL = 0.575 L/day (RSE 2.06%)
    lvc <- log(3.532); label("Volume of the central compartment (L)") # Suppl. Fig. S4: Vc = 3.532 L (RSE 4.46%)
    lq <- log(0.676); label("Inter-compartmental distribution clearance (L/day)") # Suppl. Fig. S4: Q = 0.676 L/day (RSE 1.93%)
    lvp <- log(4.749); label("Volume of the peripheral compartment (L)") # Suppl. Fig. S4: Vp = 4.749 L (RSE 2.12%)

    # Covariate effects (log-scale coefficients, Monolix covariate model).
    cov_wt_cl <- 0.331; label("Power exponent of body weight on CL (unitless)") # Suppl. Fig. S4: 'Body weight influence on CL' = 0.331 (RSE 21.39%)
    cov_study_hvtn704_cl <- 0.111; label("Log-scale effect of HVTN 704/HPTN 085 vs HVTN 703/HPTN 081 on CL (unitless)") # Suppl. Fig. S4: 'Study influence on CL' = 0.111 (RSE 24.99%)
    cov_study_hvtn704_vp <- 0.165; label("Log-scale effect of HVTN 704/HPTN 085 vs HVTN 703/HPTN 081 on Vp (unitless)") # Suppl. Fig. S4: 'Study influence on Vp' = 0.165 (RSE 16.41%)

    # Between-subject variability: Suppl. Fig. S4 reports the standard
    # deviations of the (log-normal) random effects; variances = SD^2.
    etalcl ~ 0.029584 # Suppl. Fig. S4: SD 0.172 (CV 17.19%); 0.172^2
    etalvc ~ 0.061504 # Suppl. Fig. S4: SD 0.248 (CV 24.77%); 0.248^2
    etalq ~ 0.004096 # Suppl. Fig. S4: SD 0.064 (CV 6.38%); 0.064^2
    etalvp ~ 0.021025 # Suppl. Fig. S4: SD 0.145 (CV 14.55%); 0.145^2

    propSd <- 0.188; label("Proportional residual error (fraction)") # Suppl. Fig. S4: 'Residual error (proportional)' = 0.188 (18.81%)
  })
  model({
    cl <- exp(lcl + etalcl + cov_study_hvtn704_cl * STUDY_HVTN704) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp + cov_study_hvtn704_vp * STUDY_HVTN704)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: central / vc is mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
