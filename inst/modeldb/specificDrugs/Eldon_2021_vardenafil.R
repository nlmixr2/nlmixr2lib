Eldon_2021_vardenafil <- function() {
  description <- paste(
    "Two-compartment population PK model for inhaled vardenafil dry powder",
    "(RT234) with zero-order pulmonary input (supplied via the dosing event",
    "duration column 'dur' into central) and first-order elimination in",
    "healthy adult volunteers receiving ascending multiple doses up to 2.4 mg",
    "q4h for four doses daily over 9 days (Eldon 2021). Apparent clearance",
    "and central volume carry correlated log-normal inter-individual",
    "variability (r = 0.85); residual error is exponential (log-normal). No",
    "covariates."
  )
  reference <- paste(
    "Eldon MA, Parsley EL, Maurer M, Tarara TE, Okikawa J, Weers JG.",
    "Safety, Tolerability, and Pharmacokinetics of RT234 (Vardenafil",
    "Inhalation Powder): A First-in-Human, Ascending Single- and",
    "Multiple-Dose Study in Healthy Subjects.",
    "J Aerosol Med Pulm Drug Deliv. 2021;34(4):251-261.",
    "doi:10.1089/jamp.2020.1651."
  )
  vignette <- "Eldon_2021_vardenafil"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "vardenafil",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "vardenafil",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    n_observations = 458L,
    age_range = "24-31 years",
    age_median = "27.5 years",
    weight_range = "57.3-96.0 kg",
    weight_median = "74.35 kg",
    bmi_range = "20.2-28.6 kg/m^2",
    sex_female_pct = 12.5,
    race_ethnicity = c(White = 87.5, Asian = 12.5),
    disease_state = "Healthy adult volunteers",
    dose_range = paste(
      "2.4 mg inhaled RT234 (4 capsules x 30 mg powder, 2.0% w/w vardenafil)",
      "q4h x 2 doses on Day 1 (4.8 mg/day), q4h x 3 doses on Day 2",
      "(7.2 mg/day), and q4h x 4 doses on Days 3-9 (9.6 mg/day)"
    ),
    regions = "Australia (single center: Nucleus Network, Melbourne)",
    notes = paste(
      "Phase 1 study RT234-CL101 (ACTRN12618001077257) enrolled 32 healthy",
      "adults (24 in Part 1 SAD, 8 in Part 2 MAD; demographics in Eldon 2021",
      "Table 2). The Monolix 3.2 SAEM population PK model was fitted to the",
      "8 Part 2 MAD subjects (458 plasma observations; LC-MS/MS LLOQ 0.1",
      "ng/mL; Supplementary Data Sections 1.1-2.2 and Table S1). Three",
      "subjects withdrew due to AEs on Days 6, 7, and 9, leaving 5 subjects",
      "for Day 9 Dose 4. Table 2 lists 7 males and 1 female (12.5% female)",
      "in Part 2, whereas Supplement Section 2.2.4 prose refers to '8 male",
      "subjects'. Demographic covariates were not investigated due to the",
      "small, homogeneous cohort."
    )
  )

  ini({
    # Structural PK parameters -- Supplement Table S1 ('Fixed Effects') and
    # Section 2.2.1 MLXTRAN script ($PSI Cl V1 Q V2). Zero-order inhalation
    # input duration (DA1 = Tk0 in the MLXTRAN script) is an observed
    # per-occasion dosing duration supplied via the event table 'dur' column
    # rather than an estimated model parameter.
    lcl <- log(145); label("Apparent clearance, CL/F (L/h)") # Supplement Table S1 'Cl/F (L/hr)' = 145 (SE 12, RSE 8%)
    lvc <- log(282); label("Apparent central volume of distribution, V1/F (L)") # Supplement Table S1 'V1/F (L)' = 282 (SE 40, RSE 14%)
    lq <- log(83.5); label("Apparent inter-compartmental clearance, Q/F (L/h)") # Supplement Table S1 'Q/F(L/hr)' = 83.5 (SE 43, RSE 51%)
    lvp <- log(245); label("Apparent peripheral volume of distribution, V2/F (L)") # Supplement Table S1 'V2/F (L)' = 245 (SE 28, RSE 11%)

    # Inter-individual variability -- Supplement Table S1 ('Random Effects'
    # and 'Covariance') and Sections 2.2.2 and 3.2.1.3. Monolix reports omega
    # as the log-scale SD and corr_Cl_V as the correlation (r = 0.85); values
    # below are variances (omega^2) and covariance (r * omega_Cl * omega_V1).
    etalcl + etalvc ~ c(0.055696, 0.0774316, 0.148996) # Supplement Table S1 omega_Cl/F = 0.236 (0.236^2 = 0.055696, RSE 26%), corr_Cl_V = 0.85 (0.85*0.236*0.386 = 0.0774316, RSE 13%), omega_V1/F = 0.386 (0.386^2 = 0.148996, RSE 27%)
    etalq ~ 1.9881 # Supplement Table S1 omega_Q/F = 1.41 (1.41^2 = 1.9881, RSE 26%)
    etalvp ~ 0.055696 # Supplement Table S1 omega_V2/F = 0.236 (0.236^2 = 0.055696, RSE 41%; SE printed as 0.97, likely 0.097)

    # Residual error -- Supplement Section 3.2.1.2 and Table S1 ('Residual
    # Error'): Monolix exponential error model y = f * exp(a * eps).
    expSd <- 0.264; label("Exponential (log-normal) residual error SD, a (unitless)") # Supplement Table S1 'a' = 0.264 (SE 0.009, RSE 3%)
  })

  model({
    # Individual PK parameters (all log-normally distributed; Supplement Section 2.2.1)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    # Micro-constants (Supplement Section 2.2.1 MLXTRAN $PK block)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODE system (Supplement Section 2.2.1 MLXTRAN $ODE block).
    # Inhaled doses enter central via zero-order input with duration supplied
    # in the event table ('dur' in h; total time to inhale assigned capsules).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma vardenafil concentration: (mg / L) * 1000 = ng/mL
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
