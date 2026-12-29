Hennion_2024_ircpi <- function() {
  description <- paste(
    "Two-compartment linear population PK model for intravenous Ixodes ricinus-Contact",
    "Phase Inhibitor (Ir-CPI, BIOX-101) administered as a 6-hour IV infusion in healthy",
    "adult male volunteers, with fixed allometric body-weight scaling on all clearances",
    "and volumes (Hennion 2024, PAGE 32 Abstr 10800)."
  )
  reference <- paste(
    "Hennion M, Rouits E, Pireaux V, Warrinier H. Population Pharmacokinetic Model of",
    "Ixodes ricinus-Contact Phase Inhibitor for patients with Spontaneous Intracerebral",
    "Haemorrhage. PAGE 32 (2024) Abstr 10800 [www.page-meeting.org/?abstract=10800]."
  )
  vignette <- "Hennion_2024_ircpi"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    central = list(analyte = "Ir-CPI", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "Ir-CPI", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used for allometric scaling on CL, V1, Q, and V2 with fixed exponents",
        "(0.75 on clearances, 1 on volumes). Reference body weight was not",
        "stated in the abstract or poster; 70 kg standard adult reference",
        "weight is assumed (see vignette Assumptions and deviations)."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_observations = 407L,
    n_studies = 1L,
    age_range = "not reported in abstract or poster",
    weight_range = "not reported in abstract or poster",
    sex_female_pct = 0,
    race_ethnicity = "not reported in abstract or poster",
    disease_state = paste(
      "Healthy adult male volunteers in a First-in-Human Phase I single",
      "ascending-dose study supporting clinical development in spontaneous",
      "intracerebral haemorrhage (ICH)."
    ),
    dose_range = "1.5, 3, 6, and 9 mg/kg single IV dose administered as a 6-hour infusion",
    notes = paste(
      "Poster Method and Results: 32 healthy adult male participants enrolled across",
      "four dose groups of 8 (randomized 6 active : 2 placebo per group); 24 active",
      "subjects contributed 407 quantifiable plasma Ir-CPI concentrations analysed",
      "in NONMEM v7.5 (FOCEI). Baseline age, weight, and race summary statistics",
      "were not reported in the PAGE abstract or poster."
    )
  )

  ini({
    # Structural PK parameters for a 70 kg reference adult (Poster Table 1; identical point estimates in abstract Results)
    lcl <- log(7.65);  label("Central clearance CL (L/h)")                    # Poster Table 1 'Cl (L/h)' = 7.65 (RSE 6.44%; abstract 6.41%)
    lvc <- log(39.3);  label("Central volume of distribution V1 (L)")         # Poster Table 1 'V1 (L)' = 39.3 (RSE 13.2%; abstract 12.4%)
    lq  <- log(12.8);  label("Inter-compartmental clearance Q (L/h)")         # Poster Table 1 'Q (L/h)' = 12.8 (RSE 5.95%; abstract 6.27%)
    lvp <- log(178.0); label("Peripheral volume of distribution V2 (L)")      # Poster Table 1 'V2 (L)' = 178.0 (RSE 7.19%; abstract 6.57%)

    # Allometric body-weight exponents (Poster Table 1; Poster Results: 'allometric scaling with fixed exponents')
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)")  # Poster Table 1 'WT ~ CL' = 0.75
    cov_wt_vc <- fixed(1);    label("Allometric exponent of body weight on V1 (unitless)")  # Poster Table 1 'WT ~ V1' = 1
    cov_wt_q  <- fixed(0.75); label("Allometric exponent of body weight on Q (unitless)")   # Poster Table 1 'WT ~ Q' = 0.75
    cov_wt_vp <- fixed(1);    label("Allometric exponent of body weight on V2 (unitless)")  # Poster Table 1 'WT ~ V2' = 1

    # Inter-individual variability (exponential model; omega^2 = log(CV^2 + 1), Poster Table 1)
    etalcl ~ 0.022545  # Poster Table 1 'Cl (L/h)' IIV-CV 15.1%, omega^2 = log(0.151^2 + 1)
    etalvc ~ 0.044778  # Poster Table 1 'V1 (L)' IIV-CV 21.4%, omega^2 = log(0.214^2 + 1)
    etalq  ~ 0.024967  # Poster Table 1 'Q (L/h)' IIV-CV 15.9%, omega^2 = log(0.159^2 + 1)
    etalvp ~ 0.020807  # Poster Table 1 'V2 (L)' IIV-CV 14.5%, omega^2 = log(0.145^2 + 1)

    # Proportional residual unexplained variability (Poster Table 1)
    propSd <- 0.162; label("Proportional residual error (fraction)")          # Poster Table 1 'sigma^2 prop - CV(%)' = 16.2% (RSE 4.93%)
  })

  model({
    # Individual PK parameters with body-weight allometric scaling (70 kg assumed reference)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q  <- exp(lq  + etalq)  * (WT / 70)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp

    # Micro-constants (Poster Figure 2)
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Two-compartment IV model with linear elimination from central (Poster Figure 2)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Plasma concentration: dose in mg and volume in L give mg/L; * 1000 gives ug/L
    # matching Poster Figures 1 and 3 ('Ir-CPI plasma concentration [ug/L]')
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
