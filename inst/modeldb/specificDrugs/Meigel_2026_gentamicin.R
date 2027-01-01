Meigel_2026_gentamicin <- function() {
  description <- "In silico (meta-analysis-derived). Two-compartment intravenous PK model for gentamicin in term-born pediatric patients (1 day to 12 years), built to study how glomerular-filtration maturation drives aminoglycoside exposure (Meigel 2026). Clearance is modeled as proportional to the individual's absolute measured GFR (CL = ks_gfr * mGFR), reflecting exclusive renal elimination; central and peripheral volumes and intercompartmental clearance are allometric power functions of body weight. Prefactors and exponents come from a weighted log-log meta-regression of 18 published pediatric gentamicin popPK studies; between-subject variability on the volumes and Q is log-normal, and the simulations carry no residual (observation) error."
  reference <- "Meigel FJ, Alvarez-Elias AC, Hussein R, Fuertinger DH. Impact of kidney maturation on aminoglycoside exposure in term-born pediatric patients: an in silico study. Pediatr Nephrol. 2026. doi:10.1007/s00467-026-07420-5. Clearance-vs-GFR proportionality from Lim 2015; parameter meta-regression over 18 pediatric gentamicin popPK studies (Online Supplement Sect. 3, 5)."
  vignette <- "Meigel_2026_aminoglycoside_gfr_maturation"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c("ks_gfr")

  # Gentamicin is given as a 30-minute IV infusion into the central
  # compartment, so there is no depot state. The analyte is plasma/serum
  # gentamicin (Meigel 2026 Outcome definition: 'peak and trough gentamicin
  # concentrations'; the validation data are serum concentrations).
  compartmentData <- list(
    central = list(analyte = "gentamicin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "gentamicin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the allometric power scaling of Vc, Vp and Q (Meigel 2026 Online Supplement Sect. 2.5, 3.5: log(Parameter) = a + b*log(Weight)). No reference weight: the printed prefactor exp(a) already absorbs the normalization, so the scaling is the raw power law Parameter = exp(a) * WT^b. Virtual-cohort weights are sampled from WHO growth standards; cohort medians (Table 1) range 3.3 kg (neonates) to 32.9 kg (older children).",
      source_name = "Weight"
    ),
    CRCL = list(
      description = "Measured glomerular filtration rate, BSA-normalized to 1.73 m^2 (51Cr-EDTA / inulin reference method)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Meigel 2026 uses measured GFR (mGFR) normalized to 1.73 m^2 as the sole determinant of aminoglycoside clearance (Online Supplement Sect. 4). Age-specific mGFR percentiles are from Smeets 2022 (term neonates, inulin) and Piepsz 2006 (infants/children, 51Cr-EDTA), plateauing near 95 mL/min/1.73 m^2 after ~2 years. Inside model() it is converted to absolute GFR in L/h as CRCL * (BSA/1.73) * 0.06 (Online Supplement eq. 7). Cohort medians (Table 1): 33.3 (neonates), 65.2 (infants), 90.3 (young children), 95.1 (older children).",
      source_name = "mGFR"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Used only to de-normalize CRCL to an absolute GFR in L/h (Online Supplement eq. 7: GFR_abs = GFR_ref * BSA/1.73 * 60/1000). Meigel 2026 computes BSA from weight and height with the Haycock formula (eq. 6): BSA = 0.024265 * Height(cm)^0.3964 * Weight(kg)^0.5378. Cohort medians (Table 1): 0.22 (neonates) to 1.12 (older children) m^2.",
      source_name = "BSA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10000L,
    n_studies = 18L,
    age_range = "1 day to 12 years postnatal age (term-born, gestational age >= 37 weeks). Ten age-homogeneous virtual cohorts at 1 day, 7 days, 1, 3, 6, 12 months, 2, 4, 8, 12 years (1000 subjects each, strict 1:1 female:male).",
    weight_range = "Cohort medians [Q1-Q3] (Table 1): neonates 3.3 [2.9-3.7] kg, infants 6.8 [5.1-8.4] kg, young children 11.9 [9.9-14.9] kg, older children 32.9 [26.0-41.3] kg. Sampled from WHO growth standards.",
    sex_female_pct = 50,
    race_ethnicity = "Not applicable (virtual population from WHO growth standards).",
    disease_state = "Simulated term-born pediatric patients with normal renal maturation; no augmented renal clearance, AKI, or extracorporeal support. Preterm infants excluded.",
    dose_range = "Guideline weight-based intravenous gentamicin as a 30-minute infusion once daily: 4 mg/kg q24h for term neonates, 7 mg/kg q24h for infants and children > 1 month (Dutch Pediatric Formulary / 'Blue Book'). Simulated over 10 days.",
    regions = "Not applicable (in silico). Parameter meta-regression over internationally published pediatric popPK studies.",
    notes = "In silico pharmacokinetic study. Structural PK parameters (Vc, Vp, Q) derived by weighted log-log meta-regression of 18 published pediatric gentamicin popPK studies (Online Supplement Sect. 3.6); mGFR-to-clearance proportionality ks_gfr from digitized clearance-vs-GFR data (Lim 2015), corrected for the CKD-EPI-Cr overestimation of 51Cr-EDTA clearance (Jonsson 2020, factor 1.262). Simulations were deterministic (Python SciPy solve_ivp, LSODA); inter-individual variability is log-normal on the PK parameters only, with no residual/observation error. Validated against Hollander 2023 (target attainment) and Seaton 2007 (malnourished pediatric concentration trajectories, RSMLE 0.632)."
  )

  ini({
    # Structural PK parameters from the meta-regression (Meigel 2026 Online
    # Supplement Sect. 3.6 'Results Summary', gentamicin row). The regression
    # is log(Parameter) = a + b*log(Weight), reported as the prefactor exp(a)
    # and the exponent b. The log-prefactor lX = log(exp(a)) = a is stored so
    # the model reads vc = exp(lvc + etalvc) * WT^cov_wt_vc.
    lvc <- log(0.473); label("Central-volume allometric prefactor exp(a); WT in kg (L)")  # Meigel 2026 Suppl. Table 3.6: Vc gentamicin prefactor 0.473
    lvp <- log(0.285); label("Peripheral-volume allometric prefactor exp(a); WT in kg (L)")  # Meigel 2026 Suppl. Table 3.6: Vp gentamicin prefactor 0.285
    lq <- log(0.057); label("Intercompartmental-clearance allometric prefactor exp(a); WT in kg (L/h)")  # Meigel 2026 Suppl. Table 3.6: Q gentamicin prefactor 0.057

    # Allometric exponents b (estimated slopes of the log-log regression; not
    # theoretical 0.75/1 values, so not fixed()).
    cov_wt_vc <- 0.871; label("Allometric exponent on WT for Vc (unitless)")  # Meigel 2026 Suppl. Table 3.6: Vc gentamicin exponent 0.871
    cov_wt_vp <- 1.03; label("Allometric exponent on WT for Vp (unitless)")  # Meigel 2026 Suppl. Table 3.6: Vp gentamicin exponent 1.03
    cov_wt_q <- 0.810; label("Allometric exponent on WT for Q (unitless)")  # Meigel 2026 Suppl. Table 3.6: Q gentamicin exponent 0.810

    # Proportionality constant linking absolute measured GFR to drug
    # clearance (CL = ks_gfr * mGFR_abs). Held fixed in the simulation; it is
    # the OLS slope K_{S,1} (filtration fraction of GFR appearing as
    # clearance) multiplied by the CKD-EPI/51Cr-EDTA bias correction
    # K_{S,2} = 1.262 (Jonsson 2020): 0.6313 * 1.262 = 0.7967 ~ 0.7966.
    ks_gfr <- fixed(0.7966); label("Clearance-to-GFR proportionality constant (unitless)")  # Meigel 2026 Suppl. Table 5.4: K_S gentamicin 79.66%

    # Between-subject variability. Meigel 2026 Online Supplement Sect. 3.6
    # 'Total Variability [%]' column, used to simulate log-normal IIV in the
    # virtual cohort (Sect. 3.5). Read as log-normal CV, so omega^2 =
    # log(CV^2 + 1). No covariances reported, so the etas are independent.
    etalvc ~ 0.048130  # log(0.222^2 + 1); Meigel 2026 Suppl. Table 3.6: Vc total variability 22.2%
    etalvp ~ 0.109998  # log(0.341^2 + 1); Meigel 2026 Suppl. Table 3.6: Vp total variability 34.1%
    etalq ~ 0.937901  # log(1.247^2 + 1); Meigel 2026 Suppl. Table 3.6: Q total variability 124.7%

    # No residual (observation) error: the Meigel 2026 simulations are
    # deterministic given the per-subject parameters (Online Supplement Sect.
    # 2.6, Pharmacokinetic model). A zero proportional error is encoded so the
    # model carries an explicit, documented error structure.
    propSd <- fixed(0); label("Proportional residual error; ZERO - the source simulates deterministically (fraction)")  # Meigel 2026: deterministic simulation, no residual error reported
  })

  model({
    # Individual PK parameters. Volumes and Q are raw allometric power laws of
    # body weight (the prefactor already absorbs any normalization, so there
    # is no /reference-weight term). Clearance is proportional to the
    # individual's absolute measured GFR and carries no eta of its own; its
    # variability enters through vc.
    vc <- exp(lvc + etalvc) * WT^cov_wt_vc
    vp <- exp(lvp + etalvp) * WT^cov_wt_vp
    q <- exp(lq + etalq) * WT^cov_wt_q

    # Absolute GFR in L/h from BSA-normalized mGFR (Online Supplement eq. 7:
    # GFR_abs = GFR_ref * BSA/1.73 * 60/1000). CL = ks_gfr * GFR_abs with the
    # reabsorbed fraction k_reabs = 0 (aminoglycosides are filtered and not
    # reabsorbed; Online Supplement eq. 1 and Sect. 2.1-2.2).
    gfrabs <- CRCL * (BSA / 1.73) * 0.06
    cl <- ks_gfr * gfrabs

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV model with first-order elimination (Online Supplement
    # eqs. 1-2). Dose (mg) enters central directly via the 30-min infusion set
    # on the event record.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, vc in L, so central/vc is mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
