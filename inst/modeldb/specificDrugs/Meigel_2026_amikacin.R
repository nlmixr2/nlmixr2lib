Meigel_2026_amikacin <- function() {
  description <- "In silico (meta-analysis-derived). Two-compartment intravenous PK model for amikacin in term-born pediatric patients (1 day to 12 years), from the aminoglycoside GFR-maturation study of Meigel 2026 (secondary analysis). Clearance is proportional to the individual's absolute measured GFR (CL = ks_gfr * mGFR); central and peripheral volumes and intercompartmental clearance are allometric power functions of body weight. Prefactors and exponents come from a weighted log-log meta-regression of 15 published pediatric amikacin popPK studies; between-subject variability on the volumes and Q is log-normal, and the simulations carry no residual (observation) error."
  reference <- "Meigel FJ, Alvarez-Elias AC, Hussein R, Fuertinger DH. Impact of kidney maturation on aminoglycoside exposure in term-born pediatric patients: an in silico study. Pediatr Nephrol. 2026. doi:10.1007/s00467-026-07420-5. Amikacin clearance-vs-GFR proportionality from Tod 1998; parameter meta-regression over 15 pediatric amikacin popPK studies (Online Supplement Sect. 3, 5)."
  vignette <- "Meigel_2026_aminoglycoside_gfr_maturation"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c("ks_gfr")

  compartmentData <- list(
    central = list(analyte = "amikacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amikacin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the allometric power scaling of Vc, Vp and Q (Meigel 2026 Online Supplement Sect. 2.5, 3.5: log(Parameter) = a + b*log(Weight)). No reference weight: the printed prefactor exp(a) already absorbs the normalization, so the scaling is the raw power law Parameter = exp(a) * WT^b.",
      source_name = "Weight"
    ),
    CRCL = list(
      description = "Measured glomerular filtration rate, BSA-normalized to 1.73 m^2 (51Cr-EDTA / inulin reference method)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Sole determinant of aminoglycoside clearance (Meigel 2026 Online Supplement Sect. 4). Converted to absolute GFR in L/h inside model() as CRCL * (BSA/1.73) * 0.06 (eq. 7). Age-specific mGFR percentiles from Smeets 2022 and Piepsz 2006.",
      source_name = "mGFR"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "De-normalizes CRCL to an absolute GFR in L/h (eq. 7). Meigel 2026 computes BSA from weight and height with the Haycock formula (eq. 6): BSA = 0.024265 * Height(cm)^0.3964 * Weight(kg)^0.5378.",
      source_name = "BSA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10000L,
    n_studies = 15L,
    age_range = "1 day to 12 years postnatal age (term-born). Same ten age-homogeneous virtual cohorts as the gentamicin analysis.",
    weight_range = "WHO-growth-standard weights; cohort medians 3.3 kg (neonates) to 32.9 kg (older children) (Table 1).",
    sex_female_pct = 50,
    race_ethnicity = "Not applicable (virtual population from WHO growth standards).",
    disease_state = "Simulated term-born pediatric patients with normal renal maturation.",
    dose_range = "Guideline weight-based intravenous amikacin once daily as a 30-minute infusion ('Blue Book' / Dutch Pediatric Formulary); simulated over 10 days.",
    regions = "Not applicable (in silico).",
    notes = "Secondary analysis of Meigel 2026. Structural PK parameters (Vc, Vp, Q) from weighted log-log meta-regression of 15 published pediatric amikacin popPK studies (Online Supplement Sect. 3.6, amikacin rows); mGFR-to-clearance proportionality ks_gfr from digitized clearance-vs-GFR data (Tod 1998), corrected for the Cockcroft-Gault overestimation of 51Cr-EDTA clearance (Jonsson 2020, factor 1.309). Deterministic simulation with log-normal IIV on the PK parameters only; no residual error."
  )

  ini({
    # Structural PK parameters from the meta-regression (Meigel 2026 Online
    # Supplement Sect. 3.6 'Results Summary', amikacin rows): prefactor exp(a)
    # and exponent b of log(Parameter) = a + b*log(Weight).
    lvc <- log(0.529); label("Central-volume allometric prefactor exp(a); WT in kg (L)")  # Meigel 2026 Suppl. Table 3.6: Vc amikacin prefactor 0.529
    lvp <- log(0.424); label("Peripheral-volume allometric prefactor exp(a); WT in kg (L)")  # Meigel 2026 Suppl. Table 3.6: Vp amikacin prefactor 0.424
    lq <- log(0.012); label("Intercompartmental-clearance allometric prefactor exp(a); WT in kg (L/h)")  # Meigel 2026 Suppl. Table 3.6: Q amikacin prefactor 0.012

    cov_wt_vc <- 0.823; label("Allometric exponent on WT for Vc (unitless)")  # Meigel 2026 Suppl. Table 3.6: Vc amikacin exponent 0.823
    cov_wt_vp <- 1.01; label("Allometric exponent on WT for Vp (unitless)")  # Meigel 2026 Suppl. Table 3.6: Vp amikacin exponent 1.01
    cov_wt_q <- 1.86; label("Allometric exponent on WT for Q (unitless)")  # Meigel 2026 Suppl. Table 3.6: Q amikacin exponent 1.86

    # Clearance-to-GFR proportionality: K_{S,1} = 0.6175 (OLS slope, Tod 1998)
    # times the Cockcroft-Gault/51Cr-EDTA bias correction K_{S,2} = 1.309
    # (Jonsson 2020): 0.6175 * 1.309 = 0.8083 ~ 0.8086. Held fixed.
    ks_gfr <- fixed(0.8086); label("Clearance-to-GFR proportionality constant (unitless)")  # Meigel 2026 Suppl. Table 5.4: K_S amikacin 80.86%

    # Between-subject variability from the 'Total Variability [%]' column
    # (Online Supplement Sect. 3.6), read as log-normal CV: omega^2 =
    # log(CV^2 + 1). The amikacin Vp total variability is printed to low
    # precision ('33.') and is taken as 33.0%; see the vignette Assumptions
    # and deviations. Etas independent (no covariances reported).
    etalvc ~ 0.103391  # log(0.330^2 + 1); Meigel 2026 Suppl. Table 3.6: Vc total variability 33.0%
    etalvp ~ 0.103391  # log(0.330^2 + 1); Meigel 2026 Suppl. Table 3.6: Vp total variability '33.' (read as 33.0%)
    etalq ~ 0.465628  # log(0.770^2 + 1); Meigel 2026 Suppl. Table 3.6: Q total variability 77%

    # Deterministic simulation: no residual (observation) error.
    propSd <- fixed(0); label("Proportional residual error; ZERO - the source simulates deterministically (fraction)")  # Meigel 2026: deterministic simulation, no residual error reported
  })

  model({
    vc <- exp(lvc + etalvc) * WT^cov_wt_vc
    vp <- exp(lvp + etalvp) * WT^cov_wt_vp
    q <- exp(lq + etalq) * WT^cov_wt_q

    # Absolute GFR (L/h) from BSA-normalized mGFR; CL = ks_gfr * GFR_abs with
    # the reabsorbed fraction k_reabs = 0 (Online Supplement eqs. 1, 7).
    gfrabs <- CRCL * (BSA / 1.73) * 0.06
    cl <- ks_gfr * gfrabs

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
