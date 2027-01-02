Wilson_2024_phenoxymethylpenicillin <- function() {
  description <- "Two-compartment population PK model with first-order oral absorption for phenoxymethylpenicillin (penicillin-V) given alone or boosted with probenecid 500 mg four times daily in healthy adult volunteers (Wilson 2024). Oral dose enters a depot (Ka), the total-drug central compartment (V/F) exchanges with a small peripheral compartment through rate constants K23 / K32, and apparent clearance switches from CL1/F without probenecid to CL2/F with probenecid (binary covariate). Free concentration is total times the observed mean free fraction (18.6%). Fitted with the Pmetrics non-parametric adaptive grid (NPAG); the paper reports only the population medians, so this is a typical-value model with no between-subject variability or residual error."
  reference <- "Wilson RC, Riezk A, Arkell P, Ming D, Armiger R, Latham V, Gilchrist MJ, Martson AG, Hope WW, Holmes AH, Rawson TM. Towards pharmacokinetic boosting of phenoxymethylpenicillin (penicillin-V) using probenecid for the treatment of bacterial infections. Sci Rep. 2024;14:16762. doi:10.1038/s41598-024-67354-6"
  vignette <- "Wilson_2024_phenoxymethylpenicillin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "depot"

  covariateData <- list(
    CONMED_PROBENECID = list(
      description = "Probenecid co-administration indicator (1 = penicillin-V taken with probenecid 500 mg four times daily, 0 = penicillin-V alone)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Wilson 2024 Supplementary 1A: Ke = (Cl1 * (1 - PBC) + Cl2 * PBC) / V, with Cl2 applying 'when administered alongside probenecid'. Probenecid 500 mg was taken orally four times daily alongside every penicillin-V dose of the intervention visit (six doses, 6-hourly). Crossover design, so the indicator is per-visit (time-varying within subject across visits separated by a >= 7-day washout). The indicator does not scale with probenecid dose or concentration; only the 500 mg four-times-daily regimen was studied.",
      source_name = "PBC"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "phenoxymethylpenicillin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Compartment X(1) of Wilson 2024 Equation 1 / Supplementary 1A ('Bolus'); the oral tablet dose enters here and transfers to the central compartment at rate Ka."
    ),
    central = list(
      analyte = "phenoxymethylpenicillin (total)",
      units = "mg",
      specimen = "serum",
      verified = TRUE,
      notes = "Compartment X(2) ('Total') of Wilson 2024 Equation 2 / Supplementary 1A. Output equation Y(1) = X(2) / V is the total serum penicillin-V concentration the model was fitted to; clearance acts here."
    ),
    peripheral1 = list(
      analyte = "phenoxymethylpenicillin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Compartment X(3) ('Peripheral') of Wilson 2024 Equation 3 / Supplementary 1A, exchanging with the central compartment through K23 / K32. Unobserved."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 2L,
    age_range = "adults over 18 years; mean 53 years (SD 17)",
    weight_range = "mean 72 kg (SD 9)",
    height = "mean 171.5 cm (SD 7.8)",
    sex_female_pct = 45,
    disease_state = "Healthy volunteers with eGFR > 90 mL/min/1.73 m2 who had previously taken a penicillin; no active infection, no gout, no interacting medication.",
    renal_function = "Creatinine mean 68 umol/L (SD 7); CKD-EPI eGFR median 98 mL/min/1.73 m2 (IQR 94-115).",
    albumin = "Mean 41 g/L (SD 2).",
    dose_range = "Penicillin-V 250 mg (n = 5), 500 mg (n = 10) or 750 mg (n = 5) orally four times daily (6-hourly) for six doses, with and without probenecid 500 mg four times daily in randomised crossover order.",
    regions = "United Kingdom (Imperial College NIHR Clinical Research Facility, Hammersmith Hospital, London)",
    notes = "Demographics from Wilson 2024 Table 1 (ADDPROPEN crossover study, December 2021 - June 2022). Serum sampled 45 and 180 min after the observed 6th dose of each visit; total and free (ultrafiltration) penicillin-V by LC-MS/MS (LLOQ 0.01 mg/L). For the population model these sparse data were pooled with rich penicillin-V-alone data from an earlier healthy-volunteer study (Rawson 2021, Open Forum Infect Dis, doi:10.1093/ofid/ofab573); the pooled cohort size is not stated, so n_subjects = 20 is the new-study cohort only. Fitted with Pmetrics NPAG."
  )

  ini({
    # Structural parameters: Wilson 2024 Supplementary 1B, population
    # 'Median' column of the Pmetrics NPAG final model. Clearances and
    # volume are apparent (divided by the unestimated oral bioavailability F).
    lka <- log(1.154)
    label("Absorption rate constant Ka (1/h)") # Supplementary 1B 'Ka (hr-1)' median 1.154 (95% CrI 0.942-1.356)
    lvc <- log(26.510)
    label("Apparent central volume V/F (L)") # Supplementary 1B 'V/F (L)' median 26.510 (95% CrI 14.858-39.471)
    lcl_mono <- log(63.148)
    label("Apparent clearance CL1/F, penicillin-V alone (L/h)") # Supplementary 1B 'Cl1/F (L/hr)' median 63.148 (95% CrI 54.757-68.229)
    lcl_combo <- log(21.792)
    label("Apparent clearance CL2/F, penicillin-V with probenecid (L/h)") # Supplementary 1B 'Cl2/F (L/hr)' median 21.792 (95% CrI 16.186-30.515)
    lk12 <- log(0.004)
    label("Central-to-peripheral rate constant K23 (1/h)") # Supplementary 1B 'K23 (hr-1)' median 0.004 (95% CrI 0.001-0.251)
    lk21 <- log(8.315)
    label("Peripheral-to-central rate constant K32 (1/h)") # Supplementary 1B 'K32 (hr-1)' median 8.315 (95% CrI 3.065-9.79)

    # Free fraction: observed, not estimated by the model. Results 'Primary
    # outcome': 'The mean (SD) free fraction of penicillin-V in this study was
    # observed to be 18.6 (1.7) %'; the PTA simulations computed free
    # concentration 'from the mean population free fraction'.
    fu <- fixed(0.186)
    label("Fraction unbound of penicillin-V in serum (fraction)") # Results 'Primary outcome', mean free fraction 18.6%
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    # Supplementary 1A: Ke = (Cl1 * (1 - PBC) + Cl2 * PBC) / V
    cl <- exp(lcl_mono) * (1 - CONMED_PROBENECID) + exp(lcl_combo) * CONMED_PROBENECID
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- cl / vc

    # Wilson 2024 Equations 1-3 (X(1) = depot, X(2) = central, X(3) = peripheral1)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Output equation Y(1) = X(2) / V: total serum concentration.
    Cc <- central / vc
    # Free serum concentration used for the fT > MIC target attainment.
    Cc_unbound <- Cc * fu
  })
}
