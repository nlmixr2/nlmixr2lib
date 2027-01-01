Healy_2023_gabapentin <- function() {
  description <- "One-compartment population PK model for oral gabapentin in children aged 3 months to <18 years with chronic pain (Healy 2023), adapted from the Ouellet 2001 infant and child model and used for clinical trial simulations of a weight-banded titration regimen. First-order absorption with a lag time and a saturable, daily-dose-dependent relative bioavailability, apparent clearance proportional to absolute creatinine clearance and an apparent central volume linear in body weight."
  reference <- "Healy P, Verrest L, Felisi M, Ceci A, Della Pasqua O, on behalf of the GAPP Consortium. Dose rationale for gabapentin and tramadol in pediatric patients with chronic pain. Pharmacol Res Perspect. 2023;11(5):e01138. doi:10.1002/prp2.1138"
  vignette <- "Healy_2023_gabapentin_tramadol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "depot"

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance, absolute (NOT normalized to 1.73 m^2 body surface area)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Supplement Table S2 'CL = theta1 * CRCL (L/h)': CL/F is directly proportional to CRCL, with no centering value. The source cohort derived CRCL from serum creatinine with the Schwartz formula below 12 years and the Cockcroft-Gault formula from 12 years (Supplement, Demographic Characteristics). Main-text Table 1 tabulates the virtual cohort's CRCL as 173.7 mL/min (79.4-281.5), values that are only physiological per 1.73 m^2; the paper's simulated exposures (Table 3, Figure 1A) are reproduced only when that value is de-indexed by body surface area (CRCL x BSA / 1.73) before entering this equation, so supply the absolute value. See the vignette for the comparison.",
      source_name = "CRCL"
    ),
    DOSE_GABAPENTIN_MGD = list(
      description = "Total daily gabapentin dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the Supplement equation 1 dose-dependent bioavailability, F = (2340 * Dose / (3080 + Dose)) / Dose, here taken relative to its value at 900 mg/day (the lowest approved adult daily dose named in the Introduction). The DAILY dose, not the per-administration dose: with t.i.d. dosing the daily dose reproduces the dose trend of Table 3 and the per-administration dose does not. Constant within a titration step and updated when the daily dose changes; carry the value of the step on every record, dose and observation alike.",
      source_name = "Dose"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear (not allometric) term on the apparent central volume: V = (theta2 + theta3 * WT) * 2.05 (Supplement Table S2).",
      source_name = "WT"
    )
  )

  paper_specific_parameters <- c("ldmax_fdepot")

  compartmentData <- list(
    depot = list(analyte = "gabapentin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "gabapentin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    age_range = "3 months to <18 years (simulated target population)",
    age_median = "4.0 years (virtual cohort, Table 1)",
    weight_range = "4.5-76.6 kg (virtual cohort, Table 1)",
    weight_median = "15.1 kg (virtual cohort, Table 1)",
    disease_state = "Chronic (neuropathic) pain; the underlying Ouellet 2001 model was fitted to infants and children with epilepsy",
    dose_range = "5-63 mg/kg/day given t.i.d., titrated in five steps within two weight bands (5-15 kg: 7-63 mg/kg/day; >15 kg: 5-45 mg/kg/day; Table 2)",
    regions = "Virtual cohort built from NHANES (USA), CALIPER (Canada) and WHO child growth standards",
    notes = "No new clinical data were fitted. The authors took the Ouellet et al. (Epilepsy Res 2001;47:229-41) population PK model of gabapentin in infants and children with epilepsy, dropped its race effect, and used the Supplement Table S2 estimates to simulate the GABA-1 trial protocol in an 800-subject virtual cohort (two weight bands of 400; 94 subjects per simulated trial arm). Virtual-cohort demographics: main-text Table 1."
  )

  ini({
    # Supplement Table S2 'Parameter estimates of the final pharmacokinetic
    # model used in the simulation scenarios'. Values are the population
    # estimates; the 95% CI is in each comment.
    cov_crcl_cl <- 0.116
    label("Apparent clearance CL/F per mL/min of absolute creatinine clearance (L/h/(mL/min))") # Table S2 theta1, 'CL = theta1 * CRCL (L/h)' = 0.116 (0.110-0.122)
    lvc <- log(3.26)
    label("Intercept of the apparent central volume before the 2.05 multiplier (L)") # Table S2 theta2, 'V = (theta2 + theta3 * WT) * 2.05 (L)' = 3.26 (-0.68-7.20)
    cov_wt_vc <- 1.34
    label("Slope of the apparent central volume on body weight before the 2.05 multiplier (L/kg)") # Table S2 theta3 = 1.34 (1.13-1.55)
    lka <- log(1.24)
    label("First-order absorption rate constant (1/h)") # Table S2 theta4 = 1.24 (1.01-1.47), printed 'Ka (min-1)'; per hour, see vignette Assumptions
    ltlag <- log(0.181)
    label("Absorption lag time (h)") # Table S2 theta5, 'Tlag (h)' = 0.181 (0.106-0.256)

    # Supplement equation 1, F = (2340 * Dose / (3080 + Dose)) / Dose: fixed
    # constants of the printed equation, not Healy 2023 estimates.
    ldmax_fdepot <- fixed(log(2340))
    label("Dmax: maximal absorbed gabapentin amount per day (mg/day)") # Supplement equation 1, 2340
    lfdepot_dose50 <- fixed(log(3080))
    label("D50: daily dose at which absorption is 50% saturated (mg/day)") # Supplement equation 1, 3080

    # Inter-individual variability: Table S2 Omega1-Omega4, exponential
    # model (Supplement text), values taken as variances.
    etacov_crcl_cl ~ 0.088 # Table S2 'CL' Omega1 = 0.088
    etalvc ~ 0.094 # Table S2 'Vd' Omega2 = 0.094
    etalka ~ 0.185 # Table S2 'Ka' Omega3 = 0.185
    etaltlag ~ 0.626 # Table S2 'Tlag' Omega4 = 0.626

    # Residual variability: combined additive and proportional (Supplement
    # text); the additive term carries concentration units, so both are SDs.
    addSd <- 1.32
    label("Additive residual error (mg/L)") # Table S2 'Additive (ug/mL)' sigma1 = 1.32
    propSd <- 0.064
    label("Proportional residual error (fraction)") # Table S2 'Proportional' sigma2 = 0.064
  })
  model({
    # Table S2: CL = theta1 * CRCL, through the origin (CRCL in absolute
    # mL/min, so the slope is L/h per mL/min).
    cl <- cov_crcl_cl * CRCL * exp(etacov_crcl_cl)
    # Table S2: V = (theta2 + theta3 * WT) * 2.05. The 2.05 is a constant of
    # the printed equation, not a theta; the Supplement lists Ouellet's
    # covariates as weight and population (patients with epilepsy vs healthy
    # subjects) on volume.
    vc <- (exp(lvc) + cov_wt_vc * WT) * 2.05 * exp(etalvc)
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Supplement equation 1, F = (2340 * Dose / (3080 + Dose)) / Dose, which
    # the supplement calls the RELATIVE bioavailability, with Dose the daily
    # dose. CL/F already carries the absolute bioavailability, so F enters
    # relative to its value at a reference daily dose of 900 mg/day (the
    # lowest approved adult dose, Introduction). The paper prints no reference
    # dose; 900 mg/day is the maintainers' normalisation, chosen because it
    # reproduces Table 3 (see the vignette Assumptions).
    dmax_fdepot <- exp(ldmax_fdepot)
    d50_fdepot <- exp(lfdepot_dose50)
    fabs_dose <- dmax_fdepot / (d50_fdepot + DOSE_GABAPENTIN_MGD)
    fabs_ref <- dmax_fdepot / (d50_fdepot + 900)
    f(depot) <- fabs_dose / fabs_ref
    alag(depot) <- tlag

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
