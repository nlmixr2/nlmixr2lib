vanRij_2005_flumazenil <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order elimination for",
    "intravenous bolus 11C-flumazenil at tracer (PET) doses in patients",
    "with epilepsy or depression (van Rij 2005). Arterial plasma parent",
    "concentrations are decay-corrected to the time of injection, so the",
    "model carries no physical decay. Clearance is 20% lower in epilepsy and",
    "central volume rises linearly with body weight."
  )
  reference <- paste(
    "van Rij CM, Huitema ADR, Swart EL, Greuter HNJM, Lammertsma AA,",
    "van Loenen AC, Franssen EJF. Population plasma pharmacokinetics of",
    "11C-flumazenil at tracer concentrations. Br J Clin Pharmacol.",
    "2005;60(5):477-485. doi:10.1111/j.1365-2125.2005.02487.x."
  )
  vignette <- "vanRij_2005_flumazenil"
  units <- list(time = "min", dosing = "MBq", concentration = "MBq/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear deviation from 70 kg on the central volume,",
        "V1 * (1 + cov_wt_vc * (WT - 70)) (van Rij 2005 Methods, Model 3;",
        "Table 2 'V1, weight (%)' 0.55 per kg). Cohort mean 69.7 kg,",
        "median 75 kg, range 38-105 kg (Table 1). A weight effect on V2 was",
        "dropped at backward elimination."
      ),
      source_name = "WGT"
    ),
    DIS_EPILEPSY = list(
      description = "Epilepsy patient indicator (1 = epilepsy, 0 = non-epilepsy reference)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (depression patients in this cohort)",
      notes = paste(
        "van Rij 2005 'PROT is 0 for depression and 1 for epilepsy'",
        "(Methods, Model 2: theta1 * theta2^PROT). Enters as",
        "cov_dis_epilepsy_cl^DIS_EPILEPSY on CL. The reference cohort is the",
        "17 depression patients; 34 of the 51 patients had epilepsy",
        "(Table 1). The paper considered and rejected anticonvulsant",
        "comedication as the mechanism (Discussion)."
      ),
      source_name = "PROT"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened as Model 1, theta1 * theta2^SEX with SEX = 1 for female",
        "(same orientation as SEXF); not retained in the final model."
      ),
      source_name = "SEX"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened as Model 4, theta1 * (1 + theta2 * (AGE - 33)); not",
        "retained in the final model."
      ),
      source_name = "AGE"
    )
  )

  compartmentData <- list(
    central = list(analyte = "11C-flumazenil", units = "MBq", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "11C-flumazenil", units = "MBq", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 51L,
    n_studies = 1L,
    n_observations = 330L,
    age_range = "11-54 years",
    age_mean = "32.8 years (median 36)",
    weight_range = "38-105 kg",
    weight_mean = "69.7 kg (median 75)",
    height = "mean 171.7 cm (median 177, range 150-197)",
    sex_female_pct = 49.0,
    disease_state = paste(
      "34 patients with epilepsy and 17 with depression undergoing",
      "11C-flumazenil PET; no benzodiazepines for at least 1 week before",
      "the scan."
    ),
    dose_range = paste(
      "Single intravenous bolus of about 370 MBq 11C-flumazenil",
      "(1-4 ug flumazenil)."
    ),
    regions = "Netherlands (VU University Medical Center, Amsterdam)",
    notes = paste(
      "van Rij 2005 Table 1 and Methods. Retrospective data from successive",
      "PET studies, 1999-2003. Seven arterial samples per patient at 2.5,",
      "5, 10, 20, 30, 40 and 60 min; parent 11C-flumazenil in plasma by",
      "HPLC with radiometric detection, decay-corrected to injection time.",
      "NONMEM V, FOCE with interaction."
    )
  )

  ini({
    lcl <- log(1.53); label("Clearance in depression patients (L/min)") # Table 2 final model 'CL (mL min-1)' 1530 (COV 6.6%) -> 1.53 L/min
    lvc <- log(24.8); label("Central volume of distribution V1 at 70 kg (L)") # Table 2 final model 'V1 (x 1000 mL)' 24.8 (COV 3.8%)
    lvp <- log(27.3); label("Peripheral volume of distribution V2 (L)") # Table 2 final model 'V2 (x 1000 mL)' 27.3 (COV 5.4%)
    lq <- log(2.51); label("Intercompartmental clearance Q (L/min)") # Table 2 final model 'Q (mL min-1)' 2510 (COV 6.5%) -> 2.51 L/min

    cov_dis_epilepsy_cl <- 0.80; label("Multiplicative factor on CL for epilepsy patients (unitless)") # Table 2 'CL, type of disease' 0.80 (COV 8.6%); Methods Model 2 theta2^PROT
    cov_wt_vc <- 0.0055; label("Linear fractional change in V1 per kg from 70 kg (1/kg)") # Table 2 'V1, weight (%)' 0.55 (COV 27.1%) per kg; Methods Model 3 (1 + theta2 * (WGT - 70))

    etalcl ~ log(1 + 0.252^2) # Table 2 final model 'CoCL (%)' 25.2; omega^2 = log(1 + 0.252^2)
    etalvc ~ log(1 + 0.217^2) # Table 2 final model 'CoV1 (%)' 21.7; omega^2 = log(1 + 0.217^2)
    etalvp ~ log(1 + 0.316^2) # Table 2 final model 'CoV2 (%)' 31.6; omega^2 = log(1 + 0.316^2)
    etalq ~ log(1 + 0.209^2) # Table 2 final model 'CoQ (%)' 20.9; omega^2 = log(1 + 0.209^2)

    propSd <- 0.0816; label("Proportional residual error (fraction)") # Table 2 final model 'Proportional error (%)' 8.16 (COV 24.2%); Methods C = Chat * (1 + eps)
  })
  model({
    # Methods Model 2: CL = theta1 * theta2^PROT (PROT = 1 for epilepsy)
    # Methods Model 3: V1 = theta1 * (1 + theta2 * (WGT - 70))
    cl <- exp(lcl + etalcl) * cov_dis_epilepsy_cl^DIS_EPILEPSY
    vc <- exp(lvc + etalvc) * (1 + cov_wt_vc * (WT - 70))
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # MBq / L, decay-corrected to the time of injection
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
