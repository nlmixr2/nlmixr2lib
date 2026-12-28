vanDonge_2021_creatinine <- function() {
  description <- paste(
    "Turnover model of serum creatinine (Scr) and creatinine clearance in",
    "extremely low birth weight (ELBW, <= 1000 g) neonates over the first",
    "6 weeks of life (van Donge 2021). Creatinine is produced at a constant",
    "zero-order rate and eliminated by a postnatal-age-dependent clearance",
    "CL(t) = CLBL + Emax * t^Hill / (t50^Hill + t^Hill) acting on a",
    "volume of distribution fixed at 0.7 L/kg of current weight; Scr starts",
    "at an estimated concentration at birth. Gestational age raises Scr at",
    "birth and shortens t50, caesarean delivery shortens t50, and daily",
    "ibuprofen treatment lowers the baseline clearance by about 5%.",
    "Model time is postnatal age in days.",
    sep = " "
  )
  reference <- paste(
    "van Donge T, Allegaert K, Gotta V, Smits A, Levtchenko E, Mekahli D,",
    "van den Anker J, Pfister M.",
    "Characterizing dynamics of serum creatinine and creatinine clearance in",
    "extremely low birth weight neonates during the first 6 weeks of life.",
    "Pediatr Nephrol. 2021;36(3):649-659.",
    "doi:10.1007/s00467-020-04749-3.",
    sep = " "
  )
  vignette <- "vanDonge_2021_creatinine"
  units <- list(
    time = "day (postnatal age, PNA)",
    dosing = "n/a (no exogenous dosing; endogenous creatinine model)",
    concentration = "mg/dL (serum creatinine)"
  )

  covariateData <- list(
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed. Power effects centred on the cohort median 26.73 weeks",
        "(Table 2 legend): exponent 1.6 on Scr at birth and -2.35 on t50.",
        "Cohort median [IQR] 27 [25, 28] weeks (Table 1)."
      ),
      source_name = "GA"
    ),
    WT = list(
      description = "Current body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. Sets the volume of distribution Vd = 0.7 L/kg * WT",
        "(Eq. 4). The authors linearly interpolated between birth weight",
        "and the recorded current weights; birth weight was used when no",
        "current weight was recorded (Methods, Model development)."
      ),
      source_name = "weight"
    ),
    DELIVERY_CAESAREAN = list(
      description = "Caesarean-section delivery indicator (1 = C-section, 0 = vaginal delivery)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (vaginal delivery)",
      notes = paste(
        "Time-fixed. MOD in Table 2 ('1 for C-section and 0 for vaginal",
        "delivery'); multiplies t50 by (1 - 0.24 * MOD). 65% of the cohort",
        "was delivered by C-section (Table 1)."
      ),
      source_name = "MOD"
    ),
    CONMED_IBUPROFEN = list(
      description = "Ibuprofen treatment indicator, per postnatal day (1 = treated that day, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ibuprofen)",
      notes = paste(
        "Time-varying ('ibuprofen treatment (yes/no per day)', Results).",
        "Selects the factor (1 + 2.55) instead of (1 + 2.73) on CLBL",
        "(Table 2). 64% of the cohort received ibuprofen (Table 1), dosed",
        "per label at 10 mg/kg then 5 mg/kg/day every 24 h for two to four",
        "further days (Discussion)."
      ),
      source_name = "IBU"
    )
  )

  covariatesDataExcluded <- list(
    WT_BIRTH = list(
      description = "Birth weight",
      units = "kg",
      type = "continuous",
      notes = "Screened (stepwise forward/backward, p < 0.05) but not retained in the final model; birth weight enters only through the interpolated current weight that sets Vd."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained in the final model (Methods, Model development; Table 2)."
    ),
    CONMED_INOTROPE = list(
      description = "Treatment with inotropic agents (disease-severity marker)",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained: 'the need for treatment with inotropic agents [was] not [a] significant covariate' (Discussion)."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "creatinine",
      units = "mg/dL",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 148L,
    n_studies = 1L,
    n_observations = 2814L,
    age_range = "postnatal age 0 to 42 days",
    gestational_age_range = "median 27 weeks (IQR 25-28)",
    weight_range = "birth weight median 820 g (IQR 710-900), all <= 1000 g; current weight median 920 g (IQR 795-1105)",
    sex_female_pct = 57,
    race_ethnicity = "Not reported (single Belgian NICU)",
    disease_state = paste(
      "Extremely low birth weight (<= 1000 g) neonates admitted to the",
      "neonatal intensive care unit; 65% delivered by caesarean section,",
      "86% exposed to antenatal betamethasone, 64% treated with ibuprofen",
      "and 51% with inotropic agents (Table 1)."
    ),
    dose_range = "n/a (endogenous creatinine; ibuprofen exposure enters as a daily yes/no covariate)",
    regions = "Belgium (University Hospitals Leuven NICU, July 2007 - August 2011)",
    notes = paste(
      "Retrospective data, median 20 (IQR 14-25) enzymatic, IDMS-traceable",
      "Scr observations per neonate (Roche Cobas c702). Ten of 158 neonates",
      "were excluded for missing GA or MOD. External evaluation in 69 ELBW",
      "neonates (1212 Scr, June 2015 - March 2017). Fit in Monolix 2019R1",
      "with log-normal IIV and a proportional residual error."
    )
  )

  ini({
    # Scr at birth, Eq. 2; Table 2 legend 'Median GA was set at 26.73 weeks'.
    lrbase <- log(0.597); label("Serum creatinine at birth for GA 26.73 weeks, Creabirth (mg/dL)") # Table 2 'Creabirth (mg/dl)' = 0.597 (RSE 2.31%)
    e_ga_rbase <- 1.6; label("Power exponent of GA/26.73 on Scr at birth (unitless)") # Table 2 'GA effect on Creabirth' = 1.6 (RSE 21.6%)

    lksyn <- log(3.55); label("Creatinine production rate, kinproduction (mg/day)") # Table 2 'Kinproduction (mg/day)' = 3.55 (RSE 1.44%)

    # Clearance at postnatal age 0 (CLBL) and its ibuprofen factors. Table 2
    # prints the relationship CLBL_i = CLBL_pop * (1 + 2.73) without and
    # CLBL_pop * (1 + 2.55) with ibuprofen.
    lcl_pna0 <- log(0.075); label("Baseline creatinine clearance before its ibuprofen factor, CLBL_pop (L/day)") # Table 2 'CLBL (L/day)' = 0.075 (RSE 3.95%)
    e_noibu_cl_pna0 <- 2.73; label("Factor term on CLBL without ibuprofen, CLBL * (1 + 2.73) (unitless)") # Table 2 'IBU effect on CLBL (no/yes)' = 2.73 (RSE 0.29%)
    e_conmed_ibuprofen_cl_pna0 <- 2.55; label("Factor term on CLBL with ibuprofen, CLBL * (1 + 2.55) (unitless)") # Table 2 'IBU effect on CLBL (no/yes)' = 2.55 (RSE 0.61%)

    lcl_matspan <- log(0.874); label("Maximum additional creatinine clearance gained after birth, Emax (L/day)") # Table 2 'Emax (day-1)' = 0.874 (RSE 0.36%); Eq. 4 and Results text give the unit as L/day
    lpna50 <- log(21.1); label("Postnatal age at half of Emax for GA 26.73 weeks, vaginal delivery, t50 (day)") # Table 2 't50 (days)' = 21.1 (RSE 8.72%)
    e_ga_pna50 <- -2.35; label("Power exponent of GA/26.73 on t50 (unitless)") # Table 2 'GA effect on t50' = -2.35 (RSE 36.3%)
    e_delivery_caesarean_pna50 <- -0.24; label("Fractional change in t50 with caesarean delivery (unitless)") # Table 2 'MOD effect on t50' = -0.24 (RSE 47%)
    hill <- 1.31; label("Hill coefficient of the postnatal clearance increase (unitless)") # Table 2 'Hill' = 1.31 (RSE 4.79%)

    # Log-normal IIV; Table 2 'IIV' column prints omega (SD) with CV% in
    # brackets, CV = sqrt(exp(omega^2) - 1), so the variance is omega^2.
    etalrbase ~ 0.063504 # Table 2 IIV 'Creabirth' omega = 0.252 [25.6% CV]; 0.252^2
    etalcl_pna0 ~ 0.065025 # Table 2 IIV 'CLBL' omega = 0.255 [25.9% CV]; 0.255^2
    etalpna50 ~ 0.2401 # Table 2 IIV 't50' omega = 0.49 [52% CV]; 0.49^2
    etahill ~ 0.231361 # Table 2 IIV 'Hill' omega = 0.481 [51% CV]; 0.481^2

    propSd <- 0.11; label("Proportional residual error on serum creatinine (fraction)") # Table 2 'Proportional error' = 0.11 (RSE 1.5%) [11%]
  })

  model({
    # Model time is postnatal age in days (Eq. 4, 't is the time after birth').
    pna_d <- t

    rbase <- exp(lrbase + etalrbase) * (GA / 26.73)^e_ga_rbase
    ksyn <- exp(lksyn)

    cl_pna0 <- exp(lcl_pna0 + etalcl_pna0) *
      (1 + e_noibu_cl_pna0 * (1 - CONMED_IBUPROFEN) +
        e_conmed_ibuprofen_cl_pna0 * CONMED_IBUPROFEN)
    cl_matspan <- exp(lcl_matspan)
    pna50 <- exp(lpna50 + etalpna50) * (GA / 26.73)^e_ga_pna50 *
      (1 + e_delivery_caesarean_pna50 * DELIVERY_CAESAREAN)
    hill_i <- hill * exp(etahill)

    # Eq. 4: CL(t) in L/day, Vd = 0.7 L/kg x current weight.
    cl <- cl_pna0 + cl_matspan * pna_d^hill_i / (pna50^hill_i + pna_d^hill_i)
    vc <- 0.7 * WT
    kel <- cl / vc

    # Eq. 3 with the state as Scr in mg/dL: the production rate (mg/day) is
    # turned into a concentration rate by dividing by Vd (L) and by 10 dL/L.
    d/dt(central) <- ksyn / (10 * vc) - kel * central
    central(0) <- rbase

    # Creatinine clearance in mL/min for reporting (1 L/day = 1000/1440 mL/min).
    crcl <- cl * 1000 / 1440

    Cc <- central
    Cc ~ prop(propSd)
  })
}
