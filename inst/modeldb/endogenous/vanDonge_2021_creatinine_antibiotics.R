vanDonge_2021_creatinine_antibiotics <- function() {
  description <- paste(
    "Turnover model of serum creatinine (Scr) and creatinine clearance in",
    "extremely low birth weight (ELBW, <= 1000 g) neonates over the first",
    "6 weeks of life, refined to carry the effect of amikacin or vancomycin",
    "exposure (van Donge 2021, Int J Environ Res Public Health). Creatinine",
    "is produced at a constant zero-order rate and eliminated by a",
    "postnatal-age-dependent clearance CL(t) = CLBL + Emax * t^Hill /",
    "(t50^Hill + t^Hill) acting on a volume of distribution fixed at",
    "0.7 L/kg of current weight; Scr starts at an estimated concentration",
    "at birth. Gestational age raises Scr at birth and shortens t50,",
    "caesarean delivery shortens t50, daily ibuprofen lowers the baseline",
    "clearance, and antibiotic exposure (amikacin or vancomycin on a given",
    "day) lengthens t50 by about 30%, transiently lowering clearance and",
    "raising Scr. Amikacin and vancomycin are modelled only as daily",
    "exposure covariates; neither drug's PK is modelled. Model time is",
    "postnatal age in days.",
    sep = " "
  )
  reference <- paste(
    "van Donge T, Fuchs A, Leroux S, Pfister M, Rodieux F, Atkinson A,",
    "Giannoni E, Bielicki J, van den Anker J, Pfister M, Allegaert K.",
    "Amikacin or vancomycin exposure alters the postnatal serum creatinine",
    "dynamics in extreme low birth weight neonates.",
    "Int J Environ Res Public Health. 2021;18(2):662.",
    "doi:10.3390/ijerph18020662.",
    sep = " "
  )
  vignette <- "vanDonge_2021_creatinine_antibiotics"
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
        "Time-fixed. Power effects centred on the cohort median 26.56 weeks",
        "(Table 4 legend): exponent 1.35 on Scr at birth and -3.09 on t50.",
        "Cohort median [IQR] 27 [26, 28] weeks (Table 3)."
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
        "(Section 2.2, carried from the base model). The authors",
        "interpolated between birth weight and the recorded current",
        "weights. Cohort current weight median 920 g (IQR 790-1130)",
        "(Table 3)."
      ),
      source_name = "weight"
    ),
    DELIVERY_CAESAREAN = list(
      description = "Caesarean-section delivery indicator (1 = C-section, 0 = vaginal delivery)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (vaginal delivery)",
      notes = paste(
        "Time-fixed. MOD in Table 4 ('1 for C-section and 0 for vaginal",
        "delivery'); multiplies t50 by (1 - 0.271 * MOD). 68% of the",
        "cohort was delivered by caesarean section (Table 3)."
      ),
      source_name = "MOD"
    ),
    CONMED_IBUPROFEN = list(
      description = "Ibuprofen treatment indicator, per postnatal day (1 = treated that day, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ibuprofen)",
      notes = paste(
        "Time-varying ('IBU, ibuprofen exposure (1 for yes and 0 for no)',",
        "Table 4). Selects the factor (1 + 3.23) instead of (1 + 3.3) on",
        "CLBL (Table 4). 61% of the cohort received ibuprofen (Table 3)."
      ),
      source_name = "IBU"
    ),
    CONMED_AMIKACIN = list(
      description = "Amikacin exposure indicator, per postnatal day (1 = exposed that day, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no amikacin that day)",
      notes = paste(
        "Time-varying. OR-combined with CONMED_VANCOMYCIN in the model to",
        "form the single antibiotic exposure flag AB that the authors",
        "fitted (Table 4: 'AB, antibiotic exposure present (1 for yes and 0",
        "for no)'). 71% of the cohort received amikacin on at least one day",
        "(Table 3). No amikacin PK is modelled; it enters only as a daily",
        "exposure covariate."
      ),
      source_name = "amikacin exposure"
    ),
    CONMED_VANCOMYCIN = list(
      description = "Vancomycin exposure indicator, per postnatal day (1 = exposed that day, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no vancomycin that day)",
      notes = paste(
        "Time-varying. OR-combined with CONMED_AMIKACIN in the model to",
        "form the single antibiotic exposure flag AB that the authors",
        "fitted (Table 4). 72% of the cohort received vancomycin on at",
        "least one day (Table 3). No vancomycin PK is modelled; it enters",
        "only as a daily exposure covariate."
      ),
      source_name = "vancomycin exposure"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_INOTROPE = list(
      description = "Treatment with inotropic agents (disease-severity / sepsis marker)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened but not retained, carried from the base model: 'the need",
        "for treatment with inotropic agents [was] not [an] independent",
        "covariate in our model' (Discussion)."
      )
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
    n_subjects = 217L,
    n_studies = 1L,
    n_observations = 4026L,
    age_range = "postnatal age 0 to 42 days",
    gestational_age_range = "median 27 weeks (IQR 26-28)",
    weight_range = "birth weight median 830 g (IQR 720-910), all <= 1000 g; current weight median 920 g (IQR 790-1130)",
    sex_female_pct = 53,
    race_ethnicity = "Not reported (single Belgian NICU)",
    disease_state = paste(
      "Extremely low birth weight (<= 1000 g) neonates admitted to the",
      "neonatal intensive care unit; 68% delivered by caesarean section,",
      "61% treated with ibuprofen, and 77% exposed to either amikacin or",
      "vancomycin for suspected late-onset sepsis (Table 3)."
    ),
    dose_range = "n/a (endogenous creatinine; amikacin, vancomycin and ibuprofen exposure enter as daily yes/no covariates)",
    regions = "Belgium (University Hospitals Leuven NICU)",
    notes = paste(
      "Pooled dataset of 4026 enzymatic, IDMS-traceable serum creatinine",
      "observations (Roche) in 217 ELBW neonates, median 19 (IQR 14-24)",
      "observations per neonate (Table 3). Refines the base creatinine",
      "model of van Donge 2021 (Pediatr Nephrol; doi:10.1007/s00467-020-04749-3)",
      "by adding the amikacin/vancomycin exposure effect on t50. Fit in",
      "Monolix 2019R1 with log-normal IIV and a proportional residual error."
    )
  )

  ini({
    # Scr at birth, with the GA power effect; Table 4 legend 'Median
    # gestational age (GA) was set at 26.56 weeks'.
    lrbase <- log(0.631)
    label("Serum creatinine at birth for GA 26.56 weeks, Creabirth (mg/dL)") # Table 4 'Creabirth (mg/dL)' = 0.631 (RSE 1.95%)
    cov_ga_rbase <- 1.35
    label("Power exponent of GA/26.56 on Scr at birth (unitless)") # Table 4 'GA effect on Creabirth' = 1.35 (RSE 21.1%)

    lksyn <- log(4.11)
    label("Creatinine production rate, Kinproduction (mg/day)") # Table 4 'Kinproduction (mg/day)' = 4.11 (RSE 1.07%)

    # Clearance at postnatal age 0 (CLBL) and its ibuprofen factors. Table 4
    # prints CLBL_i = CLBL_pop * (1 + 3.3) without and CLBL_pop * (1 + 3.23)
    # with ibuprofen.
    lcl_pna0 <- log(0.0798)
    label("Baseline creatinine clearance before its ibuprofen factor, CLBL_pop (L/day)") # Table 4 'CLBL (L/day)' = 0.0798 (RSE 2.98%)
    cov_noibu_cl_pna0 <- 3.3
    label("Factor term on CLBL without ibuprofen, CLBL * (1 + 3.3) (unitless)") # Table 4 'IBU effect on CLBL (no/yes)' = 3.3 (RSE 1.36%)
    cov_conmed_ibuprofen_cl_pna0 <- 3.23
    label("Factor term on CLBL with ibuprofen, CLBL * (1 + 3.23) (unitless)") # Table 4 'IBU effect on CLBL (no/yes)' = 3.23 (RSE 1.85%)

    lcl_matspan <- log(0.995)
    label("Maximum additional creatinine clearance gained after birth, Emax (L/day)") # Table 4 'Emax (day-1)' = 0.995 (RSE 3.87%); Eq. 1 and Results give the unit as L/day ('day-1' label is a typo)
    lpna50 <- log(22.8)
    label("Postnatal age at half of Emax for GA 26.56 weeks, vaginal delivery, no antibiotic, t50 (day)") # Table 4 't50 (days)' = 22.8 (RSE 7.76%)
    cov_ga_pna50 <- -3.09
    label("Power exponent of GA/26.56 on t50 (unitless)") # Table 4 'GA effect on t50' = -3.09 (RSE 19%)
    cov_delivery_caesarean_pna50 <- -0.271
    label("Fractional change in t50 with caesarean delivery (unitless)") # Table 4 'MOD effect on t50' = -0.271 (RSE 30.3%)
    cov_ab_pna50 <- 0.305
    label("Fractional change in t50 under amikacin or vancomycin exposure (unitless)") # Table 4 'AB effect on t50 (yes)' = 0.305 (RSE 0.91%)
    hill <- 1.31
    label("Hill coefficient of the postnatal clearance increase (unitless)") # Table 4 'Hill' = 1.31 (RSE 4.76%)

    # Log-normal IIV; Table 4 'IIV (CV%)' column prints omega (SD) with CV%
    # in brackets, CV = sqrt(exp(omega^2) - 1), so the variance is omega^2.
    etalrbase ~ 0.065536 # Table 4 IIV 'Creabirth' omega = 0.256 [26% CV]; 0.256^2
    etalcl_pna0 ~ 0.075076 # Table 4 IIV 'CLBL' omega = 0.274 [28% CV]; 0.274^2
    etalpna50 ~ 0.201601 # Table 4 IIV 't50' omega = 0.449 [47% CV]; 0.449^2
    etahill ~ 0.226576 # Table 4 IIV 'Hill' omega = 0.476 [50% CV]; 0.476^2

    propSd <- 0.109
    label("Proportional residual error on serum creatinine (fraction)") # Table 4 'Proportional error' = 0.109 (RSE 1.27%) [11%]
  })

  model({
    # Model time is postnatal age in days (Eq. 1, 't reflects postnatal age').
    pna_d <- t

    rbase <- exp(lrbase + etalrbase) * (GA / 26.56)^cov_ga_rbase
    ksyn <- exp(lksyn)

    cl_pna0 <- exp(lcl_pna0 + etalcl_pna0) *
      (1 + cov_noibu_cl_pna0 * (1 - CONMED_IBUPROFEN) +
        cov_conmed_ibuprofen_cl_pna0 * CONMED_IBUPROFEN)
    cl_matspan <- exp(lcl_matspan)

    # Antibiotic exposure flag AB: receiving either amikacin or vancomycin on
    # this day, the logical OR of the two daily indicators (1 - (1-a)*(1-v)).
    ab <- 1 - (1 - CONMED_AMIKACIN) * (1 - CONMED_VANCOMYCIN)

    # t50 with its GA, caesarean-delivery and antibiotic covariate effects
    # (Table 4): t50_i = t50_pop * (GA/GAm)^-3.09 * (1 - 0.271*MOD) * (1 + 0.305*AB).
    pna50 <- exp(lpna50 + etalpna50) * (GA / 26.56)^cov_ga_pna50 *
      (1 + cov_delivery_caesarean_pna50 * DELIVERY_CAESAREAN) *
      (1 + cov_ab_pna50 * ab)
    hill_i <- hill * exp(etahill)

    # Eq. 1: CL(t) in L/day, Vd = 0.7 L/kg x current weight.
    cl <- cl_pna0 + cl_matspan * pna_d^hill_i / (pna50^hill_i + pna_d^hill_i)
    vc <- 0.7 * WT
    kel <- cl / vc

    # Turnover of Scr (mg/dL): the production rate (mg/day) is turned into a
    # concentration rate by dividing by Vd (L) and by 10 dL/L.
    d/dt(central) <- ksyn / (10 * vc) - kel * central
    central(0) <- rbase

    # Creatinine clearance in mL/min for reporting (1 L/day = 1000/1440 mL/min).
    crcl <- cl * 1000 / 1440

    Cc <- central
    Cc ~ prop(propSd)
  })
}
