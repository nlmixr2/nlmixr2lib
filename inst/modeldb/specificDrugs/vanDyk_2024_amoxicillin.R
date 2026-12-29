vanDyk_2024_amoxicillin <- function() {
  description <- paste(
    "Two-compartment population PK model for oral amoxicillin (administered as",
    "twice-daily co-amoxiclav dispersible tablets in 7:1, 4:1, and 14:1",
    "ratios) in African children aged 2 months to 6 years hospitalized with",
    "severe community-acquired pneumonia (PediCAP trial, interim analysis;",
    "n = 82). Absorption is sequential zero-order input of duration D1 into",
    "the depot (dose records must carry rate = -2) followed by first-order",
    "transfer ka to the central compartment; relative bioavailability F is",
    "fixed to 1. Apparent clearances (CL/F, Q/F) and volumes (Vc/F, Vp/F) are",
    "scaled allometrically by total body weight referenced to 8 kg (assumed",
    "theory-based exponents 0.75 and 1), and CL/F carries a sigmoidal Hill",
    "maturation function of postmenstrual age in weeks (PMA50 = 47.8 weeks,",
    "Hill = 9.05). Random effects are between-subject variability on CL/F and",
    "between-occasion variability on ka, D1, and F; residual error is combined",
    "proportional plus additive. The companion clavulanic acid model from the",
    "same PAGE 2024 poster is modellib('vanDyk_2024_clavulanicAcid').",
    sep = " "
  )
  reference <- paste(
    "van Dyk J, on behalf of the PediCAP trial team.",
    "Oral amoxicillin/clavulanate in paediatric patients with severe",
    "community acquired pneumonia: a popPK analysis from the PediCAP trial.",
    "PAGE 32 (2024) Abstr 11020 [www.page-meeting.org/?abstract=11020].",
    sep = " "
  )
  vignette <- "vanDyk_2024_amoxicillin_clavulanicAcid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "amoxicillin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "amoxicillin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amoxicillin", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor referenced to 8 kg (Poster Table 3 footnote:",
        "'Allometrically scaled for an 8 kg individual'; Abstract Results:",
        "'allometry was described using total body weight normalised to 8 kg').",
        "Exponents are not printed in the abstract or poster; theory-based",
        "exponents 0.75 (CL/F, Q/F) and 1 (Vc/F, Vp/F) are assumed. Poster",
        "Table 2 median 9.8 kg, range 4.1-22 kg (4:1 subgroup range 4.0-11.7 kg).",
        sep = " "
      ),
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Declared in WEEKS (not the register default of months) because",
        "Poster Table 3 reports PMA50 = 47.8 weeks and Figure 1 applies",
        "PMA^Hill / (PMA50^Hill + PMA^Hill) directly on CL/F. Gestational age",
        "derivation is not stated in the abstract or poster; Figure 3 places",
        "the birth reference line at approximately 9.2 months (~40 weeks)",
        "postmenstrual age, consistent with PAGE = 40 + postnatal_months * 4.345",
        "for term-born children.",
        sep = " "
      ),
      source_name = "PMA"
    ),
    OCC = list(
      description = "Dosing-occasion index: 1, 2, ... for the 1st, 2nd, ... dose",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_<param> ~ ... | OCC'",
        "for between-occasion variability on ka, D1, and F (Poster Table 3).",
        "rxode2 draws an occasion effect per subject and occasion only when at",
        "least one subject has two or more OCC levels; supply at least two",
        "occasions per subject (e.g. prior twice-daily dose OCC = 1 and",
        "sampled dose OCC = 2) and carry each dose's OCC down through its",
        "dosing interval.",
        sep = " "
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Tested on model parameters (Abstract Methods: 'The effect of age,",
        "creatinine clearance, co-amoxiclav formulation and food was tested on",
        "model parameters') and not retained in the final model.",
        sep = " "
      ),
      source_name = "creatinine clearance"
    ),
    FED = list(
      description = "Food status indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Tested on model parameters (Abstract Methods) and not retained in",
        "the final model.",
        sep = " "
      ),
      source_name = "food"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 82L,
    n_studies = 1L,
    n_observations = 376L,
    age_range = "2-61 months postnatal age (Poster Table 2; inclusion 2 months to 6 years)",
    age_median = "12 months (Poster Table 2; abstract reports 11.1 months, range 2.22-60.6)",
    weight_range = "4.1-22 kg (Poster Table 2 overall; 4:1 subgroup prints 4.0-11.7 kg; abstract 4.0-22 kg)",
    weight_median = "9.8 kg (Poster Table 2; abstract reports 8.3 kg)",
    weight_for_age_zscore = "-1.12 (-5.1 to 1.97) median (range) (Poster Table 2; abstract -1.18, range -5.61 to 3.09)",
    sex_female_pct = 42.7,
    disease_state = "Hospitalized children with severe community-acquired pneumonia (CAP) stepping down from >= 24 h IV antibiotics to oral co-amoxiclav dispersible tablets (PediCAP trial, ISRCTN63115131)",
    dose_range = "Twice-daily weight-banded oral co-amoxiclav dispersible tablets (7:1, 4:1, 14:1 ratios; Poster Table 1): daily amoxicillin dose 400-2000 mg/day (200-1000 mg per dose) across weight bands <6 to 20-<25 kg (abstract also lists a 25-<35 kg band at 1600 mg per dose)",
    regions = "Mozambique, South Africa, Uganda, Zambia, Zimbabwe",
    notes = paste(
      "Interim population PK analysis from the ongoing PediCAP randomized",
      "controlled trial (PediCAP-A 7:1 n = 43; PediCAP-B 4:1 n = 17, 14:1",
      "n = 22; total N = 82 in Poster Table 2, 47 [57%] male). Five blood",
      "samples over 6 h immediately prior to and following oral administration;",
      "HPLC-MS/MS assay with LOD 0.05 ug/mL for amoxicillin, M3 likelihood",
      "handling of BLQ data (Poster Methods). NONMEM v7.5.1 FOCE-I. Abstract",
      "reports N = 83 and 376 observations per drug under an earlier transit",
      "model with M6 BLQ handling; this model encodes the updated PAGE 2024",
      "poster Table 3 / Figure 1 parameterisation.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters for a mature 8 kg child (Poster Table 3, Amoxicillin).
    lcl <- log(10.2)
    label("Apparent clearance for a mature 8 kg child (L/h)") # Poster Table 3 'CL/F (L/h)' = 10.2 (95% CI 9.73-10.7)
    lvc <- log(12.5)
    label("Apparent central volume for an 8 kg child (L)") # Poster Table 3 'Vc/F (L)' = 12.5 (95% CI 11.9-13.5)
    lvp <- log(2.07)
    label("Apparent peripheral volume for an 8 kg child (L)") # Poster Table 3 'Vp/F (L)' = 2.07 (95% CI 1.92-2.27)
    lq <- log(0.342)
    label("Apparent intercompartmental clearance for an 8 kg child (L/h)") # Poster Table 3 'Q/F (L/h)' = 0.342 (95% CI 0.320-0.393)
    lka <- log(1.04)
    label("First-order absorption rate constant (1/h)") # Poster Table 3 'ka (h^-1)' = 1.04 (95% CI 0.952-1.14)
    ld1 <- log(1.04)
    label("Zero-order absorption input duration (h)") # Poster Table 3 'D1 (h)' = 1.04 (95% CI 0.995-1.10)
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability (fraction)") # Poster Table 3 'F (.)' = 1 FIX

    # Allometric exponents: Poster Table 3 marks CL/F, Vc/F, Vp/F, Q/F as
    # allometrically scaled for an 8 kg individual without printing exponents;
    # theory-based exponents 0.75 (clearances) and 1 (volumes) are assumed.
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of WT on CL/F; assumed theory-based value (unitless)") # Poster Table 3 footnote: allometrically scaled to 8 kg; exponent assumed 0.75
    cov_wt_q <- fixed(0.75)
    label("Allometric exponent of WT on Q/F; assumed theory-based value (unitless)") # Poster Table 3 footnote: allometrically scaled to 8 kg; exponent assumed 0.75
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of WT on Vc/F; assumed theory-based value (unitless)") # Poster Table 3 footnote: allometrically scaled to 8 kg; exponent assumed 1
    cov_wt_vp <- fixed(1)
    label("Allometric exponent of WT on Vp/F; assumed theory-based value (unitless)") # Poster Table 3 footnote: allometrically scaled to 8 kg; exponent assumed 1

    # Sigmoidal Hill maturation function on CL/F (Poster Figure 1 & Table 3).
    ltmat50 <- log(47.8)
    label("Postmenstrual age at 50% CL/F maturation, PMA50 (week)") # Poster Table 3 'PMA50 (weeks)' = 47.8 (95% CI 46.4-48.3)
    hill <- 9.05
    label("Hill coefficient of the CL/F maturation function (unitless)") # Poster Table 3 'Hill coefficient (.)' = 9.05 (95% CI 9.05-9.70)

    # Random effects (Poster Table 3). Reported as %CV; converted via
    # omega^2 = log(1 + CV^2).
    etalcl ~ 0.020524 # Poster Table 3 'CL/F' BSV = 14.4% CV (95% CI 12.6-16.0); log(1 + 0.144^2)
    etaiov_lka ~ 0.316342 | OCC # Poster Table 3 'ka' BOV = 61.0% CV (95% CI 53.1-61.5); log(1 + 0.610^2)
    etaiov_ld1 ~ 0.236880 | OCC # Poster Table 3 'D1' BOV = 51.7% CV (95% CI 40.3-51.9); log(1 + 0.517^2)
    etaiov_lfdepot ~ 0.132235 | OCC # Poster Table 3 'F' BOV = 37.6% CV (95% CI 36.3-42.3); log(1 + 0.376^2)

    # Combined proportional and additive residual error (Poster Table 3).
    propSd <- 0.161
    label("Proportional residual error (fraction)") # Poster Table 3 'Prop error (%)' = 16.1 (95% CI 14.4-17.8)
    addSd <- 0.103
    label("Additive residual error (mg/L)") # Poster Table 3 'Add error (mg/L)' = 0.103 (95% CI 0.084-0.103)
  })

  model({
    # 1. Derived size and maturation factors (Poster Figure 1 & Table 3).
    fsize_cl <- (WT / 8)^cov_wt_cl
    fsize_q <- (WT / 8)^cov_wt_q
    fsize_vc <- (WT / 8)^cov_wt_vc
    fsize_vp <- (WT / 8)^cov_wt_vp

    tmat50 <- exp(ltmat50)
    fmat <- PAGE^hill / (tmat50^hill + PAGE^hill)

    # 2. Individual PK parameters.
    cl <- exp(lcl + etalcl) * fsize_cl * fmat
    vc <- exp(lvc) * fsize_vc
    vp <- exp(lvp) * fsize_vp
    q <- exp(lq) * fsize_q
    ka <- exp(lka + etaiov_lka)
    d1 <- exp(ld1 + etaiov_ld1)
    fdepot <- exp(lfdepot + etaiov_lfdepot)

    # 3. Micro-constants.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (Poster Figure 1). Oral dose enters depot via zero-order
    #    input over duration D1 (dose records must carry rate = -2) and
    #    transfers to central at first-order rate ka.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Bioavailability and zero-order input duration.
    f(depot) <- fdepot
    dur(depot) <- d1

    # 6. Observation (mg / L = mg/L) and combined error model.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
