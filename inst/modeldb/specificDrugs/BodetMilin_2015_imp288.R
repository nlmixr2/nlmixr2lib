BodetMilin_2015_imp288 <- function() {
  description <- paste(
    "Two-compartment population PK model for the serum activity of the radiolabelled",
    "bivalent HSG hapten peptide IMP288 (111In or 177Lu) given 24 or 48 h after the bispecific",
    "antibody TF2 in pretargeted radioimmunotherapy of CEA-expressing metastatic lung cancer",
    "(Bodet-Milin 2015). Central volume proportional to body surface area; clearance a power",
    "function of the molar ratio of injected IMP288 to the TF2 still circulating at the time of",
    "IMP288 injection. Serum activity in MBq/L on the 177Lu scale. Typical-value model: the",
    "between-subject and residual variances were not reported.",
    sep = " "
  )
  reference <- paste(
    "Bodet-Milin C, Ferrer L, Rauscher A, Masson D, Rbah-Vidal L, Faivre-Chauvet A, Cerato E,",
    "Rousseau C, Hureaux J, Couturier O, Salaun PY, Goldenberg DM, Sharkey RM, Kraeber-Bodere F,",
    "Barbet J. Pharmacokinetics and Dosimetry Studies for Optimization of Pretargeted",
    "Radioimmunotherapy in CEA-Expressing Advanced Lung Cancer Patients. Front Med (Lausanne).",
    "2015;2:84. doi:10.3389/fmed.2015.00084",
    sep = " "
  )
  vignette <- "BodetMilin_2015_pretargeted_radioimmunotherapy"
  units <- list(time = "h", dosing = "MBq", concentration = "MBq/L")

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Central volume is directly proportional to BSA (Vc = volume per m^2 * BSA; Bodet-Milin",
        "2015 Table 5 footnote a). BSA formula not stated.",
        sep = " "
      ),
      source_name = "BSA"
    ),
    PRETARGET_MOLAR_RATIO = list(
      description = paste(
        "Molar ratio of injected IMP288 to the TF2 present in the circulation at the time of",
        "IMP288 injection",
        sep = " "
      ),
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "MR = injected IMP288 (nmol) / (TF2 serum concentration extrapolated to the IMP288",
        "injection time (nmol/L) * TF2 central volume (L)), both from the patient's TF2 PK fit",
        "(Bodet-Milin 2015 Methods 'Pharmacokinetics'). Constant within a session. Observed",
        "2.3-125.5 (Table 5). Use BodetMilin_2015_tf2 to compute it for a new regimen.",
        sep = " "
      ),
      source_name = "MR"
    )
  )

  compartmentData <- list(
    central = list(analyte = "IMP288 (radiolabelled)", units = "MBq", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "IMP288 (radiolabelled)", units = "MBq", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 8,
    n_studies = 1,
    age_range = "53-80 years (9 treated patients)",
    age_median = "65 years (9 treated patients)",
    sex_female_pct = 22.2,
    disease_state = paste(
      "CEA-expressing metastatic lung cancer (6 small-cell, 3 non-small-cell of 9 treated),",
      "after at least one (NSCLC) or two (SCLC) prior lines of therapy",
      sep = " "
    ),
    dose_range = paste(
      "IMP288 by 30-min i.v. infusion 24 or 48 h after TF2: 4.4 nmol/m^2 labelled with 185 MBq",
      "111In (imaging session S1) and, 7-8 days later, 24 nmol/m^2 labelled with 1.1 GBq/m^2",
      "177Lu (therapy session S2; median 2147 MBq, range 1641-3026)",
      sep = " "
    ),
    regions = "France (six centres; NCT01221675, EudraCT 200800603096)",
    notes = paste(
      "Bodet-Milin 2015 Table 3 (demographics of the 9 treated patients). 16 serum kinetics",
      "(8 patients x 111In and 177Lu sessions) fitted together; 111In activities were decay-",
      "corrected and converted to 177Lu-equivalent counts before fitting, assuming identical",
      "PK for the two labels. Fitted with the authors' in-house population PK software,",
      "validated against Monolix.",
      sep = " "
    )
  )

  ini({
    # Bodet-Milin 2015 Table 5, 'Population values / Estimation' row; the 'SD' row beneath it
    # is the estimation uncertainty (Table 5 footnote a). Table 5 labels k2,1 = 0.027 and
    # k1,2 = 0.019; only k(central->peripheral) = 0.019 with k(peripheral->central) = 0.027
    # reproduces the reported alpha / beta half-lives (3.4 / 28.9 h), so k2,1 is the
    # peripheral-to-central constant (as in Table 4).
    lcl <- log(1.42)
    label("IMP288 clearance at a molar ratio of 1, AS (L/h)") # Table 5 'AS' Estimation = 1.42 (SD 0.07); clearance = AS * MR^BS
    cov_pretarget_molar_ratio_cl <- 0.182
    label("Power exponent of the molar ratio on clearance, BS (unitless)") # Table 5 'BS' Estimation = 0.182 (SD 0.012)
    lk12 <- log(0.019)
    label("Central-to-peripheral rate constant (1/h)") # Table 5 'k1,2' Estimation = 0.019 (SD 0.002)
    lk21 <- log(0.027)
    label("Peripheral-to-central rate constant (1/h)") # Table 5 'k2,1' Estimation = 0.027 (SD 0.001)
    lvc <- log(6.38)
    label("Central volume per unit body surface area (L/m^2)") # Table 5 'Volume/m2' Estimation = 6.38 L/m2 (SD 0.27)

    # Residual error not reported; fixed at zero so the model is a typical-value predictor.
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)") # not reported in Bodet-Milin 2015
  })

  model({
    # Vc = volume/m^2 * BSA; clearance = AS * MR^BS; kel = clearance / Vc (Table 5 footnote a).
    vc <- exp(lvc) * BSA
    cl <- exp(lcl) * PRETARGET_MOLAR_RATIO^cov_pretarget_molar_ratio_cl
    kel <- cl / vc
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
