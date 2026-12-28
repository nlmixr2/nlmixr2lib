Matar_2013_amikacin <- function() {
  description <- paste(
    "Two-compartment IV population PK model for amikacin in 56 critically",
    "ill adult Kuwaiti (Arab) ICU patients (Matar 2013, nonparametric NPAG",
    "fit in MM-USCPACK), parameterised in micro-constants: a central volume",
    "per kg body weight, two distribution rate constants and an elimination",
    "rate constant proportional to creatinine clearance (nonrenal",
    "elimination fixed to zero). The NPAG discrete joint density is",
    "approximated by independent log-normal marginals centred on the",
    "published medians with variances matched to the published CV%.",
    "Residual error is the fixed assay-error polynomial, a linear sum of",
    "additive and proportional terms.",
    sep = " "
  )
  reference <- paste(
    "Matar KM, Al-lanqawi Y, Abdul-Malek K, Jelliffe R.",
    "Amikacin population pharmacokinetics in critically ill Kuwaiti patients.",
    "Biomed Res Int. 2013;2013:202818. doi:10.1155/2013/202818.",
    "PMID: 23484093; PMCID: PMC3581152.",
    sep = " "
  )
  vignette <- "Matar_2013_amikacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "amikacin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "amikacin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The central volume is estimated per kg (Vc in L/kg; Matar 2013",
        "Sect. 2.7 and Table 2), so vc = Vc * WT (linear, exponent 1, no",
        "reference weight). Cohort mean 72.6 kg (range 50-110; Table 1)."
      ),
      source_name = "weight"
    ),
    CRCL = list(
      description = paste(
        "Creatinine clearance estimated from serum creatinine by the",
        "MM-USCPACK software (Matar 2013 Sect. 2.7, citing ref 8)."
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the elimination rate constant linearly with no intercept,",
        "kel = knr + ks * CRCL with knr fixed to 0 (Eq. 2). Table 1 reports",
        "the column in mL/min (mean 75.06, range 7.81-177.10). MM-USCPACK",
        "estimates creatinine clearance by the Jelliffe method, which its",
        "authors usually express per 1.73 m^2; the paper does not say",
        "whether the values were BSA-normalised, so the units are kept as",
        "printed. Serum creatinine mean 1.50 mg/dL (0.60-6.26). Whether the",
        "column was time-varying in the fit is not stated."
      ),
      source_name = "CLcr"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Entered into MM-USCPACK (Sect. 2.7) but used only through the creatinine clearance estimate; not a separate covariate on any parameter. Mean 57.4 years (19-90; Table 1)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Entered into MM-USCPACK (Sect. 2.7) but used only through the creatinine clearance estimate. Mean 166.2 cm (148-182; Table 1)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Entered into MM-USCPACK (Sect. 2.7) but used only through the creatinine clearance estimate. 24 of 56 female (Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Used only to estimate CRCL (Sect. 2.7). Mean 1.50 mg/dL (0.60-6.26; Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 56L,
    n_studies = 1L,
    age_range = "19-90 years (mean 57.4)",
    weight_range = "50-110 kg (mean 72.6)",
    height_range = "148-182 cm (mean 166.2)",
    sex_female_pct = 42.9,
    race_ethnicity = "Kuwaiti (Arab)",
    disease_state = paste(
      "Critically ill adults in the intensive care unit receiving amikacin:",
      "septicaemia (23), pneumonia (6) and severe trauma (27)."
    ),
    dose_range = paste(
      "Amikacin 500 mg every 12 h as a 5-min IV infusion (the standard",
      "Kuwaiti regimen; Sect. 2.3)."
    ),
    regions = "Kuwait (Al-Amiri Hospital ICU, December 2008 to October 2010)",
    renal_function = "Creatinine clearance 75.06 mL/min (range 7.81-177.10); serum creatinine 1.50 mg/dL (0.60-6.26) (Table 1).",
    n_concentrations = 331L,
    notes = paste(
      "Routine TDM data: 85 peaks (1 h after the start of the infusion) and",
      "246 troughs (within 30 min before a dose). NPAG (MM-USCPACK) from a",
      "uniform prior over 40009 grid points; converged at cycle 669 with 27",
      "support points, log-likelihood -777.4437 (Sect. 3.2). The marginal",
      "densities of ks and Vc look bimodal (Fig. 1): a minor ks mode near",
      "0.033-0.039 and a minor Vc mode near 0.36 L/kg. Independent",
      "log-normal marginals cannot carry that shape or the reported",
      "Vc-ks correlation (r^2 = 0.44, Fig. 5)."
    )
  )

  ini({
    # Structural PK -- Matar 2013 Table 2 MEDIAN column. Figure 2 compares
    # population predictions from the mean and from the median parameter
    # vectors: the medians track the data (observed = 1.05 x predicted - 0.8,
    # ME 0.29, MSE 35.08) while the means underpredict (observed = 1.57 x
    # predicted + 0.53, ME -3.71, MSE 55.89). The means are listed in the
    # vignette's source trace.
    lkel_renal <- log(0.002576); label("Renal elimination rate constant per unit creatinine clearance, ks (1/h/(mL/min))") # Table 2: ks median 0.002576 (mean 0.004045, SD 0.007054, CV 174.389%)
    lk12 <- log(0.584539); label("Central-to-peripheral rate constant (1/h)") # Table 2: k12 median 0.584539 (mean 2.21207, SD 5.5061, CV 248.912%)
    lk21 <- log(0.23237); label("Peripheral-to-central rate constant (1/h)") # Table 2: k21 median 0.23237 (mean 1.43121, SD 2.7957, CV 195.338%)
    lvc <- log(0.218929); label("Central volume per kg body weight (L/kg)") # Table 2: Vc median 0.218929 (mean 0.23012, SD 0.08658, CV 37.6236%)

    # IIV -- log-normal variances matched to the Table 2 CV%:
    # omega^2 = log(1 + (CV/100)^2). No covariance matrix is printed; the
    # etas are independent.
    etalkel_renal ~ 1.39653 # Table 2: ks CV 174.389%; log(1 + 1.74389^2)
    etalk12 ~ 1.973486 # Table 2: k12 CV 248.912%; log(1 + 2.48912^2)
    etalk21 ~ 1.57188 # Table 2: k21 CV 195.338%; log(1 + 1.95338^2)
    etalvc ~ 0.13239 # Table 2: Vc CV 37.6236%; log(1 + 0.376236^2)

    # Residual error -- assay SD polynomial, Eq. 3: SD = 0.2451 + 0.0950 * C
    # (C^2 term set to zero). NPAG weighted each observation by 1/SD^2 from
    # this polynomial; no extra process-noise term (gamma or lambda) is
    # reported. The two terms add linearly, which is nlmixr2's combined1().
    addSd <- fixed(0.2451); label("Additive residual SD, assay polynomial A0 (mg/L)") # Eq. 3 (Sect. 3.1): A0 = 0.2451
    propSd <- fixed(0.0950); label("Proportional residual SD, assay polynomial A1 (fraction)") # Eq. 3 (Sect. 3.1): A1 = 0.0950
  })

  model({
    # Eq. 2: Kel = knr + ks * CLcr, with knr fixed to 0 (Sect. 2.7)
    kel_renal <- exp(lkel_renal + etalkel_renal)
    kel <- kel_renal * CRCL
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    vc <- exp(lvc + etalvc) * WT

    # Amikacin given as a 5-min IV infusion into the central compartment;
    # the infusion duration comes from the event table's rate / dur column.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
