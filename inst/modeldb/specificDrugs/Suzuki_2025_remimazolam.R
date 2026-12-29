Suzuki_2025_remimazolam <- function() {
  description <- paste(
    "One-compartment PK model for remimazolam during and after a 24-h",
    "continuous intravenous infusion of 0.1 mg/kg/h in mechanically",
    "ventilated adults after major surgery (Suzuki 2025, surgical group).",
    "Individual one-compartment fits in Phoenix WinNonlin (two-stage, no",
    "population model) to the plasma concentrations from the start of the",
    "infusion to 6 h after its end. Typical values are the geometric means",
    "of the ten individual fits, reported per kilogram of body weight",
    "(Supplementary Table S3), so clearance and volume scale linearly with",
    "total body weight. Between-subject variability is the geometric CV of",
    "the individual estimates; no residual error magnitude was reported.",
    sep = " "
  )
  reference <- paste(
    "Suzuki Y, Doi M, Aoki Y, Kato H, Kobayashi K, Mimuro S, Mochizuki T,",
    "Yamada T, Miura M, Uchida S, Nakajima Y.",
    "Prolonged infusion of remimazolam in surgical and medical intensive",
    "care unit patients: a pilot pharmacokinetic study.",
    "J Intensive Care. 2025;14:4 (published online 11 December 2025).",
    "doi:10.1186/s40560-025-00840-9.",
    sep = " "
  )
  vignette <- "Suzuki_2025_remimazolam"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "remimazolam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Actual total body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Clearance and volume are reported per kilogram (Supplementary",
        "Table S3: CL in mL/min/kg, Vd in mL/kg), so both are multiplied",
        "by WT. The infusion rate was 0.1 mg/kg/h 'calculated according to",
        "actual body weight' (Methods, Study procedures). Surgical-group",
        "weight 64.5 (SD 8.4) kg (Table 1)."
      ),
      source_name = "Body weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "69.6 (SD 9.0) years",
    weight_range = "64.5 (SD 8.4) kg",
    sex_female_pct = 20,
    race_ethnicity = c(Asian = 100),
    disease_state = paste(
      "Mechanically ventilated adults after elective surgery (four",
      "esophageal cancer resections, six oral or laryngeal surgeries)",
      "requiring at least 24 h of sedation; hepatic dysfunction excluded."
    ),
    dose_range = paste(
      "Remimazolam continuous IV infusion at a fixed 0.1 mg/kg/h (actual",
      "body weight) for a median 24.0 h (range 24.0-25.0); total dose",
      "median 154 mg (IQR 138-170)."
    ),
    regions = "Japan (Hamamatsu University School of Medicine, January 2021 - April 2024)",
    co_medication = paste(
      "Sevoflurane (9) or desflurane (1) in the operating room; propofol",
      "(10) and dexmedetomidine (8) in the ICU; opioid analgesics permitted;",
      "benzodiazepines excluded (Supplementary Table S1)."
    ),
    notes = paste(
      "Demographics are Table 1 (surgical group). The paper also studied",
      "10 medical-ICU patients (infusion median 102 h), analysed by",
      "noncompartmental analysis only; the compartmental fit covers the",
      "surgical group. Arterial samples at 6, 12, 18 and 24 h during the",
      "infusion, immediately before its end, and 5, 10, 30, 60 min and",
      "2 and 6 h after it (the 12- and 24-h post-infusion samples were",
      "not used in the one-compartment fit). LC-MS/MS, LLOQ 0.5 ng/mL."
    )
  )

  ini({
    # Supplementary Table S3, 'One-compartment model analysis', surgical
    # group, 'Geometric mean' column; minutes and mL converted to hours and
    # litres. The main-text Results print the volume median as
    # '1011.94 mL'; Table S3 gives it as mL/kg, the only reading that
    # matches CL = k10 * Vd and AUC0-inf = dose / CL (see the vignette).
    lcl <- log(0.9288); label("Clearance per kg body weight, CL (L/h/kg)") # Table S3: CL geometric mean 15.48 mL/min/kg = 15.48 * 60 / 1000 L/h/kg
    lvc <- log(1.1699); label("Volume of distribution per kg body weight, Vd (L/kg)") # Table S3: Vd geometric mean 1169.9 mL/kg = 1.1699 L/kg

    # Geometric CV of the ten individual estimates (Table S3 'GCV%'),
    # converted with omega^2 = log(GCV^2 + 1). The GCV of CL is consistent
    # with its printed 95% CI (13.75-17.43, n = 10). No correlation was
    # reported. Two-stage variance includes the estimation error of each
    # individual fit.
    etalcl ~ 0.02750 # Table S3: CL GCV 16.7%; log(0.167^2 + 1)
    etalvc ~ 0.16426 # Table S3: Vd GCV 42.3%; log(0.423^2 + 1)

    # The weighting and residual error of the individual fits were not
    # reported.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # Not reported; fixed to 0
  })

  model({
    cl <- exp(lcl + etalcl) * WT
    vc <- exp(lvc + etalvc) * WT
    kel <- cl / vc

    d/dt(central) <- -kel * central

    # mg / L = ug/mL; x 1000 gives ng/mL, the unit of the paper's tables.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
