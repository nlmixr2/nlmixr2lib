Weinelt_2021_meropenem <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous meropenem in",
    "critically ill adults (Weinelt 2021): the Ehmann 2019 ICU model",
    "reduced to its single clinically relevant covariate and re-estimated",
    "on the Ehmann dataset. Clearance rises linearly with Cockcroft-Gault",
    "creatinine clearance (centred at 80.8 mL/min) up to an estimated",
    "hinge at 154 mL/min and is constant above it; IIV on CL, V1 and V2,",
    "IOV on CL (one occasion per monitored infusion), and combined",
    "proportional and additive residual error. Basis of a tabular",
    "initial-dosing tool for prolonged and continuous infusions."
  )
  reference <- paste(
    "Weinelt FA, Stegemann MS, Theloe A, Pfaefflin F, Achterberg S,",
    "Schmitt L, Huisinga W, Michelet R, Hennig S, Kloft C. Development of",
    "a Model-Informed Dosing Tool to Optimise Initial Antibiotic Dosing -",
    "A Translational Example for Intensive Care Units. Pharmaceutics.",
    "2021;13(12):2128. doi:10.3390/pharmaceutics13122128. Model",
    "structure: Supplementary Material S1 Figure S2; final estimates:",
    "Supplementary Material S1 Table S1. Dataset and full model from",
    "Ehmann L et al. Int J Antimicrob Agents. 2019;54(3):309-317,",
    "doi:10.1016/j.ijantimicag.2019.06.016."
  )
  vignette <- "Weinelt_2021_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Raw Cockcroft-Gault creatinine clearance in mL/min, NOT",
        "BSA-normalised (source CLCRCG). CL rises linearly with CRCL",
        "centred at 80.8 mL/min (median CLCRCG of non-CRRT patients on the",
        "first study day; Table S1 footnote c) up to crcl_hinge (154",
        "mL/min) and is constant above it (Figure S2). The dosing tool",
        "covered CRCL 10-300 mL/min (Methods 2.4.1)."
      ),
      source_name = "CLCRCG"
    ),
    OCC = list(
      description = "Occasion index (one per monitored meropenem infusion)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting 'etaiov_lcl ~ ... | OCC', not by a",
        "model() expression. 'Occasion was defined as monitored meropenem",
        "infusion' (Table S1 footnote d): give every record the index of",
        "the infusion that opened its interval."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on V1 in the full Ehmann 2019 model; removed in the",
        "reduced model because only CLCRCG had a clinically relevant",
        "impact on PTA (Results 3.1)."
      ),
      source_name = "WT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear effect on V2 in the full Ehmann 2019 model; removed in the",
        "reduced model (Results 3.1)."
      ),
      source_name = "ALB"
    )
  )

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 48,
    n_studies = 1,
    n_observations = 1376,
    age_range = "32.0-69.9 years (5th-95th percentile)",
    age_median = "55.5 years",
    weight_range = "47.4-121 kg (5th-95th percentile)",
    weight_median = "70.5 kg",
    sex_female_pct = 43.7,
    disease_state = paste(
      "Critically ill adults with severe infections receiving meropenem",
      "in intensive care (Ehmann 2019 cohort); patients on renal",
      "replacement therapy, obese and paediatric patients were not",
      "included in model development (Discussion)."
    ),
    renal_function = paste(
      "Cockcroft-Gault creatinine clearance median 80.8 mL/min, 5th-95th",
      "percentile 24.8-191 mL/min (Table 2)."
    ),
    albumin = "Serum albumin median 2.80 g/dL, 5th-95th percentile 2.20-3.56 g/dL (Table 2).",
    co_medication = "6 (12.5%) patients on extracorporeal membrane oxygenation (Table 2).",
    regions = paste(
      "Not stated in Weinelt 2021 for the model-development cohort; the",
      "external evaluation cohort was treated at Charite-Universitaetsmedizin",
      "Berlin, Germany."
    ),
    notes = paste(
      "Demographics are the Ehmann et al. column of Table 2. That column",
      "lists 42 patients, but its percentages (27 male = 56.3%, 6 ECMO =",
      "12.5%) are computed on 48 patients, the size of the Ehmann 2019",
      "dataset with 1376 samples; 48 is recorded here. The model was",
      "externally evaluated in 34 Charite ICU patients (66 samples with",
      "full dosing history) and used as the basis of a tabular",
      "initial-dosing tool."
    )
  )

  ini({
    lcl <- log(9.25)
    label("Clearance at CRCL 80.8 mL/min (L/h)") # Table S1 'CL [L/h]' 9.25 (RSE 4.5%)
    lvc <- log(8.22)
    label("Central volume of distribution (L)") # Table S1 'V1 [L]' 8.22 (RSE 11.8%)
    lq <- log(28.3)
    label("Intercompartmental clearance (L/h)") # Table S1 'Q [L/h]' 28.3 (RSE 15.8%)
    lvp <- log(16.3)
    label("Peripheral volume of distribution (L)") # Table S1 'V2 [L]' 16.3 (RSE 7.40%)
    cov_crcl_cl <- 0.00984
    label("Fractional change in CL per mL/min of CRCL from 80.8 mL/min (1/(mL/min))") # Table S1 'CLCRCG_CL' 0.00984 (RSE 9.10%)
    lcrcl_hinge <- log(154)
    label("CRCL above which CL no longer rises (mL/min)") # Table S1 'CLCRCG_INF [mL/min]' 154 (RSE 7.20%)

    # IIV and IOV, log-normal; variance = log(CV^2 + 1), the inverse of the
    # Table S1 footnote %CV = sqrt(exp(omega^2) - 1) * 100.
    etalcl ~ 0.0708694 # Table S1 IIV 'CL, %CV' 27.1 -> log(1 + 0.271^2)
    etalvc ~ 0.158904 # Table S1 IIV 'V1, %CV' 41.5 -> log(1 + 0.415^2)
    etalvp ~ 0.0399935 # Table S1 IIV 'V2, %CV' 20.2 -> log(1 + 0.202^2)
    etaiov_lcl ~ 0.0160003 | OCC # Table S1 IOV 'CL, %CV' 12.7 -> log(1 + 0.127^2)

    propSd <- 0.165
    label("Proportional residual error (fraction)") # Table S1 'Proportional, %CV' 16.5 (RSE 6.30%)
    addSd <- 0.251
    label("Additive residual error (mg/L)") # Table S1 'Additive, SD [mg/L]' 0.251 (RSE 26.1%)
  })

  model({
    # Figure S2: CL_CLCRCG = CL * (1 + CLCRCG_CL * (CLCRCG - 80.8)) below
    # CLCRCG_INF, else CL_INF = the same expression at CLCRCG_INF. Clamping
    # CRCL at the hinge gives both arms in one continuous expression.
    crcl_hinge <- exp(lcrcl_hinge)
    cl <- exp(lcl + etalcl + etaiov_lcl) * (1 + cov_crcl_cl * (min(CRCL, crcl_hinge) - 80.8))
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
