Liebchen_2021_meropenem <- function() {
  description <- paste(
    "One-compartment population PK model for meropenem given by continuous intravenous",
    "infusion to critically ill adults without renal replacement therapy (Liebchen 2021).",
    "Total clearance is the sum of three arms: a glomerular-filtration arm fixed to each",
    "patient's measured creatinine clearance (no estimated coefficient), an estimated",
    "non-GFR arm, and a spontaneous (non-enzymatic) degradation arm fixed to the in vitro",
    "first-order degradation rate in buffered human serum at 37 degC (0.025 1/h) times the",
    "volume. The volume is fixed to a literature value (26.2 L, Mattioli 2016) because it",
    "could not be estimated from steady-state samples. Exponential inter-individual",
    "variability on total clearance and proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Liebchen U, Rakete S, Vogeser M, Arend FM, Kinast C, Scharf C, Zoller M,",
    "Schoenermarck U, Paal M, Simon P, Nicolau DP. The Role of Non-Enzymatic Degradation",
    "of Meropenem-Insights from the Bottle to the Body. Antibiotics (Basel)",
    "2021;10(6):715. doi:10.3390/antibiotics10060715",
    sep = " "
  )
  vignette <- "Liebchen_2021_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "meropenem, total", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Creatinine clearance MEASURED from a urine collection, used as the estimate of",
        "glomerular filtration rate; raw mL/min, NOT BSA-normalized",
        sep = " "
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Section 4.4: CrCl = (creaUrin x volumeUrin) / (collection time x creaPlasma),",
        "'subsequently used as an estimate for glomerular filtration rate (GFR)'. Section 4.7:",
        "'the renal clearance was fixed to the GFR', so the GFR arm is CRCL converted to L/h",
        "(x 60 / 1000) with no estimated coefficient. Table 1: median 139 mL/min (range",
        "28-307) over the 24 samples. Time-varying in the source (one sample per day);",
        "supply the value in force at each record.",
        sep = " "
      ),
      source_name = "GFR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6L,
    n_studies = 1L,
    n_observations = 24L,
    age_range = "35-72 years (median 46)",
    weight_range = "47-170 kg (median 86)",
    sex_female_pct = 33.3,
    renal_function = "Measured creatinine clearance 28-307 mL/min (median 139); no extracorporeal renal replacement therapy",
    disease_state = "Critically ill adults in the intensive care unit receiving continuous-infusion meropenem with daily therapeutic drug monitoring on at least three consecutive days",
    dose_range = "Continuous IV infusion 3-6 g/24 h (median 6 g/24 h, i.e. 250 mg/h); samples drawn at steady state once daily after > 48 h of infusion",
    regions = "Germany (University Hospital, LMU Munich)",
    notes = "Demographics from Liebchen 2021 Table 1 and Section 2.3. Sparse steady-state sampling only, which is why the volume is fixed. The authors state the model 'should not be used for dose optimization strategies without restrictions' (Discussion)."
  )

  ini({
    lcl_nonrenal <- log(3.6)
    label("Clearance not attributable to glomerular filtration, CLnonGFR (L/h)") # Table 2 'CLnonGFR' = 3.6 (RSE 28%)
    lvc <- fixed(log(26.2))
    label("Volume of distribution, literature value from Mattioli 2016 (L)") # Table 2 'V [L]' = 26.2; Section 4.7, from Mattioli 2016 (ref 26)
    kdeg <- fixed(0.025)
    label("First-order spontaneous degradation rate of meropenem in buffered serum at 37 degC (1/h)") # Section 2.2 '0.025/h'; Section 4.7 CLdecay = k*V, Table 2 'CLdecay' = 0.66

    etalcl ~ 0.021958 # Table 2 'omega CL (CV %)' = 14.9; omega^2 = log(1 + 0.149^2)

    propSd <- 0.135
    label("Proportional residual error (fraction)") # Table 2 'sigma Prop. (CV %)' = 13.5%
  })
  model({
    # Glomerular-filtration arm: fixed to the measured creatinine clearance
    # (mL/min -> L/h), no estimated coefficient (Section 4.7).
    cl_renal <- CRCL * 60 / 1000
    cl_nonrenal <- exp(lcl_nonrenal)
    vc <- exp(lvc)
    # Spontaneous-decay arm, CLdecay = k * V (Section 4.7).
    cl_decay <- kdeg * vc
    # Exponential IIV on total clearance, CL = CLGFR + CLnonGFR + CLdecay
    # (Table 2 footnote).
    cl <- (cl_renal + cl_nonrenal + cl_decay) * exp(etalcl)

    kel <- cl / vc
    d / dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
