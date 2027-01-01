Liu_2022_meropenem <- function() {
  description <- paste(
    "One-compartment intravenous population PK model with linear elimination for",
    "24 h continuous-infusion meropenem in 76 adult onco-haematological patients with",
    "febrile neutropenia, fitted to steady-state concentrations only (Liu 2022, PAGE 30",
    "abstract comparing nlmixr with Monolix). This file carries the nlmixr estimates",
    "(CL 12.30 L/h, V 28.5 L); no covariate was retained. The proportional residual",
    "error was not reported and is fixed to zero. Distinct from Liu_2026_meropenem,",
    "which adds a CKD-EPI eGFR effect on clearance and a C-reactive protein turnover",
    "PD model in a larger cohort.",
    sep = " "
  )
  reference <- paste(
    "Liu C, Cojutti PG, Bussini L, Rosselli Del Turco E, Bartoletti M, Pea F.",
    "Comparison of performances of the open-source R package 'nlmixr' vs. Monolix for",
    "population pharmacokinetics of continuous infusion meropenem in patients with",
    "onco-hematological malignancies. PAGE 30 (2022) Abstr 10210",
    "[www.page-meeting.org/?abstract=10210].",
    sep = " "
  )
  vignette <- "Liu_2022_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "CKD-EPI estimated creatinine clearance, BSA-normalised",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = paste(
        "Abstract Methods: 'Creatinine clearance (CLCR) was estimated by CKD-EPI formula'.",
        "Covariate analysis was run in Monolix only; no covariate was retained (delta OFV",
        "3.4, delta AIC 1.4, delta BIC -0.91 against the base model, below the 3.84",
        "criterion). The abstract does not name which covariates were tested beyond the",
        "collected dose and serum creatinine. Results: median 103 (range 16-211.9)",
        "mL/min/1.73 m^2."
      ),
      source_name = "CLCR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 76L,
    n_studies = 1L,
    n_observations = "111 meropenem steady-state plasma concentrations (Css)",
    age_range = "17-83 years",
    age_median = "62 years",
    weight_range = "45-107 kg",
    weight_median = "71 kg",
    height_median = "1.70 m (range 1.48-1.95)",
    sex_female_pct = 31.6,
    race_ethnicity = "Not reported; single-centre Italian cohort.",
    disease_state = paste(
      "Adult onco-haematological patients with febrile neutropenia admitted to the",
      "Division of Hematology and treated with 24 h continuous-infusion meropenem,",
      "TDM-guided on the steady-state concentration."
    ),
    renal_function = "CKD-EPI creatinine clearance median 103 mL/min/1.73 m^2 (range 16-211.9).",
    dose_range = paste(
      "24 h continuous infusion given as an aqueous solution reconstituted every 6 h",
      "and infused over 6 h (stability restriction); daily doses are not reported in",
      "the abstract."
    ),
    regions = "Italy (IRCCS Azienda Ospedaliero Universitaria di Bologna)",
    notes = paste(
      "Retrospective single-centre study, January 2021 to February 2022. 52/76 (68.4%)",
      "male. The same data were fitted in nlmixr and in Monolix 2021R1; this file holds",
      "the nlmixr estimates. Monolix gave CL 12.45 L/h, V 13.82 L, IIV CV 72.5% (CL)",
      "and 940% (V)."
    )
  )

  ini({
    # Typical values: abstract Results, first value of each pair, which the
    # sentence assigns to nlmixr ('nlmixr and Monolix gave ... CL estimates
    # (12.30 and 12.45 L/h, respectively) ... V estimates (28.5 and 13.82 L,
    # respectively)').
    lcl <- log(12.30); label("Meropenem clearance (L/h)")             # Abstract Results: nlmixr CL = 12.30 L/h (Monolix 12.45 L/h)
    lvc <- log(28.5); label("Meropenem volume of distribution (L)")   # Abstract Results: nlmixr V = 28.5 L (Monolix 13.82 L)

    # IIV: abstract Results 'Between subject variability (CV%)', nlmixr values
    # CL 90.7% and V 47.1%. nlmixr reports CV% of a log-normal eta as
    # sqrt(exp(omega^2) - 1), so omega^2 = log(1 + CV^2). No correlation is
    # reported, so the matrix is diagonal.
    etalcl ~ 0.6003   # log(1 + 0.907^2); Abstract Results: nlmixr BSV CL = 90.7% (Monolix 72.5%)
    etalvc ~ 0.2004   # log(1 + 0.471^2); Abstract Results: nlmixr BSV V = 47.1% (Monolix 940%)

    # Residual error: abstract Methods 'A proportional error model was used';
    # its magnitude is not reported, so it is fixed to zero.
    propSd <- fixed(0); label("Proportional residual error, not reported in the abstract (fraction)") # Abstract Methods: proportional error model, value not reported
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
