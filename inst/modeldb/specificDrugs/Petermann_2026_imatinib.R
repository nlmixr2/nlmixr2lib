Petermann_2026_imatinib <- function() {
  description <- paste(
    "One-compartment population PK model for oral imatinib in adult patients",
    "undergoing routine therapeutic drug monitoring at Lausanne University",
    "Hospital (Petermann 2026): first-order absorption with ka fixed, linear",
    "elimination, log-normal IIV on apparent CL and V, and a proportional",
    "residual error. No covariates were retained in the final model; the",
    "model was built for model-informed precision dosing.",
    sep = " "
  )
  reference <- paste(
    "Petermann YJ, Chen J, Alberi L, Alexandra S, Veuve F, Choong E, Thoma Y,",
    "Rigamonti R, Da Rocha Carvalho B, Carrara S, Girardin FR, Buclin T,",
    "Csajka C, Guidi M. Optimizing imatinib sampling strategies through a",
    "population approach: a crucial step to model-informed precision dosing",
    "validation for point-of-care therapeutic drug monitoring. BMC Pharmacol",
    "Toxicol. 2026;27:139. doi:10.1186/s40360-026-01181-5.",
    sep = " "
  )
  vignette <- "Petermann_2026_imatinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "imatinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "imatinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "male (0)",
      notes = paste(
        "Screened in the forward covariate step (dOFV = -6.9, a 15% lower CL",
        "in females) but not retained in the final model because the effect",
        "was below the paper's 20% clinical-relevance threshold and did not",
        "reduce the IIV (Results, 'Population pharmacokinetic model').",
        "No final coefficient is reported."
      ),
      source_name = "Sex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 146L,
    n_studies = 1L,
    n_observations = 244L,
    age_range = "18-90 years (median 62)",
    weight_range = "Not reported (body weight more than 95% missing)",
    sex_female_pct = 37,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Adult ambulatory and hospitalised patients on imatinib undergoing",
      "routine TDM; indications not tabulated (imatinib TDM at the centre",
      "covers CML and GIST)."
    ),
    dose_range = "100-800 mg once daily or 200-400 mg twice daily (Table 1); 400 mg once daily in 73%",
    regions = "Switzerland (University Hospital of Lausanne, 2012-2024)",
    notes = paste(
      "Retrospective TDM data; 244 of 534 concentrations retained after",
      "excluding records with unreliable dose or sampling times. Median 1",
      "sample per patient (range 1-13); median time after dose 17 h",
      "(0.5-29 h); 8% of samples collected before 3 h. All patients assumed",
      "at steady state. LC-MS/MS assay, LLOQ 20 ng/mL. Fitted in",
      "MonolixSuite 2024R1."
    )
  )

  ini({
    lka <- fixed(log(1.28)); label("Absorption rate constant ka (1/h)") # Table 2, 'ka [h-1] 1.28 FIX'; Results text 'ka had to be fixed to 1.28 h-1'
    lcl <- log(11); label("Apparent clearance CL/F (L/h)") # Table 2, 'CL [L/h] 11 (4.5)'
    lvc <- log(365); label("Apparent volume of distribution V/F (L)") # Table 2, 'Vd [L] 365 (11)'

    # Table 2 reports IIV as CV% with the footnote CV = sqrt(exp(omega^2) - 1),
    # so omega^2 = log(1 + CV^2).
    etalcl ~ 0.10337 # Table 2, 'omega Cl [CV%] 33 (14)'; log(1 + 0.33^2)
    etalvc ~ 0.28998 # Table 2, 'omega Vd [CV%] 58 (19)'; log(1 + 0.58^2)

    # Table 2 footnote applies the same CV = sqrt(exp(x^2) - 1) conversion to
    # sigma_prop, so the proportional SD is sqrt(log(1 + 0.34^2)).
    propSd <- 0.33075; label("Proportional residual error (fraction)") # Table 2, 'sigma prop [CV%] 34 (6.6)'; sqrt(log(1 + 0.34^2))
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, V in L: central / vc is mg/L; x 1000 gives ng/mL, the
    # paper's concentration units.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
