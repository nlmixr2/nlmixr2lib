Kang_2024_pyronaridine_rat <- function() {
  description <- paste(
    "Preclinical (rat). One-compartment population PK model with",
    "first-order absorption for oral pyronaridine in whole blood of male",
    "Sprague-Dawley rats given 60 mg/kg pyronaridine tetraphosphate once or",
    "once daily for 3 days (Kang et al. 2024, Int J Mol Sci 25:6998).",
    "Fitted by NLME (FOCE-ELS, Phoenix WinNonlin 8.4) to the pooled single-",
    "and multiple-dose individual data. Parameters are apparent (per F) and",
    "normalised to body weight, so doses are given in mg/kg of pyronaridine",
    "base and the volume and clearance are in L/kg and L/h/kg. Whole blood",
    "is the matrix because pyronaridine partitions strongly into",
    "erythrocytes. One of three per-species pyronaridine fits that the",
    "paper scales allometrically to a 70 kg human."
  )
  reference <- paste(
    "Kang DW, Kim JH, Kim KM, Cho SJ, Choi GW, Cho HY. Inter-Species",
    "Pharmacokinetic Modeling and Scaling for Drug Repurposing of",
    "Pyronaridine and Artesunate. Int J Mol Sci. 2024;25(13):6998.",
    "doi:10.3390/ijms25136998.",
    sep = " "
  )
  vignette <- "Kang_2024_pyronaridine_artesunate_interspecies"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/L")

  # No covariates. Volume and clearance are per kg of body weight because
  # the paper normalises dose and parameters to body weight (Table 1, L/kg
  # and L/h/kg); body weight enters only through the per-kg dose.
  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "pyronaridine", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pyronaridine", units = "mg/kg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 11L,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "205.2 +/- 7.3 g (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = "Healthy male rats (IACUC220095, CHA University, Republic of Korea).",
    dose_range = paste(
      "Oral pyronaridine tetraphosphate 60 mg/kg (34.1 mg/kg pyronaridine",
      "base) co-administered with artesunate 20 mg/kg, either once",
      "(n = 6) or once daily for 3 days (n = 5)."
    ),
    regions = "Republic of Korea",
    notes = paste(
      "Kang 2024 Section 4.4 and Table 2 (groups R1 and R2). Blood sampled",
      "from the jugular vein up to 144-264 h. Population analysis on",
      "individual data with exponential IIV on ka, V/F and CL/F."
    )
  )

  ini({
    lka <- log(1.67)
    label("Absorption rate constant ka (1/h)") # Kang 2024 Table 1, pyronaridine, rat: ka = 1.67 1/h (CV 8.84%)
    lvc <- log(110.00)
    label("Apparent central volume of distribution V/F per kg body weight (L/kg)") # Kang 2024 Table 1, pyronaridine, rat: V/F = 110.00 L/kg (CV 4.96%)
    lcl <- log(2.18)
    label("Apparent clearance CL/F per kg body weight (L/h/kg)") # Kang 2024 Table 1, pyronaridine, rat: CL/F = 2.18 L/h/kg (CV 6.15%)

    # IIV column of Kang 2024 Table 1 read as the Phoenix omega-matrix
    # diagonal (variance of eta); see the vignette Assumptions section for
    # why the variance reading is used over the footnote's 'omega' label.
    etalka ~ 0.02 # Kang 2024 Table 1, rat pyronaridine IIV on ka = 0.02 (13.44)
    etalvc ~ 1.69 # Kang 2024 Table 1, rat pyronaridine IIV on V/F = 1.69 (16.25)
    etalcl ~ 0.04 # Kang 2024 Table 1, rat pyronaridine IIV on CL/F = 0.04 (28.17)

    # Kang 2024 Methods 4.6 prints an additive error for pyronaridine, but
    # the estimate 0.34 can only be a proportional (fractional) SD against
    # blood concentrations of 10-1000 ug/L; see the vignette Assumptions.
    propSd <- 0.34
    label("Proportional residual error (fraction)") # Kang 2024 Table 1, pyronaridine, rat: epsilon = 0.34 (CV 4.13%)
  })

  model({
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)
    kel <- cl / vc

    # Kang 2024 Table 3, one-compartment model: dAa/dt = -ka*Aa;
    # dA1/dt = ka*Aa - C*CL/F; C = A1/V.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg/kg and V in L/kg give mg/L; x 1000 converts to ug/L, the
    # unit of the paper's blood concentrations (Figure 1, Table S1).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
