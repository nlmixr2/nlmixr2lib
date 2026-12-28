Kang_2024_pyronaridine_hamster <- function() {
  description <- paste(
    "Preclinical (golden hamster). One-compartment PK model with",
    "first-order absorption for oral pyronaridine in whole blood of male",
    "golden hamsters given 180 or 360 mg/kg pyronaridine tetraphosphate",
    "once daily for 3 days (Kang et al. 2024, Int J Mol Sci 25:6998; data",
    "from Kang et al. 2023, Pharmaceutics 15:838). Sampling was destructive",
    "and sparse, so the model was fitted to the naive-pooled mean",
    "concentrations in Phoenix WinNonlin 8.4 and carries no between-subject",
    "variability. Parameters are apparent (per F) and normalised to body",
    "weight, so doses are given in mg/kg of pyronaridine base. One of three",
    "per-species pyronaridine fits that the paper scales allometrically to",
    "a 70 kg human. A different, minimal-PBPK analysis of the same hamster",
    "data is Kang_2023_pyronaridine_hamster_pbpk."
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

  # No covariates: naive-pooled fit with per-kg parameters (Table 1).
  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "pyronaridine", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pyronaridine", units = "mg/kg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "hamster (male golden / Syrian, Janvier Labs)",
    n_subjects = 108L,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "102.01 +/- 5.72 g (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = "Healthy (uninfected) male golden hamsters.",
    dose_range = paste(
      "Oral pyronaridine tetraphosphate/artesunate once daily for 3 days:",
      "180/60 mg/kg (group H1, n = 60) or 360/120 mg/kg (group H2, n = 48);",
      "102.4 or 204.8 mg/kg pyronaridine base (51.2 mg base per 90 mg salt)."
    ),
    regions = "Republic of Korea",
    notes = paste(
      "Kang 2024 Section 4.4 and Table 2; the hamster data are re-used from",
      "Kang 2023 (Pharmaceutics 15:838). Naive-pooled analysis, so Table 1",
      "reports no IIV for hamsters."
    )
  )

  ini({
    lka <- log(11.62)
    label("Absorption rate constant ka (1/h)") # Kang 2024 Table 1, pyronaridine, hamster: ka = 11.62 1/h (CV 30.21%)
    lvc <- log(53.32)
    label("Apparent volume of distribution V/F per kg body weight (L/kg)") # Kang 2024 Table 1, pyronaridine, hamster: V/F = 53.32 L/kg (CV 6.58%)
    lcl <- log(2.15)
    label("Apparent clearance CL/F per kg body weight (L/h/kg)") # Kang 2024 Table 1, pyronaridine, hamster: CL/F = 2.15 L/h/kg (CV 4.36%)

    # Printed as additive in Methods 4.6; the estimate 0.36 is read as a
    # proportional SD (see the vignette Assumptions section).
    propSd <- 0.36
    label("Proportional residual error (fraction)") # Kang 2024 Table 1, pyronaridine, hamster: epsilon = 0.36 (CV 7.95%)
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl)
    kel <- cl / vc

    # Kang 2024 Table 3, one-compartment model of pyronaridine in hamsters.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/kg over L/kg gives mg/L; x 1000 gives ug/L (Figure 1, Table S1).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
