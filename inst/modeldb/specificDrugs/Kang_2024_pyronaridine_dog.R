Kang_2024_pyronaridine_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment population PK model with",
    "first-order absorption for oral pyronaridine in whole blood of male",
    "beagle dogs given a single 90 mg/head dose of pyronaridine",
    "tetraphosphate (51.2 mg pyronaridine base) (Kang et al. 2024, Int J Mol",
    "Sci 25:6998). Fitted by NLME (FOCE-ELS, Phoenix WinNonlin 8.4) to",
    "individual data. Parameters are apparent (per F) and normalised to",
    "body weight, so doses are given in mg/kg of pyronaridine base (51.2 mg",
    "/ 9.5 kg = 5.39 mg/kg in the study). One of three per-species",
    "pyronaridine fits that the paper scales allometrically to a 70 kg",
    "human."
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

  # No covariates; per-kg parameters (Table 1).
  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "pyronaridine", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pyronaridine", units = "mg/kg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "pyronaridine", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "9.5 +/- 0.3 kg (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = "Healthy male beagle dogs (IACUC 21-KE-762, KNOTUS Co., Ltd., Republic of Korea).",
    dose_range = "Single oral 90 mg/head pyronaridine tetraphosphate (51.2 mg pyronaridine base).",
    regions = "Republic of Korea",
    notes = "Kang 2024 Section 4.4 and Table 2 (group D1); blood sampled 0-120 h."
  )

  ini({
    lka <- log(2.46)
    label("Absorption rate constant ka (1/h)") # Kang 2024 Table 1, pyronaridine, dog: ka = 2.46 1/h (CV 22.43%)
    lvc <- log(18.98)
    label("Apparent central volume of distribution V/F per kg body weight (L/kg)") # Kang 2024 Table 1, pyronaridine, dog: V/F = 18.98 L/kg (CV 10.20%)
    lvp <- log(13.70)
    label("Apparent peripheral volume of distribution V2/F per kg body weight (L/kg)") # Kang 2024 Table 1, pyronaridine, dog: V2/F = 13.70 L/kg (CV 17.82%)
    lcl <- log(0.68)
    label("Apparent clearance CL/F per kg body weight (L/h/kg)") # Kang 2024 Table 1, pyronaridine, dog: CL/F = 0.68 L/h/kg (CV 8.54%)
    lq <- log(1.30)
    label("Apparent intercompartmental clearance CL2/F per kg body weight (L/h/kg)") # Kang 2024 Table 1, pyronaridine, dog: CL2/F = 1.30 L/h/kg (CV 28.88%)

    # IIV column read as variances (Phoenix omega diagonal); see vignette.
    etalka ~ 0.46 # Kang 2024 Table 1, dog pyronaridine IIV on ka = 0.46 (60.48)
    etalvc ~ 0.03 # Kang 2024 Table 1, dog pyronaridine IIV on V/F = 0.03 (142.17)
    etalcl ~ 0.05 # Kang 2024 Table 1, dog pyronaridine IIV on CL/F = 0.05 (48.35)

    # Printed as additive in Methods 4.6; read as a proportional SD.
    propSd <- 0.20
    label("Proportional residual error (fraction)") # Kang 2024 Table 1, pyronaridine, dog: epsilon = 0.20 (CV 10.15%)
  })

  model({
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    cl <- exp(lcl + etalcl)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Kang 2024 Table 3, two-compartment model of pyronaridine in dogs:
    # dA1/dt = ka*Aa + C2*CL2/F - C*CL2/F - C*CL/F; dA2/dt = C*CL2/F - C2*CL2/F.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg over L/kg gives mg/L; x 1000 gives ug/L (Figure 1, Table S1).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
