Sabo_2021_sirolimus_day8 <- function() {
  description <- "One-compartment population PK model with first-order absorption for oral sirolimus solution at steady state (day 8 of once-daily dosing) in children, adolescents and young adults with refractory or relapsed solid tumours in the RAPIRI phase I trial (Sabo 2021). Fitted separately from the first-dose model (Sabo_2021_sirolimus_day1 / Sabo_2021_sirolimus_day8). Apparent clearance Cl/F and apparent volume Vd/F both scale with median-normalised body surface area (reference 1.3 m^2) by estimated power exponents. Log-normal inter-individual variability on ka, Cl/F and Vd/F and a proportional residual error on whole-blood sirolimus."
  reference <- paste(
    "Sabo AN, Jannier S, Becker G, Lessinger JM, Entz-Werle N, Kemmel V.",
    "Sirolimus Pharmacokinetics Variability Points to the Relevance of",
    "Therapeutic Drug Monitoring in Pediatric Oncology. Pharmaceutics.",
    "2021;13(4):470. doi:10.3390/pharmaceutics13040470",
    sep = " "
  )
  vignette <- "Sabo_2021_sirolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Sabo 2021 Section 2.2: whole-blood sirolimus by LC-MS/MS (DOSIMMUNE kit),
  # LLOQ 0.80 ug/L.
  compartmentData <- list(
    depot = list(analyte = "sirolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sirolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters Cl/F as (BSA/1.3)^1.09 and Vd/F as (BSA/1.3)^1.41 (Sabo 2021 Equations (2)-(3), Table 3 day-8 final model). The centring value is the cohort median; the paper does not tabulate it, but the Discussion gives 'Cl/F = 11.9 L/h for a BS of 1.3 m2', which equals the Table 3 typical value and so pins the reference at 1.3 m^2 (also the day-8 Table 2 mean, 1.3 +/- 0.4 m^2). The BSA formula is not stated.",
      source_name = "BS"
    )
  )

  # Covariates screened (Sabo 2021 Section 2.3.2) but not retained in the
  # day-8 final model. Documentation only.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (also as a categorical age >= 12 years), not retained once BSA was in the model. Day-8 mean +/- SD 12.6 +/- 5.6 years (Table 2)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened, not retained once BSA was in the model. Day-8 mean +/- SD 40.7 +/- 17.4 kg (Table 2)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened, not retained. Day-8 mean +/- SD 146.0 +/- 29.25 cm (Table 2)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened, not retained. Day-8 mean +/- SD 18.1 +/- 2.8 kg/m^2 (Table 2)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened ('gender'), no effect. Day 8: 21 male / 13 female (Table 2)."
    ),
    TUMTP_BRAIN = list(
      description = "Central nervous system tumour indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened ('CNS tumor diagnostic'), no effect. Day 8: 14 CNS / 20 other (Table 2)."
    ),
    CONMED_TMPSMX = list(
      description = "Concomitant cotrimoxazole (trimethoprim-sulfamethoxazole) prophylaxis",
      units = "(binary)",
      type = "binary",
      notes = "Screened; Cl/F 1.71-fold lower on cotrimoxazole (p = 0.0079) but the OFV drop (6.05) missed the backward-deletion criterion (7.88), so not retained (Section 3.2, Discussion). 15 of 34 patients on day 8."
    ),
    CONMED_STEROID = list(
      description = "Concomitant glucocorticoid",
      units = "(binary)",
      type = "binary",
      notes = "Screened, no effect. 3 patients (Table 2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 34L,
    n_studies = 1L,
    age_range = "1-21 years (eligibility); day-8 mean +/- SD 12.6 +/- 5.6 years",
    weight_range = "day-8 mean +/- SD 40.7 +/- 17.4 kg",
    bsa_range = "day-8 mean +/- SD 1.3 +/- 0.4 m^2",
    sex_female_pct = 38.2,
    disease_state = "Refractory or relapsed paediatric solid tumours (14 CNS tumours, 20 other) in the RAPIRI phase I trial (NCT01282697).",
    dose_range = "Oral sirolimus solution (1 mg/mL) 1, 1.5, 2 or 2.5 mg/m^2 once daily; no irinotecan on day 8 (irinotecan was given on days 1 and 15 of each 28-day cycle).",
    regions = "France (multicentre).",
    assay = "Whole-blood LC-MS/MS (DOSIMMUNE kit), LLOQ 0.80 ug/L.",
    sampling = "Pre-dose and 0.5, 1, 1.5, 2, 4 and 8 h after the day-8 dose; 229 observations.",
    notes = "42 patients were enrolled; 34 day-8 profiles were analysable. The day-1 and day-8 data were modelled separately (Sabo 2021 Table 3)."
  )

  ini({
    # Day-8 final-model estimates, Sabo 2021 Table 3 ('Final Model
    # Estimation (RSE)', D8 column).
    lka <- log(0.97); label("Absorption rate constant ka (1/h)")                                   # Table 3 D8 final: ka = 0.97 1/h (RSE 27.1%)
    lcl <- log(11.9); label("Apparent clearance Cl/F at the reference BSA (L/h)")                  # Table 3 D8 final: Cl/F = 11.9 L/h (RSE 9.2%); Equation (2)
    lvc <- log(238); label("Apparent volume of distribution Vd/F at the reference BSA (L)")       # Table 3 D8 final: Vd/F = 238.0 L (RSE 9.9%); Equation (3)
    cov_bsa_cl <- 1.09; label("Power exponent of median-normalised BSA on Cl/F (unitless)")         # Table 3 D8 final: beta_Cl_BS = 1.09 (RSE 21.2%)
    cov_bsa_vc <- 1.41; label("Power exponent of median-normalised BSA on Vd/F (unitless)")         # Table 3 D8 final: beta_Vd_BS = 1.41 (RSE 15.5%)

    # IIV, exponential (Section 2.3.1). Table 3 'IIV (CV)' rows are read as
    # 100 * the Monolix log-scale SD omega; variance = omega^2. The day-8
    # RSEs of 13.4-13.5% on the Cl/F rows are below the ~24% floor that a
    # VARIANCE estimate from 34 subjects can reach, so the column is not a
    # variance.
    etalka ~ 2.839225    # Table 3 D8 final: IIV-ka = 168.5% (RSE 21.2%) -> 1.685^2
    etalcl ~ 0.251001    # Table 3 D8 final: IIV-Cl/F = 50.1% (RSE 13.5%) -> 0.501^2
    etalvc ~ 0.086436    # Table 3 D8 final: IIV-Vd/F = 29.4% (RSE 25.1%) -> 0.294^2

    propSd <- 0.306; label("Proportional residual error (fraction)")                              # Table 3 D8 final: b = 0.306 (RSE 6.19%)
  })

  model({
    # Median BSA of the day-8 cohort (Discussion: 'Cl/F = 11.9 L/h for a BS
    # of 1.3 m2').
    ref_bsa <- 1.3

    # Sabo 2021 Equations (2)-(3).
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (BSA / ref_bsa)^cov_bsa_cl
    vc <- exp(lvc + etalvc) * (BSA / ref_bsa)^cov_bsa_vc

    kel <- cl / vc

    # One-compartment disposition with first-order absorption; F is not
    # estimated and is absorbed into Cl/F and Vd/F.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL; x1000 gives ug/L (= ng/mL).
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
