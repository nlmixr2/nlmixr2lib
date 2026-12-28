Sabo_2021_sirolimus_day1 <- function() {
  description <- "One-compartment population PK model with first-order absorption for oral sirolimus solution after the FIRST dose (day 1) in children, adolescents and young adults with refractory or relapsed solid tumours receiving sirolimus with irinotecan in the RAPIRI phase I trial (Sabo 2021). Fitted separately from the day-8 steady-state model (Sabo_2021_sirolimus_day1 / Sabo_2021_sirolimus_day8). Apparent volume Vd/F scales with median-normalised body surface area by an estimated power exponent; apparent clearance Cl/F has no covariate. Log-normal inter-individual variability on ka, Cl/F and Vd/F and a proportional residual error on whole-blood sirolimus."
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
      notes = "Enters Vd/F as (BSA/1.2)^1.35 (Sabo 2021 Equation (3) form, Table 3 day-1 final model). The paper centres BS on the cohort MEDIAN but does not print the day-1 median; 1.2 m^2 is the day-1 Table 2 mean (1.2 +/- 0.4 m^2), used as the centring value. The BSA formula is not stated. Day-1 cohort mean +/- SD 1.2 +/- 0.4 m^2.",
      source_name = "BS"
    )
  )

  # Covariates screened (Sabo 2021 Section 2.3.2) but not retained in the
  # day-1 final model. Documentation only.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (also as a categorical age >= 12 years), not retained. Day-1 mean +/- SD 11.7 +/- 5.9 years (Table 2)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened, not retained once BSA was in the model. Day-1 mean +/- SD 38.5 +/- 18.6 kg (Table 2)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened, not retained. Day-1 mean +/- SD 140.9 +/- 31.2 cm (Table 2)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened, not retained. Day-1 mean +/- SD 18.1 +/- 2.9 kg/m^2 (Table 2)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened ('gender'), no effect. Day 1: 16 male / 11 female (Table 2)."
    ),
    TUMTP_BRAIN = list(
      description = "Central nervous system tumour indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened ('CNS tumor diagnostic'), no effect. Day 1: 12 CNS / 15 other (Table 2)."
    ),
    CONMED_TMPSMX = list(
      description = "Concomitant cotrimoxazole (trimethoprim-sulfamethoxazole) prophylaxis",
      units = "(binary)",
      type = "binary",
      notes = "Screened; Cl/F 2.20-fold lower on cotrimoxazole (p = 0.0207) but the OFV drop (7.13) missed the backward-deletion criterion (7.88), so not retained (Section 3.2, Discussion). 11 of 27 patients on day 1."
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
    n_subjects = 27L,
    n_studies = 1L,
    age_range = "1-21 years (eligibility); day-1 mean +/- SD 11.7 +/- 5.9 years",
    weight_range = "day-1 mean +/- SD 38.5 +/- 18.6 kg",
    bsa_range = "day-1 mean +/- SD 1.2 +/- 0.4 m^2",
    sex_female_pct = 40.7,
    disease_state = "Refractory or relapsed paediatric solid tumours (12 CNS tumours, 15 other) in the RAPIRI phase I trial (NCT01282697).",
    dose_range = "Oral sirolimus solution (1 mg/mL) 1, 1.5, 2 or 2.5 mg/m^2 once daily; a 90-minute IV irinotecan infusion (125, 200 or 240 mg/m^2) given just before the first sirolimus dose.",
    regions = "France (multicentre).",
    assay = "Whole-blood LC-MS/MS (DOSIMMUNE kit), LLOQ 0.80 ug/L.",
    sampling = "Pre-dose and 0.5, 1, 2, 3 and 6.5 h after the first dose; 127 observations.",
    notes = "42 patients were enrolled; 27 day-1 profiles were analysable. The day-1 and day-8 data were modelled separately (Sabo 2021 Table 3)."
  )

  ini({
    # Day-1 final-model estimates, Sabo 2021 Table 3 ('Final Model
    # Estimation (RSE)', D1 column).
    lka <- log(0.46); label("Absorption rate constant ka (1/h)")                                   # Table 3 D1 final: ka = 0.46 1/h (RSE 39.2%)
    lcl <- log(23.9); label("Apparent clearance Cl/F (L/h)")                                       # Table 3 D1 final: Cl/F = 23.9 L/h (RSE 21.8%)
    lvc <- log(88.9); label("Apparent volume of distribution Vd/F at the reference BSA (L)")      # Table 3 D1 final: Vd/F = 88.9 L (RSE 35.5%)
    cov_bsa_vc <- 1.35; label("Power exponent of median-normalised BSA on Vd/F (unitless)")         # Table 3 D1 final: beta_Vd_BS = 1.35 (RSE 31.0%)

    # IIV, exponential (Section 2.3.1). Table 3 'IIV (CV)' rows are read as
    # 100 * the Monolix log-scale SD omega; variance = omega^2. The day-1
    # RSE of 19.2% on the Cl/F row is below the ~27% floor that a VARIANCE
    # estimate from 27 subjects can reach, so the column is not a variance.
    etalka ~ 0.64        # Table 3 D1 final: IIV-ka = 80.0% (RSE 25.3%) -> 0.800^2
    etalcl ~ 0.863041    # Table 3 D1 final: IIV-Cl/F = 92.9% (RSE 19.2%) -> 0.929^2
    etalvc ~ 0.390625    # Table 3 D1 final: IIV-Vd/F = 62.5% (RSE 38.3%) -> 0.625^2

    propSd <- 0.538; label("Proportional residual error (fraction)")                              # Table 3 D1 final: b = 0.538 (RSE 8.90%)
  })

  model({
    # Centring value for BSA: unprinted day-1 median, taken as the Table 2
    # day-1 mean (1.2 m^2).
    ref_bsa <- 1.2

    # Sabo 2021 Equation (3) form; day 1 has no covariate on Cl/F.
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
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
