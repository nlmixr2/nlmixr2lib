AchiniGutzwiller_2023_alemtuzumab <- function() {
  description <- "Two-compartment population PK model for intravenous alemtuzumab in children undergoing allogeneic hematopoietic stem cell transplantation for nonmalignant diseases (ARTIC study), with saturable (Michaelis-Menten) distribution into the peripheral compartment, first-order return, and parallel linear and Michaelis-Menten elimination; body weight on linear clearance and central volume and baseline lymphocyte count on linear clearance (Achini-Gutzwiller 2023)"
  reference <- "Achini-Gutzwiller FR, Schilham MW, von Asmuth EGJ, Jansen-Hoogendijk AM, Jol-van der Zijde CM, van Tol MJD, Bredius RGM, Gungor T, Lankester AC, Moes DJAR. Exposure-response analysis of alemtuzumab in pediatric allogeneic HSCT for nonmalignant diseases: the ARTIC study. Blood Adv. 2023;7(16):4462-4474. doi:10.1182/bloodadvances.2022009051"
  vignette <- "AchiniGutzwiller_2023_alemtuzumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Body weight before the first alemtuzumab dose. Reference (median) weight 18 kg (Table 2; supplement Table S2 'MWT median population body weight (18 kg)'). Fixed allometric exponents 0.75 on linear CL and 1 on the central volume.",
      source_name = "WT"
    ),
    LYMPH_ABS = list(
      description = "Absolute peripheral-blood lymphocyte count at baseline",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value just before the first alemtuzumab infusion; the paper reports it in 10^9 cells/L (numerically 1/1000 of cells/uL). Enters linear CL as the linear-ratio form (1 + cov_lymph_cl * LYMPH_ABS / 2240). Reference 2240 cells/uL = 2.24 x 10^9/L per Table 2 ('LYmed = 2.24 x 10^9/L'); supplement Table S2 footnote prints the median as 2.14 x 10^9/L and supplement Table S1 gives the cohort MEAN as 2.24 (SD 1.87) x 10^9/L.",
      source_name = "LYB"
    )
  )

  compartmentData <- list(
    central = list(analyte = "alemtuzumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "alemtuzumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 53,
    n_studies = 1,
    n_centers = 2,
    n_observations = 698,
    age_range = "IQR 0.8-8.7 years (children and adolescents aged 18 years or younger)",
    age_median = "4.4 years",
    weight_range = "IQR 8.76-33.0 kg",
    weight_median = "17.5 kg",
    sex_female_pct = 38,
    race_ethnicity = "Not reported",
    disease_state = "Children undergoing a first allogeneic hematopoietic stem cell transplantation for nonmalignant diseases: inborn errors of immunity (85%) or severe nonmalignant hematological disorders (15%)",
    dose_range = "IV alemtuzumab in at least 2 infusions of 4-12 h each, total 0.2-1.5 mg/kg (median cumulative 0.60 mg/kg, IQR 0.60-1.00; median 4 doses), usually 0.2 mg/kg/day starting a median of 11 days before HSCT",
    regions = "Switzerland (University Children's Hospital Zurich) and the Netherlands (Leiden University Medical Center)",
    baseline_lymphocytes = "mean 2.24 (SD 1.87) x 10^9/L",
    notes = "ARTIC study, 2010-2019 transplants (prospective and retrospective). Demographics from Table 1 and supplement Table S1; 698 serum concentrations (7-28 per patient) measured by sandwich ELISA (LLOQ 0.0005 ug/mL)."
  )

  ini({
    # Structural parameters: Table 2 final population PK model (NONMEM FOCE-I);
    # structure from supplement Table S2 model 7 and Figure S2.
    lcl <- log(0.214); label("Linear clearance at 18 kg and zero baseline lymphocyte count (L/day)") # Table 2 'CLpop (L per day)' = 0.214
    lvc <- log(0.985); label("Central volume of distribution at 18 kg (L)") # Table 2 'Vdpop (L)' = 0.985
    lk21 <- log(2.63); label("First-order return rate constant from peripheral to central (1/day)") # Table 2 'K21/d' = 2.63
    lvmax_peripheral1 <- log(22.3); label("Maximum rate of saturable distribution from central into peripheral1 (mg/day)") # Table 2 'Tmax (mg per day)' = 22.3
    lkm_peripheral1 <- log(2.23); label("Central concentration at half-maximal saturable distribution rate (ug/mL)") # Table 2 'Tm (ug/mL)' = 2.23
    lvmax <- log(0.0438); label("Maximum rate of saturable elimination (mg/day)") # Table 2 'Vmax (mg per day)' = 0.0438
    lkm <- log(0.633); label("Michaelis-Menten constant of saturable elimination (ug/mL)") # Table 2 'Km (ug/mL)' = 0.633

    # Covariate effects (Table 2 equations; supplement Table S2 model 7)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on linear clearance (unitless)") # Table 2 'Exponent WTmed on CLpop (fixed)' = 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on central volume (unitless)") # Table 2 'Exponent WTmed on Vd (fixed)' = 1
    cov_lymph_cl <- 0.8; label("Linear coefficient of baseline lymphocyte count ratio on linear clearance (unitless)") # Table 2 'Linear function LYmed on CLpop' = 0.8

    # IIV reported as CV%; omega^2 = log(CV^2 + 1). Diagonal (no covariances reported).
    etalcl ~ 0.44053 # Table 2 IIV CL = 74.4 CV%
    etalvc ~ 0.15890 # Table 2 IIV Vd = 41.5 CV%
    etalkm_peripheral1 ~ 0.83769 # Table 2 IIV Tm = 114.5 CV%
    etalkm ~ 1.57240 # Table 2 IIV Km = 195.4 CV%

    # Combined residual error (Results text and Table 2)
    propSd <- 0.279; label("Proportional residual error (fraction)") # Table 2 'Proportional (CV%)' = 27.9
    addSd <- 0.0231; label("Additive residual error (ug/mL)") # Table 2 'Additive (ug/mL)' = 0.0231
  })
  model({
    # Reference values: 18 kg body weight (Table 2 'WTmed = 18 kg') and
    # 2240 cells/uL baseline lymphocyte count (Table 2 'LYmed = 2.24 x 10^9/L').
    cl <- exp(lcl + etalcl) * (WT / 18)^cov_wt_cl * (1 + cov_lymph_cl * LYMPH_ABS / 2240)
    vc <- exp(lvc + etalvc) * (WT / 18)^cov_wt_vc
    k21 <- exp(lk21)
    vmax_peripheral1 <- exp(lvmax_peripheral1)
    km_peripheral1 <- exp(lkm_peripheral1 + etalkm_peripheral1)
    vmax <- exp(lvmax)
    km <- exp(lkm + etalkm)

    kel <- cl / vc

    # Dose mg / volume L = mg/L = ug/mL
    Cc <- central / vc

    d/dt(central) <- -kel * central - vmax * Cc / (km + Cc) -
      vmax_peripheral1 * Cc / (km_peripheral1 + Cc) + k21 * peripheral1
    d/dt(peripheral1) <- vmax_peripheral1 * Cc / (km_peripheral1 + Cc) - k21 * peripheral1

    Cc ~ prop(propSd) + add(addSd)
  })
}
