Chen_2022_sirolimus <- function() {
  description <- paste0(
    "One-compartment population PK model with first-order absorption for ",
    "oral sirolimus trough concentrations in Chinese pediatric patients with ",
    "PIK3CD mutation-related immunodeficiency disease (Chen 2022). The ",
    "absorption rate constant ka is fixed at 0.485 1/h from the literature ",
    "because only trough concentrations were collected. Apparent oral ",
    "clearance CL/F is allometrically scaled by body weight (fixed exponent ",
    "0.75, reference 70 kg) and reduced by 76.2% (CL/F ratio 1:0.238) with ",
    "concomitant posaconazole. Apparent volume of distribution V/F scales ",
    "linearly with body weight (fixed exponent 1, reference 70 kg). ",
    "Exponential IIV on CL/F only; additive residual error."
  )
  reference <- paste0(
    "Chen X, Wang J, Lan J, Ge X, Xu H, Zhang Y, Li Z. Initial sirolimus ",
    "dosage recommendations for pediatric patients with PIK3CD ",
    "mutation-related immunodeficiency disease. Front Pharmacol. ",
    "2022;13:919487. doi:10.3389/fphar.2022.919487."
  )
  vignette <- "Chen_2022_sirolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Allometric scaling on CL/F (exponent 0.75) and V/F (exponent 1), ",
        "both fixed, normalised to 70 kg (Chen 2022 Methods Eq. 5 and ",
        "Results Eqs. 8-9). Table 1: 23.46 +/- 7.72 kg, median 22.00 ",
        "(range 10.00-63.00) kg."
      ),
      source_name = "WT"
    ),
    CONMED_POSACONAZOLE = list(
      description = "Concomitant posaconazole indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant posaconazole)",
      notes = paste0(
        "1 = co-administered posaconazole, 0 = not (Chen 2022 Results text ",
        "below Eq. 9: 'Where a patient was co-administered posaconazole, ",
        "the POS value is 1, otherwise the POS value is 0'). Enters CL/F ",
        "via Eq. 7 and Eq. 8 as (1 + theta * POS) with theta = -0.762, ",
        "giving a CL/F ratio of 1:0.238 without:with posaconazole ",
        "(attributed to CYP3A4 inhibition). Table 1: 2 of 24 patients ",
        "received posaconazole. Posaconazole formulation, dose, and ",
        "whether the indicator was time-varying within a patient are not ",
        "reported."
      ),
      source_name = "POS"
    )
  )

  # Covariates screened in the stepwise search (Chen 2022 Methods 'Model
  # establishment' and Table 1) but not retained in the final model.
  # Documentation only.
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened ('gender'), not retained. Table 1: 16 boys, 8 girls.",
      source_name = "Gender"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 8.79 +/- 3.65 years, median 7.94 (range 2.15-17.92).",
      source_name = "Age"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 40.17 +/- 5.52 g/L, median 40.90 (range 26.10-50.20).",
      source_name = "Albumin"
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1 (IU/L): 15.71 +/- 6.16, median 15.90 (range 2.82-28.60).",
      source_name = "Alanine transaminase"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1 (IU/L): 28.31 +/- 8.95, median 25.96 (range 15.20-51.50).",
      source_name = "Aspartate transaminase"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 31.06 +/- 10.78 umol/L, median 28.00 (range 17.00-58.00).",
      source_name = "Creatinine"
    ),
    UREA = list(
      description = "Serum urea",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 3.82 +/- 0.98 mmol/L, median 3.57 (range 2.60-6.70). Reported as urea, not BUN.",
      source_name = "Urea"
    ),
    TPRO = list(
      description = "Total serum protein",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 70.67 +/- 7.36 g/L, median 70.80 (range 55.80-87.30).",
      source_name = "Total protein"
    ),
    TBA = list(
      description = "Total serum bile acids",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 6.35 +/- 4.12 umol/L, median 5.80 (range 0.90-13.70).",
      source_name = "Total bile acid"
    ),
    DBIL = list(
      description = "Direct bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 2.79 +/- 1.42 umol/L, median 2.40 (range 0.80-6.30).",
      source_name = "Direct bilirubin"
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 8.79 +/- 3.89 umol/L, median 9.25 (range 2.90-16.60).",
      source_name = "Total bilirubin"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 35.96 +/- 6.80%, median 35.01 (range 24.20-50.50).",
      source_name = "Hematocrit"
    ),
    HGB = list(
      description = "Hemoglobin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 116.67 +/- 24.72 g/L, median 119.50 (range 71.00-166.00).",
      source_name = "Hemoglobin"
    ),
    MCH = list(
      description = "Mean corpuscular hemoglobin",
      units = "pg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 25.77 +/- 2.80 pg, median 26.85 (range 18.70-28.60).",
      source_name = "Mean corpuscular hemoglobin"
    ),
    MCHC = list(
      description = "Mean corpuscular hemoglobin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened, not retained. Table 1: 323.58 +/- 24.58 g/L, median 329.00 (range 273.00-364.00).",
      source_name = "Mean corpuscular hemoglobin concentration"
    ),
    CONMED_CEFDINIR = list(
      description = "Concomitant cefdinir indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no cefdinir)",
      notes = "Screened, not retained. Table 1: 11 of 24 patients.",
      source_name = "Cefdinir"
    ),
    CONMED_OMEPRAZOLE = list(
      description = "Concomitant omeprazole indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no omeprazole)",
      notes = "Screened, not retained. Table 1: 4 of 24 patients.",
      source_name = "Omeprazole"
    ),
    CONMED_SULFAMETHOXAZOLE = list(
      description = "Concomitant sulfamethoxazole indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no sulfamethoxazole)",
      notes = "Screened, not retained. Table 1: 12 of 24 patients.",
      source_name = "Sulfamethoxazole"
    )
  )

  # Methods 'Patients': trough sirolimus concentrations were measured with
  # the Emit 2000 Sirolimus Assay (Siemens Healthcare Diagnostics Inc.), a
  # whole-blood immunoassay; Methods does not explicitly name the matrix
  # ('whole blood'), so verified = FALSE on central.
  compartmentData <- list(
    depot = list(analyte = "sirolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sirolimus", units = "mg", specimen = "whole blood", verified = FALSE)
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "2.15-17.92 years (median 7.94; mean +/- SD 8.79 +/- 3.65)",
    weight_range = "10.00-63.00 kg (median 22.00; mean +/- SD 23.46 +/- 7.72)",
    sex_female_pct = 33.3,
    race_ethnicity = "Not reported (single centre in Shanghai, China)",
    disease_state = "PIK3CD mutation-related immunodeficiency disease (activated PI3K-delta syndrome type 1, APDS-1), pediatric",
    dose_range = paste0(
      "Oral sirolimus once daily, titrated by routine TDM (individual doses ",
      "not tabulated); Monte Carlo simulations evaluated 0.01-0.10 mg/kg/day"
    ),
    regions = "China (single centre: Children's Hospital of Fudan University, Shanghai)",
    co_medication = "Posaconazole 2/24, cefdinir 11/24, omeprazole 4/24, sulfamethoxazole 12/24 (Table 1).",
    sampling_design = paste0(
      "Retrospective routine TDM, September 2017 - January 2022; trough ",
      "sirolimus concentrations measured by Emit 2000 Sirolimus Assay ",
      "(Siemens Healthcare Diagnostics Inc.). Total number of observations ",
      "not reported."
    ),
    target_range = "Trough 5-15 ng/mL used for Monte Carlo initial dosage recommendations.",
    notes = paste0(
      "16 boys and 8 girls (Table 1). Estimated in NONMEM 7 by FOCE-I with ",
      "1,000-replicate bootstrap validation. Only trough concentrations were ",
      "collected, so ka was fixed at 0.485 1/h from Wang et al. (2020)."
    )
  )

  ini({
    # Chen 2022 Table 2 (final model), Methods Eqs. 1, 2, 5, 7, Results Eqs. 8-9
    lka <- fixed(log(0.485)); label("Absorption rate constant ka, from Wang 2020 (1/h)")  # Methods 'Model establishment' and Table 2: Ka = 0.485 (fixed), from Wang et al. 2020
    lcl <- log(10.4); label("Apparent oral clearance CL/F at 70 kg without posaconazole (L/h)")  # Table 2 CL/F = 10.4 L/h, SE 0.173; Eq. 8
    lvc <- log(583); label("Apparent volume of distribution V/F at 70 kg (L)")  # Table 2 V/F = 583 L, SE 0.465; Eq. 9

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)")  # Methods Eq. 5: index = 0.75 for CL/F (Anderson and Holford 2008); Eq. 8
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)")  # Methods Eq. 5: index = 1 for V/F (Anderson and Holford 2008); Eq. 9

    cov_conmed_posaconazole_cl <- -0.762; label("Fractional change in CL/F with concomitant posaconazole (unitless)")  # Table 2 theta POS on CL/F = -0.762, SE 1.144; Eq. 7 and Eq. 8

    # Methods Eq. 1 defines eta_i with variance omega^2; Table 2 reports
    # omega CL/F = 0.303 as the SD of eta (variance = 0.303^2 = 0.091809).
    # The SD reading reproduces Figures 3-5 (target attainment and >15 ng/mL
    # probabilities), whereas treating 0.303 as a variance lowers peak PTA
    # by ~25 percentage points (see vignette). No IIV was retained on V/F.
    etalcl ~ 0.091809  # Table 2 omega CL/F = 0.303 (SD), SE 2.208; squared to variance 0.091809

    # Methods Eq. 2 defines additive residual error epsilon_1 with variance
    # sigma^2; Table 2 reports sigma 1 = 3.674 as the additive SD in ng/mL,
    # consistent with Figure 1D/1F CWRES scaling (see vignette).
    addSd <- 3.674; label("Additive residual error (ng/mL)")  # Table 2 sigma 1 = 3.674, SE 0.419, additive error; Methods Eq. 2
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl *
      (1 + cov_conmed_posaconazole_cl * CONMED_POSACONAZOLE)
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # dose in mg, V/F in L -> mg/L; multiply by 1000 for ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
