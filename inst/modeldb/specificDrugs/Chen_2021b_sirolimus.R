Chen_2021b_sirolimus <- function() {
  description <- paste0(
    "One-compartment population PK model with first-order absorption for ",
    "oral sirolimus whole-blood trough concentrations in Chinese pediatric ",
    "patients with lymphangioma (Chen 2021b). The absorption rate constant ka ",
    "is fixed at 0.485 1/h from the group's earlier pediatric sirolimus model ",
    "because only routine therapeutic-drug-monitoring troughs were ",
    "available. Apparent oral clearance CL/F is allometrically scaled by body ",
    "weight (fixed exponent 0.75) and apparent volume V/F linearly (fixed ",
    "exponent 1), both normalised to 70 kg; body weight is the only retained ",
    "covariate. Exponential IIV on CL/F only; additive residual error."
  )
  reference <- paste0(
    "Chen X, Wang D, Wang G, Huang Y, Yu X, Lu J, Zhai X, Xu H, Li Z. ",
    "Optimization of Initial Dose Regimen for Sirolimus in Pediatric Patients ",
    "With Lymphangioma. Front Pharmacol. 2021;12:668952. ",
    "doi:10.3389/fphar.2021.668952."
  )
  vignette <- "Chen_2021b_sirolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Allometric scaling on CL/F (exponent 0.75) and V/F (exponent 1), ",
        "both fixed, normalised to a 70 kg standard weight (Methods Eq. 3; ",
        "Results Eqs. 6-7). Table 1: 22.27 +/- 9.87 kg, median 21.00 (range ",
        "4.00-54.00) kg."
      ),
      source_name = "weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (Supplementary Figure, individual CL/F vs AGE) and not retained; only body weight entered the final model (Results, Modeling)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Collected (Methods, Patients; Table 1: 12 boys, 3 girls) and not retained in the final model."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened (Supplementary Figure, ALB) and not retained."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened (Supplementary Figure, ALT) and not retained."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened (Supplementary Figure, AST) and not retained."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened (Supplementary Figure, CR) and not retained."
    ),
    TPRO = list(
      description = "Total serum protein",
      units = "g/L",
      type = "continuous",
      notes = "Screened (Supplementary Figure, TP) and not retained."
    ),
    TBA = list(
      description = "Total serum bile acids",
      units = "umol/L",
      type = "continuous",
      notes = "Screened (Supplementary Figure, TBA) and not retained."
    ),
    DBIL = list(
      description = "Direct bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened (Supplementary Figure, DBIL) and not retained."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened (Supplementary Figure, TBIL) and not retained."
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure, HCT) and not retained."
    ),
    HGB = list(
      description = "Hemoglobin",
      units = "g/L",
      type = "continuous",
      notes = "Screened (Supplementary Figure, HGB) and not retained."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "sirolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sirolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "0.12-16.39 years (median 6.80; mean +/- SD 7.29 +/- 3.11)",
    weight_range = "4.00-54.00 kg (median 21.00; mean +/- SD 22.27 +/- 9.87)",
    sex_female_pct = 20,
    race_ethnicity = c(Asian = 100),
    disease_state = "Lymphangioma (lymphatic malformation), pediatric",
    dose_range = "Oral sirolimus titrated by TDM; individual doses and the number of concentrations are not reported",
    regions = "China (single centre: Children's Hospital of Fudan University, Shanghai)",
    sampling_design = paste0(
      "Retrospective routine TDM, May 2016 - December 2020; whole-blood ",
      "trough concentrations measured by Emit 2000 immunoassay (linear range ",
      "3.5-30 ng/mL)."
    ),
    notes = paste0(
      "12 boys and 3 girls. Estimated in NONMEM 7 by FOCE-I; 1,000-replicate ",
      "bootstrap and pcVPC. Urea, mean corpuscular hemoglobin and mean ",
      "corpuscular hemoglobin concentration were also screened (Table 1, ",
      "Supplementary Figure) and not retained."
    )
  )

  ini({
    # Chen 2021b Table 2 (final model), Results Eqs. 6-7
    lka <- fixed(log(0.485)); label("Absorption rate constant ka (1/h)")  # Table 2 Ka = 0.485 (fixed), from Wang 2020 (Methods, Population Pharmacokinetic Model)
    lcl <- log(11.3); label("Apparent oral clearance CL/F at 70 kg (L/h)")  # Table 2 CL/F = 11.3 L/h/70 kg, SE 9.5%; Eq. 6
    lvc <- log(388); label("Apparent volume of distribution V/F at 70 kg (L)")  # Table 2 V/F = 388 L/70 kg, SE 41.8%; Eq. 7

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)")  # Methods Eq. 3, power = 0.75 for CL/F; Eq. 6
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)")  # Methods Eq. 3, power = 1 for V/F; Eq. 7

    # Table 2 reports omega CL/F = 0.303 as the SD of eta (variance =
    # 0.303^2 = 0.091809). The SD reading reproduces the target-attainment
    # curves of Figures 4-5 and the trough spread of Figure 3; the variance
    # reading does not (see the vignette Assumptions section).
    etalcl ~ 0.091809   # Table 2 omega CL/F = 0.303 (SD), SE 18.5%

    addSd <- 3.578; label("Additive residual error (ng/mL)")  # Table 2 sigma 1 = 3.578 ng/mL, additive error, SE 3.7%
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # dose mg, V/F L -> mg/L; x1000 to ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
