Sethuramalingam_2026_asparaginase <- function() {
  description <- "One-compartment population PK model with first-order absorption and linear elimination for intramuscular biosimilar native Escherichia coli asparaginase (N-Asp, 10,000 IU/m^2) in Indian children with newly diagnosed acute lymphoblastic leukemia (Sethuramalingam 2026). Body surface area enters the volume of distribution and clearance as power covariates on log(BSA) centred at the arm median BSA of 0.80 m^2. Log-normal inter-individual variability on ka, V and CL; combined additive and proportional residual error on plasma asparaginase activity."
  reference <- "Sethuramalingam S, Mohapatra S, Agarwal PK, Kumar-M P, Hota D, Gopal J, Kulkarni A, Srinivasan A. Comparative assessment of asparaginase activity, population pharmacokinetics, and safety of biosimilar native Escherichia coli and pegylated asparaginase in children with newly diagnosed acute lymphoblastic leukemia: a pharmacometrics-based randomized clinical trial. BMC Cancer. 2026;26:1023. doi:10.1186/s12885-026-16362-y"
  vignette <- "Sethuramalingam_2026_asparaginase"
  units <- list(time = "h", dosing = "IU", concentration = "IU/L")

  compartmentData <- list(
    depot = list(analyte = "asparaginase", units = "IU", specimen = "administration site", verified = TRUE),
    central = list(analyte = "asparaginase", units = "IU", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline BSA. Enters V and CL as log(BSA / 0.80) (Table 3 covariate 'logtBSA', Monolix's centred log-transformed covariate). The paper does not print Monolix's centring constant; the maintainers centre at the N-Asp arm median BSA of 0.80 m^2 (Table 1, IQR 0.58-1.08). The dose is BSA-based (10,000 IU/m^2), so the dose record must carry amt = 10000 * BSA.",
      source_name = "BSA (logtBSA)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on the base model (Methods, PopPK model development); not retained. Only BSA was retained (Discussion: 'Other than BSA, no other covariates influenced the PK of both formulations')."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on the base model; not retained."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on the base model; not retained (BSA retained instead)."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on the base model; not retained (BSA retained instead)."
    ),
    DIS_TALL = list(
      description = "T-cell acute lymphoblastic leukemia indicator (1 = T-ALL, 0 = B-ALL)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (B-ALL)",
      notes = "'type of ALL' screened on the base model; not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_studies = 1L,
    age_range = "1-18 years (eligibility); arm mean 7.71 years (SD 5.09)",
    weight_range = "Arm median 20.23 kg (IQR 12.58-29.65)",
    height_range = "Arm median 113.5 cm (IQR 71-169)",
    bsa_range = "Arm median 0.80 m^2 (IQR 0.58-1.08)",
    sex_female_pct = 28.6,
    race_ethnicity = "Indian patients of South Asian ethnicity (100 percent).",
    disease_state = "Newly diagnosed pediatric acute lymphoblastic leukemia in the induction phase of the ICiCLe protocol; 11 B-ALL (78.6 percent), 3 T-ALL (21.4 percent).",
    dose_range = "Biosimilar native E. coli asparaginase 10,000 IU/m^2 intramuscularly on induction days 9, 12, 15, 18, 21, 24, 27 and 30; the PopPK model was fit to the first dose only.",
    regions = "India (AIIMS Bhubaneswar), October 2020 - July 2023",
    notes = "Randomized open-label parallel-group trial CTRI/2019/06/019520 (Table 1). PK samples at 0, 0.0167, 0.333, 1, 2, 4, 24 and 72 h after the first dose; asparaginase activity by the indooxine assay (LLOQ 2.34 IU/L, ULOQ 1200 IU/L). Fit in Monolix 2020R1. The P-Asp arm of the same trial is Sethuramalingam_2026_pegasparaginase."
  )

  ini({
    lka <- log(0.054); label("Absorption rate constant ka (1/h)") # Table 3, N-ASP final 'ka_pop (/h)' = 0.054
    lvc <- log(5.43); label("Apparent volume of distribution V/F at BSA = 0.80 m^2 (L)") # Table 3, N-ASP final 'V_pop (L)' = 5.43
    lcl <- log(0.32); label("Apparent clearance CL/F at BSA = 0.80 m^2 (L/h)") # Table 3, N-ASP final 'Cl_pop (L/h)' = 0.32
    cov_bsa_vc <- 1.86; label("Power exponent of BSA on V (unitless)") # Table 3, N-ASP final 'beta_V_logtBSA' = 1.86 (Results equation prints 1.85)
    cov_bsa_cl <- 0.14; label("Power exponent of BSA on CL (unitless)") # Table 3, N-ASP final 'beta_Cl_logtBSA' = 0.14

    # Table 3 reports omega as the SD of the random effect; variance = omega^2.
    etalka ~ 0.0225 # Table 3, N-ASP final 'omega_ka' = 0.15 (SD); 0.15^2
    etalvc ~ 1.2769 # Table 3, N-ASP final 'omega_V' = 1.13 (SD); 1.13^2
    etalcl ~ 1.1881 # Table 3, N-ASP final 'omega_Cl' = 1.09 (SD); 1.09^2

    addSd <- 5.73; label("Additive residual error (IU/L)") # Table 3, N-ASP final 'a' = 5.73
    propSd <- 0.41; label("Proportional residual error (fraction)") # Table 3, N-ASP final 'b' = 0.41
  })
  model({
    # Monolix 'logtBSA' = log(BSA / BSA_ref); BSA_ref = 0.80 m^2 is the arm
    # median (Table 1) because the Monolix centring constant is unprinted.
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc + cov_bsa_vc * log(BSA / 0.80))
    cl <- exp(lcl + etalcl + cov_bsa_cl * log(BSA / 0.80))

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # central in IU, vc in L -> IU/L (asparaginase activity)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
