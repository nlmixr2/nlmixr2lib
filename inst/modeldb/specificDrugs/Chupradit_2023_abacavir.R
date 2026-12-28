Chupradit_2023_abacavir <- function() {
  description <- "One-compartment population PK model for oral abacavir in African children living with HIV weighing under 25 kg and dosed with abacavir/lamivudine 60/30 mg dispersible tablets by WHO weight band (Chupradit 2023), with first-order absorption, allometric body-weight scaling of CL/F and V/F (fixed exponents 0.75 and 1, reference 12.9 kg), a hyperbolic (Hill fixed to 1) postnatal-age maturation function on CL/F, inter-individual variability on CL/F and ka, and inter-occasion variability on relative bioavailability and ka."
  reference <- paste(
    "Chupradit S, Wamalwa DC, Maleche-Obimbo E, Kekitiinwa AR,",
    "Mwanga-Amumpaire J, Bukusi EA, Nyandiko WM, Mbuthia JK, Swanson A,",
    "Cressey TR, Punyawudho B, Musiime V. Abacavir Drug Exposures in",
    "African Children Under 14 kg Using Pediatric Solid Fixed Dose",
    "Combinations According to World Health Organization Weight Bands.",
    "J Pediatric Infect Dis Soc. 2023;12(11):574-580.",
    "doi:10.1093/jpids/piad082.",
    sep = " "
  )
  vignette <- "Chupradit_2023_abacavir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c("mat50_cl")

  compartmentData <- list(
    depot = list(analyte = "abacavir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "abacavir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying (recorded at each visit). Allometric scaling of CL/F (exponent 0.75) and V/F (exponent 1), both fixed, with reference weight 12.9 kg (Chupradit 2023 Methods and Table 2 units 'L/h/12.9kg' and 'L/12.9kg').",
      source_name = "WT"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying (recorded at each visit). Chupradit 2023 Eq. 1 carries PNA in years; model() converts with PNA / 12 before the hyperbolic maturation function MF = PNA^HILL / (MAT50^HILL + PNA^HILL), MAT50 = 0.483 years, HILL fixed to 1.",
      source_name = "PNA"
    ),
    OCC = list(
      description = "Occasion (study visit) index for inter-occasion variability on relative bioavailability and ka",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Chupradit 2023 does not define an occasion or state an occasion count. Sampling visits were the 1-month visit and every 6 months thereafter, so one occasion per sampling visit is the natural reading; occasions 1-4 are encoded (the cohort averaged 2254 / 387 = 5.8 samples per child, about 2.4 visits). Records with OCC outside 1-4 carry no IOV.",
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in the stepwise covariate search (Chupradit 2023 Methods) and not retained in the final model."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the stepwise covariate search (Chupradit 2023 Methods) and not retained in the final model."
    ),
    MALNUTRITION_WAZ = list(
      description = "Malnutrition status by weight-for-age z-score: normal (WAZ > -2), moderate (-3 < WAZ < -2), severe (WAZ < -3)",
      units = "(category)",
      type = "categorical",
      reference_category = "normal (WAZ > -2)",
      notes = "Significant on CL/F in forward inclusion but removed in backward deletion (Chupradit 2023 Results); not in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 387L,
    n_studies = 1L,
    n_observations = 2254L,
    age_range = "0.3-9.7 years at baseline",
    age_mean = "2.91 years (SD 1.74) at baseline",
    weight_range = "4.4-23 kg at baseline",
    weight_mean = "11.95 kg (SD 3.69) at baseline",
    sex_female_pct = 49.61,
    race_ethnicity = "Black African (Kenya and Uganda)",
    disease_state = "Children living with HIV on lopinavir/ritonavir 40/10 mg oral pellet-based ART with an abacavir/lamivudine backbone; 73.9% normal or mild malnutrition (WAZ > -2), 15.8% moderate (WAZ -2 to -3), 10.3% severe (WAZ < -3).",
    dose_range = "Abacavir/lamivudine 60/30 mg dispersible tablets twice daily by WHO weight band: 1, 1.5, 2, 2.5 and 3 tablets (60, 90, 120, 150 and 180 mg abacavir) for 3-5.9, 6-9.9, 10-13.9, 14-19.9 and 20-24.9 kg.",
    regions = "Kenya, Uganda",
    co_medication = "Lopinavir/ritonavir 40/10 mg oral pellets; children on NNRTIs, integrase inhibitors, other protease inhibitors or rifampicin were not included.",
    studies = "LIVING study (NCT02346487).",
    notes = "Baseline demographics from Chupradit 2023 Table 1. Weight-band counts at baseline: 10 (3-5.9 kg), 118 (6-9.9), 135 (10-13.9), 116 (14-19.9), 8 (20-24.9). Sparse steady-state sampling: pre-dose, 0-1 h and 4-8 h post-dose at the 1-month visit, then pre-dose and 2-6 h post-dose every 6 months. LC-MS/MS LLOQ 20 ng/mL (0.02 mg/L); BQL data handled with the M3 method."
  )

  ini({
    # Structural parameters, typical values for a 12.9 kg child (Table 2).
    # CL/F is the fully mature value: Eq. 1 multiplies it by MF(PNA), which
    # is not normalised to the reference child.
    lcl <- log(21.40)
    label("Apparent oral clearance CL/F at 12.9 kg, fully mature (L/h)") # Table 2 'CL/F (L/h/12.9kg)' 21.40 (RSE 6.90%)
    lvc <- log(7.20)
    label("Apparent volume of distribution V/F at 12.9 kg (L)") # Table 2 'V/F (L/12.9kg)' 7.20 (RSE 10.80%)
    lka <- log(0.37)
    label("First-order absorption rate constant ka (1/h)") # Table 2 'Ka (/h)' 0.37 (RSE 3.60%)
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability, reference for the IOV on F (unitless)") # Results: IOV on F included; F not printed in Table 2, so the typical F is the conventional fixed 1

    # Allometric exponents, fixed (Methods, Population Pharmacokinetic Analysis).
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)") # Methods: 'exponents fixed at 0.75 and 1'
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V/F (unitless)") # Methods: 'exponents fixed at 0.75 and 1'

    # Maturation of CL/F on postnatal age, Eq. 1.
    mat50_cl <- 0.483
    label("Postnatal age at 50% of mature CL/F, MAT50 (year)") # Table 2 'MAT50 (years)' 0.483 (RSE 26.90%); Results '5.80 months'
    hill_cl <- fixed(1)
    label("Hill coefficient of the CL/F maturation function (unitless)") # Table 2 'HILL' 1 Fix

    # Inter-individual variability, exponential model; %CV converted with
    # omega^2 = log(1 + CV^2).
    etalcl ~ 0.081823 # Table 2 'IIVCL, %CV' 29.20; log(1 + 0.292^2)
    etalka ~ 0.046429 # Table 2 'IIVKa, %CV' 21.80; log(1 + 0.218^2)

    # Inter-occasion variability, one eta per occasion with occasions 2-4
    # sharing the occasion-1 variance (NONMEM BLOCK(1) SAME convention).
    etaiov_fdepot_1 ~ 0.204227 # Table 2 'IOV F, %CV' 47.60; log(1 + 0.476^2)
    etaiov_fdepot_2 ~ fixed(0.204227) # equal to occasion 1
    etaiov_fdepot_3 ~ fixed(0.204227) # equal to occasion 1
    etaiov_fdepot_4 ~ fixed(0.204227) # equal to occasion 1
    etaiov_ka_1 ~ 0.064927 # Table 2 'IOV Ka, %CV' 25.90; log(1 + 0.259^2)
    etaiov_ka_2 ~ fixed(0.064927) # equal to occasion 1
    etaiov_ka_3 ~ fixed(0.064927) # equal to occasion 1
    etaiov_ka_4 ~ fixed(0.064927) # equal to occasion 1

    # Residual error, proportional (Methods).
    propSd <- 0.517
    label("Proportional residual error (fraction)") # Table 2 'Proportional (%)' 51.70 (RSE 4.50%)
  })

  model({
    # 1. Occasion indicators for the inter-occasion variability.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 +
      oc3 * etaiov_ka_3 + oc4 * etaiov_ka_4

    # 2. Maturation of CL/F, Eq. 1: MF = PNA^HILL / (MAT50^HILL + PNA^HILL)
    # with PNA in years (canonical PNA is in months).
    pna_yr <- PNA / 12
    mf_cl <- pna_yr^hill_cl / (mat50_cl^hill_cl + pna_yr^hill_cl)

    # 3. Individual parameters, allometric reference weight 12.9 kg.
    cl <- exp(lcl + etalcl) * (WT / 12.9)^cov_wt_cl * mf_cl
    vc <- exp(lvc) * (WT / 12.9)^cov_wt_vc
    ka <- exp(lka + etalka + iov_ka)
    kel <- cl / vc

    # 4. One-compartment disposition with first-order absorption.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 5. Relative bioavailability with inter-occasion variability.
    f(depot) <- exp(lfdepot + iov_fdepot)

    # 6. Concentration (mg / L = mg/L) and proportional residual error.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
