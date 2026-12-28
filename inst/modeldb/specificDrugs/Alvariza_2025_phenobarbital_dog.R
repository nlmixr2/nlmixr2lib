Alvariza_2025_phenobarbital_dog <- function() {
  description <- paste(
    "Veterinary (client-owned dog).",
    "One-compartment population PK model with enzyme-turnover autoinduction",
    "for oral phenobarbital monotherapy in client-owned epileptic dogs at",
    "steady state (Alvariza 2025 Table 2, Eqs. 8-11). First-order oral",
    "absorption (ka fixed at 0.6/h in Table 2; 0.61/h in Methods) feeds a",
    "central compartment whose apparent volume scales linearly with body",
    "weight (V/F = 20 * (WT / 20) L, fixed). Apparent baseline clearance",
    "(CL/F = 0.015 L/h at WT = 20 kg, AGE = 5 years) scales with body weight",
    "by a fixed 0.75 allometric exponent and with age by an estimated power",
    "exponent (-0.15), and is multiplied by a relative metabolizing-enzyme",
    "pool (enzyme(0) = 1). Phenobarbital autoinduction is modelled as",
    "saturable inhibition of first-order enzyme degradation",
    "(d(enzyme)/dt = kenz - kenz * (1 - Cc / (Cc + ic50)) * enzyme),",
    "yielding steady-state enzyme induction (1 + Cc / ic50) over roughly",
    "15 days. Log-normal inter-individual (omega_CL = 0.28) and",
    "inter-occasion (gamma_CL = 0.34) variability act on baseline CL/F;",
    "residual error is additive (1.32 mg/L; 1 mg/L = 1 ug/mL)."
  )
  reference <- paste(
    "Alvariza S, Ibarra M, Guevara N, Maldonado C, Vazquez M, Feijoo G,",
    "Suarez G. (2025).",
    "Pharmacometrics modeling and simulation to assist phenobarbital dose",
    "optimization in dogs.",
    "Front Vet Sci. 12:1644003.",
    "doi:10.3389/fvets.2025.1644003.",
    sep = " "
  )
  vignette <- "Alvariza_2025_phenobarbital_dog"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "phenobarbital",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "phenobarbital",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    enzyme = list(
      analyte = "metabolizing enzyme pool (relative to baseline)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centered at 20 kg (population median / weighted mean; Alvariza 2025",
        "Eqs. 10-11). Scales apparent volume linearly (exponent 1, fixed) and",
        "apparent baseline clearance allometrically (exponent 0.75, fixed).",
        "Training cohort mean +/- SD: 21.3 +/- 14.0 kg (validation cohort:",
        "21.6 +/- 12.0 kg; Table 1)."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centered at 5 years (population median; Alvariza 2025 Eq. 11).",
        "Enters apparent baseline clearance as a power function",
        "(AGE / 5)^cov_age_cl with cov_age_cl = -0.15 (Table 2, beta_CL_tAGE).",
        "Training cohort mean +/- SD: 5.4 +/- 3.5 years (validation cohort:",
        "4.8 +/- 2.8 years; Table 1)."
      ),
      source_name = "AGE"
    ),
    OCC = list(
      description = "Occasion index for inter-occasion variability on CL/F",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- nesting level of the inter-occasion random effect",
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_lcl ~ ... | OCC',",
        "representing the Monolix gamma_CL inter-occasion variability reported",
        "in Table 2 (121 TDM samples from 100 training dogs; 53 samples from",
        "50 validation dogs). rxode2 draws the occasion effect per subject",
        "and occasion only when at least one subject has two or more OCC",
        "levels; if the whole event table has only one OCC level, rxSolve()",
        "errors with 'parameter(s) are required for solving: THETA[1]'",
        "(including under zeroRe()). Supply at least two OCC levels per",
        "simulation (e.g. OCC = 1 during initiation/loading and OCC = 2 at",
        "steady-state maintenance, or an evid = 2 record with a second OCC)."
      ),
      source_name = "occasion"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened on CL/F using an exponential model (Alvariza 2025 Eq. 4,",
        "coded 1 = male, 0 = female in the paper) and NOT retained in",
        "stepwise selection (Results: 'sex was not a significant covariate').",
        "Training cohort: 57 male / 43 female (43% female); validation cohort:",
        "30 male / 20 female (40% female; Table 1)."
      )
    )
  )

  population <- list(
    species = "dog (client-owned, mixed breeds)",
    n_subjects = 100L,
    n_studies = 1L,
    n_observations = 121L,
    n_validation_subjects = 50L,
    n_validation_observations = 53L,
    age_range = "mean 5.4 +/- 3.5 years (training); 4.8 +/- 2.8 years (validation)",
    age_median = "5 years (centering value, Eq. 11)",
    weight_range = "mean 21.3 +/- 14.0 kg (training); 21.6 +/- 12.0 kg (validation)",
    weight_median = "20 kg (centering value, Eqs. 10-11)",
    sex_female_pct = 43,
    disease_state = "Client-owned dogs with epilepsy undergoing oral phenobarbital monotherapy at steady state (>= 20 days after treatment initiation); no breed restrictions",
    dose_range = "Commercial oral phenobarbital tablets (15, 40, or 100 mg, whole or halved); typical clinical dosing 2.5-5.5 mg/kg; simulated optimized dosing 3-8 mg/kg q12h after 20-25 mg/kg loading (Table 3)",
    regions = "Uruguay (Therapeutic Drug Monitoring Service, University Hospital, Universidad de la Republica)",
    notes = paste(
      "Demographics from Alvariza 2025 Table 1 (100 training dogs, 121 serum",
      "samples; 50 external validation dogs, 53 serum samples). Serum",
      "phenobarbital measured by Abbott ARCHITECT iPhenobarbital CMIA",
      "(validated range 1.1-80.0 ug/mL, LLOQ 1.1 ug/mL). Modeled with SAEM",
      "in MonolixSuite 2023R1; simulations performed in Simulx 2023R1."
    )
  )

  ini({
    # Structural parameters (Alvariza 2025 Table 2, Eqs. 8-11).
    # Table 2 reports ka_pop = 0.6/h Fixed (Methods prose states 0.61/h from
    # literature refs 3, 5, 11) and V_pop = 20 L Fixed at WT = 20 kg.
    lka     <- fixed(log(0.6));   label("First-order oral absorption rate constant (1/h)")                                          # Table 2 'ka_pop (h-1)' = 0.6 Fixed (Methods text: 0.61 h-1)
    lvc     <- fixed(log(20));    label("Apparent central volume of distribution at 20 kg body weight (L)")                         # Table 2 'V_pop (L)' = 20 Fixed; Eq. 10 reference WT = 20 kg
    lcl     <- log(0.015);        label("Apparent baseline oral clearance at 20 kg body weight and 5 years age (L/h)")              # Table 2 'CL_pop (L/h)' = 0.015 (SE 0.001, RSE 6.26%)
    lkenz   <- log(0.15);         label("Enzyme turnover rate constant (1/h)")                                                      # Table 2 'Kenz_pop h-1' = 0.15 (SE 0.052, RSE 34.5%); Kenzin = Kenzout = Kenz_pop
    lic50   <- log(1.77);         label("Phenobarbital concentration for half-maximal inhibition of enzyme degradation (mg/L)")     # Table 2 'IC50_pop (mg/L)' = 1.77 (SE 0.093, RSE 5.24%)

    # Covariate effects on CL/F and V/F (Alvariza 2025 Table 2, Eqs. 10-11).
    cov_wt_cl  <- fixed(0.75);      label("Allometric exponent of body weight on clearance (unitless)")                               # Results & Eq. 11: fixed allometric exponent 3/4 = 0.75
    cov_wt_vc  <- fixed(1);         label("Allometric exponent of body weight on central volume (unitless)")                          # Results & Eq. 10: V = Vpop * (WT / 20), linear WT scaling
    cov_age_cl <- -0.15;            label("Power exponent of age on clearance (unitless)")                                            # Table 2 'beta_CL_tAGE' = -0.15 (SE 0.057, RSE 37.5%); Eq. 11

    # Random effects on CL/F (Alvariza 2025 Table 2).
    # Monolix reports standard deviations (omega_CL = 0.28, gamma_CL = 0.34);
    # nlmixr2 ini() takes variances (SD^2).
    etalcl     ~ 0.28^2           # Table 2 'omega_CL' = 0.28 (Monolix SD, CV 29.08%, SE 0.092, RSE 32.1%); var = 0.0784
    etaiov_lcl ~ 0.34^2 | OCC     # Table 2 'gamma_CL' = 0.34 (Monolix SD, CV 34.72%, SE 0.079, RSE 23.5%); var = 0.1156

    # Residual unexplained variability (Alvariza 2025 Table 2, Eq. 2).
    # Additive error in mg/L (= ug/mL).
    addSd <- 1.32;                label("Additive residual error (mg/L)")                                                           # Table 2 'a' = 1.32 (SE 0.37, RSE 27.7%); Eq. 2: Ci,j = Cpred,i,j + a * eps_i,j
  })

  model({
    # 1. Individual parameters (Eqs. 1, 10, 11)
    ka   <- exp(lka)
    vc   <- exp(lvc) * (WT / 20)^cov_wt_vc
    cl   <- exp(lcl + etalcl + etaiov_lcl) * (WT / 20)^cov_wt_cl * (AGE / 5)^cov_age_cl
    kenz <- exp(lkenz)
    ic50 <- exp(lic50)

    # 2. Micro-constant and serum concentration (mg/L = ug/mL)
    kel <- cl / vc
    Cc  <- central / vc

    # 3. ODE system: one-compartment oral PK with enzyme-turnover autoinduction.
    #    Printed Eqs. 8-9 omit '* depot' on ka and '* enzyme' on the enzyme
    #    degradation term; restored here per Figure 1 and Hassan/Smythe
    #    enzyme-turnover structure, verified against Figure 5.
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * enzyme * central
    d/dt(enzyme)  <-  kenz - kenz * (1 - Cc / (Cc + ic50)) * enzyme
    enzyme(0)     <-  1

    # 4. Observation and additive residual error (Eq. 2)
    Cc ~ add(addSd)
  })
}
