Steffens_2023_carbimazole <- function() {
  description <- "PK/PD model of carbimazole (via its active metabolite methimazole) and levothyroxine on free thyroxine (FT4) in children and adolescents with Graves' disease (Steffens 2023). A literature-fixed linear PK model (carbimazole absorption, first-order conversion to methimazole, two-compartment methimazole disposition with weight-proportional volume) drives an Imax inhibition of the endogenous T4 production rate of a one-compartment T4 turnover model that also receives oral levothyroxine during block-and-replace therapy. Endogenous T4 production depends on age at diagnosis and disease severity (mild / moderate / severe); the T4 volume scales with time-varying body weight. Fitted in Monolix to 494 FT4 measurements from 44 Swiss children."
  reference <- "Steffens B, Koch G, Gachter P, Bachmann S, Schropp J, Szinnai G, Pfister M. Clinically practical pharmacometrics computer model to evaluate and personalize pharmacotherapy in pediatric rare diseases: application to Graves' disease. Front Med (Lausanne). 2023;10:1099470. doi:10.3389/fmed.2023.1099470"
  vignette <- "Steffens_2023_carbimazole"
  units <- list(
    time = "day",
    dosing = "mg (carbimazole, into depot) and ug (levothyroxine, into depot_lt4)",
    concentration = "mg/L (methimazole, Cc_mmz) and pmol/L (free thyroxine, ft4)"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying (the authors linearly interpolated missing visit weights). Scales the methimazole volume proportionally (VM = fVM * WT) and the T4 volume as a power of WT / 42.7 kg, where 42.7 kg is the median weight of the cohort over the entire treatment duration.",
      source_name = "W(t)"
    ),
    AGE_DIAGNOSIS = list(
      description = "Age at diagnosis of Graves' disease",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Disease: paediatric Graves' disease. Time-fixed. Power effect on the endogenous T4 production rate, log(kendo_i) = log(kendo) + 0.464 * log(AGE_DIAGNOSIS / 8.98); 8.98 years is the Monolix weighted-mean centring value.",
      source_name = "AGE (age at diagnosis)"
    ),
    DIS_GRAVES_MOD = list(
      description = "Moderate Graves' disease at diagnosis indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (mild or severe Graves' disease; mild is the reference when DIS_GRAVES_SEV is also 0)",
      notes = "1 = moderate Graves' disease (FT4 at diagnosis 50-70 pmol/L, Leger et al.); 0 otherwise. Paired with DIS_GRAVES_SEV; both 0 = mild (FT4 < 50 pmol/L), the reference group. Three patients without an FT4 at diagnosis were graded from TSH and/or total T4.",
      source_name = "disease severity category (Cat 2 = moderate)"
    ),
    DIS_GRAVES_SEV = list(
      description = "Severe Graves' disease at diagnosis indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (mild or moderate Graves' disease; mild is the reference when DIS_GRAVES_MOD is also 0)",
      notes = "1 = severe Graves' disease (FT4 at diagnosis > 70 pmol/L, Leger et al.); 0 otherwise. Paired with DIS_GRAVES_MOD; at most one of the two may be 1.",
      source_name = "disease severity category (Cat 1 = severe)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Tested as a covariate (Methods, 'Covariate testing') but not retained in the final model."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "carbimazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "carbimazole", units = "mg", specimen = "plasma", verified = TRUE),
    central_mmz = list(analyte = "methimazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_mmz = list(analyte = "methimazole", units = "mg", specimen = "not applicable", verified = TRUE),
    depot_lt4 = list(analyte = "levothyroxine", units = "ug", specimen = "administration site", verified = TRUE),
    t4_serum = list(
      analyte = "thyroxine (total; endogenous plus levothyroxine)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    )
  )

  # Carbimazole doses (mg) go into depot; levothyroxine doses (ug) into depot_lt4.
  dosing <- c("depot", "depot_lt4")

  # Free thyroxine is the model's only observed output; no registered PD-output
  # name covers it, and a single paper does not mint one.
  paper_specific_compartments <- c("ft4")
  paper_specific_parameters <- c("lv_t4_serum")

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 1L,
    n_observations = "494 FT4 measurements",
    age_range = "approximately 2-17 years at diagnosis (Figure 3)",
    age_median = "11.0 years (IQR 8.4-13.5) at diagnosis",
    weight_median = "31.4 kg (IQR 27.8-50.0) at diagnosis; 42.7 kg median over the entire treatment duration",
    sex_female_pct = 75,
    disease_state = "Paediatric Graves' disease (ORPHA:525731), positive TSH-receptor antibodies; 13 mild (FT4 < 50 pmol/L), 15 moderate (50-70 pmol/L), 16 severe (> 70 pmol/L) at diagnosis; median FT4 at diagnosis 59.9 pmol/L",
    dose_range = "Carbimazole three times daily, median starting dose 19.28 mg/day (0.72 mg/kg/day, range 0.36-1.40 mg/kg/day); 27 patients on carbimazole monotherapy, 17 on carbimazole/levothyroxine block-and-replace therapy (levothyroxine once daily from a median of day 75, median starting dose 1.86 ug/kg/day)",
    regions = "Switzerland (University Children's Hospital Basel, University Hospital Bern, University Children's Hospital Zurich, Children's Hospital Eastern Switzerland St. Gallen)",
    notes = "Retrospective multicentre cohort treated 1990-2020, median follow-up 1.89 years (IQR 1.69-1.97). Baseline demographics: Table 1; treatment details: Table 2."
  )

  ini({
    # Component I: carbimazole -> methimazole PK, all fixed from the literature
    # (Results, 'Component I'; Table 3)
    lka <- fixed(log(144)); label("Carbimazole absorption rate constant kaC (1/day)") # Table 3 'kaC' = 144 fix
    lkmet_mmz <- fixed(log(28.8)); label("Carbimazole-to-methimazole metabolic transit rate constant kt (1/day)") # Table 3 'kt' = 28.8 fix
    fm <- fixed(0.61); label("Metabolic conversion factor fM, methimazole mass formed per carbimazole mass (MW 114.17 / 186.23) (fraction)") # Table 3 'fM' = 0.61 fix
    lkel_mmz <- fixed(log(2.77)); label("Methimazole elimination rate constant kelM (1/day)") # Table 3 'kelM' = 2.77 fix
    lk12_mmz <- fixed(log(2.4)); label("Methimazole central-to-peripheral rate constant k12 (1/day)") # Table 3 'k12' = 2.4 fix
    lk21_mmz <- fixed(log(2.4)); label("Methimazole peripheral-to-central rate constant k21 (1/day)") # Table 3 'k21' = 2.4 fix
    lvc_mmz <- fixed(log(0.5)); label("Methimazole central volume per kg body weight fVM (L/kg)") # Table 3 'fVM' = 0.5 fix

    # Component II: levothyroxine input and T4 turnover (Table 3)
    lka_lt4 <- fixed(log(20)); label("Levothyroxine absorption rate constant kaT4 (1/day)") # Table 3 'kaT4' = 20 fix
    lfdepot_lt4 <- fixed(log(0.6)); label("Levothyroxine bioavailability FT4 (fraction)") # Results, Component II: 'bioavailability of LT4 was set to FT4 = 0.6'
    lkin_t4_serum <- log(261); label("Endogenous T4 production rate kendoT4, mild Graves' disease at age 8.98 years (nmol/day)") # Table 3 'kendoT4' = 261 (RSE 7%)
    lkout_t4_serum <- fixed(log(0.1)); label("T4 elimination rate constant kelT4 (1/day)") # Table 3 'kelT4' = 0.1 fix
    limax <- fixed(log(0.9)); label("Maximal inhibition of endogenous T4 production by methimazole Imax (fraction)") # Table 3 'Imax' = 0.9 fix
    lic50 <- log(0.024); label("Methimazole concentration for half-maximal inhibition IC50 (mg/L)") # Table 3 'IC50' = 0.024 (RSE 18%)
    lv_t4_serum <- log(20.3); label("T4 volume of distribution at the 42.7 kg reference weight fVT4 (L)") # Table 3 'fVT4' = 20.3 (RSE 9%)
    e_wt_v_t4_serum <- 0.7; label("Power exponent beta of body weight on the T4 volume (unitless)") # Table 3 'beta' = 0.7 (RSE 18%)

    # Covariate effects on log(kendoT4) (Results, final covariate equation; Table 3)
    e_age_diagnosis_kin_t4_serum <- 0.464; label("Power exponent of age at diagnosis (AGE_DIAGNOSIS / 8.98 years) on kendoT4 (unitless)") # Table 3 'betakendoT4AGE' = 0.464 (RSE 13%)
    e_graves_sev_kin_t4_serum <- 0.52; label("Severe vs mild Graves' disease effect on log(kendoT4) (unitless)") # Table 3 'betakendoT4Cat1' = 0.52 (RSE 14%)
    e_graves_mod_kin_t4_serum <- 0.16; label("Moderate vs mild Graves' disease effect on log(kendoT4) (unitless)") # Table 3 'betakendoT4Cat2' = 0.16 (RSE 49%)

    # IIV: Table 3 reports log-normal SDs; variance = SD^2
    etalkin_t4_serum ~ 0.0016 # Table 3 'omega kendoT4' SD 0.04 (RSE 58%)
    etalic50 ~ 0.5929 # Table 3 'omega IC50' SD 0.77 (RSE 15%)
    etalv_t4_serum ~ fixed(0.01) # Table 3 'omega fVT4' SD 0.1 fix
    etae_wt_v_t4_serum ~ fixed(0.0625) # Table 3 'omega beta' SD 0.25 fix (log-normal on beta)

    # Residual error on FT4
    propSd <- 0.344; label("Proportional residual error on FT4 (fraction)") # Table 3 'Prop. res. error' = 0.344 (RSE 4%)
  })

  model({
    # Methimazole PK (Equations 1-5)
    ka <- exp(lka)
    kmet_mmz <- exp(lkmet_mmz)
    kel_mmz <- exp(lkel_mmz)
    k12_mmz <- exp(lk12_mmz)
    k21_mmz <- exp(lk21_mmz)
    vc_mmz <- exp(lvc_mmz) * WT

    # T4 turnover (Equations 6-8) and the final covariate model for kendoT4
    ka_lt4 <- exp(lka_lt4)
    kin_t4_serum <- exp(
      lkin_t4_serum +
        e_age_diagnosis_kin_t4_serum * log(AGE_DIAGNOSIS / 8.98) +
        e_graves_sev_kin_t4_serum * DIS_GRAVES_SEV +
        e_graves_mod_kin_t4_serum * DIS_GRAVES_MOD +
        etalkin_t4_serum
    )
    kout_t4_serum <- exp(lkout_t4_serum)
    imax <- exp(limax)
    ic50 <- exp(lic50 + etalic50)
    wt_exp_v_t4_serum <- e_wt_v_t4_serum * exp(etae_wt_v_t4_serum)
    v_t4_serum <- exp(lv_t4_serum + etalv_t4_serum) * (WT / 42.7)^wt_exp_v_t4_serum

    # Levothyroxine dose in ug enters as nmol T4: 1 ug / 776.9 g/mol = 1.29 nmol
    # (Methods, Equation 6 text)
    ug_to_nmol_t4 <- 1.29

    Cc_mmz <- central_mmz / vc_mmz
    inhib <- imax * Cc_mmz / (ic50 + Cc_mmz)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kmet_mmz * central
    d/dt(central_mmz) <- fm * kmet_mmz * central - kel_mmz * central_mmz -
      k12_mmz * central_mmz + k21_mmz * peripheral1_mmz
    d/dt(peripheral1_mmz) <- k12_mmz * central_mmz - k21_mmz * peripheral1_mmz
    d/dt(depot_lt4) <- -ka_lt4 * depot_lt4
    d/dt(t4_serum) <- ug_to_nmol_t4 * ka_lt4 * depot_lt4 +
      kin_t4_serum * (1 - inhib) - kout_t4_serum * t4_serum

    f(depot_lt4) <- exp(lfdepot_lt4)
    # Pre-treatment equilibrium of endogenous production (Equation 7)
    t4_serum(0) <- kin_t4_serum / kout_t4_serum

    # FT4 (pmol/L) = 0.03% of total T4 (nmol/L) x 1000 pmol/nmol (Equation 8)
    ft4 <- 0.3 * t4_serum / v_t4_serum
    ft4 ~ prop(propSd)
  })
}
