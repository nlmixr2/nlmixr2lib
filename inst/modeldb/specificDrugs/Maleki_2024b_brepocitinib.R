Maleki_2024b_brepocitinib <- function() {
  description <- paste(
    "Linear mixed-effects dose-exposure model (Monolix) relating the",
    "steady-state systemic trough plasma concentration of brepocitinib",
    "(PF-06700841, a TYK2/JAK1 inhibitor) to the amount of active drug",
    "applied per topical application of brepocitinib cream, in adults",
    "with mild or moderate atopic dermatitis or mild to moderate chronic",
    "plaque psoriasis from two phase 2b studies. The model has no time",
    "axis: Ctrough = slope * (WT/70)^-0.75 * (1 + sum of additive",
    "covariate shifts) * drug amount, with the intercept fixed at zero.",
    "The typical slope refers to a 70 kg patient with atopic dermatitis",
    "on 3% cream once daily; psoriasis, twice-daily application and the",
    "0.1%, 0.3% and 1% cream strengths each add a shift to a single",
    "multiplier of the slope. Log-normal interindividual variability on",
    "the slope; residual error is a combined (additive plus proportional)",
    "error on log-transformed concentrations, with the proportional term",
    "acting on log(Cc).",
    sep = " "
  )

  reference <- paste(
    "Maleki F, Chang C, Purohit VS, Nicholas T. Pharmacokinetic Profile",
    "of Brepocitinib with Topical Administration in Atopic Dermatitis and",
    "Psoriasis Populations: Strategy to Inform Clinical Trial Design in",
    "Adult and Pediatric Populations. Pharm Res. 2024;41(4):623-636.",
    "doi:10.1007/s11095-024-03654-w. Parameter values from Table 2;",
    "covariate-model structure and residual-error model from the Monolix",
    "model file in the Online Resource (Supplementary Material).",
    sep = " "
  )

  vignette <- "Maleki_2024b_brepocitinib"

  units <- list(
    time = "day (unused; the model has no time axis and predicts the steady-state trough directly)",
    dosing = "mg (amount of active brepocitinib per topical application, supplied as the DOSE_BREPOCITINIB_MG covariate, not as dose events)",
    concentration = "ng/mL"
  )

  covariateData <- list(
    DOSE_BREPOCITINIB_MG = list(
      description = "Amount of active brepocitinib applied per topical application, in mg: the cream strength (as a mass fraction) times the mass of cream applied per application.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The regressor of the linear model (Maleki 2024 Eq. 1, AMT_Drug;",
        "Monolix regressor DRUG_mg). For a 3% (30 mg/g) cream,",
        "DOSE_BREPOCITINIB_MG = 0.03 * cream amount in mg (Eq. 2). The",
        "cream amount per application was derived in the source data as",
        "(cream dispensed - cream returned) / number of actual doses",
        "(Eq. 3), i.e. the average over the dispensing interval. For",
        "projections the paper sets the cream amount to the application",
        "rate times the treated area: 2 mg/cm^2 * (treated fraction of",
        "BSA) * 20,000 cm^2 for a 70 kg adult (Results 'Optimal Treatment",
        "Selection'). Per APPLICATION, not per day: twice-daily dosing",
        "enters through REGI_BID. Median (range) in the analysis data",
        "23.8 mg (0.1-501 mg)."
      ),
      source_name = "DRUG_mg (AMT_Drug in the paper)"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power function on the slope with the exponent fixed at -0.75,",
        "referenced to 70 kg (Eq. 1; Monolix beta_slope_logtBWT = -0.75,",
        "method = FIXED). The negative exponent is the reciprocal of a",
        "0.75 allometric exponent on apparent clearance, because",
        "slope = F / (CL * tau) (Methods 'LMER Model Development')."
      ),
      source_name = "BWT"
    ),
    DIS_PSORIASIS = list(
      description = "Patient-type indicator: 1 = mild to moderate chronic plaque psoriasis (study B7931023), 0 = mild or moderate atopic dermatitis (study B7931022).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (atopic dermatitis)",
      notes = paste(
        "Monolix covariate PTST with categories 'Atopic Dematitis'",
        "(reference) and Psoriasis; DIS_PSORIASIS = as.integer(PTST ==",
        "'Psoriasis'). The only two patient types in the analysis, so the",
        "reference complement here is atopic dermatitis."
      ),
      source_name = "PTST"
    ),
    REGI_BID = list(
      description = "Dosing-regimen indicator: 1 = cream applied twice daily, 0 = once daily.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (once daily)",
      notes = paste(
        "Monolix covariate Regimen transformed to Regimen_Ref with",
        "reference G_QD; REGI_BID = as.integer(Regimen == 'BID')."
      ),
      source_name = "Regimen"
    ),
    FORM_BREPOCITINIB_CREAM0P1PCT = list(
      description = "Cream-strength indicator: 1 = brepocitinib 0.1% cream, 0 = another strength.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (3% cream when all three strength indicators are 0)",
      notes = paste(
        "One of three mutually exclusive strength indicators decomposing",
        "the Monolix four-level covariate Strength_Ref (reference",
        "'G_3.0%'). Set all three to 0 for the 3% cream."
      ),
      source_name = "Strength (level '0.1%')"
    ),
    FORM_BREPOCITINIB_CREAM0P3PCT = list(
      description = "Cream-strength indicator: 1 = brepocitinib 0.3% cream, 0 = another strength.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (3% cream when all three strength indicators are 0)",
      notes = paste(
        "Monolix Strength level '0.3%'. Maleki 2024 Table 2 labels this",
        "row 'Effect of 1.3% dose strength on slope'; no 1.3% strength",
        "was studied and the Monolix model file names the coefficient",
        "beta_Cov_Strength_Ref_G_0_3_, so the row is the 0.3% strength."
      ),
      source_name = "Strength (level '0.3%')"
    ),
    FORM_BREPOCITINIB_CREAM1PCT = list(
      description = "Cream-strength indicator: 1 = brepocitinib 1% cream, 0 = another strength.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (3% cream when all three strength indicators are 0)",
      notes = "Monolix Strength level '1.0%'.",
      source_name = "Strength (level '1.0%')"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 256L,
    n_studies = 2L,
    n_observations = 1143L,
    age_range = "17-75 years (median 45)",
    age_median = "45 years",
    weight_range = "47.5-143 kg (median 79)",
    weight_median = "79 kg",
    sex_female_pct = 39.1,
    race_ethnicity = c(White = 71.1, Asian = 19.9, `African American` = 7.0, Other = 2.0),
    disease_state = paste(
      "118 adults with mild or moderate atopic dermatitis (NCT03903822,",
      "B7931022) and 138 adults with mild to moderate chronic plaque",
      "psoriasis (NCT02969018, B7931023)."
    ),
    dose_range = paste(
      "Brepocitinib cream 0.1%, 0.3%, 1% or 3% applied once daily, or",
      "0.3%, 1% or 3% twice daily (3% twice daily in one of the two",
      "populations only, see notes), at a target application rate of 2 mg cream/cm^2 of treated",
      "body surface area; treated BSA 1-22% (atopic dermatitis) and 2-15%",
      "(psoriasis); 6 weeks (atopic dermatitis) or 12 weeks (psoriasis)."
    ),
    regions = NA_character_,
    notes = paste(
      "Demographics from Maleki 2024 Table 1. Pre-dose trough samples on",
      "days 1, 8, 15, 22, 29 and 43 (atopic dermatitis) and days 1, 8,",
      "15, 29, 43, 57, 71 and 85 (psoriasis); 1,143 of 2,997 records were",
      "analysed after excluding BLQ (56%) and missing-BSA (5%) records.",
      "The Table 1 column labelled AD sums to 138 patients and the one",
      "labelled PsO to 118, whereas the Results text gives 118 atopic",
      "dermatitis and 138 psoriasis patients; the 3% twice-daily arm (28",
      "patients) appears only in the 138-patient column. The totals and",
      "the overall percentages are unaffected."
    )
  )

  ini({
    # Typical slope for the reference patient (70 kg, atopic dermatitis,
    # 3% cream once daily). Table 2 prints the unit as '1/L'; the slope
    # converts mg of drug to ng/mL of trough, so the working unit is
    # (ng/mL)/mg.
    lslope <- log(0.0232)
    label("Ctrough per mg of drug applied, reference patient ((ng/mL)/mg)") # Table 2 'Slope (1/L)' = 0.0232 (footnote a: 3.0% once-daily, atopic dermatitis)

    cov_wt_slope <- fixed(-0.75)
    label("Power exponent of body weight on the slope (unitless)") # Eq. 1 fixed exponent -0.75; Monolix beta_slope_logtBWT = -0.75 method = FIXED

    # Additive shifts in a single slope multiplier (Monolix 'Cov' with
    # typical value 1 FIXED and a normal distribution with no variability).
    cov_dis_psoriasis_slope <- -0.449
    label("Additive shift in the slope multiplier for psoriasis (unitless)") # Table 2 'Effect of moderate patients with PsO on slope' = -0.449
    cov_regi_bid_slope <- 0.564
    label("Additive shift in the slope multiplier for twice-daily dosing (unitless)") # Table 2 'Effect of twice daily dosing regimen on slope' = 0.564
    cov_form_cream0p1pct_slope <- 6.38
    label("Additive shift in the slope multiplier for 0.1% cream (unitless)") # Table 2 'Effect of 0.1% dose strength on slope' = 6.38
    cov_form_cream0p3pct_slope <- 2.91
    label("Additive shift in the slope multiplier for 0.3% cream (unitless)") # Table 2 'Effect of 1.3% dose strength on slope' = 2.91 (a typo for 0.3%; Monolix G_0_3_)
    cov_form_cream1pct_slope <- 0.946
    label("Additive shift in the slope multiplier for 1% cream (unitless)") # Table 2 'Effect of 1.0% dose strength on slope' = 0.946

    etalslope ~ 0.840889 # Table 2 omega_slope (SD) = 0.917; variance = 0.917^2

    expSd <- 0.516
    label("Constant term of the log-scale residual error (unitless)") # Table 2 'Additive residual error (sigma_add, SD)' = 0.516; Monolix a
    propSd <- 0.4
    label("Proportional term of the log-scale residual error, on log(Cc) (fraction)") # Table 2 'Proportional residual error (sigma_pro, SD)' = 0.4; Monolix b
  })
  model({
    # Single multiplier of the slope, additive in the covariate shifts
    # (Monolix Cov = Cov_pop + sum of beta * indicator, Cov_pop = 1 fixed).
    cov_mult <- 1 + cov_dis_psoriasis_slope * DIS_PSORIASIS +
      cov_regi_bid_slope * REGI_BID +
      cov_form_cream0p1pct_slope * FORM_BREPOCITINIB_CREAM0P1PCT +
      cov_form_cream0p3pct_slope * FORM_BREPOCITINIB_CREAM0P3PCT +
      cov_form_cream1pct_slope * FORM_BREPOCITINIB_CREAM1PCT

    slope <- exp(lslope + etalslope) * (WT / 70)^cov_wt_slope

    # Steady-state systemic trough, ng/mL; intercept fixed at 0 (Eq. 1).
    Cc <- cov_mult * slope * DOSE_BREPOCITINIB_MG

    # Monolix DV = {distribution = logNormal, errorModel = combined2(a, b)},
    # the 'log-transform combined error model' of Eq. 6 with DV and IPRED on
    # the log scale: log(y) = log(Cc) + sqrt(a^2 + (b * log(Cc))^2) * e.
    # propT() makes the proportional term act on the transformed prediction
    # log(Cc); prop() would act on Cc and give a log-scale SD of 8 at 20 ng/mL,
    # which the paper's pcVPC (Figure 3) rules out.
    Cc ~ lnorm(expSd) + propT(propSd) + combined2()
  })
}
