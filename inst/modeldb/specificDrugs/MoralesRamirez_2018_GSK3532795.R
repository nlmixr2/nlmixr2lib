MoralesRamirez_2018_GSK3532795 <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for",
    "the oral HIV-1 maturation inhibitor GSK3532795 (formerly BMS-955176;",
    "no INN assigned), given once daily with food at 60, 120 or 180 mg on a",
    "tenofovir disoproxil fumarate/emtricitabine backbone to",
    "treatment-naive adults with HIV-1 in the phase 2b study AI468038",
    "(Morales-Ramirez 2018). Apparent clearance carries multiplicative",
    "effects of Black or African-American race (0.768) and other",
    "non-White race (0.983) versus White, and of Grade 1 (1.00) and",
    "Grade 2 or higher (1.18) treatment-emergent diarrhea versus no",
    "diarrhea. Log-normal between-subject variability on CL/F, V/F and ka,",
    "between-occasion variability on the relative bioavailability, and a",
    "combined proportional plus additive residual error."
  )
  reference <- paste(
    "Morales-Ramirez J, Bogner JR, Molina JM, Lombaard J, Dicker IB,",
    "Stock DA, DeGrosky M, Gartland M, Pene Dumitrescu T, Min S, Llamoso",
    "C, Joshi SR, Lataillade M. Safety, efficacy, and dose response of the",
    "maturation inhibitor GSK3532795 (formerly known as BMS-955176) plus",
    "tenofovir/emtricitabine once daily in treatment-naive HIV-1-infected",
    "adults: Week 24 primary analysis from a randomized Phase IIb trial.",
    "PLoS One. 2018;13(10):e0205368. doi:10.1371/journal.pone.0205368.",
    "PMCID PMC6198970. The final population PK estimates are in S4 Table;",
    "the steady-state noncompartmental results are in S2 Table."
  )
  vignette <- "MoralesRamirez_2018_GSK3532795"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "GSK3532795", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "GSK3532795", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    RACE_BLACK = list(
      description = "Black or African-American race: 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White, when RACE_NONBLACK_NONWHITE is also 0)",
      notes = paste(
        "Time-fixed. About 15% of the 151 participants with PK data",
        "(Results, 'Population PK'). Multiplies CL/F by 0.768 (S4 Table",
        "'ARCL', theta4), the 23% reduction stated in the Discussion.",
        "Mutually exclusive with RACE_NONBLACK_NONWHITE."
      ),
      source_name = "ARCL (race category Black or African American)"
    ),
    RACE_NONBLACK_NONWHITE = list(
      description = "Race other than White or Black: 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White, when RACE_BLACK is also 0)",
      notes = paste(
        "Time-fixed. Pools the Asian (<1%) and 'other' (<7%) participants",
        "of the PK population (Results, 'Population PK'). Multiplies CL/F",
        "by 0.983 (S4 Table 'ORCL', theta5; 95% CI 0.857-1.15, not",
        "significant). Mutually exclusive with RACE_BLACK."
      ),
      source_name = "ORCL (other race categories)"
    ),
    AE_DIARRHEA_GRADE_1 = list(
      description = "Grade 1 treatment-emergent diarrhea on the record: 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diarrhea, when AE_DIARRHEA_GRADE_GE2 is also 0)",
      notes = paste(
        "Graded on the DAIDS Toxicity Table (Grades 1-4; S1 Protocol).",
        "Multiplies CL/F by 1.00 (S4 Table 'Dia1CL', theta6), i.e. no",
        "effect. The source does not say whether the indicator was",
        "time-varying or a per-subject flag; supply the grade in force on",
        "each record (constant per subject reproduces a per-subject",
        "coding). Mutually exclusive with AE_DIARRHEA_GRADE_GE2."
      ),
      source_name = "Dia1CL (Grade 1 diarrhoea)"
    ),
    AE_DIARRHEA_GRADE_GE2 = list(
      description = "Grade 2 or higher treatment-emergent diarrhea on the record: 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diarrhea, when AE_DIARRHEA_GRADE_1 is also 0)",
      notes = paste(
        "DAIDS Grades 2-4 pooled. Multiplies CL/F by 1.18 (S4 Table",
        "'Dia2CL', theta7; 95% CI 1.01-1.40), the 18% increase stated in",
        "the Results and Discussion. Same record-level reading as",
        "AE_DIARRHEA_GRADE_1, with which it is mutually exclusive."
      ),
      source_name = "Dia2CL (Grade 2 or greater diarrhoea)"
    ),
    OCC = list(
      description = "Occasion index (1-6) for the between-occasion variability on bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "S4 Table reports one between-occasion variance on F1 but the",
        "source does not define an occasion. The protocol (S1 Protocol",
        "Table 5.1-2) collects PK at six visits: the optional Week 2",
        "intensive visit and the sparse visits at Weeks 4, 8, 12, 16 and",
        "24. The model therefore carries six occasion slots; assign each",
        "dose to the visit whose samples it precedes. Records outside",
        "1-6 carry no between-occasion variability."
      ),
      source_name = "not named in the source"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 151L,
    n_studies = 1L,
    age_range = "19-65 years in the GSK3532795 arms; arm medians 30-34 years (Table 1)",
    sex_female_pct = 100 - (0.840 * 50 + 0.846 * 52 + 0.863 * 51) / 153 * 100,
    race_ethnicity = c(White = 77, Black = 15, Asian = 1, Other = 7),
    disease_state = paste(
      "Antiretroviral treatment-naive HIV-1 infection, plasma HIV-1 RNA at",
      "least 1000 copies/mL and CD4+ T-cell count above 200 cells/uL at",
      "screening; mean baseline HIV-1 RNA 4.2-4.3 log10 copies/mL in the",
      "GSK3532795 arms (Table 1)"
    ),
    dose_range = paste(
      "GSK3532795 60, 120 or 180 mg once daily with food, with tenofovir",
      "disoproxil fumarate 300 mg / emtricitabine 200 mg once daily"
    ),
    regions = "58 sites in 12 countries across South America, North America, South Africa and Europe",
    notes = paste(
      "Phase 2b study AI468038 (205891): 206 participants randomised, 153",
      "to GSK3532795 and 53 to efavirenz. 151 GSK3532795-treated",
      "participants contributed PK data: intensive sampling over one",
      "24-h interval at Week 2 in a subset (8-10 per arm with",
      "noncompartmental results, S2 Table) and sparse samples at Weeks",
      "4-24 in all. Race split of the PK population from the Results; the",
      "female percentage is computed from the per-arm male percentages of",
      "Table 1 for the 153 treated with GSK3532795."
    )
  )

  ini({
    lka <- log(0.0236); label("First-order absorption rate constant ka (1/h)") # S4 Table 'Ka ~ theta3' = 0.0236 1/h (RSE 12.2%)
    lcl <- log(2.24); label("Apparent clearance CL/F, White, no diarrhea (L/h)") # S4 Table 'CL ~ theta1' = 2.24 L/h (RSE 3.79%)
    lvc <- log(5.58); label("Apparent volume of distribution V/F (L)") # S4 Table 'V ~ theta2' = 5.58 L (RSE 16.7%)
    lfdepot <- fixed(log(1)); label("Relative bioavailability F1, reference (unitless)") # S4 Table: F1 carries only IOV, no estimated typical value

    cov_race_black_cl <- 0.768; label("CL/F multiplier for Black or African-American race vs White (unitless)") # S4 Table 'ARCL ~ theta4' = 0.768 (RSE 7.34%)
    cov_race_nbnw_cl <- 0.983; label("CL/F multiplier for other non-White race vs White (unitless)") # S4 Table 'ORCL ~ theta5' = 0.983 (RSE 7.60%)
    cov_ae_diarrhea_grade_1_cl <- 1.00; label("CL/F multiplier for Grade 1 diarrhea vs none (unitless)") # S4 Table 'Dia1CL ~ theta6' = 1.00 (RSE 4.24%)
    cov_ae_diarrhea_grade_ge2_cl <- 1.18; label("CL/F multiplier for Grade 2 or higher diarrhea vs none (unitless)") # S4 Table 'Dia2CL ~ theta7' = 1.18 (RSE 8.11%)

    etalcl ~ 0.0610 # S4 Table 'IIVCL ~ Omega1,1' = 0.0610 (%CV 25.1)
    etalvc ~ 0.462 # S4 Table 'IIVV ~ Omega2,2' = 0.462 (%CV 76.6)
    etalka ~ 0.164 # S4 Table 'IIVKa ~ Omega3,3' = 0.164 (%CV 42.2)

    # Between-occasion variability on F1, one reported variance (S4 Table
    # 'IOVF1 ~ Omega4,4' = 0.0512, %CV 22.9), expanded over six occasion
    # slots so each subject draws independently per occasion; slots 2-6
    # repeat the slot-1 variance.
    etaiov_fdepot_1 ~ 0.0512 # S4 Table 'IOVF1 ~ Omega4,4' = 0.0512 (%CV 22.9)
    etaiov_fdepot_2 ~ fixed(0.0512) # same variance as occasion 1
    etaiov_fdepot_3 ~ fixed(0.0512) # same variance as occasion 1
    etaiov_fdepot_4 ~ fixed(0.0512) # same variance as occasion 1
    etaiov_fdepot_5 ~ fixed(0.0512) # same variance as occasion 1
    etaiov_fdepot_6 ~ fixed(0.0512) # same variance as occasion 1

    propSd <- sqrt(0.0165); label("Proportional residual error (fraction)") # S4 Table 'errprop ~ Sigma1,1' variance 0.0165 (%CV 12.9)
    addSd <- sqrt(37400); label("Additive residual error (ng/mL)") # S4 Table 'erradd ~ Sigma2,2' variance 37400 (SD 193)
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4 +
      oc5 * etaiov_fdepot_5 + oc6 * etaiov_fdepot_6

    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) *
      cov_race_black_cl^RACE_BLACK *
      cov_race_nbnw_cl^RACE_NONBLACK_NONWHITE *
      cov_ae_diarrhea_grade_1_cl^AE_DIARRHEA_GRADE_1 *
      cov_ae_diarrhea_grade_ge2_cl^AE_DIARRHEA_GRADE_GE2
    vc <- exp(lvc + etalvc)
    fdepot <- exp(lfdepot + iov_fdepot)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot

    # dose in mg, volume in L: central / vc is mg/L; x 1000 gives ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
