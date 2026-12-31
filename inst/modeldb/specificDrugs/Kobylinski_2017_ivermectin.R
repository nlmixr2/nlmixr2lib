Kobylinski_2017_ivermectin <- function() {
  description <- paste(
    "Two-compartment population PK model for a single oral dose of ivermectin",
    "in healthy Thai adult volunteers (Kobylinski 2017). Absorption follows a",
    "Savic flexible transit-compartment model (n = 2 transit compartments,",
    "MTT = 0.496 h) feeding a first-order absorption step (ka = 0.317 /h),",
    "with relative bioavailability fixed to 1 and inter-individual variability",
    "on F, MTT, CL/F, and Vp/F. Body weight scales CL/F and Q/F allometrically",
    "(exponent fixed to 0.75) and Vc/F and Vp/F linearly (exponent fixed to 1),",
    "centred on 55 kg; residual unexplained variability is additive on the",
    "natural-log concentration scale."
  )
  reference <- paste(
    "Kobylinski KC, Ubalee R, Ponlawat A, Nitatsukprasert C,",
    "Phasomkulsolsil S, Wattanakul T, Tarning J, Na-Bangchang K,",
    "McCardle PW, Davidson SA, Richardson JH (2017). Ivermectin",
    "susceptibility and sporontocidal effect in Greater Mekong Subregion",
    "Anopheles. Malaria Journal 16:280. doi:10.1186/s12936-017-1923-8.",
    "Clinical PK data from Na-Bangchang et al. (2006) Trans R Soc Trop Med",
    "Hyg 100:335-345."
  )
  vignette <- "Kobylinski_2017_ivermectin"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ng/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed (single-dose study). Fixed allometric scaling centred on",
        "the median trial body weight of 55 kg: (WT / 55)^0.75 on CL/F and",
        "Q/F, and (WT / 55)^1 on Vc/F and Vp/F (Methods, 'Pharmacokinetic",
        "modelling'; retained based on strong biological prior despite",
        "negligible delta OFV = 0.516)."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as 'gender' in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Evaluated across the cohort BMI range 17.8-22.8 kg/m^2 (Discussion); not found to be a significant covariate on any PK parameter."
    ),
    HGB = list(
      description = "Haemoglobin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    ),
    HCT = list(
      description = "Haematocrit",
      units = "%",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    ),
    DBIL = list(
      description = "Direct bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    ),
    ALP = list(
      description = "Alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    ),
    BUN = list(
      description = "Blood urea nitrogen",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Methods, 'Pharmacokinetic modelling'); not retained in the final model."
    )
  )

  # Issue #482: analyte, amount units, and biological matrix for each ODE state.
  # The n = 2 Savic transit absorption chain is represented analytically by
  # rxode2's transit() input into the absorption depot compartment.
  compartmentData <- list(
    depot = list(
      analyte = "ivermectin",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ivermectin",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ivermectin",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    n_observations = 534L,
    weight_median = "55 kg",
    bmi_range = "17.8-22.8 kg/m^2",
    sex_female_pct = 47.8,
    race_ethnicity = c(Thai = 100),
    disease_state = "Healthy volunteers",
    dose_range = "Single oral dose of 200 ug/kg ivermectin",
    regions = "Thailand",
    notes = paste(
      "Frequent venous plasma samples (534 observations, none below LLOQ)",
      "collected for up to 7 days (168 h) in 23 healthy Thai volunteers",
      "(12 males, 11 females) from Na-Bangchang et al. (2006) Trans R Soc",
      "Trop Med Hyg 100:335-345 (Methods and Results, 'Pharmacokinetic",
      "modelling'; BMI range from Discussion). Age range and body-weight",
      "range were not tabulated in Kobylinski 2017."
    )
  )

  ini({
    # Structural PK parameters at the 55 kg reference body weight (Table 1)
    lfdepot <- fixed(log(1)); label("Relative oral bioavailability F (fraction)") # Table 1 row 'F' = 1 (fixed)
    lka <- log(0.317); label("First-order absorption rate constant ka (1/h)") # Table 1 row 'ka (h-1)' = 0.317 (RSE 3.97%, 95% CI 0.296-0.343)
    lmtt <- log(0.496); label("Mean absorption transit time MTT across n = 2 transit compartments (h)") # Table 1 row 'MTT (h)' = 0.496 (RSE 17.1%, 95% CI 0.350-0.679); Results: flexible transit absorption model (n = 2)
    lcl <- log(9.02); label("Apparent oral elimination clearance CL/F at 55 kg (L/h)") # Table 1 row 'CL/F (l/h)' = 9.02 (RSE 5.49%, 95% CI 8.08-10.1)
    lvc <- log(115); label("Apparent central volume of distribution Vc/F at 55 kg (L)") # Table 1 row 'VC/F (l)' = 115 (RSE 4.38%, 95% CI 106-125)
    lq <- log(16.2); label("Apparent inter-compartmental clearance Q/F at 55 kg (L/h)") # Table 1 row 'Q/F (l/h)' = 16.2 (RSE 5.34%, 95% CI 14.7-18.1)
    lvp <- log(157); label("Apparent peripheral volume of distribution Vp/F at 55 kg (L)") # Table 1 row 'VP/F (l)' = 157 (RSE 6.59%, 95% CI 139-178)

    # Allometric exponents (Methods, 'Pharmacokinetic modelling')
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of body weight on CL/F and Q/F (unitless)") # Methods: scaling clearances with an exponent of 3/4, centred on 55 kg
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of body weight on Vc/F and Vp/F (unitless)") # Methods: scaling volumes with an exponent of 1, centred on 55 kg

    # Inter-individual variability (Table 1; footnote a: %CV = 100 * sqrt(exp(variance) - 1),
    # inverted as variance = log(1 + CV^2)). No IIV estimated on ka, Vc/F, or Q/F.
    etalfdepot ~ log(1 + 0.107^2) # Table 1 row 'F' IIV = 10.7 %CV (RSE 42.9%, 95% CI 4.82-14.1); variance = 0.011384
    etalmtt ~ log(1 + 0.561^2) # Table 1 row 'MTT (h)' IIV = 56.1 %CV (RSE 36.2%, 95% CI 31.9-77.4); variance = 0.273624
    etalcl ~ log(1 + 0.231^2) # Table 1 row 'CL/F (l/h)' IIV = 23.1 %CV (RSE 25.2%, 95% CI 15.3-27.5); variance = 0.051986
    etalvp ~ log(1 + 0.228^2) # Table 1 row 'VP/F (l)' IIV = 22.8 %CV (RSE 36.0%, 95% CI 13.5-29.9); variance = 0.050678

    # Residual unexplained variability: additive error on natural-log-transformed
    # concentrations (Methods). Table 1 reports variance sigma = 0.0361
    # (95% CI 0.0263-0.0463), corresponding to SD = sqrt(0.0361) = 0.19.
    expSd <- sqrt(0.0361); label("Residual unexplained variability on natural-log plasma concentration; SD (unitless)") # Table 1 row 'sigma' = 0.0361 (variance; 95% CI 0.0263-0.0463), SD = 0.19
  })

  model({
    # 1. Individual PK parameters (allometric scaling centred on 55 kg)
    fdepot <- exp(lfdepot + etalfdepot)
    ka <- exp(lka)
    mtt <- exp(lmtt + etalmtt)
    cl <- exp(lcl + etalcl) * (WT / 55)^cov_wt_cl_q
    vc <- exp(lvc) * (WT / 55)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 55)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 55)^cov_wt_vc_vp

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. ODE system
    # Flexible Savic transit-compartment absorption (n = 2 transit compartments,
    # ktr = (2 + 1) / MTT = 3 / MTT inside rxode2::transit()) feeding the depot
    # compartment, which empties into central at first-order rate ka.
    # f(depot) <- 0 suppresses the direct bolus so the dose enters solely
    # through transit(2, mtt, fdepot).
    d/dt(depot) <- transit(2, mtt, fdepot) - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Bioavailability suppression for analytical transit() input
    f(depot) <- 0

    # 5. Observation and error (ug / L = ng / mL)
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
