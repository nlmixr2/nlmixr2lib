Derbalah_2022_enoxaparin <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "linear elimination for subcutaneous enoxaparin (chromogenic anti-Xa",
    "activity) in 160 normal-weight and overweight/obese children aged",
    "0 to 18 years (Derbalah 2022). Clearance scales with fat-free mass",
    "(FFM / 20 kg) raised to an estimated exponent of 0.712; volume of",
    "distribution scales linearly with FFM / 20 kg. FFM is the Al-Sallami",
    "paediatric fat-free mass computed from weight, BMI, age and sex.",
    "Between-subject variability on clearance and volume is fully correlated",
    "(one shared random effect, scaled by 1.44 on volume); ka is fixed to",
    "0.659 1/h and carries its own random effect. Combined proportional and",
    "additive residual error on anti-Xa activity in IU/mL. Dose in mg."
  )
  reference <- "Derbalah A, Duffull S, Sherwin CM, Job K, Al-Sallami H. Optimal dosing of enoxaparin in overweight and obese children. Br J Clin Pharmacol. 2022;88(12):5348-5358. doi:10.1111/bcp.15459"
  vignette <- "Derbalah_2022_enoxaparin"
  units <- list(time = "h", dosing = "mg", concentration = "IU/mL")
  dosing <- "depot"

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass, the body-size descriptor for clearance (allometric, estimated exponent) and volume (linear).",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference value 20 kg (population median; Supplement 2 NONMEM $PK: TVCL = THETA(1)*(FFM/20)**THETA(4), TVV = THETA(2)*(FFM/20)).",
        "The model reads FFM as a data column, as the NONMEM code does.",
        "Derbalah 2022 Equations 1-2 (Al-Sallami et al. paediatric FFM) compute it from total body weight WT (kg), BMI (kg/m^2) and postnatal age (years):",
        "males FFM = (0.88 + (1 - 0.88)/(1 + (AGE/13.4)^-12.7)) * 9270*WT/(6680 + 216*BMI);",
        "females FFM = (1.11 + (1 - 1.11)/(1 + (AGE/7.1)^-1.1)) * 9270*WT/(8780 + 244*BMI).",
        "The paper applies the equations across the whole 0-18 year cohort and states no total-body-weight fallback for young children.",
        "The derivation is reproduced in the validation vignette."
      ),
      source_name = "FFM"
    )
  )

  # Covariates that Derbalah 2022 screened (Methods 'Model building'; Appendix
  # S2 Table A2.1) but did not retain in the final model. WT, BMI, AGE and SEXF
  # are still needed upstream to compute FFM.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight (screened as linear and allometric descriptor of CL and V; not retained)",
      units = "kg",
      type = "continuous",
      notes = "Appendix S2 Table A2.1: allometric TBW on CL with estimated exponent and TBW on V gave dOFV -626.4 versus -669.0 for the final FFM model (row 7). Cohort median 19.2 kg, range 1.51-151 kg (Table 1). Required to compute FFM."
    ),
    BMI = list(
      description = "Body mass index (screened; not retained)",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened per Methods 'Model building'. Cohort median 16.58 kg/m^2, range 8.44-52.35 (Table 1). Required to compute FFM."
    ),
    AGE = list(
      description = "Postnatal age (screened; not retained)",
      units = "years",
      type = "continuous",
      notes = "Screened per Methods 'Model building'. Cohort median 5.85 years, range 0.0004-18 (Table 1). Required to compute FFM."
    ),
    SEXF = list(
      description = "Female sex (screened; not retained)",
      units = "(binary)",
      type = "binary",
      notes = "Screened per Methods 'Model building'. 68 of 160 patients female (Table 1). Selects the female FFM equation."
    ),
    PMA = list(
      description = "Postmenstrual age, tested through a sigmoid GFR maturation function on CL (screened; not retained)",
      units = "weeks",
      type = "continuous",
      notes = "Equation 6 with Hill 3.4 and PMA50 47.7 weeks fixed (Anderson and Holford); Discussion: 'did not achieve any significant improvement in model fitness'. PMA = postnatal age + 40 weeks."
    ),
    BSA = list(
      description = "Body surface area (screened; not retained)",
      units = "m^2",
      type = "continuous",
      notes = "Equation 4, BSA = sqrt(WT*HT/3600). Screened per Methods 'Model building'."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "enoxaparin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "enoxaparin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 160,
    n_studies = 1,
    n_encounters = 196,
    n_observations = "552 anti-Xa samples; median 3 (range 1-13) per encounter",
    age_range = "0.0004-18 years (median 5.85)",
    weight_range = "1.51-151 kg (median 19.2)",
    bmi_range = "8.44-52.35 kg/m^2 (median 16.58)",
    sex_female_pct = 42.5,
    obesity_status = "34 of 160 (21.3%) overweight or obese (BMI above the 85th or 95th CDC percentile for age and sex)",
    race_ethnicity = "Not reported.",
    disease_state = "Hospitalised children receiving treatment-dose enoxaparin, without concomitant anticoagulants.",
    dose_range = "1.5 mg/kg every 12 h below 2 months of age and 1 mg/kg every 12 h otherwise (institutional protocol); observed median 1.16 mg/kg (IQR 0.93-1.39) twice daily, subcutaneous.",
    regions = "United States (Primary Children's Hospital, Salt Lake City, Utah).",
    notes = "Retrospective data, 1 January 1996 to 31 December 2016 (Derbalah 2022 Methods 'Data', Table 1). Anti-Xa by chromogenic one-stage assay (Stago), LLOQ 0.1 IU/mL. Two patients had height/weight imputed."
  )

  ini({
    # Final-model estimates: Derbalah 2022 Table 2, with the omega variances and
    # the eta scaling factor from Supplement 3 (R simulation code,
    # theta <- c(4.09, 34.3, 0.659, 0.712, 1.44); omega diag 5.13E-02, 2.92E-01).
    #
    # Units: the paper prints CL in 'mL/h/20 kg FFM' and V in 'mL/20 kg FFM',
    # but its dose is in mg and its concentration is anti-Xa in IU/mL, and the
    # code computes concentration as amount / V. The printed numbers are
    # therefore in units of 100 mL (dL): mg / dL equals IU/mL at the
    # enoxaparin potency of 100 anti-Xa IU per mg. They are kept as printed and
    # labelled dL here.
    lcl <- log(4.09); label("Clearance at 20 kg FFM (dL/h)") # Table 2 'thetaCL (mL/h/20 kg FFM)' = 4.09 (RSE 4%); Supplement 3 theta[1]
    lvc <- log(34.3); label("Volume of distribution at 20 kg FFM (dL)") # Table 2 'thetaV (mL/20 kg FFM)' = 34.3 (RSE 7%); Supplement 3 theta[2]
    lka <- fixed(log(0.659)); label("Absorption rate constant (1/h)") # Table 2 'thetaka (/h)' = 0.659 FIX, taken from the published model of reference 5; Supplement 2 $THETA(3) '0.659 FIX'
    cov_ffm_cl <- 0.712; label("Allometric exponent of FFM on clearance (unitless)") # Table 2 'Allometric exponent (thetaCL,FFM)' = 0.712 (RSE 4%); Supplement 3 theta[4]
    vc_eta_scale <- 1.44; label("Scale factor applied to the shared CL random effect on V (unitless)") # Supplement 3 theta[5] = 1.44 ('scaling factor for eta on V'); Supplement 2 $PK V = TVV*EXP(ETA(1)*THETA(5))

    # Between-subject variability. CL and V share ETA(1) (Table 2 'Corr (CL,V)'
    # = 100%); V's log-scale deviation is vc_eta_scale * etalcl. Table 2 prints
    # exact log-normal CVs: sqrt(exp(0.0513) - 1) = 22.9%,
    # sqrt(exp(0.0513 * 1.44^2) - 1) = 33.5% (33.4% printed), and
    # sqrt(exp(0.292) - 1) = 58.2%.
    etalcl ~ 0.0513 # Supplement 3 omega[1,1] = 5.13E-02; Table 2 'omegaCL (%)' = 22.9 (shrinkage 15%)
    etalka ~ 0.292 # Supplement 3 omega[2,2] = 2.92E-01; Table 2 'omegaka (%)' = 58.2 (shrinkage 75%)

    # Residual error, Supplement 2 $ERROR Y = IPRED + IPRED*EPS(1) + EPS(2).
    propSd <- 0.0469; label("Proportional residual error (fraction)") # Table 2 'sigmaprop (%)' = 4.69 (shrinkage 11%)
    addSd <- 0.0059; label("Additive residual error (IU/mL)") # Table 2 'sigmaadd (U/mL)' = 0.0059 (shrinkage 11%)
  })

  model({
    # Reference fat-free mass 20 kg (Supplement 2 $PK).
    ref_ffm <- 20

    cl <- exp(lcl + etalcl) * (FFM / ref_ffm)^cov_ffm_cl
    vc <- exp(lvc + vc_eta_scale * etalcl) * (FFM / ref_ffm)
    ka <- exp(lka + etalka)

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # central (mg) / vc (dL) = mg/dL, equal to anti-Xa IU/mL at 100 IU per mg.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
