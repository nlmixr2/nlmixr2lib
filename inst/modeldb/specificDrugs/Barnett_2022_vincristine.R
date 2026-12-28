Barnett_2022_vincristine <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous vincristine in",
    "children with cancer, including neonates and infants (Barnett 2022;",
    "n = 57, 2 weeks to 17.2 years, 199 plasma concentrations). Linear",
    "elimination; allometric scaling on body weight for every parameter",
    "(exponents fixed at 0.75 for CL and Q and 1 for V1 and V2, referenced",
    "to the 19.8 kg cohort median). The peripheral volume V2 additionally",
    "carries a linear age effect centred on the 5.6-year cohort median and a",
    "linear study effect that lowers V2 by 63.8% for patients from the",
    "neonate and infant study. IIV on CL, Q and V2; log-normal residual",
    "error on log-transformed concentrations."
  )
  reference <- paste(
    "Barnett S, Hellmann F, Parke E, Makin G, Tweddle DA, Osborne C,",
    "Hempel G, Veal GJ. Vincristine dosing, drug exposure and therapeutic",
    "drug monitoring in neonate and infant cancer patients.",
    "Eur J Cancer. 2022;164:127-136. doi:10.1016/j.ejca.2021.09.014"
  )
  vignette <- "Barnett_2022_vincristine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "vincristine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vincristine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source term BW. Allometric size descriptor on all four PK",
        "parameters, Methods Eq. 1 TVP = thetaP x (BW/BWmedian)^k with k fixed",
        "at 0.75 for clearances and 1 for volumes. Table 2 footnote: 'The",
        "parameters are given for a patient with a body weight of 19.8 kg',",
        "the cohort median of Table 1 (range 2.9-84.7 kg)."
      ),
      source_name = "BW"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear covariate on V2 (Results 'Vincristine pharmacokinetics':",
        "'The age effect was included using a linear relationship'; Table 2",
        "'Age on V2' = -0.0537). The paper does not print the equation; it is",
        "taken as the PsN stepwise-covariate-model linear form",
        "1 + theta x (AGE - median), centred on the 5.6-year cohort median",
        "(Results 'Patient characteristics and treatment'), with age in",
        "years. Cohort range 2 weeks to 17.2 years; the factor stays",
        "positive up to about 24 years and should not be extrapolated past",
        "the cohort range."
      ),
      source_name = "age"
    ),
    STUDY_BARNETT2022INFANT = list(
      description = "Patient from the Barnett 2022 neonate and infant vincristine study (1 = yes, 0 = older-children studies)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Table 2 'Study on V2' = -0.638. Results 'Vincristine",
        "pharmacokinetics': 'For study, a linear effect was added for",
        "neonate and infant patients, leading to a lower V2', applied as",
        "V2 x (1 + theta x STUDY_BARNETT2022INFANT). In the source the study",
        "and the age band coincide: the neonate and infant patients (aged",
        "< 1 year and/or <= 12 kg, n = 26, solid tumours) came from one study",
        "and the older children (ALL) from the others, so for simulation set",
        "it to 1 for patients aged < 1 year or weighing <= 12 kg."
      ),
      source_name = "Study"
    )
  )

  covariatesDataExcluded <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = paste(
        "Methods Eq. 2 BSA scaling on all PK parameters was tested against",
        "allometric weight scaling and not retained (Results 'Vincristine",
        "pharmacokinetics': OFV -58.5 with allometric weight scaling vs 50.3",
        "with BSA scaling)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 57L,
    n_studies = 3L,
    n_pk_samples = 199L,
    age_range = "2 weeks to 17.2 years",
    age_median = "5.6 years",
    weight_range = "2.9-84.7 kg",
    weight_median = "19.8 kg",
    bsa_range = "0.21-2.1 m^2 (median 0.78)",
    sex_female_pct = 36.8,
    race_ethnicity = "Not reported in source",
    disease_state = paste(
      "Children with cancer receiving vincristine as standard chemotherapy:",
      "26 neonates and infants (aged < 1 year and/or <= 12 kg) with solid",
      "tumours (rhabdomyosarcoma, Wilms tumour, glioma and others) and 31",
      "older children with acute lymphoblastic leukaemia (Table 1).",
      "GFR > 60 mL/min/1.73 m^2 and a central venous catheter required."
    ),
    dose_range = paste(
      "Short IV bolus of 0.02-0.05 mg/kg or 0.75-1.5 mg/m^2 in neonates and",
      "infants; 1.5 mg/m^2 capped at 2 mg in older children."
    ),
    regions = "United Kingdom",
    sampling_window = "Commonly 0.25, 0.5, 1, 2, 4, 6, 8 and 24 h after the dose; 11 of 210 samples below the 0.5 ng/mL LLOQ were excluded.",
    notes = "Three UK multicentre clinical pharmacology studies (ISRCTN52616678, ISRCTN64515327, ISRCTN10139334); NONMEM 7.3 FOCE-I; parameter precision by a 1000-replicate bootstrap."
  )

  ini({
    # Structural parameters: Barnett 2022 Table 2, for a 19.8 kg patient (Table
    # 2 footnote). Allometric exponents 0.75 (CL, Q) and 1 (V1, V2) are fixed
    # (Methods Eq. 1 and following text).
    lcl <- log(13.4) ; label("Clearance CL at 19.8 kg (L/h)")                       # Table 2 'CL (L/h)' = 13.4 (RSE 8%)
    lvc <- log(8.31) ; label("Central volume of distribution V1 at 19.8 kg (L)")      # Table 2 'V1 (L)' = 8.31 (RSE 17%)
    lq <- log(77.6) ; label("Intercompartmental clearance Q2 at 19.8 kg (L/h)")       # Table 2 'Q2 (L/h)' = 77.6 (RSE 17%)
    lvp <- log(303) ; label("Peripheral volume of distribution V2 at 19.8 kg, 5.6 years, non-infant study (L)") # Table 2 'V2 (L)' = 303 (RSE 18%)

    # Covariate effects on V2 (Table 2; linear forms per Results 'Vincristine
    # pharmacokinetics').
    cov_age_vp <- -0.0537 ; label("Linear effect of (AGE - 5.6 years) on V2 (1/year)")                  # Table 2 'Age on V2' = -0.0537 (RSE 19%)
    cov_study_barnett2022infant_vp <- -0.638 ; label("Fractional change in V2 for the neonate and infant study (unitless)") # Table 2 'Study on V2' = -0.638 (RSE 12%)

    # Inter-individual variability, exponential (Methods 'Population
    # pharmacokinetic analysis'). Table 2 prints percentages with no stated
    # definition; read as CV% and converted with omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.365^2) # Table 2 'IIV on CL (%)' = 36.5
    etalq ~ log(1 + 0.77^2)   # Table 2 'IIV on Q2 (%)' = 77
    etalvp ~ log(1 + 0.439^2) # Table 2 'IIV on V2 (%)' = 43.9

    # Residual error: concentrations were log-transformed and a 'log error
    # model' used (Methods), i.e. additive on the log scale.
    expSd <- 0.231 ; label("Log-scale residual error SD (unitless)") # Table 2 'Log error (%)' = 23.1
  })

  model({
    # Individual parameters. Allometric weight scaling on all parameters
    # (Methods Eq. 1, reference 19.8 kg); V2 also carries the linear age and
    # study effects (PsN linear forms, centred on the 5.6-year median age).
    cl <- exp(lcl + etalcl) * (WT / 19.8)^0.75
    vc <- exp(lvc) * (WT / 19.8)
    q <- exp(lq + etalq) * (WT / 19.8)^0.75
    vp <- exp(lvp + etalvp) * (WT / 19.8) *
      (1 + cov_age_vp * (AGE - 5.6)) *
      (1 + cov_study_barnett2022infant_vp * STUDY_BARNETT2022INFANT)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg over volume in L gives mg/L; x 1000 gives ng/mL (= ug/L).
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
