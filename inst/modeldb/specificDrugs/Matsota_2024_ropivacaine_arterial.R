Matsota_2024_ropivacaine_arterial <- function() {
  description <- paste(
    "One-compartment population PK model for total ropivacaine measured in ARTERIAL",
    "(radial-artery) plasma after an ultrasound-guided continuous thoracic paravertebral",
    "(PVT) nerve block in adults undergoing open thoracotomy (Matsota 2024). Both the",
    "pre-incision 125 mg PVT bolus and the postoperative 28 mg/h PVT infusion enter a",
    "pre-absorption compartment for the thoracic paravertebral space, which empties into",
    "the central compartment by a first-order rate constant kb. Clearance and volume are",
    "apparent (CL/F, V/F) because the route is extravascular. Female sex lowers CL/F",
    "through a log-scale coefficient (CL/F x exp(-0.17) in women). The authors fitted",
    "the arterial and venous data as two independent models; the venous model is",
    "Matsota_2024_ropivacaine_venous."
  )
  reference <- paste(
    "Matsota P, Karalis V, Saranteas T, Kiospe F, Markantonis SL. Ropivacaine",
    "pharmacokinetics in the arterial and venous pools after ultrasound-guided continuous",
    "thoracic paravertebral nerve block. J Anaesthesiol Clin Pharmacol.",
    "2024;40(2):283-292. doi:10.4103/joacp.joacp_353_22. PMID 38919447; PMCID PMC11196052."
  )
  vignette <- "Matsota_2024_ropivacaine"
  units <- list(time = "min", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "ropivacaine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "ropivacaine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Time-fixed. Monolix categorical covariate on the log-normal clearance:",
        "log(CL/F_i) = log(CL/F_pop) + beta_Cl_Sex * [female] + eta_i. Table 2 legend",
        "describes beta_Cl_Sex as 'the decrease of clearance in women', and Figure 3a places",
        "the male median of the individual log(CL) near log(190.48) = 5.25, so male is the",
        "reference category. The cohort was 5 women and 13 men (Table 1)."
      ),
      source_name = "Sex"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened by stepwise forward selection / backward elimination; not retained (Results)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened untransformed, median-centred and allometrically; not retained. The",
        "Discussion reports that allometric models were worse than the sex-on-CL model."
      )
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened; not retained (Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_median = "67.5 years",
    age_range = "range width 32 years (Table 1 prints 'median, range' as 67.5 (32))",
    weight_range = "not reported",
    bmi_median = "27.2 kg/m^2 (Table 1 range width 16.7)",
    sex_female_pct = 27.8,
    race_ethnicity = "not reported (single centre in Greece)",
    disease_state = paste(
      "ASA I-III adults scheduled for elective open thoracotomy under general anaesthesia",
      "combined with an ultrasound-guided continuous thoracic paravertebral block at T5, T6",
      "or T7; morbid obesity, hypoalbuminaemia and severe cardiac or hepatic disease excluded."
    ),
    dose_range = paste(
      "25 mL of ropivacaine 0.5 % (125 mg) through the PVT catheter before incision, then",
      "ropivacaine 0.2 % at 14 mL/h (28 mg/h) through the same catheter from the end of",
      "surgery for the first three postoperative days."
    ),
    regions = "Greece (University Hospital 'Attikon', Athens)",
    sampling = "radial-artery plasma; total ropivacaine by HPLC, LLOQ 0.084 ug/mL",
    notes = "ClinicalTrials.gov NCT03721406. 29 patients screened, 18 enrolled (Figure 1)."
  )

  ini({
    # Table 2, arterial block. Monolix 2020R1, SAEM. Vap and Cl are apparent (V/F,
    # CL/F) per the Table 2 footnote a. Time unit min; volumes converted mL -> L so
    # that Cc = central / vc is in mg/L = ug/mL.
    lka <- log(0.021)
    label("PVT space -> blood first-order rate constant kb (1/min)") # Table 2 arterial: kb = 0.021 1/min (RSE 12.3 %)
    lvc <- log(160.98332)
    label("Apparent central volume of distribution Vap = V/F (L)") # Table 2 arterial: Vap = 160,983.32 mL (RSE 8.4 %)
    lcl <- log(0.19048)
    label("Apparent clearance CL/F, male reference (L/min)") # Table 2 arterial: Cl = 190.48 mL/min (RSE 5.0 %)
    cov_sexf_cl <- -0.17
    label("Log-scale effect of female sex on CL/F (unitless)") # Table 2 arterial: beta_Cl_Sex = -0.17 (RSE 17.1 %, P < 0.001)

    # Table 2 reports the standard deviations of the random effects (Monolix omega)
    # and the Vap-Cl correlation; variance = omega^2, covariance = r * omega_cl * omega_vc.
    # kb carries no random effect (Discussion: its IIV could not be estimated).
    etalcl + etalvc ~ c(
      0.04,
      0.06052,
      0.1156
    ) # Table 2 arterial: omega_Cl = 0.2, omega_Vap = 0.34, corr_Vap_Cl = 0.89 -> 0.2^2, 0.89*0.2*0.34, 0.34^2

    propSd <- 0.32
    label("Proportional residual error (fraction)") # Table 2 arterial: error model b = 0.32 (RSE 5.34 %)
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl + cov_sexf_cl * SEXF + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    # Figure 2: dose (bolus and infusion) into the PVT space, first-order transfer kb
    # to the central compartment, linear elimination Cl.
    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
