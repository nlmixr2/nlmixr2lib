Watson_2022_tafenoquine <- function() {
  description <- "Two-compartment population PK model for single-dose oral tafenoquine in healthy volunteers and adults with Plasmodium vivax malaria (Watson 2022 individual patient data meta-analysis, Appendix 6). Absorption runs through a depot and six transit compartments with the absorption rate constant equal to the transit rate constant (ktr = 7/MTT). Body weight enters as fixed allometry (0.75 on CL/F and Q/F, 1 on Vc/F and Vp/F) referenced to 70 kg; age is a linear effect on CL/F centred on 35 years; vomiting with re-dosing raises relative bioavailability; and malaria patients have a longer absorption mean transit time, a smaller central volume and a larger peripheral volume than healthy volunteers. Interindividual variability on F, MTT, CL/F, Q/F and Vp/F; additive residual error on log-transformed concentrations."
  reference <- paste(
    "Watson JA, Commons RJ, Tarning J, Simpson JA, Llanos Cuentas A, Lacerda MVG,",
    "Green JA, Koh GCKW, Chu CS, Nosten FH, Price RN, Day NPJ, White NJ (2022).",
    "The clinical pharmacology of tafenoquine in the radical cure of Plasmodium",
    "vivax malaria: An individual patient data meta-analysis.",
    "eLife 11:e83433. doi:10.7554/eLife.83433.",
    "Final estimates: Appendix 6 - table 1 and its footnotes; structure: Appendix 6",
    "text and Materials and methods, 'Population pharmacokinetic modelling'.",
    sep = " "
  )
  vignette <- "Watson_2022_tafenoquine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Time-fixed. Fixed allometric function on the clearances (exponent 0.75) and linear on the volumes (exponent 1.0) (Materials and methods, 'Population pharmacokinetic modelling'). Referenced to 70 kg: the Appendix 6 - table 1 footnote states the population estimates are 'for a typical healthy individual with a body weight of 70 kg and 35 years of age'.",
      source_name = "body weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Time-fixed. Linear effect on CL/F centred on 35 years, CL/F x (1 + theta x (AGE - 35)) with theta = -0.00434 per year (Appendix 6 - table 1 footnote), i.e. a 4.34% decrease in CL/F per 10 years.",
      source_name = "Age"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-volunteer indicator (1 = healthy volunteer, 0 = patient with P. vivax malaria)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (healthy volunteer). The Appendix 6 - table 1 typical values are for a healthy individual, and the 'Patient' covariate effects multiply the patient cohort by (1 + theta); in model() the patient indicator is computed as (1 - DIS_HEALTHY).",
      notes = "Time-fixed, defined by study: the phase 1 drug-drug interaction study enrolled 72 healthy volunteers; DETECTIVE parts 1 and 2 and GATHER enrolled adults with acute P. vivax malaria, who all received chloroquine with tafenoquine. Acts on MTT (+93.7%), Vc/F (-27.6%) and Vp/F (+140%) in patients.",
      source_name = "Patient"
    ),
    AE_EMESIS = list(
      description = "Vomited within 1 hour of the tafenoquine dose and was re-dosed (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no vomiting).",
      notes = "Subject-level. 14 malaria patients vomited within 1 h and were re-dosed at the same dose; time since dose was counted from the second dose (Materials and methods). The model carries ONE dose record at the re-dose time and raises relative bioavailability by 44.7% ('44.7% higher total dose when 1st dose was vomited and re-administered', Appendix 6), so the record's amount is the nominal single dose, not the sum of both administrations.",
      source_name = "Vomit"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated on all PK parameters by stepwise covariate modelling (Materials and methods, 'Population pharmacokinetic modelling'); not retained in the final model."
    ),
    FORM_CAPSULE = list(
      description = "Capsule formulation indicator (1 = capsule, 0 = tablet)",
      units = "(binary)",
      type = "binary",
      notes = "DETECTIVE part 1 used capsules, the other studies tablets (Materials and methods, 'Drug administration'). Tafenoquine formulation was evaluated on all PK parameters; not retained in the final model."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tafenoquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "tafenoquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "tafenoquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "tafenoquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "tafenoquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "tafenoquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "tafenoquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tafenoquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tafenoquine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 718L,
    n_studies = 4L,
    n_observations = 4499L,
    age_range = "adults; efficacy-population group means 33-37 years (SD 13-17)",
    weight_range = "efficacy-population group means 51-72 kg; tafenoquine doses 0.5-14.3 mg/kg",
    sex_female_pct = 27.8,
    disease_state = "72 healthy volunteers (phase 1 drug-drug interaction study, tafenoquine alone or with dihydroartemisinin-piperaquine or artemether-lumefantrine) and 646 adults with uncomplicated Plasmodium vivax malaria given tafenoquine with chloroquine (DETECTIVE parts 1 and 2, GATHER). Patients had > 70% of the population median G6PD activity.",
    dose_range = "Single oral doses of 50, 100, 300 or 600 mg tafenoquine base (capsule in DETECTIVE part 1, tablet elsewhere)",
    regions = "Brazil, Cambodia, Colombia, Ethiopia, India, Peru, Philippines, Thailand, Vietnam; phase 1 study in healthy volunteers",
    notes = "Pooled individual data from the tafenoquine pre-registration programme (NCT01376167, NCT02216123, NCT02184637). 4499 plasma tafenoquine concentrations: 859 from 72 healthy volunteers and 3640 from 646 patients (Appendix 2). LLOQ 2 ng/mL; 2.56% of observations BLQ, imputed as LLOQ/2. NONMEM 7.4, FOCE-I, ADVAN5 TRANS1, log-transformed concentrations. Demographic summaries are for the efficacy population (Table 1, n = 1073), which overlaps but is not identical to the PK population; the paper prints no separate PK-population demographic table."
  )

  ini({
    # ----------------------------------------------------------------------
    # Structural typical values. Appendix 6 - table 1, column 'Population
    # estimates (%RSE)', for a typical HEALTHY individual of 70 kg and 35 years
    # (table footnote).
    # ----------------------------------------------------------------------
    lfdepot <- fixed(log(1)); label("Relative oral bioavailability F (unitless)") # Appendix 6 - table 1 'F (%)' = 1 fixed
    lmtt <- log(3.14); label("Mean absorption transit time MTT, healthy volunteer (h)") # Appendix 6 - table 1 'MTT (h)' = 3.14 (RSE 12.8%); SIR 3.05 (2.30-3.87)
    lcl <- log(3.14); label("Apparent clearance CL/F at 70 kg and 35 years (L/h)") # Appendix 6 - table 1 'CL/F (L/h)' = 3.14 (RSE 8.43%); SIR 3.14 (2.71-3.70)
    lvc <- log(1330); label("Apparent central volume Vc/F at 70 kg, healthy volunteer (L)") # Appendix 6 - table 1 'Vc/F (L)' = 1330 (RSE 12.9%); SIR 1360 (1040-1710)
    lq <- log(5.82); label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)") # Appendix 6 - table 1 'Q/F (L/h)' = 5.82 (RSE 18.3%); SIR 5.72 (3.99-8.05)
    lvp <- log(311); label("Apparent peripheral volume Vp/F at 70 kg, healthy volunteer (L)") # Appendix 6 - table 1 'Vp/F (L)' = 311 (RSE 14.4%); SIR 318 (248-424)

    # ----------------------------------------------------------------------
    # Allometric body-weight scaling, fixed (Materials and methods,
    # 'Population pharmacokinetic modelling': 'Body weight was implemented as
    # a fixed allometric function on clearance parameters (exponent of 0.75)
    # and as a linear function on volume parameters (exponent of 1.0)').
    # ----------------------------------------------------------------------
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on WT/70 for CL/F and Q/F (unitless)") # Materials and methods, 'Population pharmacokinetic modelling'
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on WT/70 for Vc/F and Vp/F (unitless)") # Materials and methods, 'Population pharmacokinetic modelling'

    # ----------------------------------------------------------------------
    # Covariate effects. Appendix 6 - table 1 footnote: Age - CL/F as
    # (1 + theta x (Age - 35)); every other effect as (1 + theta) in the
    # indicated subgroup.
    # ----------------------------------------------------------------------
    cov_age_cl <- -0.00434; label("Linear age effect on CL/F per year from 35 years (1/year)") # Appendix 6 - table 1 'Age - CL/F' = -0.00434 (RSE 23.4%)
    cov_ae_emesis_fdepot <- 0.447; label("Fractional increase in F after vomiting and re-dosing (unitless)") # Appendix 6 - table 1 'Vomit - F' = 0.447 (RSE 16.3%)
    cov_patient_mtt <- 0.937; label("Fractional change in MTT in malaria patients versus healthy volunteers (unitless)") # Appendix 6 - table 1 'Patient - MTT' = 0.937 (RSE 24.7%)
    cov_patient_vc <- -0.276; label("Fractional change in Vc/F in malaria patients versus healthy volunteers (unitless)") # Appendix 6 - table 1 'Patient - Vc/F' = -0.276 (RSE 29.4%)
    cov_patient_vp <- 1.40; label("Fractional change in Vp/F in malaria patients versus healthy volunteers (unitless)") # Appendix 6 - table 1 'Patient - Vp/F' = 1.40 (RSE 21.6%)

    # ----------------------------------------------------------------------
    # Interindividual variability, exponential on each parameter. The table
    # reports these directly as variances ('IIV, inter-individual variability
    # presented as variance estimates'). IIV on Vc/F was removed from the final
    # model (Appendix 6: dOFV 3.16).
    # ----------------------------------------------------------------------
    etalfdepot ~ 0.0850 # Appendix 6 - table 1 'IIV F' = 0.0850 (RSE 19.2%)
    etalmtt ~ 0.0831 # Appendix 6 - table 1 'IIV MTT' = 0.0831 (RSE 21.0%)
    etalcl ~ 0.0338 # Appendix 6 - table 1 'IIV CL/F' = 0.0338 (RSE 18.8%)
    etalq ~ 0.151 # Appendix 6 - table 1 'IIV Q/F' = 0.151 (RSE 20.5%)
    etalvp ~ 0.0256 # Appendix 6 - table 1 'IIV Vp/F' = 0.0256 (RSE 25.3%)

    # Additive error on natural-log concentrations, reported as a variance:
    # SD = sqrt(0.0225) = 0.15.
    expSd <- 0.15; label("Additive residual SD on log-transformed concentrations (unitless)") # Appendix 6 - table 1 'RUV' = 0.0225 variance (RSE 18.8%); 'additive residual error presented as variance estimates'
  })

  model({
    patient <- 1 - DIS_HEALTHY

    fdepot <- exp(lfdepot + etalfdepot) * (1 + cov_ae_emesis_fdepot * AE_EMESIS)
    mtt <- exp(lmtt + etalmtt) * (1 + cov_patient_mtt * patient)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q * (1 + cov_age_cl * (AGE - 35))
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc_vp * (1 + cov_patient_vc * patient)
    q <- exp(lq + etalq) * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp * (1 + cov_patient_vp * patient)

    # Depot plus six transit compartments, each emptying at ktr, with the
    # absorption rate constant equal to ktr (Appendix 6). MORU's transit
    # parameterisation, KTR = (NN + 1) / MTT with NN = 6 transit compartments,
    # makes MTT the mean time of the whole seven-compartment chain.
    ntr <- 6
    ktr <- (ntr + 1) / mtt

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(transit6) <- ktr * transit5 - ktr * transit6
    d/dt(central) <- ktr * transit6 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # mg / L x 1000 = ng/mL (LLOQ 2 ng/mL, Appendix 2).
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
