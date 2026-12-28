Liu_2020_apocynin_mouse <- function() {
  description <- "Preclinical (mouse). One-compartment IV-bolus population PK model of apocynin (a Nox2 NADPH-oxidase inhibitor) in male CD1 mice after a single 5 mg/kg intravenous bolus, naive-pooled fit in Phoenix WinNonlin 8.1 selected by AICc over 2- and 3-compartment alternatives (Liu 2020 Table 1, 1-CA column). Parameters are per body weight: clearance in mL/h/kg and central volume in mL/kg, reproducing the WinNonlin per-kg output in which the 5 mg/kg dose is entered as 5,000,000 ng/kg."
  reference <- "Liu F, Fan LM, Michael N, Li J-M. In vivo and in silico characterization of apocynin in reducing organ oxidative stress: A pharmacokinetic and pharmacodynamic study. Pharmacol Res Perspect. 2020;8(4):e00635. doi:10.1002/prp2.635. PMID 32761799; PMCID PMC7406636. Structural parameters: Table 1 (1-CA column). Dose, species and sampling: Materials and methods ('In vivo PKPD experiments')."
  vignette <- "Liu_2020_apocynin"
  units <- list(time = "h", dosing = "ng/kg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "apocynin", units = "ng/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD1, male, 12 weeks)",
    n_subjects = 3L,
    n_studies = 1L,
    age_range = "12 weeks",
    weight_range = "25-30 g",
    sex_female_pct = 0,
    race_ethnicity = NA,
    disease_state = "Healthy mice; single IV bolus for PK characterization.",
    dose_range = "5 mg/kg IV bolus (dosing volume 5 mL/kg) via a lateral tail vein",
    regions = "UK",
    notes = paste(
      "Naive-pooled fit: 3 mice per time point sampled at 0, 1, 2.5, 5, 15, 30, 60 and 180 minutes (nObs = 24 in Table 1, pooling the 1-360 minute plasma concentrations).",
      "The 1-compartment model was selected by the smallest AICc (379.70) over 2-CA (385.84) and 3-CA (393.50); 2-CA and 3-CA had an identical log-likelihood, indicating the extra compartments were not supported.",
      "No between-animal variability was estimated and the residual-error term (one of the three estimated parameters, nParm = 3) is not reported in form or value, so it is encoded as fixed(0).",
      "Table 1 is internally inconsistent: the printed 1-CA AUC0-inf (681.33 ng*h/mL) does not equal dose/tvCL1 (902.34 ng*h/mL) at the stated 5 mg/kg, and both differ by >25% from the NCA values; see the validation vignette Errata."
    )
  )

  ini({
    lcl <- log(5541.14)
    label("Clearance (mL/h/kg)") # Table 1, 1-CA column: tvCL1 = 5541.14 (printed 'mL/h'; per-kg, consistent with NCA CL = 7760.69 mL/h/kg)
    lvc <- log(530.72)
    label("Central volume of distribution (mL/kg)") # Table 1, 1-CA column: tvV1 = 530.72 (printed 'mL'; per-kg, consistent with NCA Vd = 568.74 mL/kg)

    propSd <- fixed(0)
    label("Proportional residual SD; not reported for the naive-pooled WinNonlin fit (fraction)") # Table 1: nParm = 3 (CL, V, and one residual-error parameter) but the residual model's form and value are not printed
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
