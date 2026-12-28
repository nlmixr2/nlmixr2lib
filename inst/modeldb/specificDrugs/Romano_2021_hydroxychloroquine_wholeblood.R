Romano_2021_hydroxychloroquine_wholeblood <- function() {
  description <- paste(
    "Paediatric-extrapolation population PK model for oral",
    "hydroxychloroquine in whole blood (Romano 2021), adapted from the adult",
    "Carmichael 2003 one-compartment model by adding fixed allometric",
    "scaling on body weight (exponent 0.75 on clearance, 1 on volume,",
    "reference 70 kg). First-order absorption with a lag time and fixed",
    "bioavailability of 0.746. Lung tissue concentration is derived from",
    "the whole-blood concentration with the paper's fixed lung:blood ratio",
    "of 29. Used by the authors to predict lung exposure and probability of",
    "target attainment for COVID-19 dosing in children aged 2-17 years.",
    sep = " "
  )
  reference <- paste(
    "Romano F, D'Agate S, Della Pasqua O. Model-Informed Repurposing of",
    "Medicines for SARS-CoV-2: Extrapolation of Antiviral Activity and Dose",
    "Rationale for Paediatric Patients. Pharmaceutics. 2021;13(8):1299.",
    "doi:10.3390/pharmaceutics13081299.",
    "Adult structural model and parameter values from Carmichael SJ,",
    "Charles B, Tett SE. Population pharmacokinetics of hydroxychloroquine",
    "in patients with rheumatoid arthritis. Ther Drug Monit.",
    "2003;25(6):671-681. doi:10.1097/00007691-200312000-00005.",
    sep = " "
  )
  vignette <- "Romano_2021_sarscov2_paediatric_repurposing"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of clearance (exponent 0.75) and volume",
        "(exponent 1) with reference weight 70 kg (Table S12 $PK). The",
        "paediatric virtual cohort spanned 12.5-100 kg."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "hydroxychloroquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "hydroxychloroquine", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 963L,
    age_range = "2-17 years (virtual paediatric cohort)",
    age_median = "10 years (IQR 6-13)",
    weight_range = "12.5-100 kg",
    weight_median = "39.4 kg (IQR 23.3-58.25)",
    disease_state = paste(
      "Virtual paediatric cohort (NHANES demographics) simulated for",
      "SARS-CoV-2 infection; adult parameter source: patients with",
      "rheumatoid arthritis (Carmichael 2003)."
    ),
    dose_range = paste(
      "Oral hydroxychloroquine base: short course 10 mg/kg then 5 mg/kg at",
      "6, 24 and 48 h; extended course 10 mg/kg, 5 mg/kg at 6 h, then",
      "2.5 mg/kg daily from 24 h for 8 further days (Table 2)."
    ),
    regions = "United States (NHANES virtual cohort); adult source data Australia",
    notes = paste(
      "No new estimation was performed: the adult Carmichael 2003",
      "parameters were extrapolated to children with fixed allometric",
      "exponents (Romano 2021 Section 2.3 and Table S12)."
    )
  )

  ini({
    lka <- log(0.765)
    label("First-order absorption rate constant ka (1/h)") # Table S12 $THETA(3) 0.765; Table S2 ka 0.765
    lcl <- log(9.89)
    label("Apparent hydroxychloroquine clearance CL at 70 kg (L/h)") # Table S12 $THETA(1) 9.89; Table S2 CL 9.89
    lvc <- log(605)
    label("Apparent hydroxychloroquine volume V at 70 kg (L)") # Table S12 $THETA(2) 605; Table S2 V 605
    ltlag <- log(0.445)
    label("Absorption lag time tlag (h)") # Table S12 $THETA(4) 0.445 (ALAG1); Table S2 tlag 0.445
    lfdepot <- fixed(log(0.746))
    label("Oral bioavailability F (unitless)") # Table S12 $THETA(5) 0.746 (F1); Table S2 F 0.746; fixed in Carmichael 2003

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on clearance (unitless)") # Table S12 $PK (WT/70)**0.75
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on volume (unitless)") # Table S12 $PK (WT/70)

    lkp_lung <- fixed(log(29))
    label("Lung tissue to whole-blood concentration ratio (unitless)") # Table S2 kp 29; Section 2.4 'HCQ (ratio = 1:29)'

    etalcl ~ 0.127 # Table S12 $OMEGA 'IIV CL' 0.127; Table S2 omega2 CL 0.127
    etalvc ~ 0.25 # Table S12 $OMEGA 'IIV V' 0.25; Table S2 omega2 V 0.25
    etalka ~ 0.94 # Table S12 $OMEGA 'IIV KA' 0.94; Table S2 omega2 ka 0.94

    propSd <- 0.209
    label("Proportional residual SD (fraction)") # Table S12 $THETA(6) 0.209 'Prop.RE (sd)'; Table S2 sigma2 prop 0.044
    addSd <- 19.104
    label("Additive residual SD (ng/mL)") # Table S12 $THETA(7) 19.104 'Add.RE (sd)'; Table S2 sigma2 add 365
  })
  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- exp(ltlag)
    f(depot) <- exp(lfdepot)

    # Table S12 $PK S2 = V/1000: dose in mg, concentration in ng/mL
    Cc <- 1000 * central / vc
    # Section 2.4: lung tissue concentration (ng/mL, i.e. ng/g tissue)
    Clung <- exp(lkp_lung) * Cc

    Cc ~ add(addSd) + prop(propSd)
  })
}
