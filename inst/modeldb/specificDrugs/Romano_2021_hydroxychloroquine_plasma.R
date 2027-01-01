Romano_2021_hydroxychloroquine_plasma <- function() {
  description <- paste(
    "Paediatric-extrapolation population PK model for oral",
    "hydroxychloroquine in plasma (Romano 2021), adapted from the adult",
    "Lim 2009 two-compartment model by adding fixed allometric scaling on",
    "body weight (exponent 0.75 on CL and Q, 1 on Vc and Vp, reference",
    "70 kg). First-order absorption with a lag time and complete",
    "bioavailability. Used by the authors to compare predicted systemic",
    "exposure in children aged 2-17 years with hydroxychloroquine safety",
    "thresholds for COVID-19 dosing.",
    sep = " "
  )
  reference <- paste(
    "Romano F, D'Agate S, Della Pasqua O. Model-Informed Repurposing of",
    "Medicines for SARS-CoV-2: Extrapolation of Antiviral Activity and Dose",
    "Rationale for Paediatric Patients. Pharmaceutics. 2021;13(8):1299.",
    "doi:10.3390/pharmaceutics13081299.",
    "Adult structural model and parameter values from Lim HS, Im JS,",
    "Cho JY, Bae KS, Klein TA, Yeom JS, Kim TS, Choi JS, Jang IJ, Park JW.",
    "Pharmacokinetics of hydroxychloroquine and its clinical implications",
    "in chemoprophylaxis against malaria caused by Plasmodium vivax.",
    "Antimicrob Agents Chemother. 2009;53:1468-1475.",
    "doi:10.1128/AAC.00339-08.",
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
        "Allometric scaling of CL and Q (exponent 0.75) and of Vc and Vp",
        "(exponent 1) with reference weight 70 kg (Table S13 $PK). The",
        "paediatric virtual cohort spanned 12.5-100 kg."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "hydroxychloroquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "hydroxychloroquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE)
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
      "SARS-CoV-2 infection; adult parameter source: Lim 2009",
      "(hydroxychloroquine malaria chemoprophylaxis)."
    ),
    dose_range = paste(
      "Oral hydroxychloroquine base: short course 10 mg/kg then 5 mg/kg at",
      "6, 24 and 48 h; extended course 10 mg/kg, 5 mg/kg at 6 h, then",
      "2.5 mg/kg daily from 24 h for 8 further days (Table 2)."
    ),
    regions = "United States (NHANES virtual cohort); adult source data Korea",
    notes = paste(
      "No new estimation was performed: the adult Lim 2009 parameters",
      "were extrapolated to children with fixed allometric exponents",
      "(Romano 2021 Section 2.3 and Table S13)."
    )
  )

  ini({
    lka <- log(1.15)
    label("First-order absorption rate constant ka (1/h)") # Table S13 $THETA(3) 1.15; Table S3 ka 1.15
    lcl <- log(10.9)
    label("Apparent hydroxychloroquine clearance CL at 70 kg (L/h)") # Table S13 $THETA(1) 10.9; Table S3 CL 10.9
    lvc <- log(437)
    label("Apparent central volume Vc at 70 kg (L)") # Table S13 $THETA(2) 437; Table S3 Vc 437
    lq <- log(45.1)
    label("Apparent inter-compartmental clearance Q at 70 kg (L/h)") # Table S13 $THETA(4) 45.1; Table S3 Q 45.1
    lvp <- log(1390)
    label("Apparent peripheral volume Vp at 70 kg (L)") # Table S13 $THETA(5) 1390; Table S3 Vp 1390
    ltlag <- log(0.389)
    label("Absorption lag time tlag (h)") # Table S13 $THETA(6) 0.389 (ALAG1); Table S3 tlag 0.389

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL and Q (unitless)") # Table S13 $PK (WT/70)**0.75
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on Vc and Vp (unitless)") # Table S13 $PK (WT/70)

    etalcl ~ 0.161 # Table S13 $OMEGA 'IIV CL' 0.161; Table S3 omega2 CL 0.161
    etalvc ~ 0.232 # Table S13 $OMEGA 'IIV V2' 0.232; Table S3 omega2 Vc 0.232
    etalvp ~ 0.715 # Table S13 $OMEGA 'IIV V3' 0.715; Table S3 omega2 Vp 0.715
    etaltlag ~ 0.0359 # Table S13 $OMEGA 'IIV ALAG1' 0.0359; Table S3 omega2 tlag 0.0359

    propSd <- 0.27
    label("Proportional residual SD (fraction)") # Table S13 $THETA(7) 0.27 'Prop.RE (sd)'; Table S3 sigma2 prop 0.0729
    addSd <- 2.77
    label("Additive residual SD (ng/mL)") # Table S13 $THETA(8) 2.77 'Add.RE (sd)'; Table S3 sigma2 add 7.7
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- exp(ltlag + etaltlag)

    # Table S13 $PK S2 = V2/1000: dose in mg, concentration in ng/mL
    Cc <- 1000 * central / vc

    Cc ~ add(addSd) + prop(propSd)
  })
}
