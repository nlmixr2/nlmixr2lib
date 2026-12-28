Kanodia_2021_ampreloxetine <- function() {
  description <- "Two-compartment population PK model for oral ampreloxetine (TD-9855, a norepinephrine reuptake inhibitor) in healthy adults and adults with ADHD or fibromyalgia (Kanodia 2021), with an absorption lag, first-order absorption and elimination, additive female-sex shifts on CL/F and V1/F, an additive smoking shift on CL/F, and a direct Emax prediction of brain norepinephrine transporter (NET) occupancy from plasma concentration."
  reference <- paste(
    "Kanodia J, Lo A, Baldwin RM, Graham RA, Bourdet DL. Pharmacokinetics",
    "of Ampreloxetine, a Norepinephrine Reuptake Inhibitor, in Healthy",
    "Subjects and Adults with Attention-Deficit/Hyperactive Disorder or",
    "Fibromyalgia Pain. Clin Pharmacokinet. 2021;60(1):121-131.",
    "doi:10.1007/s40262-020-00918-7.",
    "NET occupancy model from Smith JAM, Patil DL, Daniels OT, Ding YS,",
    "Gallezot JD, Henry S, et al. Preclinical to clinical translation of",
    "CNS transporter occupancy of TD-9855, a novel norepinephrine and",
    "serotonin reuptake inhibitor. Int J Neuropsychopharmacol.",
    "2015;18(2):pyu027. doi:10.1093/ijnp/pyu027.",
    sep = " "
  )
  vignette <- "Kanodia_2021_ampreloxetine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "ampreloxetine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ampreloxetine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ampreloxetine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Time-fixed. Kanodia 2021 Table 5 prints the sex effects as 'Sex effect on CL [if female]' = -16.9 L/h and 'Sex effect on V1 [if female]' = -720 L, entering additively (Methods 'Population Pharmacokinetic Analysis': categorical covariates 'using an additive model'), so the typical CL/F = 47.2 L/h and V1/F = 2040 L are those of a male non-smoker. 324 of 499 subjects were female (ESM Table 2).",
      source_name = "Sex"
    ),
    SMOKE = list(
      description = "Current-smoker indicator, 1 = smoker, 0 = non-smoker.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-smoker)",
      notes = "Time-fixed baseline status. Kanodia 2021 Table 5 'Smoking effect on CL' = +16.0 L/h, additive. 82 of 499 subjects were smokers, all in the phase II ADHD and fibromyalgia studies (ESM Table 2); the paper does not distinguish former from never smokers.",
      source_name = "Smoking status"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL/F and V1/F (exponential model) over 18-65 years and not statistically significant (Kanodia 2021 Results 'Population Pharmacokinetic Analysis')."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL/F and V1/F (exponential model) over 43.1-157 kg and not statistically significant (Kanodia 2021 Results 'Population Pharmacokinetic Analysis')."
    ),
    CRCL = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL/F and V1/F (exponential model) over 45.2-201 mL/min and not statistically significant (Kanodia 2021 Results 'Population Pharmacokinetic Analysis')."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 499,
    n_studies = 4,
    n_observations = 2978,
    age_range = "18-65 years",
    age_mean = "38.7 years",
    weight_range = "43.1-157 kg",
    weight_mean = "80.6 kg",
    crcl_range = "45.2-201 mL/min (mean 100.5)",
    sex_female_pct = 64.9,
    smoker_pct = 16.4,
    disease_state = "Healthy volunteers (phase I SAD and MAD, n = 68), adults with attention-deficit/hyperactivity disorder (phase II, n = 192) and adults with fibromyalgia (phase II, n = 239).",
    dose_range = "2-50 mg single oral doses (SAD); 4-40 mg once daily for 14 days (MAD); 5 mg once daily, or 10 mg once daily for 1 week then 20 mg once daily for 5 weeks (ADHD); 2.5 then 5 mg, or 10 then 20 mg once daily (fibromyalgia).",
    regions = "United States",
    notes = "Pooled phase I SAD/MAD (rich sampling) and two phase II studies (sparse sampling on days 8, 15, 29 and 43). Demographics from Kanodia 2021 ESM Table 2. Fitted with NONMEM 7.2 FOCE."
  )

  ini({
    ltlag <- log(1.74); label("Absorption lag time (h)") # Table 5 'Dose lag (h)' 1.74 (RSE 1.52%)
    lka <- log(0.2); label("First-order absorption rate constant ka (1/h)") # Table 5 'Ka' 0.2 (RSE 7.17%); printed unit 'L/h' is a typo for 1/h
    lcl <- log(47.2); label("Apparent clearance CL/F, male non-smoker (L/h)") # Table 5 'CL/F (L/h)' 47.2 (RSE 3.72%)
    lvc <- log(2040); label("Apparent central volume V1/F, male (L)") # Table 5 'V1/F (L)' 2040 (RSE 6.25%)
    lq <- log(15.4); label("Apparent inter-compartmental clearance Q/F (L/h)") # Table 5 'Q/F (L/h)' 15.4 (RSE 20.1%)
    lvp <- log(357); label("Apparent peripheral volume V2/F (L)") # Table 5 'V2/F (L)' 357 (RSE 16.6%)

    cov_sexf_cl <- -16.9; label("Additive shift on CL/F for female sex (L/h)") # Table 5 'Sex effect on CL [if female] (L/h)' -16.9 (RSE 11.6%)
    cov_smoke_cl <- 16.0; label("Additive shift on CL/F for current smokers (L/h)") # Table 5 'Smoking effect on CL (L/h)' 16.0 (RSE 16.1%)
    cov_sexf_vc <- -720; label("Additive shift on V1/F for female sex (L)") # Table 5 'Sex effect on V1 [if female] (L)' -720.0 (RSE 18.1%)

    emax <- fixed(100); label("Maximal brain NET occupancy (%)") # Smith 2015 Methods 'Transporter Occupancy Projections': r max = 100% used for projections
    lec50 <- fixed(log(1.2)); label("Plasma concentration giving 50% brain NET occupancy (ng/mL)") # Kanodia 2021 Methods 'Population Pharmacokinetic-Pharmacodynamic Simulation' IC50 = 1.2 ng/mL (Smith 2015 PET estimate 1.21 ng/mL)

    etalcl ~ 0.226521 # Table 5 IIV CL/F 50.4% CV (RSE 10.9%); log(1 + 0.504^2)
    etalvc ~ 0.137602 # Table 5 IIV V1/F 38.4% CV (RSE 31.9%); log(1 + 0.384^2)
    etalka ~ 0.110081 # Table 5 IIV Ka 34.1% CV (RSE 48.1%); log(1 + 0.341^2)

    propSd <- 0.247; label("Proportional residual error (fraction)") # Table 5 'Proportional residual error (%)' 24.7 (RSE 8.7%)
    addSd <- 0.199; label("Additive residual error (ng/mL)") # Table 5 'Additive residual error (ng/mL)' 0.199 (RSE 24.0%)
  })

  model({
    # Categorical covariates enter additively on the linear scale (Methods
    # 'Population Pharmacokinetic Analysis'); the reference subject is a
    # male non-smoker.
    tvcl <- exp(lcl) + cov_sexf_cl * SEXF + cov_smoke_cl * SMOKE
    tvvc <- exp(lvc) + cov_sexf_vc * SEXF

    tlag <- exp(ltlag)
    ka <- exp(lka + etalka)
    cl <- tvcl * exp(etalcl)
    vc <- tvvc * exp(etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Dose in mg, volume in L: mg/L x 1000 = ng/mL
    Cc <- 1000 * central / vc

    # Brain NET occupancy (%) from the PET-derived direct Emax model
    ec50 <- exp(lec50)
    occ <- emax * Cc / (ec50 + Cc)

    Cc ~ add(addSd) + prop(propSd)
  })
}
