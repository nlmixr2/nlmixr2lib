Kuan_2021_metformin <- function() {
  description <- "Two-compartment population PK model for oral immediate-release metformin in 52 adults across Cockcroft-Gault creatinine clearance 9.5-167 mL/min (metformin-naive volunteers and patients with type 2 diabetes and stage 4 chronic kidney disease) (Kuan 2021). The Duong 2013 structure re-estimated on the Dunedin and Middlemore data: first-order absorption with a lag time, bioavailability fixed at 0.55 with between-occasion variability, clearance proportional to creatinine clearance (reference 100 mL/min) and central volume proportional to total body weight (reference 70 kg), correlated IIV on CL and V1, and combined additive and proportional residual error."
  reference <- "Kuan IHS, Wilson LC, Leishman JC, Cosgrove S, Walker RJ, Putt TL, Schollum JBW, Wright DFB. Metformin doses to ensure efficacy and safety in patients with reduced kidney function. PLoS One. 2021;16(2):e0246247. doi:10.1371/journal.pone.0246247"
  vignette <- "Kuan_2021_metformin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "depot"

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault equation on total body weight, RAW mL/min and NOT BSA-normalised: (140 - age) x weight / (72 x Scr in mg/dL), x 0.85 if female, with Scr converted from umol/L by dividing by 88.42 (S3 File, Eq S3).",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as the through-origin linear ratio CRCL / 100 on CL (S2 File Eq S1 writes CLcr / 6 with CLcr in L/h; 6 L/h = 100 mL/min). Pooled-cohort median 29.0 mL/min, range 9.5-167.0 (Table 2). Kuan 2021 simulates with the unscaled Cockcroft-Gault value, as Duong 2013 did (Methods, 'Evaluation of the proposed metformin dose bands').",
      source_name = "CLcr"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as the through-origin linear ratio WT / 70 on the central volume (S2 File Eq S2). Pooled-cohort median 85.7 kg, range 48.0-149.8 (Table 2).",
      source_name = "TBW"
    ),
    OCC = list(
      description = "Occasion index for the between-occasion variability on bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Consumed by the nesting syntax 'etaiov_lfdepot ~ ... | OCC'; each occasion draws its own bioavailability deviation. The paper does not define an occasion; the Dunedin subjects had one single-dose occasion and the Middlemore subjects a first-dose day and weekly trough visits (S1 File). The validation article uses one occasion per dosing day.",
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "metformin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "metformin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 52L,
    n_studies = 2L,
    n_observations = 395L,
    age_range = "20-79 years",
    age_median = "61.5 years",
    weight_range = "48.0-149.8 kg",
    weight_median = "85.7 kg",
    sex_female_pct = 15.4,
    renal_function = "Cockcroft-Gault creatinine clearance median 29.0 mL/min (range 9.5-167.0); MDRD eGFR median 28.0 mL/min/1.73 m^2 (range 8.9-118.5)",
    disease_state = "Dunedin study (n = 34): metformin-naive adults without type 2 diabetes, stratified by eGFR >= 60, 30-59 and < 30 mL/min. Middlemore study (n = 18): adults with type 2 diabetes and stable stage 4 chronic kidney disease (eGFR 15-30 mL/min/1.73 m^2).",
    dose_range = "Dunedin: single oral 500 mg immediate-release dose, fasted. Middlemore: 250, 500 or 1000 mg orally once daily for four weeks.",
    regions = "New Zealand (Dunedin Public Hospital; Middlemore Hospital, Auckland)",
    notes = "Demographics from Table 2 (median [range]); sex 8 F : 44 M. 395 plasma concentrations after 17 outliers with |WRES| > 5 were excluded; samples below the 0.02 mg/L LLOQ handled with M3 (S2 File). Study designs from S1 File; the Middlemore study is Dissanayake 2017 (Kidney Int Rep 2017;2:705-12)."
  )

  ini({
    # Final estimates from S3 Table of S2 File ('Parameter values estimated
    # from the Dunedin and Middlemore data'; value (SE)). Bioavailability is
    # fixed at 0.55 in the model, so the rows labelled 'CL/F', 'V1/F', 'Q/F'
    # and 'V2/F' are the systemic values (apparent CL/F = 40.2 / 0.55 = 73 L/h).
    lcl <- log(40.2); label("Clearance at a creatinine clearance of 100 mL/min (L/h)") # S3 Table 'CL/F (L/h)' = 40.2 (SE 3.7)
    lvc <- log(71.2); label("Central volume at 70 kg total body weight (L)") # S3 Table 'V1/F (L)' = 71.2 (SE 10.2)
    lq <- log(5.3); label("Intercompartmental clearance (L/h)") # S3 Table 'Q/F (L/h)' = 5.3 (SE 0.53)
    lvp <- log(190.8); label("Peripheral volume (L)") # S3 Table 'V2/F (L)' = 190.8 (SE 24.8)
    lka <- log(0.39); label("First-order absorption rate constant (1/h)") # S3 Table 'ka (h-1)' = 0.39 (SE 0.04)
    ltlag <- log(0.09); label("Absorption lag time (h)") # S3 Table 'TLAG (h)' = 0.09 (SE 0.02)
    lfdepot <- fixed(log(0.55)); label("Oral bioavailability (fraction)") # S3 Table 'F1' = 0.55 (fix), per Duong 2017

    # IIV: S3 Table CV% converted as omega^2 = log(1 + CV^2); the correlation
    # 0.39 becomes the covariance 0.39 * sqrt(omega2_CL * omega2_V1). IIV on
    # Q and V2 was fixed to zero (S2 File, modification 1) and is omitted.
    etalcl + etalvc ~ c(
      0.190425,
      0.046917, 0.075999
    ) # S3 Table 'etaCL (CV%)' 45.8, 'etaV1 (CV%)' 28.1, correlation 'etaCL, etaV1' 0.39
    etaiov_lfdepot ~ 0.080216 | OCC # S3 Table 'Between occasion variability F1 (CV%)' = 28.9

    addSd <- fixed(0.01); label("Additive residual error (mg/L)") # S3 Table 'sigma add (mg/L)' = 0.01 (fix)
    propSd <- 0.34; label("Proportional residual error (fraction)") # S3 Table 'sigma prop' = 0.34 (SE 0.01)
  })

  model({
    # S2 File Eq S1: CL = theta_CL x (CLcr / 6) x exp(eta), CLcr in L/h;
    # CRCL here is in mL/min, so CLcr / 6 = CRCL / 100.
    cl <- exp(lcl + etalcl) * (CRCL / 100)
    # S2 File Eq S2: V1 = theta_V1 x (TBW / 70) x exp(eta)
    vc <- exp(lvc + etalvc) * (WT / 70)
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot + etaiov_lfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot
    alag(depot) <- tlag

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
