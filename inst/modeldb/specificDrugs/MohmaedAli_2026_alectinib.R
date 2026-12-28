MohmaedAli_2026_alectinib <- function() {
  description <- paste(
    "One-compartment population PK model for an oral stable-isotope-labelled",
    "microtracer of alectinib (2H6-alectinib, alectinib-d6; 100 ug single",
    "dose) in adults with ALK-positive non-small cell lung cancer at steady",
    "state on 600 mg alectinib twice daily, from a fed (Dutch breakfast)",
    "versus fasted crossover food-effect study. Absorption through a depot",
    "and two transit compartments with one rate constant ktr = 3 / MTT;",
    "first-order elimination. CL/F and V/F are allometrically scaled by body",
    "weight (exponents 0.75 and 1, reference 70 kg). Relative",
    "bioavailability is 1 fed and 0.65 fasted and the mean transit time",
    "is 3.14 h fed and 0.72-fold fasted. Correlated between-subject",
    "variability on CL/F and V/F fixed to the EMA alectinib model,",
    "between-subject and between-occasion variability on MTT and F, and a",
    "proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Mohmaed Ali MI, van der Heijden LT, Tibben M, Rosing H, Kalicharan R,",
    "Ruiter G, Beijnen JH, Huisman-Siebinga H, Huitema ADR, Steeghs N.",
    "Reducing the Burden of Interaction Studies in Cancer Patients Using a",
    "Stable Isotopically Labeled Microtracer: A Proof-of-Concept Study with",
    "Alectinib. Clin Pharmacol Ther. 2026;119(3):713-720.",
    "doi:10.1002/cpt.70141. Final NONMEM code in Data S1.",
    sep = " "
  )
  vignette <- "MohmaedAli_2026_alectinib"
  units <- list(time = "h", dosing = "ug", concentration = "pg/mL")

  compartmentData <- list(
    depot = list(analyte = "alectinib-d6", units = "ug", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "alectinib-d6", units = "ug", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "alectinib-d6", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "alectinib-d6", units = "ug", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of CL/F (exponent 0.75) and V/F (exponent 1)",
        "with reference weight 70 kg, included a priori from the EMA",
        "reference model (Methods 'Model development'; Data S1 code TVCL =",
        "THETA(1)*(WT/70)**0.75, TVV = THETA(2)*(WT/70)**1). Study median",
        "82.9 kg (range 69.1-111.1 kg; Table 1)."
      ),
      source_name = "WT"
    ),
    FED = list(
      description = "Fed-state dose-record indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "1 = microtracer taken with a standardised Dutch breakfast",
        "(320-392 kcal, 7.5-7.8 g fat; Table S1), 0 = taken after an",
        "overnight fast with breakfast 2 h after the dose. The Data S1 code",
        "uses FASTED = 1 - FED as the exponent of the fasted-state thetas",
        "(MTT = THETA(3)*THETA(4)**FASTED, F1 = THETA(5)*THETA(6)**FASTED),",
        "so the model's reference state (F = 1) is the fed state; FED = 0",
        "is this column's reference category only by register convention."
      ),
      source_name = "FASTED (inverted)"
    ),
    OCC = list(
      description = "Occasion index for between-occasion variability on MTT and F",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "1 = first microtracer administration (fed, study occasion 1);",
        "2 = second administration (fasted, occasion 2, at least 7 days",
        "later). Data S1 code: IOVMTT = FLAG1*ETA(5) + FLAG2*ETA(6) and",
        "IOVF = FLAG1*ETA(7) + FLAG2*ETA(8) with $OMEGA BLOCK(1) SAME for",
        "each pair. Records with OCC outside 1:2 carry no between-occasion",
        "variability."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "40-72 years",
    age_median = "57 years",
    weight_range = "69.1-111.1 kg",
    weight_median = "82.9 kg",
    sex_female_pct = 50,
    disease_state = paste(
      "ALK-positive non-small cell lung cancer (stage IIIA 20%, IIIC 10%,",
      "IV 70%), WHO performance status 0 (90%) or 1 (10%), on alectinib",
      "for a median 43.8 months (range 10.8-72.8) at inclusion (Table 1)."
    ),
    dose_range = paste(
      "100 ug 2H6-alectinib microtracer once fed and once fasted, together",
      "with the usual 600 mg alectinib dose of a 600 mg twice-daily regimen."
    ),
    regions = "Netherlands (single centre, Netherlands Cancer Institute).",
    notes = paste(
      "Prospective single-centre open-label crossover food-effect study;",
      "occasion 1 fed, occasion 2 fasted, at least 7 days apart. Plasma",
      "sampling predose and 0.5, 1, 1.5, 2, 4, 6 and 8 h after the",
      "microtracer; 140 2H6-alectinib samples (21 between 1 and 5 pg/mL,",
      "16 below 1 pg/mL). Only the microtracer concentrations were used",
      "in the final model (Results 'PK evaluation')."
    )
  )

  ini({
    # Structural PK -- Table 2 final estimates (typical 70 kg patient, fed).
    # Data S1 $THETA lists initial values only (61.9, 1016, 2.5, 0.7, 0.614,
    # 2.5); the final values are those of Table 2.
    lcl <- log(84.2)
    label("Apparent clearance CL/F at 70 kg (L/h)") # Table 2 'CL/F (L/h)' = 84.2 (RSE 31.2%); THETA(1)
    lvc <- log(776)
    label("Apparent volume of distribution V/F at 70 kg (L)") # Table 2 'VD/F (L)' = 776 (RSE 28.7%); THETA(2)
    lmtt <- log(3.14)
    label("Absorption mean transit time, fed (h)") # Table 2 'MTTfed (h)' = 3.14 (RSE 16.0%); THETA(3)
    lfdepot <- fixed(log(1))
    label("Relative bioavailability, fed (unitless)") # Table 2 'Ffed' = 1 Fixed; THETA(5) 1 FIX

    # Fasted-state effects, multiplicative on the fed value: THETA**FASTED.
    cov_fasted_mtt <- 0.72
    label("Fasted-to-fed ratio of the mean transit time (unitless)") # Table 2 'MTTfasted (fraction of fed state)' = 0.72 (RSE 20.5%); THETA(4)
    cov_fasted_fdepot <- 0.65
    label("Fasted-to-fed ratio of relative bioavailability (unitless)") # Table 2 'Ffasted (fraction of fed state)' = 0.65 (RSE 12.4%); THETA(6)

    # Allometric exponents fixed a priori (Methods 'Model development').
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)") # Methods: 'fixed exponents of 0.75 and 1 for CL/F and VD/F'; Data S1 (WT/70)**0.75
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V/F (unitless)") # Methods: 'fixed exponents of 0.75 and 1 for CL/F and VD/F'; Data S1 (WT/70)**1

    # IIV on CL/F and V/F fixed to the EMA alectinib model; the Data S1
    # $OMEGA BLOCK(2) variances are fixed values, so they are final.
    # Table 2 prints them as sqrt(exp(omega^2) - 1): 41.9% and 41.8%.
    etalcl + etalvc ~ fixed(0.162, 0.07865012, 0.161) # Data S1 $OMEGA BLOCK(2) 0.162, 0.07865012, 0.161; Table 2 'IIVCL/F' 41.9%, 'IIVVD/F' 41.8%, 'IIVCL/F-VD/F' 49.0%

    # Estimated IIV, Table 2 %CV converted with omega^2 = log(CV^2 + 1),
    # the same conversion that reproduces the fixed CL/F and V/F rows.
    etalmtt ~ 0.018061 # Table 2 'IIVMTT (%)' = 13.5; log(0.135^2 + 1) = 0.018061
    etalfdepot ~ 0.43384 # Table 2 'IIVF (%)' = 73.7; log(0.737^2 + 1) = 0.43384

    # Between-occasion variability, one eta per occasion with a shared
    # variance ($OMEGA BLOCK(1) SAME); the second of each pair is fixed to
    # the first.
    etaiov_mtt_1 ~ 0.17623 # Table 2 'IOVMTT (%)' = 43.9; log(0.439^2 + 1) = 0.17623
    etaiov_mtt_2 ~ fixed(0.17623) # Data S1 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_1 ~ 0.051112 # Table 2 'IOVF (%)' = 22.9; log(0.229^2 + 1) = 0.051112
    etaiov_fdepot_2 ~ fixed(0.051112) # Data S1 $OMEGA BLOCK(1) SAME

    # Residual error. The fixed additive SDs for 1-5 pg/mL (0.25) and
    # below 1 pg/mL (0.5) are selected on the OBSERVED value and are not
    # encoded; above 5 pg/mL the additive SD is 0 (Data S1 $SIGMA 0 FIX).
    propSd <- 0.253
    label("Proportional residual error (fraction)") # Table 2 'Proportional residual error (%)' = 25.3 (RSE 20.4%)
  })

  model({
    # Occasion indicators; OCC outside 1:2 zeroes both.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2

    fasted <- 1 - FED

    # Individual parameters (Data S1 $PK).
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    mtt <- exp(lmtt + etalmtt + iov_mtt) * cov_fasted_mtt^fasted
    fdepot <- exp(lfdepot + etalfdepot + iov_fdepot) * cov_fasted_fdepot^fasted

    # ADVAN5: depot -> transit1 -> transit2 -> central, K12 = K23 = K34 =
    # KTR = 3 / MTT; K40 = CL / V.
    ktr <- 3 / mtt
    kel <- cl / vc

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(central) <- ktr * transit2 - kel * central

    f(depot) <- fdepot
    # The source's absorption lag (Table 2 'Lag time (hours)' = 1.51,
    # THETA(7)) applies only to two named study subjects in the fed state
    # (Data S1 'IF(ID.EQ.2.AND.FASTED.EQ.0) ALAG1 = THETA(7)', likewise
    # ID 4), so it is not part of the population model.

    # Dose in ug and V/F in L give ug/L; x1000 gives pg/mL (Data S1
    # S4 = V / 1000).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
