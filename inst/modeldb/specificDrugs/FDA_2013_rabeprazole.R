FDA_2013_rabeprazole <- function() {
  description <- paste(
    "Two-compartment population PK model for rabeprazole in neonates, infants,",
    "children, adolescents and adults (6 days to 55.7 years, 1.15-100 kg),",
    "fitted by the sponsor (Eisai) and summarised in the FDA Pharmacometric",
    "Review of the pediatric NDA 204736 (AcipHex Sprinkle). Oral doses enter a",
    "depot by a zero-order input of duration D1 after an absorption lag time,",
    "then move to central by first-order absorption; IV doses enter central.",
    "CL and Vc carry a power effect of body weight (reference 70 kg) times a",
    "sigmoid age-maturation function in years. Bioavailability and lag time",
    "differ by formulation (tablet, Phase 1/Phase 3 granules, to-be-marketed",
    "granules); nasogastric dosing prolongs the lag, the tablet shortens D1",
    "and speeds KA, and the fed or unknown state slows KA. Log-normal",
    "between-subject variability on CL, Vc, Q, Vp, F, lag, D1 and KA,",
    "between-occasion variability on F, lag, D1 and KA, and a proportional",
    "residual error that differs between oral and IV records."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. NDA 204736 ORIG-1",
    "(AcipHex Sprinkle, rabeprazole sodium delayed-release capsules; Eisai",
    "Inc.), pediatric supplement to NDA 020973 (AcipHex, originally approved",
    "1999-08-19). Clinical Pharmacology Review with Appendix 4.1 Pharmacometric",
    "Review (reviewers Insook Kim, Jingyu Yu, Jeffrey Kraft; team leaders",
    "Sue-Chih Lee, Nitin Mehrotra, Michael Pacanowski; signed 2013-03-06),",
    "Section 3.2, Figure 4, CL/Vc equations and Table 4 (Pharmacometric Review",
    "pp. 5 and 8 of 13; PDF pp. 34 and 37); Table 2 and Table 16 (PK metrics",
    "by age). Sponsor report: 'Rabeprazole: A Population PK Model in Neonates,",
    "Infants and Adults'. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/20973_clinpharm_review.pdf"
  )
  vignette <- "FDA_2013_rabeprazole"
  paper_specific_parameters <- c("ltm50_cl")
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (WT/70)^e on CL and Vc (Pharmacometric Review p. 8 equations; reference weight 70 kg as printed). Observed range 1.15-100 kg.",
      source_name = "Weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sigmoid maturation AGE^hill / (TM50^hill + AGE^hill) on CL and Vc",
        "(Pharmacometric Review p. 8 equations; 'AGE50 = age in years at which",
        "parameter has reached 50% of adult value'). Must be > 0: at AGE = 0",
        "CL and Vc are 0. Observed range 0.02-55.7 years. The review does not",
        "say whether neonatal age is postnatal or corrected; the maintainers",
        "use postnatal age."
      ),
      source_name = "Age"
    ),
    FORM_TABLET = list(
      description = "Tablet formulation indicator (1 = rabeprazole tablet, 0 = granule formulation or IV)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 1 / Phase 3 granules)",
      notes = paste(
        "Selects the tablet lag time (2.00 h) and the tablet-and-to-be-marketed",
        "bioavailability (56.0%), and multiplies D1 by 0.576 and KA by 1.38",
        "(Table 4). The reference formulation is the Phase 1 / Phase 3 granule",
        "formulation, not an oral liquid. FORM_TABLET and FORM_RABEPRAZOLE_TBM",
        "are mutually exclusive; both 0 = Phase 1 or Phase 3 granules."
      ),
      source_name = "tablet formulation"
    ),
    FORM_RABEPRAZOLE_TBM = list(
      description = "To-be-marketed rabeprazole granule formulation indicator (1 = to-be-marketed granules)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 1 / Phase 3 granules)",
      notes = "Selects the to-be-marketed granule lag time (0.633 h) and the tablet-and-to-be-marketed bioavailability (56.0%) (Table 4).",
      source_name = "to-be-marketed granules"
    ),
    ROUTE_NGT = list(
      description = "Nasogastric-tube administration indicator (1 = dose given by nasogastric tube)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (swallowed oral dose)",
      notes = "Multiplies the absorption lag time by 1.31 (Table 4 'Effect of nasogastric administration'). Neonates in RABGRD1005 were dosed by nasogastric or orogastric tube.",
      source_name = "nasogastric administration"
    ),
    FED = list(
      description = "Fed or unknown prandial state at dosing (1 = not fasted or unknown, 0 = fasted)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = "Multiplies KA by 0.344 (Table 4 'Effect of FED status (not fasted or unknown status)', fixed). Set FED = 1 for an unknown meal state, as the sponsor did.",
      source_name = "FED status"
    ),
    ROUTE_ORAL = list(
      description = "Oral dose record indicator (1 = oral formulation, 0 = intravenous)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intravenous)",
      notes = "Selects the residual error: 32.4% CV for oral formulations and 17.9% CV for the IV formulation (Table 4). IV doses go into central and never read the absorption parameters.",
      source_name = "oral vs IV formulation"
    ),
    OCC = list(
      description = "Occasion index for between-occasion variability on F, lag time, D1 and KA",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Table 4 reports BOV on BIO (109%), ALAG (37.9%), D1 (52.3%) and KA",
        "(36.5%). The review does not define an occasion; the vignette starts",
        "a new occasion at each dose. rxode2 draws the occasion effects per",
        "subject and occasion only when at least one subject has two or more",
        "OCC levels; give every record an integer value."
      ),
      source_name = "occasion"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "rabeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rabeprazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rabeprazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 597L,
    age_range = "6 days (0.02 years) to 55.7 years",
    weight_range = "1.15-100 kg",
    sex_female_pct = 45.7,
    race_ethnicity = c(White = 79.1, Black = 11.9),
    age_groups = c(
      "neonates and preterm infants with corrected age < 44 weeks" = 69L,
      "infants 1-11 months" = 261L,
      "children 1-11 years" = 119L,
      adolescents = 26L,
      adults = 122L
    ),
    disease_state = "Pediatric patients with GERD (neonates, infants, children, adolescents) and healthy adults",
    dose_range = "1-3 mg (neonates), 0.14-1.0 mg/kg or 5-20 mg (infants and children), 10-20 mg (adolescents and adults); oral granules or tablets, plus IV",
    studies = "RABGRD1005, RABGRD1003, RABGRD3004, RABGRD1002, RABGRD3003, E3810-A001-119, E3810-A001-015, RABGRD1004, RABGRD1006, RABGRD1007 and others pooled by the sponsor (the review does not list the popPK data set study by study)",
    regions = "Not reported in the review",
    notes = "Pharmacometric Review Section 3.2 (p. 7) and Table 2 (p. 4) / Table 16 (counts by age group, which sum to 597). Fitted by the sponsor; the FDA reviewer accepted it without re-estimation."
  )

  ini({
    # Disposition (Table 4; reference subject 70 kg, mature)
    lcl <- log(15.5); label("Clearance CL at 70 kg, fully mature (L/h)") # Table 4 theta10 'Clearance (CL, L/h)' 15.5 (%SE 2.0)
    lvc <- log(15.3); label("Central volume Vc at 70 kg, fully mature (L)") # Table 4 theta7 'Central volume of distribution (Vc, L)' 15.3 (%SE 2.8)
    lq <- log(3.09); label("Intercompartmental clearance Q (L/h)") # Table 4 theta8 'Intercompartmental clearance (CLp, L/h)' 3.09 (%SE 5.1)
    lvp <- log(28.9); label("Peripheral volume Vp (L)") # Table 4 theta9 'Volume of distribution for the peripheral compartment (Vp, L)' 28.9 (%SE 16.5)

    # Body weight and age on CL and Vc (Pharmacometric Review p. 8 equations)
    cov_wt_cl <- 0.353; label("Power exponent of WT/70 on CL (unitless)") # Table 4 theta15 'Effect of weight' on CL 0.353 (%SE 10.6)
    ltm50_cl <- fixed(log(0.283)); label("Age at 50% of adult CL, TM50 (year)") # Table 4 theta12 'AGE50 (yrs)' on CL 0.283 FIX
    lhill_cl <- log(1.62); label("Hill coefficient of the CL age-maturation function (unitless)") # Table 4 theta11 'gamma AGE' on CL 1.62 (%SE 20.1)
    cov_wt_vc <- 0.370; label("Power exponent of WT/70 on Vc (unitless)") # Table 4 theta16 'Effect of weight' on Vc 0.370 (%SE 14.5)
    lage50_vc <- log(0.310); label("Age at 50% of adult Vc, TM50 (year)") # Table 4 theta14 'AGE50 (yrs)' on Vc 0.310 (%SE 29.6)
    lhill_vc <- log(1.01); label("Hill coefficient of the Vc age-maturation function (unitless)") # Table 4 theta13 'gamma AGE' on Vc 1.01 (%SE 21.0)

    # Bioavailability by formulation (absolute; IV data in the fit)
    lfdepot <- log(0.422); label("Bioavailability of the Phase 1 and Phase 3 granules (fraction)") # Table 4 theta1 'Bioavailability for the Ph1 and Ph3 granules (BIO, %)' 42.2 (%SE 5.2)
    lfdepot_tablet_tbm <- log(0.560); label("Bioavailability of the tablet and the to-be-marketed granules (fraction)") # Table 4 theta19 'Bioavailability for the tablet and to-be-marketed granules (BIO, %)' 56.0 (%SE 3.0)

    # The Table 4 categorical effects (nasogastric, tablet, FED) are applied
    # as multipliers theta^cov. The review's general categorical equation
    # (1 + theta)^cov would make the fixed FED effect raise KA by 34%; the
    # review's own food-effect study (fed Cmax 45-55% of fasted, Tmax 2.5 ->
    # 4.5 h) and the earlier model's food effect (-46.1%, Table 3) both show
    # food slows absorption, which only the multiplier reading reproduces.

    # Absorption lag time by formulation
    ltlag <- log(0.467); label("Absorption lag time, Phase 1 and Phase 3 granules (h)") # Table 4 theta3 'ALAG2' 0.467 (%SE 7.6)
    ltlag_tablet <- log(2.00); label("Absorption lag time, tablet (h)") # Table 4 theta2 'ALAG' tablet 2.00 (%SE 0.1)
    ltlag_tbm <- log(0.633); label("Absorption lag time, to-be-marketed granules (h)") # Table 4 theta4 'ALAG3' 0.633 (%SE 2.4)
    cov_route_ngt_tlag <- 1.31; label("Multiplier on the lag time for nasogastric administration (unitless)") # Table 4 theta18 'Effect of nasogastric administration' 1.31 (%SE 6.3)

    # Zero-order input into the depot, then first-order absorption
    ld1 <- log(1.36); label("Duration of zero-order input into the depot D1 (h)") # Table 4 theta5 'Duration of input into the depot compartment (D1, h-1)' 1.36 (%SE 4.4); unit printed h-1, a duration in h
    cov_form_tablet_d1 <- 0.576; label("Multiplier on D1 for the tablet (unitless)") # Table 4 theta21 'Effect of tablet formulation' on D1 0.576 (%SE 9.0)
    lka <- log(1.72); label("Absorption rate constant KA, fasted, granules (1/h)") # Table 4 theta6 'Absorption rate constant (KA, h-1)' 1.72 (%SE 6.9)
    cov_fed_ka <- fixed(0.344); label("Multiplier on KA for the fed or unknown prandial state (unitless)") # Table 4 theta17 'Effect of FED status (not fasted or unknown status)' 0.344 FIX
    cov_form_tablet_ka <- 1.38; label("Multiplier on KA for the tablet (unitless)") # Table 4 theta20 'Effect of tablet formulation' on KA 1.38 (%SE 9.6)

    # Between-subject variability (Table 4 'BSV' column, % CV)
    etalcl ~ log(1 + 0.412^2) # Table 4 BSV CL 41.2%
    etalvc ~ log(1 + 0.142^2) # Table 4 BSV Vc 14.2%
    etalq ~ log(1 + 0.392^2) # Table 4 BSV CLp 39.2%
    etalvp ~ log(1 + 1.03^2) # Table 4 BSV Vp 103%
    etalfdepot ~ log(1 + 0.459^2) # Table 4 BSV BIO 45.9%
    etaltlag ~ log(1 + 0.488^2) # Table 4 BSV ALAG 48.8%
    etald1 ~ log(1 + 0.425^2) # Table 4 BSV D1 42.5%
    etalka ~ log(1 + 0.391^2) # Table 4 BSV KA 39.1%

    # Between-occasion variability (Table 4 'BOV' column, % CV). Written as
    # literals: rxode2 drops log() from an OCC-nested variance expression.
    etaiov_lfdepot ~ 0.783034 | OCC # = log(1 + 1.09^2); Table 4 BOV BIO 109%
    etaiov_ltlag ~ 0.134217 | OCC # = log(1 + 0.379^2); Table 4 BOV ALAG 37.9%
    etaiov_ld1 ~ 0.241792 | OCC # = log(1 + 0.523^2); Table 4 BOV D1 52.3%
    etaiov_lka ~ 0.125068 | OCC # = log(1 + 0.365^2); Table 4 BOV KA 36.5%

    # Residual error (Table 4, % CV)
    propSd_Cc_oral <- 0.324; label("Proportional residual error, oral formulations (fraction)") # Table 4 sigma1 'Residual unexplained variability for oral formulations (%CV)' 32.4 (%SE 3.6)
    propSd_Cc_iv <- 0.179; label("Proportional residual error, IV formulation (fraction)") # Table 4 sigma2 'Residual unexplained variability the IV formulation (%CV)' 17.9 (%SE 8.7)
  })
  model({
    # Sigmoid age maturation (AGE in years), equal to 1 in adults
    hill_cl <- exp(lhill_cl)
    tm50_cl <- exp(ltm50_cl)
    fmat_cl <- AGE^hill_cl / (tm50_cl^hill_cl + AGE^hill_cl)
    hill_vc <- exp(lhill_vc)
    age50_vc <- exp(lage50_vc)
    fmat_vc <- AGE^hill_vc / (age50_vc^hill_vc + AGE^hill_vc)

    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * fmat_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * fmat_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    # Formulation: FORM_TABLET and FORM_RABEPRAZOLE_TBM are mutually
    # exclusive; both 0 selects the Phase 1 / Phase 3 granules.
    form_gran <- 1 - FORM_TABLET - FORM_RABEPRAZOLE_TBM
    lf_form <- lfdepot * form_gran + lfdepot_tablet_tbm * (FORM_TABLET + FORM_RABEPRAZOLE_TBM)
    fdepot <- exp(lf_form + etalfdepot + etaiov_lfdepot)

    ltlag_form <- ltlag * form_gran + ltlag_tablet * FORM_TABLET + ltlag_tbm * FORM_RABEPRAZOLE_TBM
    tlag <- exp(ltlag_form + etaltlag + etaiov_ltlag) * cov_route_ngt_tlag^ROUTE_NGT

    d1 <- exp(ld1 + etald1 + etaiov_ld1) * cov_form_tablet_d1^FORM_TABLET
    ka <- exp(lka + etalka + etaiov_lka) * cov_fed_ka^FED * cov_form_tablet_ka^FORM_TABLET

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag
    dur(depot) <- d1
    f(depot) <- fdepot

    # mg / L -> ng/mL
    Cc <- 1000 * central / vc

    propSd <- propSd_Cc_iv + (propSd_Cc_oral - propSd_Cc_iv) * ROUTE_ORAL
    Cc ~ prop(propSd)
  })
}
