Hopkins_2015_leflunomide_pbpk <- function() {
  description <- "PBPK (semi-physiological, 15 compartments). Leflunomide and its active metabolite teriflunomide in adults with rheumatoid arthritis (population fit) pooled with literature mean teriflunomide data in healthy volunteers and multiple-sclerosis patients. Parallel leflunomide and teriflunomide trees of gut, portal blood, lung (arterial mixing), liver and body compartments: leflunomide is converted to teriflunomide by hepatic metabolism (fraction fm of the fixed hepatic metabolic clearance) and by blood-borne degradation; teriflunomide in the liver is split into protein-bound and unbound pools by a fast association-dissociation equilibrium with the plasma fraction unbound, is cleared from the unbound pool by intrinsic clearance and by biliary secretion, and undergoes enterohepatic recycling (95% of bile reabsorbed into portal blood, abolished by cholestyramine). Outputs total and unbound plasma teriflunomide. Allometric scaling on fat-free mass (exponent 0.75 for flows and clearances, 1 for volumes, reference 70 kg) and a power effect of ALT on teriflunomide intrinsic clearance (final covariate model)."
  reference <- paste(
    "Hopkins AM, Wiese MD, Proudman SM, O'Doherty CE, Foster DJR, Upton RN.",
    "Semiphysiologically Based Pharmacokinetic Model of Leflunomide Disposition",
    "in Rheumatoid Arthritis Patients.",
    "CPT Pharmacometrics Syst Pharmacol. 2015;4(6):362-371.",
    "doi:10.1002/psp4.46.",
    sep = " "
  )
  vignette <- "Hopkins_2015_leflunomide_pbpk"
  # Time in days (every rate in Table 1 and the control stream is per day),
  # doses in mg, volumes in L, so amount / volume is mg/L -- the unit the
  # paper reports total and free teriflunomide concentrations in.
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "depot_teriflunomide")

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric size descriptor for every flow, clearance and volume, reference 70 kg (control stream MFFM = 70): flows and clearances (cardiac output, hepatic blood flow, leflunomide hepatic metabolic clearance, teriflunomide intrinsic and biliary clearances, bile flow) scale with (FFM/70)^0.75 and volumes (lung, liver, portal blood, bile, leflunomide and teriflunomide body volumes) with (FFM/70)^1. Computed from total body weight, height and sex (Janmahasatian et al. 2005, the paper's reference 33). Cohort median 44.55 kg (range 28.7-91.4; Supplementary Table 2). Time-varying in the source dataset (example dataset psp40004-0362-sd1.csv carries FFM per record).",
      source_name = "FFM"
    ),
    ALT = list(
      description = "Serum alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on teriflunomide intrinsic clearance referenced to the cohort median 26 U/L (Eq. 6: CLINT = 176 * (FFM/70)^0.75 * (ALT/26)^-0.669). Cohort range 8-159 U/L (Supplementary Table 2). Missing values imputed by LOCF / NOCB, or the median when a patient had no value (Methods, Covariate model).",
      source_name = "ALT"
    ),
    CONMED_COLESTYRAMINE = list(
      description = "Cholestyramine (colestyramine) washout in progress: 1 = bile-acid-binding resin given, 0 = not given",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no cholestyramine; 95% of bile flow reabsorbed into portal blood)",
      notes = "Source column WASHOUT. When 1, the bile reabsorption flow is set to 0 and the whole bile flow is excreted (Table 1 footnote: 'When cholestyramine is administered, assume all bile contents to be eliminated; i.e., QREABS = 0, QE = BILEFLOW'; control stream IF (WASHOUT.EQ.1) KREABS = BILEFLOW*0, KE = BILEFLOW). Time-varying: set to 1 from the start of the washout onwards. Only three literature teriflunomide studies (Supplementary Table 1 studies 1, 2 and 4) had a washout; no RA patient did.",
      source_name = "WASHOUT"
    )
  )

  paper_specific_parameters <- c(
    "cprot",
    "f_hepatic_artery_hepatic_flow",
    "f_portal_vein_hepatic_flow"
  )

  compartmentData <- list(
    depot = list(analyte = "leflunomide", units = "mg", specimen = "administration site", verified = TRUE),
    portal = list(analyte = "leflunomide", units = "mg", specimen = "whole blood", verified = TRUE),
    lung = list(analyte = "leflunomide", units = "mg", specimen = "whole blood", verified = TRUE),
    liver = list(analyte = "leflunomide", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "leflunomide", units = "mg", specimen = "plasma", verified = TRUE),
    a_metabolized = list(
      analyte = "leflunomide metabolites other than teriflunomide",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    depot_teriflunomide = list(
      analyte = "teriflunomide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    portal_teriflunomide = list(analyte = "teriflunomide", units = "mg", specimen = "whole blood", verified = TRUE),
    lung_teriflunomide = list(analyte = "teriflunomide", units = "mg", specimen = "whole blood", verified = TRUE),
    liver_teriflunomide_bound = list(
      analyte = "teriflunomide (protein-bound)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_teriflunomide = list(analyte = "teriflunomide (unbound)", units = "mg", specimen = "tissue", verified = TRUE),
    central_teriflunomide = list(analyte = "teriflunomide", units = "mg", specimen = "plasma", verified = TRUE),
    bile_transit_teriflunomide = list(analyte = "teriflunomide", units = "mg", specimen = "bile", verified = TRUE),
    a_metabolized_teriflunomide = list(
      analyte = "teriflunomide metabolites",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_feces_teriflunomide = list(analyte = "teriflunomide", units = "mg", specimen = "faeces", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 69,
    n_studies = 21,
    age_range = "19.2-86.2 years (RA cohort)",
    age_median = "54.2 years (RA cohort)",
    weight_range = "40.4-151.7 kg (RA cohort)",
    weight_median = "72.3 kg (RA cohort)",
    sex_female_pct = 75,
    disease_state = "Rheumatoid arthritis (individual data); healthy volunteers and multiple-sclerosis patients (literature mean data)",
    dose_range = "Leflunomide 10-20 mg orally daily or on alternate days (RA cohort); literature studies: oral teriflunomide 7-100 mg single or daily, IV teriflunomide 10 mg, oral leflunomide 20 mg single dose",
    regions = "Australia (Royal Adelaide Hospital RA inception cohort, 2000-2013); literature studies from FDA and TGA regulatory reviews",
    notes = "Individual data: 69 RA patients on leflunomide added to triple DMARD therapy, 156 samples with paired total and free teriflunomide (Supplementary Table 2: 17 male / 69; FFM median 44.55 kg, range 28.7-91.4; ALT median 26 U/L, range 8-159; CrCl median 84.0 mL/min; 83% on methotrexate, 77% on sulfasalazine at baseline). Literature data: 272 mean total teriflunomide concentrations from 20 studies of 6-364 subjects each (Supplementary Table 1): 1 IV and 8 oral teriflunomide studies in healthy volunteers, 8 oral teriflunomide studies in MS patients and 3 oral leflunomide studies in healthy volunteers; 3 studies included a cholestyramine washout."
  )

  ini({
    # ---- Fixed system physiology (per 70 kg FFM; Table 1 'Fixed' rows) ----
    qc <- fixed(8640); label("Cardiac output per 70 kg FFM (L/day)") # Table 1 QCO = 8640; control stream QCO = 8640*((FFM/MFFM)**0.75)
    q_liver <- fixed(2160); label("Hepatic blood flow per 70 kg FFM (L/day)") # Table 1 QH = 2160; control stream QH = 2160*((FFM/MFFM)**0.75)
    f_hepatic_artery_hepatic_flow <- fixed(0.25); label("Hepatic-artery fraction of hepatic blood flow (fraction)") # Table 1 QHA = QH x 0.25; control stream QHA = QH*0.25
    f_portal_vein_hepatic_flow <- fixed(0.75); label("Portal-vein fraction of hepatic blood flow (fraction)") # Table 1 QHP = QH x 0.75; control stream QHP = QH*0.75
    v_lung <- fixed(1); label("Lung (arterial mixing) volume per 70 kg FFM (L)") # Table 1 VLUNG = 1; control stream VLUNG = 1*(FFM/MFFM)
    v_liver <- fixed(1.5); label("Liver volume per 70 kg FFM (L)") # Table 1 VLIV = 1.5; control stream VLIV = 1.5*(FFM/MFFM)
    v_portal <- fixed(0.5); label("Portal blood volume per 70 kg FFM (L)") # Table 1 VPORT = 0.5; control stream VPORTAL = 0.5*(FFM/MFFM)
    v_bile <- fixed(0.5); label("Bile volume per 70 kg FFM (L)") # Table 1 VBILE = 0.5; control stream VBILE = 0.5*(FFM/MFFM)
    q_bile <- fixed(0.5); label("Bile flow per 70 kg FFM (L/day)") # Table 1 BILEFLOW = 0.5; control stream BILEFLOW = 0.5*((FFM/MFFM)**0.75)
    freab <- fixed(0.95); label("Fraction of bile flow reabsorbed into portal blood without cholestyramine (fraction)") # Table 1 aQREABS = BILEFLOW x 0.95, aQE = BILEFLOW x 0.05; control stream KREABS = BILEFLOW*0.95
    cprot <- fixed(4500); label("Concentration of unoccupied plasma-protein binding sites (mg/L)") # Table 1 CPROT = 4500; control stream CPROT = 4500

    # ---- Leflunomide (parent; all fixed, Table 1) ----
    lka <- fixed(log(24)); label("Leflunomide absorption rate constant (1/day)") # Table 1 KALEF = 24; control stream KAL = 24
    lvc <- fixed(log(7.5)); label("Leflunomide body-compartment volume per 70 kg FFM (L)") # Table 1 VBODYLEF = 7.5; control stream VBL = 7.5*(FFM/MFFM)
    lcl <- fixed(log(566.4)); label("Leflunomide hepatic metabolic clearance (CLM) per 70 kg FFM (L/day)") # Table 1 CLM = 566.4; control stream CLM = 566.4*((FFM/MFFM)**0.75)
    kdeg <- fixed(23.21); label("Leflunomide blood-borne degradation rate constant to teriflunomide (1/day)") # control stream RBBM = 23.21 (Table 1 RATEBBM prints 23.31; code value used)
    fm <- 0.65; label("Fraction of leflunomide hepatic metabolic clearance forming teriflunomide (MFCLL) (fraction)") # Table 1 MFCLL (theta1) covariate model = 0.65 (SE 20%)

    # ---- Teriflunomide (metabolite) ----
    lka_teriflunomide <- fixed(log(39.6)); label("Teriflunomide absorption rate constant (1/day)") # Table 1 KA = 39.6; control stream KA = 39.6
    koff <- fixed(69120); label("Teriflunomide protein dissociation rate constant in liver (1/day)") # Table 1 KOFF = 69120 (= 2880 1/h, text); control stream KOFF = 69120
    logitfu_teriflunomide <- -6.15; label("Logit of teriflunomide fraction unbound (LGTFU) (unitless)") # Table 1 LGTFU (theta2) covariate model = -6.15 (SE 1.4%)
    lclint_teriflunomide <- log(176); label("Teriflunomide intrinsic clearance from unbound liver (CLINT) per 70 kg FFM at ALT 26 U/L (L/day)") # Table 1 CLINT (theta3) covariate model = 176 (SE 20.5%); Eq. 6
    lcl_bile_teriflunomide <- log(1870); label("Teriflunomide clearance from unbound liver into bile (QBILE) per 70 kg FFM (L/day)") # Table 1 QBILE (theta4) covariate model = 1870 (SE 35.5%)
    lvc_teriflunomide <- log(7.95); label("Teriflunomide body-compartment volume (VBODY) per 70 kg FFM (L)") # Table 1 VBODY (theta5) covariate model = 7.95 (SE 11.4%)
    cov_alt_clint_teriflunomide <- -0.669; label("Power exponent of ALT/26 on teriflunomide intrinsic clearance (unitless)") # Table 1 COVALT (theta6) = -0.669 (SE 27.7%); Eq. 6

    # ---- Between-subject variability (Table 1 covariate model) ----
    # The table reports sqrt(OMEGA): an SD on the logit scale for FU and a
    # '%CV' for CLINT and VBODY, taken here as 100 * sqrt(OMEGA) like the
    # residual '%CV' rows; the variance is the square.
    etalogitfu_teriflunomide ~ 0.042436 # Table 1 'FU eta (omega1; SD)' = 0.206, variance 0.206^2
    etalclint_teriflunomide ~ 1.179396 # Table 1 'CLINT (eta2) (omega2; %CV)' = 108.6, variance 1.086^2
    etalvc_teriflunomide ~ 0.323761 # Table 1 'VBODY (eta3) (omega3; %CV)' = 56.9, variance 0.569^2

    # ---- Residual error (Table 1 covariate model; proportional, %CV = 100 * sqrt(SIGMA)) ----
    propSd_teriflunomide <- 0.297; label("Proportional residual error, total teriflunomide (fraction)") # Table 1 'Total teriflunomide proportional error (sigma1; %CV)' = 29.7
    propSd_Cc_teriflunomide_unbound <- 0.392; label("Proportional residual error, free teriflunomide (fraction)") # Table 1 'Free teriflunomide proportional error (sigma2; %CV)' = 39.2
  })

  model({
    # Allometric size factors on fat-free mass, reference 70 kg
    # (control stream: flows / clearances ^0.75, volumes ^1)
    fsize_flow <- (FFM / 70)^0.75
    fsize_vol <- FFM / 70

    # System physiology
    qco <- qc * fsize_flow
    qh <- q_liver * fsize_flow
    qha <- f_hepatic_artery_hepatic_flow * qh
    qhp <- f_portal_vein_hepatic_flow * qh
    qbody <- qco - qh
    vlung <- v_lung * fsize_vol
    vliv <- v_liver * fsize_vol
    vport <- v_portal * fsize_vol
    vbile <- v_bile * fsize_vol
    bileflow <- q_bile * fsize_flow
    # Cholestyramine stops reabsorption and excretes the whole bile flow
    qreabs <- bileflow * freab * (1 - CONMED_COLESTYRAMINE)
    qexcr <- bileflow - qreabs

    # Leflunomide
    ka <- exp(lka)
    vc <- exp(lvc) * fsize_vol
    cl <- exp(lcl) * fsize_flow
    cl_teriflunomide_form <- cl * fm
    cl_other <- cl * (1 - fm)

    # Teriflunomide
    ka_teriflunomide <- exp(lka_teriflunomide)
    logitfu_ind <- logitfu_teriflunomide + etalogitfu_teriflunomide
    fu <- expit(logitfu_ind)
    clint <- exp(lclint_teriflunomide + etalclint_teriflunomide) * fsize_flow * (ALT / 26)^cov_alt_clint_teriflunomide
    cl_bile <- exp(lcl_bile_teriflunomide) * fsize_flow
    vc_teriflunomide <- exp(lvc_teriflunomide + etalvc_teriflunomide) * fsize_vol
    # Liver binding equilibrium (Eqs. 1-2): kon * CPROT is the pseudo-first-order
    # association rate, so bound/unbound = (1 - fu)/fu at equilibrium
    kon <- koff * (1 / fu - 1) / cprot

    # ---- Leflunomide tree (control stream compartments 1-6) ----
    d/dt(depot) <- -ka * depot
    d/dt(portal) <- ka * depot + qhp / vlung * lung - qhp / vport * portal
    d/dt(lung) <- qh / vliv * liver + qbody / vc * central -
      qco / vlung * lung - kdeg * lung
    d/dt(liver) <- qhp / vport * portal + qha / vlung * lung -
      (qh + cl_other + cl_teriflunomide_form) / vliv * liver
    d/dt(central) <- qbody / vlung * lung - qbody / vc * central - kdeg * central
    d/dt(a_metabolized) <- cl_other / vliv * liver

    # ---- Teriflunomide tree (control stream compartments 7-15) ----
    # Hepatic formation (CLL) and blood-borne degradation of leflunomide in
    # the lung and body compartments all deliver teriflunomide to the lung.
    d/dt(depot_teriflunomide) <- -ka_teriflunomide * depot_teriflunomide
    d/dt(portal_teriflunomide) <- ka_teriflunomide * depot_teriflunomide +
      qhp / vlung * lung_teriflunomide +
      qreabs / vbile * bile_transit_teriflunomide -
      qhp / vport * portal_teriflunomide
    d/dt(lung_teriflunomide) <- kdeg * lung + kdeg * central +
      cl_teriflunomide_form / vliv * liver +
      qh / vliv * (liver_teriflunomide_bound + liver_teriflunomide) +
      qbody / vc_teriflunomide * central_teriflunomide -
      qco / vlung * lung_teriflunomide
    d/dt(liver_teriflunomide_bound) <- (1 - fu) * (qhp / vport * portal_teriflunomide + qha / vlung * lung_teriflunomide) +
      kon * cprot * liver_teriflunomide -
      koff * liver_teriflunomide_bound -
      qh / vliv * liver_teriflunomide_bound
    d/dt(liver_teriflunomide) <- fu * (qhp / vport * portal_teriflunomide + qha / vlung * lung_teriflunomide) +
      koff * liver_teriflunomide_bound -
      kon * cprot * liver_teriflunomide -
      (qh + cl_bile + clint) / vliv * liver_teriflunomide
    d/dt(central_teriflunomide) <- qbody / vlung * lung_teriflunomide - qbody / vc_teriflunomide * central_teriflunomide
    d/dt(bile_transit_teriflunomide) <- cl_bile / vliv * liver_teriflunomide - (qreabs + qexcr) / vbile * bile_transit_teriflunomide
    d/dt(a_metabolized_teriflunomide) <- clint / vliv * liver_teriflunomide
    d/dt(a_feces_teriflunomide) <- qexcr / vbile * bile_transit_teriflunomide

    # Total and unbound plasma teriflunomide (control stream $ERROR CVEN2, CVENU2)
    Cc_teriflunomide <- central_teriflunomide / vc_teriflunomide
    Cc_teriflunomide_unbound <- fu * Cc_teriflunomide

    Cc_teriflunomide ~ prop(propSd_teriflunomide)
    Cc_teriflunomide_unbound ~ prop(propSd_Cc_teriflunomide_unbound)
  })
}
