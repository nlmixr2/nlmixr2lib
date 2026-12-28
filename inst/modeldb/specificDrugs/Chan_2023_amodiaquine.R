# Joint parent-metabolite population PK model for oral amodiaquine and its
# active metabolite desethylamodiaquine in Kenyan adults with uncomplicated
# falciparum malaria treated with artesunate-amodiaquine (Chan 2023, Br J
# Clin Pharmacol 89(3):1176; doi:10.1111/bcp.15569). Structure: Methods,
# 'Pharmacokinetic analysis' and Supporting Information Figure I; final
# estimates: Supporting Information Table I ('Population Estimates' column).

Chan_2023_amodiaquine <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for oral amodiaquine and",
    "its active metabolite desethylamodiaquine in 53 Kenyan adults with",
    "uncomplicated Plasmodium falciparum malaria receiving a 3-day course of",
    "artesunate-amodiaquine (Chan 2023). Lagged first-order absorption into",
    "a two-compartment amodiaquine disposition model with complete (molar)",
    "conversion to a three-compartment desethylamodiaquine disposition model.",
    "Fixed allometric scaling on all apparent clearances (exponent 0.75) and",
    "volumes (exponent 1) at a reference weight of 48 kg. Relative",
    "bioavailability is fixed to 1 with inter-individual variability.",
    "Predictions are venous plasma concentrations in nmol/L. Sister files",
    "modellib('Chan_2023_amodiaquine_<endpoint>') embed this model to drive",
    "the paper's linear concentration-effect models of pulse rate, blood",
    "pressure and ECG intervals.",
    sep = " "
  )
  reference <- paste(
    "Chan XHS, Chotsiri P, Capel RA, Pike J, Hanboonkunupakarn B, Lee SJ,",
    "Hanafiah M, Win YN, Cremer MA, Kiechel J-R, Ogutu B, Taylor WRJ,",
    "Burton R-AB, Tarning J, White NJ (2023). Cardiovascular",
    "concentration-effect relationships of amodiaquine and its metabolite",
    "desethylamodiaquine: Clinical and preclinical studies. British Journal",
    "of Clinical Pharmacology 89(3):1176. doi:10.1111/bcp.15569.",
    "PK parameters from Supporting Information Table I.",
    sep = " "
  )
  vignette <- "Chan_2023_amodiaquine"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/L")

  # Doses are amodiaquine base in mg. The desethylamodiaquine states hold mg
  # of desethylamodiaquine base; the molar conversion is applied on the
  # formation flux in model(). Samples were venous plasma (Methods,
  # 'Pharmacokinetic methods').
  compartmentData <- list(
    depot = list(analyte = "amodiaquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "amodiaquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amodiaquine", units = "mg", specimen = "tissue", verified = TRUE),
    central_deaq = list(analyte = "desethylamodiaquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_deaq = list(analyte = "desethylamodiaquine", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2_deaq = list(analyte = "desethylamodiaquine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fixed allometric function on all clearances (exponent 0.75) and all",
        "volumes (exponent 1), scaled by 48.0 kg, the median body weight of",
        "the prior study population (Supporting Information, 'Pharmacokinetic",
        "Modelling'; Table I footnote). Cohort median 59.0 kg (IQR",
        "53.0-62.0; Table 1)."
      ),
      source_name = "body weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 53L,
    n_studies = 1L,
    n_observations = paste(
      "363 post-dose venous plasma samples; amodiaquine measurable in 115",
      "(31.7%) and desethylamodiaquine in 352 (97.0%); concentrations below",
      "the 1 ng/mL LLOQ were omitted (Results, 'Pharmacokinetic analysis';",
      "Methods)"
    ),
    age_range = "18-60 years; median 24.0 (IQR 19.0-32.0) (Table 1)",
    weight_range = "median 59.0 kg (IQR 53.0-62.0) (Table 1)",
    sex_female_pct = 53.7,
    race_ethnicity = "Kenyan adults (not tabulated)",
    disease_state = paste(
      "Acute uncomplicated Plasmodium falciparum monoinfection",
      "(parasitaemia > 1000/uL, fever or history of fever); pregnant or",
      "lactating women and patients with significant comorbidities were",
      "excluded (Methods, 'Trial design')."
    ),
    dose_range = paste(
      "Oral amodiaquine once daily for 3 days, with artesunate: fixed-dose",
      "ASAQ (2 tablets of 100/270 mg daily; 1620 mg amodiaquine base in",
      "total) or loose artesunate + amodiaquine (4 x 153 mg amodiaquine",
      "daily; 1836 mg in total); fasted, directly observed, vomited doses",
      "re-administered (Methods, 'Drug regimen')."
    ),
    regions = "Chulaimbo Sub-District Hospital, Kisumu, Kenya",
    notes = paste(
      "Secondary analysis of an open-label randomized trial (2007-2008) of",
      "fixed versus non-fixed artesunate-amodiaquine (54 randomized, 53",
      "completed treatment). Sampling: day 0 predose, days 7/14/21/28, plus",
      "random subsets of 0.25-4 h post-dose on days 0 and 2. Fitted in",
      "NONMEM 7.4 (FOCE-I) on log-transformed molar concentrations with the",
      "Tarning 2012 pregnant-women P. vivax model (Antimicrob Agents",
      "Chemother 56:5764) as a $PRIOR."
    )
  )

  ini({
    # Typical values: Supporting Information Table I 'Population Estimates'
    # column, for a typical 48.0 kg adult with uncomplicated malaria.
    lka <- log(0.469)
    label("First-order absorption rate constant ka (1/h)") # Table I Ka = 0.469 1/h

    ltlag <- log(0.226)
    label("Absorption lag time (h)") # Table I 'Absorption lag time' = 0.226 h

    lcl <- log(2790)
    label("Apparent amodiaquine clearance CL/F at WT = 48 kg (L/h)") # Table I CL(AQ) = 2790 L/h

    lvc <- log(5840)
    label("Apparent amodiaquine central volume Vc/F at WT = 48 kg (L)") # Table I VC(AQ) = 5840 L

    lq <- log(2900)
    label("Apparent amodiaquine inter-compartmental clearance Q/F at WT = 48 kg (L/h)") # Table I Q(AQ) = 2900 L/h

    lvp <- log(34200)
    label("Apparent amodiaquine peripheral volume Vp/F at WT = 48 kg (L)") # Table I VP(AQ) = 34200 L

    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability of amodiaquine (unitless)") # Table I lists F with IIV only; typical value fixed to 1 (relative F)

    lcl_deaq <- log(35.2)
    label("Apparent desethylamodiaquine clearance CL/F at WT = 48 kg (L/h)") # Table I CL(DEAQ) = 35.2 L/h

    lvc_deaq <- log(213)
    label("Apparent desethylamodiaquine central volume Vc/F at WT = 48 kg (L)") # Table I VC(DEAQ) = 213 L

    lq_deaq <- log(181)
    label("Apparent desethylamodiaquine inter-compartmental clearance Q1/F at WT = 48 kg (L/h)") # Table I QP1(DEAQ) = 181 L/h

    lvp_deaq <- log(2760)
    label("Apparent desethylamodiaquine first peripheral volume Vp1/F at WT = 48 kg (L)") # Table I VP1(DEAQ) = 2760 L

    lq2_deaq <- log(30)
    label("Apparent desethylamodiaquine inter-compartmental clearance Q2/F at WT = 48 kg (L/h)") # Table I QP2(DEAQ) = 30 L/h

    lvp2_deaq <- log(6530)
    label("Apparent desethylamodiaquine second peripheral volume Vp2/F at WT = 48 kg (L)") # Table I VP2(DEAQ) = 6530 L

    cov_wt_cl <- fixed(0.75)
    label("Allometric WT exponent on all apparent clearances (unitless)") # Supporting Information 'Pharmacokinetic Modelling': power of 0.75

    cov_wt_vc <- fixed(1)
    label("Allometric WT exponent on all apparent volumes (unitless)") # Supporting Information 'Pharmacokinetic Modelling': power of 1

    # IIV variances (omega^2) from Table I 'Inter-Individual Variability'.
    # The printed %CV of the final estimates equals 100 * sqrt(omega^2)
    # (e.g. sqrt(0.0586) = 24.2%), not the footnote's exact log-normal form;
    # the omega^2 values are used as printed. ka, Q1 and Vp1 of
    # desethylamodiaquine carry no IIV in the table.
    etaltlag ~ 0.541 # Table I lag time 0.541 (73.6%)
    etalcl ~ 0.0586 # Table I CL(AQ) 0.0586 (24.2%)
    etalvc ~ 0.772 # Table I VC(AQ) 0.772 (87.9%)
    etalq ~ 2.94 # Table I Q(AQ) 2.94 (171%)
    etalvp ~ 0.0612 # Table I VP(AQ) 0.0612 (27.4% printed; sqrt gives 24.7%)
    etalfdepot ~ 0.0256 # Table I F 0.0256 (16.0%)
    etalcl_deaq ~ 0.0373 # Table I CL(DEAQ) 0.0373 (19.3%)
    etalvc_deaq ~ 0.691 # Table I VC(DEAQ) 0.691 (83.1%)
    etalvp2_deaq ~ 0.0211 # Table I VP2(DEAQ) 0.0211 (14.5%)

    # Additive residual error on natural-log concentrations (Supporting
    # Information 'Pharmacokinetic Modelling'). Table I prints sigma as a
    # variance (footnote 'sigma = residual error variance'); SD = sqrt.
    expSd <- 0.3286
    label("Amodiaquine additive residual SD on the log scale (unitless)") # Table I sigma AQ = 0.108 (variance); sqrt(0.108) = 0.3286

    expSd_deaq <- 0.5050
    label("Desethylamodiaquine additive residual SD on the log scale (unitless)") # Table I sigma DEAQ = 0.255 (variance); sqrt(0.255) = 0.5050
  })

  model({
    # Molecular weights (g/mol) of the free bases, for the 100% in vivo
    # conversion of amodiaquine to desethylamodiaquine on a molar basis and
    # the nmol/L outputs (the same constants as the other amodiaquine models
    # in this library).
    mwAQ <- 355.85
    mwDEAQ <- 327.81
    molarFactor <- mwDEAQ / mwAQ

    ka <- exp(lka)
    tlag <- exp(ltlag + etaltlag)
    cl <- exp(lcl + etalcl) * (WT / 48)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 48)^cov_wt_vc
    q <- exp(lq + etalq) * (WT / 48)^cov_wt_cl
    vp <- exp(lvp + etalvp) * (WT / 48)^cov_wt_vc

    cl_deaq <- exp(lcl_deaq + etalcl_deaq) * (WT / 48)^cov_wt_cl
    vc_deaq <- exp(lvc_deaq + etalvc_deaq) * (WT / 48)^cov_wt_vc
    q_deaq <- exp(lq_deaq) * (WT / 48)^cov_wt_cl
    vp_deaq <- exp(lvp_deaq) * (WT / 48)^cov_wt_vc
    q2_deaq <- exp(lq2_deaq) * (WT / 48)^cov_wt_cl
    vp2_deaq <- exp(lvp2_deaq + etalvp2_deaq) * (WT / 48)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_deaq <- cl_deaq / vc_deaq
    k12_deaq <- q_deaq / vc_deaq
    k21_deaq <- q_deaq / vp_deaq
    k13_deaq <- q2_deaq / vc_deaq
    k31_deaq <- q2_deaq / vp2_deaq

    # Supporting Information Figure I: CL(AQ) is the elimination of
    # amodiaquine from its central compartment to form desethylamodiaquine
    # in the metabolite's central compartment (complete conversion).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_deaq) <- molarFactor * kel * central - kel_deaq * central_deaq -
      k12_deaq * central_deaq + k21_deaq * peripheral1_deaq -
      k13_deaq * central_deaq + k31_deaq * peripheral2_deaq
    d/dt(peripheral1_deaq) <- k12_deaq * central_deaq - k21_deaq * peripheral1_deaq
    d/dt(peripheral2_deaq) <- k13_deaq * central_deaq - k31_deaq * peripheral2_deaq

    alag(depot) <- tlag
    fdepot <- exp(lfdepot + etalfdepot)
    f(depot) <- fdepot

    # mg / (g/mol) = mmol; mmol / L * 1e6 = nmol/L.
    Cc <- 1e6 * central / (mwAQ * vc)
    Cc_deaq <- 1e6 * central_deaq / (mwDEAQ * vc_deaq)

    Cc ~ lnorm(expSd)
    Cc_deaq ~ lnorm(expSd_deaq)
  })
}
