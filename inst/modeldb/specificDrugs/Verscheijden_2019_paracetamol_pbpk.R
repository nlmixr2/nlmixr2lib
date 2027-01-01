Verscheijden_2019_paracetamol_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, permeability-limited 4-compartment brain, R/deSolve).",
    "Paracetamol (acetaminophen) plasma and cerebrospinal-fluid disposition",
    "in adults and children (Verscheijden et al. 2019, PLoS Comput Biol).",
    "Thirteen perfusion-limited body compartments (venous and arterial blood,",
    "lung, adipose, bone, heart, kidney, muscle, skin, spleen, gut, liver,",
    "rest of body) with monoprotic-acid Rodgers and Rowland tissue partition",
    "coefficients computed from age-dependent tissue composition and albumin,",
    "plus the Gaohua / Verscheijden four-compartment brain model (brain blood,",
    "brain mass, cranial CSF, spinal CSF) with passive blood-brain and",
    "blood-CSF barrier permeability. Organ volumes, blood flows, haematocrit,",
    "albumin and CSF flows are age-, sex-, weight- and height-dependent",
    "(paediatric equations below 18 y, adult equations from 18 y). The drug",
    "is cleared from venous blood. This is the index compound of a template",
    "model validated across five drugs; forward-simulation model with fixed",
    "parameters and the virtual-population variability of the deposited code."
  )
  reference <- paste(
    "Verscheijden LFM, Koenderink JB, Johnson TN, de Wildt SN, Russel FGM.",
    "Development of a physiologically-based pharmacokinetic pediatric brain",
    "model for prediction of cerebrospinal fluid drug concentrations and the",
    "influence of meningitis. PLoS Comput Biol. 2019;15(6):e1007117.",
    "doi:10.1371/journal.pcbi.1007117."
  )
  vignette <- "Verscheijden_2019_brain_pbpk"

  paper_specific_parameters <- c(
    "bde_base",
    "bde_dec",
    "bde_wt50",
    "bde_hill",
    "bp_fu",
    "kprest",
    "psb_coef",
    "f_psc",
    "csf_neo_int",
    "csf_neo_slope"
  )

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )
  dosing <- "venous"

  compartmentData <- list(
    venous = list(analyte = "paracetamol", units = "mg", specimen = "whole blood", verified = TRUE),
    arterial = list(analyte = "paracetamol", units = "mg", specimen = "whole blood", verified = TRUE),
    lung = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    other = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    gut = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    brain_vascular = list(analyte = "paracetamol", units = "mg", specimen = "whole blood", verified = TRUE),
    brain = list(analyte = "paracetamol", units = "mg", specimen = "tissue", verified = TRUE),
    brain_csf_sas_cranial = list(analyte = "paracetamol", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal = list(analyte = "paracetamol", units = "mg", specimen = "CSF", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = paste(
        "Age. Selects the adult (>= 18 y) or paediatric (< 18 y) physiology",
        "and enters the paediatric organ volume, blood flow, haematocrit,",
        "albumin and tissue-composition equations directly. Must be > 0",
        "(several tissue-composition terms use log10(AGE))."
      ),
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Paracetamol was simulated in adults (single 1000 mg IV) and in",
        "children 3 months to 13 years (15 mg/kg IV). The < 0.25 y boundary",
        "selects the neonatal CSF-production equation shared with the",
        "meropenem model of the same paper."
      ),
      source_name = "age"
    ),
    WT = list(
      description = paste(
        "Total body weight. Drives organ volumes, the rest-of-body volume,",
        "clearance and the paediatric spinal CSF volume."
      ),
      units = "kg",
      type = "continuous",
      no_reference = "Scales clearance as (WT/70)^(b), where the exponent b is itself a function of WT; the equation has no single reference that the reference reader can resolve.",
      reference_category = NULL,
      notes = paste(
        "The deposited R code draws weight from sex-specific age-to-height",
        "and height-to-weight equations with log-normal variability (S1",
        "Table); supply the individual weight here."
      ),
      source_name = "Weight"
    ),
    HT = list(
      description = paste(
        "Body height. Drives body surface area (Du Bois) and hence cardiac",
        "output and skin volume, and enters the lung, heart, spleen, liver,",
        "adipose, bone, muscle, kidney and blood volume equations."
      ),
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Body surface area is computed internally as 0.007184 * HT^0.725 * WT^0.425.",
      source_name = "Height"
    ),
    SEXF = list(
      description = paste(
        "Female sex indicator. Selects the sex-specific organ volume, blood",
        "flow and haematocrit equations."
      ),
      units = "(binary)",
      type = "categorical",
      reference_category = "0 = male",
      notes = paste(
        "1 = female, 0 = male. The deposited code simulates males and",
        "females with separate ODE functions; the 358.5 * gender term of the",
        "infant adipose equation uses gender = 1 for female."
      ),
      source_name = "gender"
    ),
    CONMED_KETAMINE = list(
      description = paste(
        "Ketamine co-medication indicator (spinal / general anaesthesia).",
        "When 1, the CSF production rate is doubled, following the two-fold",
        "increase observed in cats under ketamine; 0 leaves it at the",
        "age-appropriate value."
      ),
      units = "(binary)",
      type = "categorical",
      reference_category = "0 = no ketamine",
      notes = paste(
        "1 = subject received ketamine, 0 = not. All paediatric paracetamol",
        "and NSAID validation studies of this paper were lumbar-puncture",
        "spinal-anaesthesia surgery cohorts receiving ketamine, so the",
        "deposited paediatric code hard-codes CSF production at 0.048 L/h",
        "(= 2 * 0.024). Set to 1 to reproduce those figures. The doubling is",
        "a physiological effect specific to this model; the register entry",
        "flags ketamine's wider confounding with site and co-medication."
      ),
      source_name = "ketamine anaesthesia"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1000L,
    n_studies = 3L,
    age_range = "3 months to 73 years (adults and children 3 months to 13 years)",
    weight_range = "not reported; generated from age and height in the virtual populations",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Adults: healthy volunteers (Singla 2012) and nerve-root compression",
      "pain / arthritis patients (Bannwarth 1992, propacetamol). Children:",
      "elective-surgery patients receiving spinal anaesthesia (Kumpulainen",
      "2007)."
    ),
    dose_range = "Single IV 1000 mg (adults) or 15 mg/kg (children).",
    regions = "Europe",
    notes = paste(
      "Forward-simulation PBPK: no parameter was estimated from individual",
      "data in this paper. Drug-specific inputs come from literature (S2",
      "Table); physiology from S1 Table and the Simcyp simulator. 1000",
      "virtual individuals per scenario, matched to each study's age range,",
      "dose and sex ratio. The deposited S1 File is the paediatric",
      "(3 months to 13 years) paracetamol code; the adult physiology is the",
      "S1 Table adult column."
    )
  )

  ini({
    # ---- Clearance. S2 Table CLiv is a PLASMA clearance; the deposited
    # code divides by the individual blood:plasma ratio to obtain blood
    # clearance (S1 File line 576). Paediatric form is the Wang 2014
    # bodyweight-dependent-exponent model.
    lcl_plasma_adult <- fixed(log(22.8)); label("Paracetamol plasma clearance, adults (L/h)") # S2 Table, CLiv (adult) = 22.8
    lcl_plasma_child <- fixed(log(17.6)); label("Paracetamol plasma clearance of a 70 kg individual, children (L/h)") # S2 Table, CLiv (ped) = 17.6*(Weight/70)^(...)
    bde_base <- fixed(1.204); label("Baseline allometric exponent of the bodyweight-dependent-exponent clearance (unitless)") # S2 Table, CLiv (ped) exponent base 1.204
    bde_dec <- fixed(0.454); label("Maximum decrease of the allometric exponent (unitless)") # S2 Table, CLiv (ped): 0.454*Weight^1.4/(...)
    bde_wt50 <- fixed(12.2); label("Body weight at half-maximal exponent decrease (kg)") # S2 Table, CLiv (ped): 12.2^1.4
    bde_hill <- fixed(1.4); label("Hill coefficient of the exponent decrease (unitless)") # S2 Table, CLiv (ped): exponent 1.4

    # ---- Physicochemical inputs to the monoprotic-acid Rodgers and Rowland
    # partition coefficients (S2 Table; olive oil:water from the S1 File).
    logp <- fixed(0.46); label("Paracetamol log10 octanol:water partition coefficient (unitless)") # S2 Table, logP = 0.46
    logp_olive_oil <- fixed(-0.83684); label("Paracetamol log10 olive oil:water partition coefficient (unitless)") # S1 File line 456: Povo = 0.1455, calculated using Simcyp
    pka <- fixed(9.38); label("Paracetamol acidic pKa (unitless)") # S2 Table, pKa = 9.38 (monoprotic acid)
    kp_rbc <- fixed(1.2); label("Paracetamol erythrocyte:plasma concentration ratio (unitless)") # S2 Table, EP = 1.2
    bp_fu <- fixed(1.09); label("Paracetamol blood:plasma ratio used to convert fu plasma to fu blood (unitless)") # S1 File line 395: Fubb = Fupl/1.09; S2 Table BP = 1.09
    kprest <- fixed(0.7); label("Partition coefficient of the rest-of-body compartment (unitless)") # S1 File line 472: Kprest = 0.7

    # ---- Binding (S2 Table).
    fu <- fixed(0.855); label("Paracetamol fraction unbound in plasma (fraction)") # S2 Table, Fupl = 0.855
    fu_brain <- fixed(0.747); label("Paracetamol fraction unbound in brain mass (fraction)") # S2 Table, Fubm = 0.747

    # ---- Brain-barrier permeability-surface-area products (S2 Table). The
    # adult values are constants; the paediatric values scale the adult
    # coefficient by brain weight (adult brain assumed 1.36 kg).
    psb_coef <- fixed(1.875); label("Blood-brain barrier PS product coefficient, equal to the adult PS product (L/h)") # S2 Table, PSb (adult) = 1.875; (ped) = Vbrain/(1.36/1.04)*1.875
    f_psc <- fixed(0.5); label("Blood-CSF barrier PS product as a fraction of the blood-brain barrier PS product (fraction)") # S2 Table, PSc = 1/2*PSb
    lps_brain_csf <- fixed(log(300)); label("Brain mass to cranial CSF PS product (L/h)") # S2 Table, PSe = 300, 'Assumed to be no barrier'

    # ---- CSF production (S1 Table) and relative CSF flows.
    lq_csf_prod_adult <- fixed(log(0.021)); label("CSF production rate, adults (L/h)") # S1 Table, Qproductionrate adult = 0.021
    lq_csf_prod_child <- fixed(log(0.024)); label("CSF production rate, 3 months to 18 years (L/h)") # S1 Table, Qproductionrate 3m-18y = 0.024
    csf_neo_int <- fixed(7.088); label("Neonatal CSF production intercept (mL/h)") # S1 Table, Qproductionrate <3m = (4.007*log10(age_days)+7.088)/1000
    csf_neo_slope <- fixed(4.007); label("Neonatal CSF production slope on log10 age in days (mL/h)") # S1 Table, Qproductionrate <3m slope
    lf_bulk <- fixed(log(0.25)); label("Bulk flow brain mass to cranial CSF as a fraction of CSF production (fraction)") # S1 Table, Qbulk = 0.25*Qproductionrate
    lf_ssink <- fixed(log(0.38)); label("Spinal CSF to blood flow as a fraction of total CSF outflow (fraction)") # S1 Table, Qssink = 0.38*(0.75*Qproductionrate+Qbulk)
    lf_sout <- fixed(log(0.9)); label("Spinal to cranial CSF flow as a fraction of the spinal sink flow (fraction)") # S1 Table, Qsout = 0.9*Qssink

    # ---- Adult haematocrit (children: age equations in model()).
    lhct_adult_male <- fixed(log(0.43)); label("Haematocrit, adult males (fraction)") # S1 Table, Hematocrit adult male = 0.43
    lhct_adult_female <- fixed(log(0.38)); label("Haematocrit, adult females (fraction)") # S1 Table, Hematocrit adult female = 0.38

    # ---- Between-subject variability of the deposited virtual-population
    # code (S1 File / S2 Table): parameter * exp(rnorm(0, SD)), so the
    # nlmixr2 variance = SD^2. S2 Table labels these 'variance' but the code
    # passes them to rnorm as the SD (S1 File line 577).
    etalcl ~ fixed(0.125316) # S1 File line 577: CLivCV = rnorm(N, 0, 0.354); variance 0.354^2
    etalq_csf_prod ~ fixed(0.01) # S1 File line 318: QproductionrateCV = rnorm(N, 0, 0.1); S1 Table 10%
    etalf_bulk ~ fixed(0.0064) # S1 File line 322: QbulkCV = rnorm(N, 0, 0.08); S1 Table 8%
    etalf_ssink ~ fixed(0.09) # S1 File line 326: QssinkCV = rnorm(N, 0, 0.3); S1 Table 30%
    etalf_sout ~ fixed(1) # S1 File line 330: QsoutCV = rnorm(N, 0, 1); S1 Table 100%
    etalhct ~ fixed(0.004225) # S1 File line 550: HematocritmaleCV = rnorm(N, 0, 0.065); females use SD 0.071 via the SEXF rescaling in model()

    # ---- Residual error: not reported (forward simulation only).
    propSd <- fixed(0); label("Proportional residual error on plasma paracetamol; not reported (fraction)") # not reported: forward-simulation model
  })

  model({
    # =====================================================================
    # Age / sex switches. adult: >= 18 y (S1 Table adult column). neo:
    # < 0.25 y selects the neonatal CSF-production equation.
    # =====================================================================
    adult <- 0
    if (AGE >= 18) adult <- 1
    neo <- 0
    if (AGE < 0.25) neo <- 1
    fem <- 0
    if (SEXF > 0.5) fem <- 1

    bsa <- 0.007184 * HT^0.725 * WT^0.425 # Du Bois body surface area
    htm <- HT / 100

    # =====================================================================
    # Organ volumes (L). Paediatric: S1 File lines 185-308. Adult: S1 Table
    # adult column.
    # =====================================================================
    # Brain
    v_brain_p <- (10 * (AGE + 0.315) / (9 + 6.92 * AGE)) / 1.04
    v_brain_a <- (1.449 - 3.62 / WT) / 1.04
    v_brain <- v_brain_p * (1 - adult) + v_brain_a * adult
    v_bb <- 0.05 * v_brain
    v_endo <- 0.005 * v_brain
    csf_frac <- 0.105 * (1 - fem) + 0.092 * fem
    v_scsf_p <- (1.94 * WT + 0.13) / 1000
    if (v_scsf_p > (0.143 / 0.8) * 0.2) v_scsf_p <- (0.143 / 0.8) * 0.2
    v_ccsf <- 0.143 * (1 - adult) + v_brain * csf_frac * 0.8 * adult
    v_scsf <- v_scsf_p * (1 - adult) + v_brain * csf_frac * 0.2 * adult
    v_bm <- v_brain - v_endo - v_bb - v_ccsf - v_scsf

    # Lung
    v_lung_m <- ((29.08 * htm * WT^0.5 + 11.06 + 35.47 * htm * WT^0.5 + 5.53) / 1000) / 1.05
    v_lung_f <- ((31.46 * htm * WT^0.5 + 1.43 + 35.3 * htm * WT^0.5 + 1.53) / 1000) / 1.05
    v_lung <- v_lung_m * (1 - fem) + v_lung_f * fem

    # Adipose
    v_ad01 <- ((908.4 + 0.706 * (WT * 1000) - 53 * HT + 358.5 * fem - 3.057 * (AGE * 365)) / 1000) / 0.92
    if (v_ad01 < 0) v_ad01 <- 0.01
    v_ad13 <- ((908.4 + 0.706 * (WT * 1000) - 53 * HT + 358.5 * fem - 3.057 * (1.1 * 365)) / 1000) / 0.92
    if (v_ad13 < 0) v_ad13 <- 0.01
    v_ad312 <- ((0.534 * WT - 1.59 * AGE + 3.03) / 0.92) * (1 - fem) +
      ((0.642 * WT - 0.12 * HT - 0.606 * AGE + 8.98) / 0.92) * fem
    if (v_ad312 < 0) v_ad312 <- 0.01
    v_ad12 <- ((1.36 * WT) / htm - 42) * (1 - fem) + ((1.61 * WT) / htm - 38.3) * fem
    if (v_ad12 < 0) v_ad12 <- 0.01
    v_adipose <- v_ad12
    if (AGE < 12.3) v_adipose <- v_ad312
    if (AGE < 3) v_adipose <- v_ad13
    if (AGE < 1) v_adipose <- v_ad01

    # Bone
    v_bo01 <- (((77.24 + 24.94 * WT + 0.21 * (AGE * 365) - 1.889 * HT) / 0.33) / 1000) / 1.3
    v_bo13 <- (((77.24 + 24.94 * WT + 0.21 * (1.1 * 365) - 1.889 * HT) / 0.33) / 1000) / 1.3
    if (v_bo13 < 0) v_bo13 <- 0.01
    v_bo318 <- (((7.4 * HT + 28.9 * WT - 789.6) / 0.4) / 1000) / 1.3
    v_bo_a <- ((WT - v_adipose * 0.92) / 1.3 * 0.058) * (1 - fem) + ((WT - v_adipose * 0.92) / 1.3 * 0.051) * fem
    v_bone <- v_bo_a
    if (AGE < 18) v_bone <- v_bo318
    if (AGE < 3) v_bone <- v_bo13
    if (AGE < 1) v_bone <- v_bo01

    # Heart
    v_heart_p <- (((22.81 * htm * WT^0.5 - 4.15) / 1000) / 1.05) * (1 - fem) +
      (((19.99 * htm * WT^0.5 - 1.53) / 1000) / 1.05) * fem
    v_heart_a <- ((155.18 * bsa^1.29) / 1000 / 1.05) * (1 - fem) + ((124.13 * bsa^1.242) / 1000 / 1.05) * fem
    v_heart <- v_heart_p * (1 - adult) + v_heart_a * adult

    # Kidney
    v_kidney_p <- (4.214 * WT^0.823 + 4.456 * WT^0.795) / 1000
    v_kidney_a <- ((15.4 + 2.04 * WT + 51.8 * htm^2) / 1000) / 1.05
    v_kidney <- v_kidney_p * (1 - adult) + v_kidney_a * adult

    # Muscle
    v_muscle_p <- ((0.3 + ((0.54 - 0.3) / 18) * AGE) * (1 - fem) + (0.3 + ((0.489 - 0.3) / 18) * AGE) * fem) *
      (WT - v_adipose * 0.92) / 1.04
    v_muscle_a <- ((0.244 * WT + 7.8 * htm - 0.098 * AGE + 3.3) / 1.04) * (1 - fem) +
      ((0.244 * WT + 7.8 * htm - 0.098 * AGE - 3.3) / 1.04) * fem
    v_muscle <- v_muscle_p * (1 - adult) + v_muscle_a * adult

    # Skin
    v_skin <- (bsa / 1000) * 45.655 + (bsa / 1000) * 1240

    # Spleen (the paediatric male equation multiplies by 1.06, as printed)
    v_spleen_p <- (((8.74 * htm * WT^0.5 + 11.06) / 1000) * 1.06) * (1 - fem) +
      (((9.36 * htm * WT^0.5 + 7.98) / 1000) / 1.06) * fem
    v_spleen_a <- (6.516 * WT^0.797) / 1000
    v_spleen <- v_spleen_p * (1 - adult) + v_spleen_a * adult

    # Gut
    gut_frac <- 0.021 * (1 - adult) + (0.021 * (1 - fem) + 0.027 * fem) * adult
    v_gut <- (gut_frac * (WT - v_adipose * 0.92)) / 1.05

    # Liver
    v_liver_p <- (((576.9 * htm + 8.9 * WT - 159.7) / 1000) / 1.05) * (1 - fem) +
      (((674.3 * htm + 6.5 * WT - 214.4) / 1000) / 1.05) * fem
    v_liver_a <- (1072.8 * bsa - 345.7) / 1000
    v_liver <- v_liver_p * (1 - adult) + v_liver_a * adult

    # Arterial and venous blood (each half of total blood volume)
    v_bl01 <- ((10^(0.7891 * (log10(WT) + 0.004132 * HT + 1.8117))) / 1000) / 2
    v_bl_c1 <- ((10^(0.6459 * log10(WT) + 0.002743 * HT + 2.0324)) / 1000) / 2
    v_bl_c2 <- ((10^(0.6412 * log10(WT) + 0.00127 * HT + 2.2169)) / 1000) / 2
    v_bl_a <- ((((13.1 * HT + 18.05 * WT - 480) / 0.5723) / 1000) / 2) * (1 - fem) +
      ((((35.5 * HT + 2.27 * WT - 3382) / 0.6178) / 1000) / 2) * fem
    v_blood_half <- v_bl_a
    if (AGE < 18) v_blood_half <- v_bl_c1
    if (AGE < 18 && AGE >= 6 && fem == 1) v_blood_half <- v_bl_c2
    if (AGE < 1) v_blood_half <- v_bl01
    v_venous <- v_blood_half
    v_arterial <- v_blood_half

    # Rest of body (body density 1 kg/L)
    v_other <- WT - v_venous - v_arterial - v_liver - v_gut - v_spleen - v_skin - v_muscle -
      v_kidney - v_heart - v_bone - v_adipose - v_lung - v_brain
    if (v_other < 0) v_other <- 0.01

    # =====================================================================
    # Blood and CSF flows (L/h). Paediatric: S1 File lines 314-389. Adult:
    # S1 Table adult column.
    # =====================================================================
    q_co_p <- bsa * (110 + (184.974 * (exp(-0.0378 * AGE) - exp(-0.2477 * AGE))))
    q_co_a <- bsa * 60 * (3 - 0.01 * (AGE - 20))
    q_co <- q_co_p * (1 - adult) + q_co_a * adult
    q_brain <- (q_co * ((10 + 2290 * (exp(-0.608 * AGE) - exp(-0.639 * AGE))) / 100)) * (1 - adult) + q_co * 0.12 * adult

    q_adipose_p <- 0.05 * (1 - fem) + ((5 + (3.59 * AGE^5 / (14.49^5 + AGE^5))) / 100) * fem
    q_adipose <- q_co * (q_adipose_p * (1 - adult) + (0.05 * (1 - fem) + 0.085 * fem) * adult)
    q_bone <- q_co * 0.05
    q_heart <- q_co * (0.04 * (1 - fem) + 0.05 * fem)
    q_kidney_p <- ((4.53 + (14.63 * AGE / (0.188 + AGE))) / 100) * (1 - fem) +
      ((4.53 + (13 * AGE^1.15 / (0.188^1.15 + AGE^1.15))) / 100) * fem
    q_kidney <- q_co * (q_kidney_p * (1 - adult) + (0.19 * (1 - fem) + 0.17 * fem) * adult)
    q_muscle_p <- ((6.03 + (12 * AGE^2.5 / (11^2.5 + AGE^2.5))) / 100) * (1 - fem) +
      ((6.03 + (7 * AGE^2.5 / (12^2.5 + AGE^2.5))) / 100) * fem
    q_muscle <- q_co * (q_muscle_p * (1 - adult) + (0.17 * (1 - fem) + 0.12 * fem) * adult)
    q_skin_p <- (1.0335 + (4 * AGE^5 / (5.16^5 + AGE^5))) / 100
    q_skin <- q_co * (q_skin_p * (1 - adult) + 0.05 * adult)
    q_spleen <- q_co * (0.02 * (1 - fem) + 0.03 * fem)
    q_gut <- q_co * (0.15 * (1 - fem) + 0.17 * fem)
    q_ha <- q_co * 0.065
    q_liver <- q_co * (0.235 * (1 - fem) + 0.265 * fem)

    q_rest_raw <- q_co - q_brain - q_adipose - q_bone - q_heart - q_kidney - q_muscle - q_skin -
      q_spleen - q_gut - q_ha
    q_lung <- q_co
    q_rest <- q_rest_raw
    if (q_rest_raw < 0) {
      q_lung <- q_co - q_rest_raw
      q_rest <- 0.1
    }

    # CSF flows (S1 File lines 317-334). The spinal-sink and spinal-outflow
    # typical values are built from the TYPICAL production and bulk flows;
    # the individual values then receive their own variability. The ketamine
    # co-medication doubles the production rate (S1 Table note).
    q_csf_prod_base <- exp(lq_csf_prod_child) * (1 - adult) + exp(lq_csf_prod_adult) * adult
    if (neo == 1) q_csf_prod_base <- (csf_neo_slope * log10(AGE * 365) + csf_neo_int) / 1000
    q_csf_prod_typ <- q_csf_prod_base * (1 + CONMED_KETAMINE)
    q_csf_prod <- q_csf_prod_typ * exp(etalq_csf_prod)
    q_bulk_typ <- exp(lf_bulk) * q_csf_prod_typ
    q_bulk <- q_bulk_typ * exp(etalf_bulk)
    q_ssink_typ <- exp(lf_ssink) * (0.75 * q_csf_prod_typ + q_bulk_typ)
    q_ssink <- q_ssink_typ * exp(etalf_ssink)
    q_sout <- exp(lf_sout) * q_ssink_typ * exp(etalf_sout)
    q_sin <- q_ssink + q_sout
    q_csink <- 0.75 * q_csf_prod + q_bulk - q_sin + q_sout

    # =====================================================================
    # Haematocrit and blood:plasma ratios (S1 File lines 549-562).
    # =====================================================================
    hct_p <- ((53 - ((43.0 * AGE^1.12 / (0.05^1.12 + AGE^1.12)) * (1 + (-0.93 * AGE^0.25 / (0.10^0.25 + AGE^0.25))))) / 100) * (1 - fem) +
      ((53 - ((37.4 * AGE^1.12 / (0.05^1.12 + AGE^1.12)) * (1 + (-0.80 * AGE^0.25 / (0.10^0.25 + AGE^0.25))))) / 100) * fem
    hct_a <- exp(lhct_adult_male) * (1 - fem) + exp(lhct_adult_female) * fem
    hct <- (hct_p * (1 - adult) + hct_a * adult) * exp(etalhct * (1 + (0.071 / 0.065 - 1) * fem))
    bp <- 1 - hct + kp_rbc * hct
    fu_brain_blood <- fu / bp_fu

    # =====================================================================
    # Tissue composition (fractions of tissue volume): EW extracellular
    # water, IW intracellular water, NL neutral lipid, NP neutral
    # phospholipid, plus plasma neutral-lipid / phospholipid fractions.
    # Paediatric: S1 File lines 402-453. Adult: S1 Table adult column.
    # =====================================================================
    lage <- log10(AGE)
    few_ad <- ((32.154 - 2.7863 * lage) * (14.1 / 18 / 100)) * (1 - adult) + 0.141 * adult
    fiw_ad <- ((32.154 - 2.7863 * lage) * (3.9 / 18 / 100)) * (1 - adult) + 0.039 * adult
    fnl_ad <- ((35.5 + 43.46 * AGE / (1.5 + AGE)) * (79 / 79.2 / 100)) * (1 - adult) + 0.79 * adult
    fnp_ad <- ((35.5 + 43.46 * AGE / (1.5 + AGE)) * (0.2 / 79.2 / 100)) * (1 - adult) + 0.002 * adult

    few_bo <- ((64.179 - 1.2697 * AGE) * (9.8 / 43.9 / 100)) * (1 - adult) + 0.098 * adult
    fiw_bo <- ((64.179 - 1.2697 * AGE) * (34.1 / 43.9 / 100)) * (1 - adult) + 0.341 * adult
    fnl_bo <- ((0.2 + 0.3655 * AGE) * (7.4 / 7.51 / 100)) * (1 - adult) + 0.074 * adult
    fnp_bo <- ((0.2 + 0.3655 * AGE) * (0.11 / 7.51 / 100)) * (1 - adult) + 0.0011 * adult

    few_gu <- ((75.378 - 0.3932 * lage) * (26.7 / 71.8 / 100)) * (1 - adult) + 0.267 * adult
    fiw_gu <- ((75.378 - 0.3932 * lage) * (45.1 / 71.8 / 100)) * (1 - adult) + 0.451 * adult
    fnl_gu <- ((2.5 + 0.185 * AGE) * (4.87 / 6.5 / 100)) * (1 - adult) + 0.0487 * adult
    fnp_gu <- ((2.5 + 0.185 * AGE) * (1.63 / 6.5 / 100)) * (1 - adult) + 0.0163 * adult

    few_he <- ((84.523 - 0.4249 * AGE) * (31.3 / 75.8 / 100)) * (1 - adult) + 0.313 * adult
    fiw_he <- ((84.523 - 0.4249 * AGE) * (44.5 / 75.8 / 100)) * (1 - adult) + 0.445 * adult
    fnl_he <- ((2.3159 + 0.0797 * AGE) * (1.15 / 2.81 / 100)) * (1 - adult) + 0.0115 * adult
    fnp_he <- ((2.3159 + 0.0797 * AGE) * (1.66 / 2.81 / 100)) * (1 - adult) + 0.0166 * adult

    few_ki <- ((83.278 - 0.2162 * AGE) * (28.3 / 78.3 / 100)) * (1 - adult) + 0.283 * adult
    fiw_ki <- ((83.278 - 0.2162 * AGE) * (50 / 78.3 / 100)) * (1 - adult) + 0.50 * adult
    fnl_ki <- ((2.73 + 1.995 * AGE / (2.59 + AGE)) * (2.07 / 3.69 / 100)) * (1 - adult) + 0.0207 * adult
    fnp_ki <- ((2.73 + 1.995 * AGE / (2.59 + AGE)) * (1.62 / 3.69 / 100)) * (1 - adult) + 0.0162 * adult

    few_li <- ((75.69 - 0.573 * lage) * (16.5 / 75.1 / 100)) * (1 - adult) + 0.165 * adult
    fiw_li <- ((75.69 - 0.573 * lage) * (58.6 / 75.1 / 100)) * (1 - adult) + 0.586 * adult
    fnl_li <- ((3 + 3.089 * AGE / (1.8 + AGE)) * (3.48 / 6 / 100)) * (1 - adult) + 0.0348 * adult
    fnp_li <- ((3 + 3.089 * AGE / (1.8 + AGE)) * (2.52 / 6 / 100)) * (1 - adult) + 0.0252 * adult

    few_lu <- ((80.973 - 0.4916 * lage) * (34.8 / 81.1 / 100)) * (1 - adult) + 0.348 * adult
    fiw_lu <- ((80.973 - 0.4916 * lage) * (46.3 / 81.1 / 100)) * (1 - adult) + 0.463 * adult
    fnl_lu <- ((1.857 - 0.211 * lage) * (0.3 / 1.2 / 100)) * (1 - adult) + 0.003 * adult
    fnp_lu <- ((1.857 - 0.211 * lage) * (0.9 / 1.2 / 100)) * (1 - adult) + 0.009 * adult

    few_mu <- ((77.211 - 0.4321 * lage) * (9.1 / 76 / 100)) * (1 - adult) + 0.091 * adult
    fiw_mu <- ((77.211 - 0.4321 * lage) * (66.9 / 76 / 100)) * (1 - adult) + 0.667 * adult
    fnl_mu <- ((1.9852 + 0.0649 * AGE) * (2.38 / 3.1 / 100)) * (1 - adult) + 0.0238 * adult
    fnp_mu <- ((1.9852 + 0.0649 * AGE) * (0.72 / 3.1 / 100)) * (1 - adult) + 0.0072 * adult

    few_sk <- ((72.395 - 1.1462 * lage) * (62.3 / 71.77 / 100)) * (1 - adult) + 0.623 * adult
    fiw_sk <- ((72.395 - 1.1462 * lage) * (9.47 / 71.77 / 100)) * (1 - adult) + 0.0947 * adult
    fnl_sk <- (3.95 * (2.84 / 3.95 / 100)) * (1 - adult) + 0.0284 * adult
    fnp_sk <- (3.95 * (1.11 / 3.95 / 100)) * (1 - adult) + 0.0111 * adult

    few_sp <- ((79.952 - 0.4178 * lage) * (20.8 / 78.7 / 100)) * (1 - adult) + 0.208 * adult
    fiw_sp <- ((79.952 - 0.4178 * lage) * (57.9 / 78.7 / 100)) * (1 - adult) + 0.579 * adult
    fnl_sp <- ((1.5 + 0.015 * AGE) * (2.01 / 3.99 / 100)) * (1 - adult) + 0.0201 * adult
    fnp_sp <- ((1.5 + 0.015 * AGE) * (1.98 / 3.99 / 100)) * (1 - adult) + 0.0198 * adult

    fnl_pl <- ((0.5578 + 0.036 * lage) * (0.35 / 0.57 / 100)) * (1 - adult) + 0.0035 * adult
    fnp_pl <- ((0.5578 + 0.036 * lage) * (0.22 / 0.57 / 100)) * (1 - adult) + 0.0022 * adult

    # =====================================================================
    # Monoprotic-acid Rodgers and Rowland partition coefficients (S1 File
    # lines 455-472). Albumin (HSA) is the extracellular binding protein;
    # KaPR is its tissue affinity constant. Each Kp uses the published
    # tissue:plasma albumin ratio (0.037 adipose, ..., 0.086 liver).
    # =====================================================================
    pow <- 10^logp
    povo <- 10^logp_olive_oil
    xa74 <- 1 + 10^(7.4 - pka)
    hsa <- (33.746 + 1.1287 * log10(365 * AGE)) * (1 - adult) + 45 * adult
    kapr <- ((1 / fu_brain_blood) - 1 - ((pow * fnl_pl + (0.3 * pow + 0.7) * fnp_pl) / xa74)) * (1 / hsa)
    kp_adipose <- (few_ad + ((1 + 10^(7 - pka)) / xa74) * fiw_ad + (povo * fnl_ad + (0.3 * povo + 0.7) * fnp_ad) / xa74 + 0.037 * hsa * kapr) * fu
    kp_lung <- (few_lu + ((1 + 10^(6.69 - pka)) / xa74) * fiw_lu + (pow * fnl_lu + (0.3 * pow + 0.7) * fnp_lu) / xa74 + 0.212 * hsa * kapr) * fu
    kp_bone <- (few_bo + ((1 + 10^(7 - pka)) / xa74) * fiw_bo + (pow * fnl_bo + (0.3 * pow + 0.7) * fnp_bo) / xa74 + 0.1 * hsa * kapr) * fu
    kp_heart <- (few_he + ((1 + 10^(7 - pka)) / xa74) * fiw_he + (pow * fnl_he + (0.3 * pow + 0.7) * fnp_he) / xa74 + 0.157 * hsa * kapr) * fu
    kp_kidney <- (few_ki + ((1 + 10^(7.2 - pka)) / xa74) * fiw_ki + (pow * fnl_ki + (0.3 * pow + 0.7) * fnp_ki) / xa74 + 0.13 * hsa * kapr) * fu
    kp_muscle <- (few_mu + ((1 + 10^(7 - pka)) / xa74) * fiw_mu + (pow * fnl_mu + (0.3 * pow + 0.7) * fnp_mu) / xa74 + 0.034 * hsa * kapr) * fu
    kp_skin <- (few_sk + ((1 + 10^(7 - pka)) / xa74) * fiw_sk + (pow * fnl_sk + (0.3 * pow + 0.7) * fnp_sk) / xa74 + 0.277 * hsa * kapr) * fu
    kp_spleen <- (few_sp + ((1 + 10^(7 - pka)) / xa74) * fiw_sp + (pow * fnl_sp + (0.3 * pow + 0.7) * fnp_sp) / xa74 + 0.097 * hsa * kapr) * fu
    kp_gut <- (few_gu + ((1 + 10^(7 - pka)) / xa74) * fiw_gu + (pow * fnl_gu + (0.3 * pow + 0.7) * fnp_gu) / xa74 + 0.158 * hsa * kapr) * fu
    kp_liver <- (few_li + ((1 + 10^(7 - pka)) / xa74) * fiw_li + (pow * fnl_li + (0.3 * pow + 0.7) * fnp_li) / xa74 + 0.086 * hsa * kapr) * fu

    # =====================================================================
    # Clearance, brain transfer.
    # =====================================================================
    cl_plasma_typ <- exp(lcl_plasma_adult) * adult +
      exp(lcl_plasma_child) * (WT / 70)^(bde_base - bde_dec * WT^bde_hill / (bde_wt50^bde_hill + WT^bde_hill)) * (1 - adult)
    cl <- cl_plasma_typ / bp * exp(etalcl)

    brain_scale <- v_brain / (1.36 / 1.04)
    psb <- psb_coef * adult + psb_coef * brain_scale * (1 - adult)
    psc <- f_psc * psb
    ps_brain_csf <- exp(lps_brain_csf)

    # =====================================================================
    # Concentrations (mg/L). Blood compartments and brain blood hold whole-
    # blood concentrations; tissues hold total tissue concentrations.
    # =====================================================================
    c_ven <- venous / v_venous
    c_art <- arterial / v_arterial
    c_lung <- lung / v_lung
    c_ad <- adipose / v_adipose
    c_bo <- bone / v_bone
    c_he <- heart / v_heart
    c_ki <- kidney / v_kidney
    c_mu <- muscle / v_muscle
    c_sk <- skin / v_skin
    c_sp <- spleen / v_spleen
    c_ot <- other / v_other
    c_gu <- gut / v_gut
    c_li <- liver / v_liver
    c_bb <- brain_vascular / v_bb
    c_bm <- brain / v_bm
    c_ccsf <- brain_csf_sas_cranial / v_ccsf
    c_scsf <- brain_csf_sas_spinal / v_scsf

    # =====================================================================
    # ODEs (S1 File lines 76-94, multiplied through by compartment volume so
    # the states are amounts in mg). IV doses enter venous blood; clearance
    # acts on the venous whole-blood concentration. Rest-of-body uses its
    # own Kp (kprest).
    # =====================================================================
    d/dt(venous) <- q_adipose * c_ad / kp_adipose * bp + q_bone * c_bo / kp_bone * bp +
      q_heart * c_he / kp_heart * bp + q_kidney * c_ki / kp_kidney * bp +
      q_muscle * c_mu / kp_muscle * bp + q_skin * c_sk / kp_skin * bp +
      q_liver * c_li / kp_liver * bp + q_brain * c_bb + q_rest * c_ot / kprest * bp -
      q_lung * c_ven - cl * c_ven
    d/dt(arterial) <- q_lung * c_lung / kp_lung * bp -
      (q_rest + q_brain + q_adipose + q_bone + q_heart + q_kidney + q_muscle + q_skin + q_spleen + q_gut + q_ha) * c_art
    d/dt(lung) <- q_lung * (c_ven - c_lung / kp_lung * bp)
    d/dt(adipose) <- q_adipose * (c_art - c_ad / kp_adipose * bp)
    d/dt(bone) <- q_bone * (c_art - c_bo / kp_bone * bp)
    d/dt(heart) <- q_heart * (c_art - c_he / kp_heart * bp)
    d/dt(kidney) <- q_kidney * (c_art - c_ki / kp_kidney * bp)
    d/dt(muscle) <- q_muscle * (c_art - c_mu / kp_muscle * bp)
    d/dt(skin) <- q_skin * (c_art - c_sk / kp_skin * bp)
    d/dt(spleen) <- q_spleen * (c_art - c_sp / kp_spleen * bp)
    d/dt(other) <- q_rest * (c_art - c_ot / kprest * bp)
    d/dt(gut) <- q_gut * (c_art - c_gu / kp_gut * bp)
    d/dt(liver) <- q_ha * c_art + q_gut * c_gu / kp_gut * bp + q_spleen * c_sp / kp_spleen * bp -
      q_liver * c_li / kp_liver * bp
    # Brain model (Eqs 2-5): passive BBB, BCSFB and brain-mass-to-CSF transfer.
    d/dt(brain_vascular) <- q_brain * (c_art - c_bb) + psb * (fu_brain * c_bm - fu_brain_blood * c_bb) +
      psc * (c_ccsf - fu_brain_blood * c_bb) + q_ssink * c_scsf + q_csink * c_ccsf
    d/dt(brain) <- psb * (fu_brain_blood * c_bb - fu_brain * c_bm) + ps_brain_csf * (c_ccsf - fu_brain * c_bm) - q_bulk * c_bm
    d/dt(brain_csf_sas_cranial) <- ps_brain_csf * (fu_brain * c_bm - c_ccsf) + psc * (fu_brain_blood * c_bb - c_ccsf) +
      q_bulk * c_bm + q_sout * c_scsf - q_sin * c_ccsf - q_csink * c_ccsf
    d/dt(brain_csf_sas_spinal) <- q_sin * c_ccsf - q_sout * c_scsf - q_ssink * c_scsf

    # =====================================================================
    # Outputs. Plasma = venous whole blood / blood:plasma ratio (S1 File
    # line 676). CSF validation uses the spinal compartment (lumbar
    # puncture). Cbrain is the brain-mass concentration.
    # =====================================================================
    Ccsf <- c_ccsf
    Ccsf_spinal <- c_scsf
    Cbrain <- c_bm
    Cc <- c_ven / bp
    Cc ~ prop(propSd)
  })
}
