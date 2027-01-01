Verscheijden_2019_meropenem_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, permeability-limited 4-compartment brain, R/deSolve).",
    "Meropenem plasma and cerebrospinal-fluid disposition in adults and",
    "children with meningitis or sepsis (Verscheijden et al. 2019, PLoS",
    "Comput Biol). Thirteen perfusion-limited body compartments with",
    "ampholyte (zwitterion) Rodgers and Rowland tissue partition coefficients",
    "computed from age-dependent tissue composition, plus the Gaohua /",
    "Verscheijden four-compartment brain model (brain blood, brain mass,",
    "cranial CSF, spinal CSF). The blood-brain and blood-CSF barrier",
    "permeability surface-area products are the meningitis-impaired values",
    "obtained by empirical optimization in the adult model, each with a 150%",
    "coefficient of variation. Organ volumes, blood flows, haematocrit and",
    "CSF flows are age-, sex-, weight- and height-dependent (paediatric",
    "equations below 18 y, adult equations from 18 y). The drug is cleared",
    "from venous blood. One of five drugs used to build and validate the",
    "paediatric brain template; forward-simulation model with fixed",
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

  paper_specific_parameters <- c("bp_fu", "csf_neo_int", "csf_neo_slope")

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )
  dosing <- "venous"

  compartmentData <- list(
    venous = list(analyte = "meropenem", units = "mg", specimen = "whole blood", verified = TRUE),
    arterial = list(analyte = "meropenem", units = "mg", specimen = "whole blood", verified = TRUE),
    lung = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    other = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    gut = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    brain_vascular = list(analyte = "meropenem", units = "mg", specimen = "whole blood", verified = TRUE),
    brain = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    brain_csf_sas_cranial = list(analyte = "meropenem", units = "mg", specimen = "CSF", verified = TRUE),
    brain_csf_sas_spinal = list(analyte = "meropenem", units = "mg", specimen = "CSF", verified = TRUE)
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
        "Meropenem was validated in adults 17 to 77 years (meningitis) and",
        "in children 1 day to 3 months (sepsis / meningitis). The < 0.25 y",
        "boundary selects the neonatal CSF-production equation (age enters it",
        "in days as 4.007*log10(age*365)+7.088)."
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
        "1 = subject received ketamine, 0 = not. When 1, CSF production is",
        "doubled (observed in cats). The meropenem meningitis / sepsis",
        "cohorts did not receive ketamine, so this covariate is 0 for every",
        "meropenem simulation; it is retained for consistency with the",
        "analgesic models of the same template. The register entry flags",
        "ketamine's wider confounding with site and co-medication."
      ),
      source_name = "ketamine anaesthesia"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1000L,
    n_studies = 2L,
    age_range = "1 day to 77 years (adults and neonates / young infants < 3 months)",
    weight_range = "not reported; generated from age and height in the virtual populations",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Adults: post-neurosurgical meningitis (Lu 2016). Children: neonates",
      "and young infants with sepsis or meningitis (Germovsek 2018, NeoMero)."
    ),
    dose_range = paste(
      "Adults IV 1500 mg every 8 h; children IV 20 mg/kg every 8 h (sepsis)",
      "or 40 mg/kg every 8 h (meningitis)."
    ),
    regions = "Europe / Asia",
    notes = paste(
      "Forward-simulation PBPK: no parameter was estimated from individual",
      "data in this paper except the empirically-optimized meningitis BBB",
      "permeability. Drug-specific inputs come from literature (S2 Table);",
      "physiology from S1 Table and the Simcyp simulator. 1000 virtual",
      "individuals per scenario. The adult meningitis permeability (PSb 0.003",
      "L/h, 150% CV) was carried to the paediatric model after brain-weight",
      "correction."
    )
  )

  ini({
    # ---- Clearance (S2 Table). Linear plasma clearance (adult constant,
    # paediatric body weight-linear); the model divides by the individual
    # blood:plasma ratio to obtain blood clearance. Both estimates come from
    # meningitis / sepsis popPK studies, so disease effects on clearance are
    # already included.
    lcl_plasma_adult <- fixed(log(22.2)); label("Meropenem plasma clearance, adults (L/h)") # S2 Table, CLiv (adult) = 22.2
    lcl_plasma_child <- fixed(log(16.7)); label("Meropenem plasma clearance of a 70 kg individual, children (L/h)") # S2 Table, CLiv (ped) = 16.7*(Weight/70)

    # ---- Physicochemical inputs to the ampholyte (zwitterion) Rodgers and
    # Rowland partition coefficients (S2 Table; olive oil:water by the
    # Poulin-Theil relation 10^(1.115*logP-1.35)).
    logp <- fixed(-0.6); label("Meropenem log10 octanol:water partition coefficient (unitless)") # S2 Table, logP = -0.6
    logp_olive_oil <- fixed(-2.019); label("Meropenem log10 olive oil:water partition coefficient (unitless)") # Poulin-Theil 10^(1.115*-0.6-1.35); Simcyp relation
    pka_a <- fixed(3.47); label("Meropenem acidic pKa (unitless)") # S2 Table, pKa = 3.47 (ampholyte, acid)
    pka_b <- fixed(9.39); label("Meropenem basic pKa (unitless)") # S2 Table, pKa = 9.39 (ampholyte, base)
    kp_rbc <- fixed(0.3); label("Meropenem erythrocyte:plasma concentration ratio (unitless)") # S2 Table, EP = 0.3 (alveolar cell blood ratio)
    bp_fu <- fixed(0.69); label("Meropenem blood:plasma ratio used to convert fu plasma to fu blood (unitless)") # S2 Table, BP = 0.69

    # ---- Binding (S2 Table). The rest-of-body Kp is set in model() to the
    # mean of the ten tissue partition coefficients (not printed; see the
    # vignette).
    fu <- fixed(0.79); label("Meropenem fraction unbound in plasma (fraction)") # S2 Table, Fupl = 0.79
    fu_brain <- fixed(0.999); label("Meropenem fraction unbound in brain mass (fraction)") # S2 Table, Fubm = 0.999 (Simcyp predicted)

    # ---- Brain-barrier permeability-surface-area products (S2 Table). The
    # meningitis-impaired BBB permeability was empirically optimized in the
    # adult model; the paediatric value scales it by brain weight (adult
    # brain assumed 1.36 kg). The printed paediatric PSb carries a spurious
    # 0.5* factor that contradicts the text, the PSc = 1/2*PSb note and the
    # figures; it is dropped here (see the vignette).
    lps_bbb <- fixed(log(0.003)); label("Blood-brain barrier PS product, adults (L/h)") # S2 Table, PSb (adult) = 0.003; (ped) = Vbrain/(1.36/1.04)*0.003 (typo '0.5*' dropped)
    lps_blood_csf_barrier <- fixed(log(0.0015)); label("Blood-CSF barrier PS product, adults (L/h)") # S2 Table, PSc = 1/2*PSb = 0.0015 (adult)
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
    etalcl ~ fixed(0.050176) # S2 Table, CLiv variance (adult) 0.224 is the log-normal SD; nlmixr2 variance 0.224^2; rescaled to 0.255 for children in model()
    etalps_bbb ~ fixed(2.25) # S2 Table, PSb CV 150% is the log-normal SD; nlmixr2 variance 1.5^2
    etalps_blood_csf_barrier ~ fixed(2.25) # S2 Table, PSc CV 150% is the log-normal SD; independent of PSb; nlmixr2 variance 1.5^2
    etalq_csf_prod ~ fixed(0.01) # S1 File line 318: QproductionrateCV = rnorm(N, 0, 0.1); S1 Table 10%
    etalf_bulk ~ fixed(0.0064) # S1 File line 322: QbulkCV = rnorm(N, 0, 0.08); S1 Table 8%
    etalf_ssink ~ fixed(0.09) # S1 File line 326: QssinkCV = rnorm(N, 0, 0.3); S1 Table 30%
    etalf_sout ~ fixed(1) # S1 File line 330: QsoutCV = rnorm(N, 0, 1); S1 Table 100%
    etalhct ~ fixed(0.004225) # S1 File line 550: HematocritmaleCV = rnorm(N, 0, 0.065); females use SD 0.071 via the SEXF rescaling in model()

    # ---- Residual error: not reported (forward simulation only).
    propSd <- fixed(0); label("Proportional residual error on plasma meropenem; not reported (fraction)") # not reported: forward-simulation model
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

    # =====================================================================
    # Ampholyte (zwitterion) Rodgers and Rowland partition coefficients,
    # following the Verscheijden 2021 morphine-6-glucuronide implementation
    # of the same framework. Both charges are present at physiological pH;
    # acidic-phospholipid binding (KaAP) is estimated from the blood-cell
    # unbound ratio. Lung uses intracellular pH 6.7, kidney 7.2, other
    # tissues 7.0. The KaAP estimate is floored at zero.
    # =====================================================================
    fiw_rbc <- 66 / 100
    fnl_rbc <- 0.3 * (0.17 / 0.46 / 100)
    fnp_rbc <- 0.3 * (0.29 / 0.46 / 100)
    pow <- 10^logp
    povo <- 10^logp_olive_oil
    zi <- 10^(pka_b - pka_a)
    z74 <- 1 + 10^(pka_b - 7.4) + 10^(7.4 - pka_a) + zi
    z7 <- 1 + 10^(pka_b - 7) + 10^(7 - pka_a) + zi
    z67 <- 1 + 10^(pka_b - 6.7) + 10^(6.7 - pka_a) + zi
    z72 <- 1 + 10^(pka_b - 7.2) + 10^(7.2 - pka_a) + zi
    a7 <- 10^(pka_b - 7) + 10^(7 - pka_a)
    a67 <- 10^(pka_b - 6.7) + 10^(6.7 - pka_a)
    a72 <- 10^(pka_b - 7.2) + 10^(7.2 - pka_a)
    y74 <- 1 + 10^(pka_b - 7.4) + 10^(7.4 - pka_a)
    y722 <- 10^(pka_b - 7.22) + 10^(7.22 - pka_a)
    kubc <- (hct - 1 + bp) / (fu_brain_blood * hct)
    kaap <- (kubc - ((1 + y722) / y74) * fiw_rbc - (pow * fnl_rbc + (0.3 * pow + 0.7) * fnp_rbc) / y74) * (y74 / (0.44 * y722))
    if (kaap < 0) kaap <- 0
    kp_adipose <- (few_ad + (z7 * fiw_ad) / z74 + (povo * fnl_ad + (0.3 * povo + 0.7) * fnp_ad) / z74 + (kaap * 0.4 * a7) / z74) * fu
    kp_lung <- (few_lu + (z67 * fiw_lu) / z74 + (pow * fnl_lu + (0.3 * pow + 0.7) * fnp_lu) / z74 + (kaap * 0.5 * a67) / z74) * fu
    kp_bone <- (few_bo + (z7 * fiw_bo) / z74 + (pow * fnl_bo + (0.3 * pow + 0.7) * fnp_bo) / z74 + (kaap * 0.67 * a7) / z74) * fu
    kp_heart <- (few_he + (z7 * fiw_he) / z74 + (pow * fnl_he + (0.3 * pow + 0.7) * fnp_he) / z74 + (kaap * 3.07 * a7) / z74) * fu
    kp_kidney <- (few_ki + (z72 * fiw_ki) / z74 + (pow * fnl_ki + (0.3 * pow + 0.7) * fnp_ki) / z74 + (kaap * 2.48 * a72) / z74) * fu
    kp_muscle <- (few_mu + (z7 * fiw_mu) / z74 + (pow * fnl_mu + (0.3 * pow + 0.7) * fnp_mu) / z74 + (kaap * 2.49 * a7) / z74) * fu
    kp_skin <- (few_sk + (z7 * fiw_sk) / z74 + (pow * fnl_sk + (0.3 * pow + 0.7) * fnp_sk) / z74 + (kaap * 1.32 * a7) / z74) * fu
    kp_spleen <- (few_sp + (z7 * fiw_sp) / z74 + (pow * fnl_sp + (0.3 * pow + 0.7) * fnp_sp) / z74 + (kaap * 2.81 * a7) / z74) * fu
    kp_gut <- (few_gu + (z7 * fiw_gu) / z74 + (pow * fnl_gu + (0.3 * pow + 0.7) * fnp_gu) / z74 + (kaap * 2.84 * a7) / z74) * fu
    kp_liver <- (few_li + (z7 * fiw_li) / z74 + (pow * fnl_li + (0.3 * pow + 0.7) * fnp_li) / z74 + (kaap * 5.09 * a7) / z74) * fu
    # Rest-of-body Kp: mean of the ten tissue partition coefficients (not
    # printed for this drug; see the vignette).
    kprest <- (kp_adipose + kp_lung + kp_bone + kp_heart + kp_kidney + kp_muscle +
      kp_skin + kp_spleen + kp_gut + kp_liver) / 10

    # =====================================================================
    # Clearance and brain transfer. The paediatric between-subject SD on
    # clearance (0.255) differs from the adult (0.224); the single eta is
    # rescaled by age.
    # =====================================================================
    cl_plasma_typ <- exp(lcl_plasma_adult) * adult + exp(lcl_plasma_child) * (WT / 70) * (1 - adult)
    cl <- cl_plasma_typ / bp * exp(etalcl * (1 + (0.255 / 0.224 - 1) * (1 - adult)))

    # BBB and BCSFB PS products, each with its own 150% CV (independent etas).
    # Adult value is the empirical optimum; paediatric scales it by brain
    # weight (adult brain assumed 1.36 kg).
    brain_scale <- adult + v_brain / (1.36 / 1.04) * (1 - adult)
    ps_bbb <- exp(lps_bbb) * brain_scale * exp(etalps_bbb)
    ps_blood_csf_barrier <- exp(lps_blood_csf_barrier) * brain_scale * exp(etalps_blood_csf_barrier)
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
    d/dt(brain_vascular) <- q_brain * (c_art - c_bb) + ps_bbb * (fu_brain * c_bm - fu_brain_blood * c_bb) +
      ps_blood_csf_barrier * (c_ccsf - fu_brain_blood * c_bb) + q_ssink * c_scsf + q_csink * c_ccsf
    d/dt(brain) <- ps_bbb * (fu_brain_blood * c_bb - fu_brain * c_bm) + ps_brain_csf * (c_ccsf - fu_brain * c_bm) - q_bulk * c_bm
    d/dt(brain_csf_sas_cranial) <- ps_brain_csf * (fu_brain * c_bm - c_ccsf) + ps_blood_csf_barrier * (fu_brain_blood * c_bb - c_ccsf) +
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
