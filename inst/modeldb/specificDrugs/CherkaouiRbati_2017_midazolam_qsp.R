CherkaouiRbati_2017_midazolam_qsp <- function() {
  description <- paste(
    "QSP / PBPK (7 compartments plus a spatially resolved liver lobule,",
    "122 ODE states). Dynamic CYP3A4 drug-drug-interaction model in which",
    "the liver is not well stirred: the Fig 1C lobule algorithm generates",
    "5 sinusoid levels whose radius narrows and blood velocity rises",
    "toward the central vein, and the resulting 1-D convection equation is",
    "solved by the method of lines over 20 intervals (21 nodes,",
    "`sinusoid_slab<n>` / `hepatocyte_slab<n>`). Drug crosses the",
    "sinusoidal membrane by passive permeability and is metabolised inside",
    "the hepatocytes, so enzyme level, inhibitor concentration and",
    "metabolic rate all vary with position along the sinusoid (paper Fig",
    "7). Two drugs are carried simultaneously - midazolam as the CYP3A4",
    "victim probe and one perpetrator - and all three interaction",
    "mechanisms act on a shared, spatially resolved CYP3A4 pool:",
    "competitive inhibition, mechanism-based inactivation and additive",
    "induction. A two-sub-compartment gut (enterocytes plus portal vein)",
    "supplies first-pass metabolism. The perpetrator slot is",
    "parameterised, and ships set to ketoconazole; the validation vignette",
    "swaps in each of the paper's other perpetrators to reproduce the",
    "Table 9 interaction ratios. Deterministic: no IIV and no residual",
    "error are reported or implemented.",
    sep = " "
  )

  reference <- paste(
    "Cherkaoui-Rbati MH, Paine SW, Littlewood P, Rauch C. A quantitative",
    "systems pharmacology approach, incorporating a novel liver model, for",
    "predicting pharmacokinetic drug-drug interactions. PLoS One.",
    "2017;12(9):e0183794. doi:10.1371/journal.pone.0183794",
    sep = " "
  )

  vignette <- "CherkaouiRbati_2017_midazolam_qsp"

  units <- list(time = "h", dosing = "umol", concentration = "umol/L")
  dosing <- c("depot", "depot_perpetrator")

  # This model carries no covariates: every parameter is a fixed physiological
  # or in vitro constant for an average 70 kg man (S1 Table), and the paper
  # reports no covariate model.
  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "midazolam", units = "umol", specimen = "administration site", verified = TRUE),
    depot_perpetrator = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    a_gut = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    a_gut_perpetrator = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    a_portal = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    a_portal_perpetrator = list(analyte = "ketoconazole", units = "umol", specimen = "whole blood", verified = TRUE),
    a_arterial = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    a_arterial_perpetrator = list(analyte = "ketoconazole", units = "umol", specimen = "whole blood", verified = TRUE),
    a_venous = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    a_venous_perpetrator = list(analyte = "ketoconazole", units = "umol", specimen = "whole blood", verified = TRUE),
    a_kidney = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    a_kidney_perpetrator = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    a_lung = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    a_lung_perpetrator = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    a_remainder = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    a_remainder_perpetrator = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    enzyme_gut = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab1 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab1 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab1 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab1 = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    enzyme_liver_slab1 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab2 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab2 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab2 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab2 = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    enzyme_liver_slab2 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab3 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab3 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab3 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab3 = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    enzyme_liver_slab3 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab4 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab4 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab4 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab4 = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    enzyme_liver_slab4 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab5 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab5 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab5 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab5 = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    enzyme_liver_slab5 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab6 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab6 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab6 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab6 = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    enzyme_liver_slab6 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab7 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab7 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab7 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab7 = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    enzyme_liver_slab7 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab8 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab8 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab8 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab8 = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    enzyme_liver_slab8 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab9 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab9 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab9 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab9 = list(analyte = "ketoconazole", units = "umol", specimen = "tissue", verified = TRUE),
    enzyme_liver_slab9 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab10 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab10 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab10 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab10 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab10 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab11 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab11 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab11 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab11 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab11 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab12 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab12 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab12 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab12 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab12 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab13 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab13 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab13 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab13 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab13 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab14 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab14 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab14 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab14 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab14 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab15 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab15 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab15 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab15 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab15 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab16 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab16 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab16 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab16 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab16 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab17 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab17 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab17 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab17 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab17 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab18 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab18 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab18 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab18 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab18 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab19 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab19 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab19 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab19 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab19 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab20 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab20 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab20 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab20 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab20 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    sinusoid_slab21 = list(analyte = "midazolam", units = "umol", specimen = "whole blood", verified = TRUE),
    sinusoid_perpetrator_slab21 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    hepatocyte_slab21 = list(analyte = "midazolam", units = "umol", specimen = "tissue", verified = TRUE),
    hepatocyte_perpetrator_slab21 = list(
      analyte = "ketoconazole",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_liver_slab21 = list(
      analyte = "cytochrome P450 3A4",
      units = "fold of baseline",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 10L,
    disease_state = "healthy adult volunteers in the 10 published CYP3A4 interaction studies of Table 2",
    dose_range = "midazolam 5-15 mg orally; perpetrators 0.03-600 mg orally, single or repeated (Table 2)",
    notes = paste(
      "Not fitted to individual data. Every physiological volume and blood flow",
      "is the average value for a 70 kg man (S1 Table) and every drug parameter",
      "is taken from the literature or computed with published algorithms; the",
      "Discussion states that no parameter was fitted. The model was evaluated",
      "against the AUC and Cmax interaction ratios of 10 clinical studies",
      "(Table 2 and Table 9), all using midazolam as the CYP3A4 probe.",
      sep = " "
    )
  )

  paper_specific_parameters <- c(
    "e0liv",
    "e0gut",
    "rbp_mdz",
    "perm_mdz",
    "km2_mdz",
    "rkm1_mdz",
    "cli3a4mdz",
    "vmax2_mdz",
    "vmax2gmdz",
    "rki_mdz",
    "rkii_mdz",
    "fimax_mdz",
    "rec50_mdz",
    "rbp_perp",
    "perm_perp",
    "km2_perp",
    "rkm1_perp",
    "cli3a4perp",
    "vmax2_perp",
    "vmax2gperp",
    "rki_perp",
    "rkii_perp",
    "fimax_perp",
    "rec50_perp"
  )

  ini({
    # ---- Physiology: S1 Table, average 70 kg man (flows L/min -> L/h) ----
    v_arterial <- fixed(1.73); label("Arterial blood volume (L)")  # S1 Table, arterial blood
    v_venous <- fixed(3.47); label("Venous blood volume (L)")  # S1 Table, venous blood
    v_kidney <- fixed(0.28); label("Kidney volume (L)")  # S1 Table, kidney
    v_lung <- fixed(1.17); label("Lung volume (L)")  # S1 Table, lungs
    v_remainder <- fixed(63.67); label("Rest-of-body volume (L)")  # S1 Table, sum of adipose, bone, brain, heart, muscle, pancreas, skin, spleen and stomach
    v_gut <- fixed(0.23); label("Gut-wall volume (L)")  # S1 Table, gut wall
    v_portal_vein <- fixed(0.34); label("Portal vein volume (L)")  # S1 Table, portal vein
    q_total <- fixed(326.46); label("Cardiac output (L/h)")  # S1 Table, total blood flow 5.441 L/min
    q_kidney <- fixed(74.4); label("Kidney blood flow (L/h)")  # S1 Table, 1.24 L/min
    q_liver <- fixed(87); label("Total liver blood flow (L/h)")  # S1 Table, 1.45 L/min
    q_portal_vein <- fixed(66); label("Portal vein blood flow (L/h)")  # S1 Table, 1.1 L/min
    q_hepatic_artery <- fixed(21); label("Hepatic artery blood flow (L/h)")  # S1 Table, liver minus portal vein
    q_remainder <- fixed(165.06); label("Rest-of-body blood flow (L/h)")  # S1 Table, cardiac output minus liver and kidney

    # ---- CYP3A4: S2 Table amounts and degradation rates ----
    e0liv <- fixed(6.62954); label("Baseline hepatic CYP3A4 concentration (umol/L)")  # S2 Table 9228.32 nmol / hepatocyte volume 1.392 L from the lobule model
    e0gut <- fixed(0.304348); label("Baseline gut-wall CYP3A4 concentration (umol/L)")  # S2 Table 70.00 nmol / gut-wall volume 0.23 L
    kdeg_liv <- fixed(0.0192); label("Hepatic CYP3A4 degradation rate (1/h)")  # S2 Table, k_deg
    kdeg_gut <- fixed(0.0288); label("Gut-wall CYP3A4 degradation rate (1/h)")  # S2 Table, k_deg^g

    # ---- Midazolam (victim) ----
    fu_blood_mdz <- fixed(0.04); label("Midazolam (victim) blood fraction unbound (fraction)")  # Midazolam row of Table 4 column 'f_u^b'
    fu_hepatocyte_mdz <- fixed(0.0202); label("Midazolam (victim) hepatocyte fraction unbound (fraction)")  # Midazolam row of Table 4 column 'f_u^h'
    fu_gut_wall_mdz <- fixed(0.0189); label("Midazolam (victim) gut-wall fraction unbound (fraction)")  # Midazolam row of Table 4 column 'f_u^gw'
    rbp_mdz <- fixed(0.66); label("Midazolam (victim) blood-to-plasma ratio (unitless)")  # Midazolam row of Table 4 column 'R_BP'
    kp_remainder_mdz <- fixed(0.84); label("Midazolam (victim) rest-of-body-to-plasma partition coefficient (unitless)")  # Midazolam row of Table 5 column 'K_p,RB'
    kp_kidney_mdz <- fixed(1.41); label("Midazolam (victim) kidney-to-plasma partition coefficient (unitless)")  # Midazolam row of Table 5 column 'K_p,Kidney'
    kp_lung_mdz <- fixed(1.61); label("Midazolam (victim) lung-to-plasma partition coefficient (unitless)")  # Midazolam row of Table 5 column 'K_p,Lungs'
    perm_mdz <- fixed(24228); label("Midazolam (victim) hepatocyte membrane permeability (um/h)")  # Midazolam row of Table 7 column 'P'
    km2_mdz <- fixed(2.3); label("Midazolam (victim) Michaelis constant of the non-CYP3A4 pathway K_m,2 (umol/L)")  # Midazolam row of Table 3 column 'K_m'
    rkm1_mdz <- fixed(0.434783); label("Midazolam (victim) reciprocal CYP3A4 Michaelis constant 1/K_m,1 (L/umol)")  # Midazolam row of Table 3 'K_m' with f_m,3A4 = 0.96; the drug is a CYP3A4 substrate so K_m,1 is the tabulated K_m
    cli3a4mdz <- fixed(1373.24); label("Midazolam (victim) CYP3A4 intrinsic clearance per unit hepatocyte volume k_cat*E_0/K_m,1 (1/h)")  # Eq 21 line 1 as f_m,3A4 * CL*_m,int / V_h = 0.96 * 1991.2 / 1.392, Table 3 and Results V_h
    vmax2_mdz <- fixed(131.602); label("Midazolam (victim) hepatic non-CYP3A4 V_max,2 (umol/L/h)")  # Eq 21 line 2 as (1 - 0.96) * 1991.2 * 2.3 / 1.392
    vmax2gmdz <- fixed(0.0481081); label("Midazolam (victim) gut-wall non-CYP3A4 V_max,2^g (umol/L/h)")  # Eq 21 line 3 from S2 Table CYP fractions and amounts
    rki_mdz <- fixed(0); label("Midazolam (victim) reciprocal competitive inhibition constant 1/K_i (L/umol)")  # Midazolam row of Table 6 column 'K_i' = +Inf (not a reversible inhibitor), entered as 0
    kinact_mdz <- fixed(0); label("Midazolam (victim) maximal CYP3A4 inactivation rate k_inact (1/h)")  # Midazolam row of Table 6 column 'k_inact'
    rkii_mdz <- fixed(0); label("Midazolam (victim) reciprocal inactivation constant 1/K_I (L/umol)")  # Midazolam row of Table 6 column 'K_I' = +Inf (not a mechanism-based inhibitor), entered as 0
    fimax_mdz <- fixed(1); label("Midazolam (victim) maximal CYP3A4 induction fold FI_max (unitless)")  # Midazolam row of Table 6 column 'FI_max'
    rec50_mdz <- fixed(0); label("Midazolam (victim) reciprocal induction potency 1/EC_50* (L/umol)")  # Midazolam row of Table 6 column 'EC_50*' (the permeability- and f_u,inc-corrected value) = +Inf (not an inducer), entered as 0
    fa_mdz <- fixed(1); label("Midazolam (victim) fraction absorbed (fraction)")  # Midazolam row of Table 7 column 'F_a'
    ka_mdz <- fixed(1.16); label("Midazolam (victim) first-order absorption rate constant (1/h)")  # Midazolam row of Table 7 column 'k_a'
    q_enterocyte_portal_vein_mdz <- fixed(15.44); label("Midazolam (victim) hybrid enterocyte-to-portal-vein flow Q_g (L/h)")  # Midazolam row of Table 7 column 'Q_g'
    clint_renal_mdz <- fixed(0.0421787); label("Midazolam (victim) intrinsic renal clearance (L/h)")  # Eq 22 from Table 3 CL_R = 0.09

    # ---- Perpetrator, default ketoconazole ----
    fu_blood_perp <- fixed(0.0136); label("Perpetrator, default ketoconazole blood fraction unbound (fraction)")  # ketoconazole row of Table 4 column 'f_u^b'
    fu_hepatocyte_perp <- fixed(0.0075); label("Perpetrator, default ketoconazole hepatocyte fraction unbound (fraction)")  # ketoconazole row of Table 4 column 'f_u^h'
    fu_gut_wall_perp <- fixed(0.0048); label("Perpetrator, default ketoconazole gut-wall fraction unbound (fraction)")  # ketoconazole row of Table 4 column 'f_u^gw'
    rbp_perp <- fixed(0.7); label("Perpetrator, default ketoconazole blood-to-plasma ratio (unitless)")  # ketoconazole row of Table 4 column 'R_BP'
    kp_remainder_perp <- fixed(1.75); label("Perpetrator, default ketoconazole rest-of-body-to-plasma partition coefficient (unitless)")  # ketoconazole row of Table 5 column 'K_p,RB'
    kp_kidney_perp <- fixed(1.01); label("Perpetrator, default ketoconazole kidney-to-plasma partition coefficient (unitless)")  # ketoconazole row of Table 5 column 'K_p,Kidney'
    kp_lung_perp <- fixed(0.39); label("Perpetrator, default ketoconazole lung-to-plasma partition coefficient (unitless)")  # ketoconazole row of Table 5 column 'K_p,Lungs'
    perm_perp <- fixed(36000); label("Perpetrator, default ketoconazole hepatocyte membrane permeability (um/h)")  # ketoconazole row of Table 7 column 'P'
    km2_perp <- fixed(1.52); label("Perpetrator, default ketoconazole Michaelis constant of the non-CYP3A4 pathway K_m,2 (umol/L)")  # ketoconazole row of Table 3 column 'K_m'
    rkm1_perp <- fixed(0); label("Perpetrator, default ketoconazole reciprocal CYP3A4 Michaelis constant 1/K_m,1 (L/umol)")  # ketoconazole row of Table 3 'K_m' with f_m,3A4 = 0; not a CYP3A4 substrate, so K_m,1 = +Inf per the Models section note, entered as 0
    cli3a4perp <- fixed(0); label("Perpetrator, default ketoconazole CYP3A4 intrinsic clearance per unit hepatocyte volume k_cat*E_0/K_m,1 (1/h)")  # Eq 21 line 1 as f_m,3A4 * CL*_m,int / V_h = 0 * 51.46 / 1.392, Table 3 and Results V_h
    vmax2_perp <- fixed(56.192); label("Perpetrator, default ketoconazole hepatic non-CYP3A4 V_max,2 (umol/L/h)")  # Eq 21 line 2 as (1 - 0) * 51.46 * 1.52 / 1.392
    vmax2gperp <- fixed(0.0205414); label("Perpetrator, default ketoconazole gut-wall non-CYP3A4 V_max,2^g (umol/L/h)")  # Eq 21 line 3 from S2 Table CYP fractions and amounts
    rki_perp <- fixed(166.667); label("Perpetrator, default ketoconazole reciprocal competitive inhibition constant 1/K_i (L/umol)")  # ketoconazole row of Table 6 column 'K_i'
    kinact_perp <- fixed(0); label("Perpetrator, default ketoconazole maximal CYP3A4 inactivation rate k_inact (1/h)")  # ketoconazole row of Table 6 column 'k_inact'
    rkii_perp <- fixed(0); label("Perpetrator, default ketoconazole reciprocal inactivation constant 1/K_I (L/umol)")  # ketoconazole row of Table 6 column 'K_I' = +Inf (not a mechanism-based inhibitor), entered as 0
    fimax_perp <- fixed(1); label("Perpetrator, default ketoconazole maximal CYP3A4 induction fold FI_max (unitless)")  # ketoconazole row of Table 6 column 'FI_max'
    rec50_perp <- fixed(0); label("Perpetrator, default ketoconazole reciprocal induction potency 1/EC_50* (L/umol)")  # ketoconazole row of Table 6 column 'EC_50*' (the permeability- and f_u,inc-corrected value) = +Inf (not an inducer), entered as 0
    fa_perp <- fixed(1); label("Perpetrator, default ketoconazole fraction absorbed (fraction)")  # ketoconazole row of Table 7 column 'F_a'
    ka_perp <- fixed(1); label("Perpetrator, default ketoconazole first-order absorption rate constant (1/h)")  # ketoconazole row of Table 7 column 'k_a'
    q_enterocyte_portal_vein_perp <- fixed(23.34); label("Perpetrator, default ketoconazole hybrid enterocyte-to-portal-vein flow Q_g (L/h)")  # ketoconazole row of Table 7 column 'Q_g'
    clint_renal_perp <- fixed(0); label("Perpetrator, default ketoconazole intrinsic renal clearance (L/h)")  # Eq 22 from Table 3 CL_R = 0

  })

  model({
    # =====================================================================
    # 1. LOBULE MESH (Fig 1C algorithm; S1 Code PathLength.m)
    #    5 sinusoid levels of length 344.8/185.3/92.5/46.0/22.5 um (Table 8), total 691.1 um,
    #    discretised into 20 equal intervals (21 nodes) by the method of lines.
    #    vb<k> / vh<k> are the blood / hepatocyte volumes (L) of node k and
    #    sx<k> its blood-hepatocyte exchange area (dm^2) x 1e-5, so that
    #    sx<k> * P (um/h) is a permeability clearance in L/h. The node values
    #    are the Fig 1C algorithm's profile rescaled to the paper's published
    #    totals: V_b = 283 mL, V_h = 1392 mL, S_ex = 10046 dm^2 (Results).
    #    Because flow is conserved across levels, vb<k> * v(x_k) / dx equals
    #    the whole-liver flow qLiv at every node, so the advection term below
    #    needs no per-node velocity constant.
    vb1 <- 0.031079099; vh1 <- 0.12297867; sx1 <- 0.0099121469  # level 1, x = 0.0 um
    vb2 <- 0.028725302; vh2 <- 0.11790933; sx2 <- 0.0093205385  # level 1, x = 34.6 um
    vb3 <- 0.026371505; vh3 <- 0.11283998; sx3 <- 0.0087289302  # level 1, x = 69.1 um
    vb4 <- 0.024017708; vh4 <- 0.10777063; sx4 <- 0.0081373218  # level 1, x = 103.7 um
    vb5 <- 0.021663911; vh5 <- 0.10270128; sx5 <- 0.0075457134  # level 1, x = 138.2 um
    vb6 <- 0.019310114; vh6 <- 0.097631927; sx6 <- 0.0069541051  # level 1, x = 172.8 um
    vb7 <- 0.016956317; vh7 <- 0.092562577; sx7 <- 0.0063624967  # level 1, x = 207.3 um
    vb8 <- 0.01460252; vh8 <- 0.087493228; sx8 <- 0.0057708883  # level 1, x = 241.9 um
    vb9 <- 0.012248723; vh9 <- 0.082423878; sx9 <- 0.00517928  # level 1, x = 276.5 um
    vb10 <- 0.0098949265; vh10 <- 0.077354529; sx10 <- 0.0045876716  # level 1, x = 311.0 um
    vb11 <- 0.016380817; vh11 <- 0.063346257; sx11 <- 0.0051692095  # level 2, x = 345.6 um
    vb12 <- 0.014024495; vh12 <- 0.058271469; sx12 <- 0.0045769664  # level 2, x = 380.1 um
    vb13 <- 0.011668173; vh13 <- 0.053196681; sx13 <- 0.0039847234  # level 2, x = 414.7 um
    vb14 <- 0.0093118504; vh14 <- 0.048121893; sx14 <- 0.0033924803  # level 2, x = 449.2 um
    vb15 <- 0.0069555282; vh15 <- 0.043047105; sx15 <- 0.0028002372  # level 2, x = 483.8 um
    vb16 <- 0.004599206; vh16 <- 0.037972317; sx16 <- 0.0022079942  # level 2, x = 518.4 um
    vb17 <- 0.0066745056; vh17 <- 0.028499132; sx17 <- 0.0022069974  # level 3, x = 552.9 um
    vb18 <- 0.0043080171; vh18 <- 0.023402449; sx18 <- 0.0016121992  # level 3, x = 587.5 um
    vb19 <- 0.0019415286; vh19 <- 0.018305766; sx19 <- 0.0010174009  # level 3, x = 622.0 um
    vb20 <- 0.0017910977; vh20 <- 0.011106204; sx20 <- 0.00072187813  # level 4, x = 656.6 um
    vb21 <- 0.00047465227; vh21 <- 0.0050647101; sx21 <- 0.000270821  # level 5, x = 691.1 um

    # =====================================================================
    # 2. SYSTEMIC BLOOD AND TISSUE CONCENTRATIONS (umol/L of blood/tissue)
    cArtM <- a_arterial / v_arterial
    cVenM <- a_venous / v_venous
    cKidM <- a_kidney / v_kidney
    cLunM <- a_lung / v_lung
    cRemM <- a_remainder / v_remainder
    cPorM <- a_portal / v_portal_vein
    cGutM <- a_gut / v_gut
    cArtP <- a_arterial_perpetrator / v_arterial
    cVenP <- a_venous_perpetrator / v_venous
    cKidP <- a_kidney_perpetrator / v_kidney
    cLunP <- a_lung_perpetrator / v_lung
    cRemP <- a_remainder_perpetrator / v_remainder
    cPorP <- a_portal_perpetrator / v_portal_vein
    cGutP <- a_gut_perpetrator / v_gut

    # Lobule inlet: flow-weighted mix of hepatic artery and portal vein (Eq 6)
    cInM <- (q_hepatic_artery * cArtM + q_portal_vein * cPorM) / (q_hepatic_artery + q_portal_vein)
    cInP <- (q_hepatic_artery * cArtP + q_portal_vein * cPorP) / (q_hepatic_artery + q_portal_vein)

    # =====================================================================
    # 3. LOBULE NODE ALGEBRA
    #    u* = unbound hepatocyte concentration; bet = sum over drugs of
    #    u * (1/K_m,1 + 1/K_i + 1/K_I) (Eq 12 denominator); ebar = free
    #    normalised enzyme E_bar (Eq 12); ind / mbi = the induction and
    #    mechanism-based-inactivation terms of Eq 12; j* = the permeation
    #    flux of Eq 4 / Eq 10; r* = the metabolic rate of Eq 10.
    cbM1 <- sinusoid_slab1 / vb1
    chM1 <- hepatocyte_slab1 / vh1
    cbP1 <- sinusoid_perpetrator_slab1 / vb1
    chP1 <- hepatocyte_perpetrator_slab1 / vh1
    uM1 <- fu_hepatocyte_mdz * chM1
    uP1 <- fu_hepatocyte_perp * chP1
    bet1 <- uM1 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP1 * (rkm1_perp + rki_perp + rkii_perp)
    ebar1 <- enzyme_liver_slab1 / (1 + bet1)
    ind1 <- (fimax_mdz - 1) * uM1 * rec50_mdz / (1 + uM1 * rec50_mdz) + (fimax_perp - 1) * uP1 * rec50_perp / (1 + uP1 * rec50_perp)
    mbi1 <- (kinact_mdz * rkii_mdz * uM1 + kinact_perp * rkii_perp * uP1) / (kdeg_liv * (1 + bet1))
    jM1 <- sx1 * perm_mdz * (fu_blood_mdz * cbM1 - uM1)
    jP1 <- sx1 * perm_perp * (fu_blood_perp * cbP1 - uP1)
    rM1 <- vh1 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar1 * uM1 + vmax2_mdz * uM1 / (km2_mdz + uM1))
    rP1 <- vh1 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar1 * uP1 + vmax2_perp * uP1 / (km2_perp + uP1))
    cbM2 <- sinusoid_slab2 / vb2
    chM2 <- hepatocyte_slab2 / vh2
    cbP2 <- sinusoid_perpetrator_slab2 / vb2
    chP2 <- hepatocyte_perpetrator_slab2 / vh2
    uM2 <- fu_hepatocyte_mdz * chM2
    uP2 <- fu_hepatocyte_perp * chP2
    bet2 <- uM2 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP2 * (rkm1_perp + rki_perp + rkii_perp)
    ebar2 <- enzyme_liver_slab2 / (1 + bet2)
    ind2 <- (fimax_mdz - 1) * uM2 * rec50_mdz / (1 + uM2 * rec50_mdz) + (fimax_perp - 1) * uP2 * rec50_perp / (1 + uP2 * rec50_perp)
    mbi2 <- (kinact_mdz * rkii_mdz * uM2 + kinact_perp * rkii_perp * uP2) / (kdeg_liv * (1 + bet2))
    jM2 <- sx2 * perm_mdz * (fu_blood_mdz * cbM2 - uM2)
    jP2 <- sx2 * perm_perp * (fu_blood_perp * cbP2 - uP2)
    rM2 <- vh2 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar2 * uM2 + vmax2_mdz * uM2 / (km2_mdz + uM2))
    rP2 <- vh2 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar2 * uP2 + vmax2_perp * uP2 / (km2_perp + uP2))
    cbM3 <- sinusoid_slab3 / vb3
    chM3 <- hepatocyte_slab3 / vh3
    cbP3 <- sinusoid_perpetrator_slab3 / vb3
    chP3 <- hepatocyte_perpetrator_slab3 / vh3
    uM3 <- fu_hepatocyte_mdz * chM3
    uP3 <- fu_hepatocyte_perp * chP3
    bet3 <- uM3 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP3 * (rkm1_perp + rki_perp + rkii_perp)
    ebar3 <- enzyme_liver_slab3 / (1 + bet3)
    ind3 <- (fimax_mdz - 1) * uM3 * rec50_mdz / (1 + uM3 * rec50_mdz) + (fimax_perp - 1) * uP3 * rec50_perp / (1 + uP3 * rec50_perp)
    mbi3 <- (kinact_mdz * rkii_mdz * uM3 + kinact_perp * rkii_perp * uP3) / (kdeg_liv * (1 + bet3))
    jM3 <- sx3 * perm_mdz * (fu_blood_mdz * cbM3 - uM3)
    jP3 <- sx3 * perm_perp * (fu_blood_perp * cbP3 - uP3)
    rM3 <- vh3 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar3 * uM3 + vmax2_mdz * uM3 / (km2_mdz + uM3))
    rP3 <- vh3 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar3 * uP3 + vmax2_perp * uP3 / (km2_perp + uP3))
    cbM4 <- sinusoid_slab4 / vb4
    chM4 <- hepatocyte_slab4 / vh4
    cbP4 <- sinusoid_perpetrator_slab4 / vb4
    chP4 <- hepatocyte_perpetrator_slab4 / vh4
    uM4 <- fu_hepatocyte_mdz * chM4
    uP4 <- fu_hepatocyte_perp * chP4
    bet4 <- uM4 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP4 * (rkm1_perp + rki_perp + rkii_perp)
    ebar4 <- enzyme_liver_slab4 / (1 + bet4)
    ind4 <- (fimax_mdz - 1) * uM4 * rec50_mdz / (1 + uM4 * rec50_mdz) + (fimax_perp - 1) * uP4 * rec50_perp / (1 + uP4 * rec50_perp)
    mbi4 <- (kinact_mdz * rkii_mdz * uM4 + kinact_perp * rkii_perp * uP4) / (kdeg_liv * (1 + bet4))
    jM4 <- sx4 * perm_mdz * (fu_blood_mdz * cbM4 - uM4)
    jP4 <- sx4 * perm_perp * (fu_blood_perp * cbP4 - uP4)
    rM4 <- vh4 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar4 * uM4 + vmax2_mdz * uM4 / (km2_mdz + uM4))
    rP4 <- vh4 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar4 * uP4 + vmax2_perp * uP4 / (km2_perp + uP4))
    cbM5 <- sinusoid_slab5 / vb5
    chM5 <- hepatocyte_slab5 / vh5
    cbP5 <- sinusoid_perpetrator_slab5 / vb5
    chP5 <- hepatocyte_perpetrator_slab5 / vh5
    uM5 <- fu_hepatocyte_mdz * chM5
    uP5 <- fu_hepatocyte_perp * chP5
    bet5 <- uM5 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP5 * (rkm1_perp + rki_perp + rkii_perp)
    ebar5 <- enzyme_liver_slab5 / (1 + bet5)
    ind5 <- (fimax_mdz - 1) * uM5 * rec50_mdz / (1 + uM5 * rec50_mdz) + (fimax_perp - 1) * uP5 * rec50_perp / (1 + uP5 * rec50_perp)
    mbi5 <- (kinact_mdz * rkii_mdz * uM5 + kinact_perp * rkii_perp * uP5) / (kdeg_liv * (1 + bet5))
    jM5 <- sx5 * perm_mdz * (fu_blood_mdz * cbM5 - uM5)
    jP5 <- sx5 * perm_perp * (fu_blood_perp * cbP5 - uP5)
    rM5 <- vh5 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar5 * uM5 + vmax2_mdz * uM5 / (km2_mdz + uM5))
    rP5 <- vh5 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar5 * uP5 + vmax2_perp * uP5 / (km2_perp + uP5))
    cbM6 <- sinusoid_slab6 / vb6
    chM6 <- hepatocyte_slab6 / vh6
    cbP6 <- sinusoid_perpetrator_slab6 / vb6
    chP6 <- hepatocyte_perpetrator_slab6 / vh6
    uM6 <- fu_hepatocyte_mdz * chM6
    uP6 <- fu_hepatocyte_perp * chP6
    bet6 <- uM6 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP6 * (rkm1_perp + rki_perp + rkii_perp)
    ebar6 <- enzyme_liver_slab6 / (1 + bet6)
    ind6 <- (fimax_mdz - 1) * uM6 * rec50_mdz / (1 + uM6 * rec50_mdz) + (fimax_perp - 1) * uP6 * rec50_perp / (1 + uP6 * rec50_perp)
    mbi6 <- (kinact_mdz * rkii_mdz * uM6 + kinact_perp * rkii_perp * uP6) / (kdeg_liv * (1 + bet6))
    jM6 <- sx6 * perm_mdz * (fu_blood_mdz * cbM6 - uM6)
    jP6 <- sx6 * perm_perp * (fu_blood_perp * cbP6 - uP6)
    rM6 <- vh6 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar6 * uM6 + vmax2_mdz * uM6 / (km2_mdz + uM6))
    rP6 <- vh6 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar6 * uP6 + vmax2_perp * uP6 / (km2_perp + uP6))
    cbM7 <- sinusoid_slab7 / vb7
    chM7 <- hepatocyte_slab7 / vh7
    cbP7 <- sinusoid_perpetrator_slab7 / vb7
    chP7 <- hepatocyte_perpetrator_slab7 / vh7
    uM7 <- fu_hepatocyte_mdz * chM7
    uP7 <- fu_hepatocyte_perp * chP7
    bet7 <- uM7 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP7 * (rkm1_perp + rki_perp + rkii_perp)
    ebar7 <- enzyme_liver_slab7 / (1 + bet7)
    ind7 <- (fimax_mdz - 1) * uM7 * rec50_mdz / (1 + uM7 * rec50_mdz) + (fimax_perp - 1) * uP7 * rec50_perp / (1 + uP7 * rec50_perp)
    mbi7 <- (kinact_mdz * rkii_mdz * uM7 + kinact_perp * rkii_perp * uP7) / (kdeg_liv * (1 + bet7))
    jM7 <- sx7 * perm_mdz * (fu_blood_mdz * cbM7 - uM7)
    jP7 <- sx7 * perm_perp * (fu_blood_perp * cbP7 - uP7)
    rM7 <- vh7 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar7 * uM7 + vmax2_mdz * uM7 / (km2_mdz + uM7))
    rP7 <- vh7 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar7 * uP7 + vmax2_perp * uP7 / (km2_perp + uP7))
    cbM8 <- sinusoid_slab8 / vb8
    chM8 <- hepatocyte_slab8 / vh8
    cbP8 <- sinusoid_perpetrator_slab8 / vb8
    chP8 <- hepatocyte_perpetrator_slab8 / vh8
    uM8 <- fu_hepatocyte_mdz * chM8
    uP8 <- fu_hepatocyte_perp * chP8
    bet8 <- uM8 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP8 * (rkm1_perp + rki_perp + rkii_perp)
    ebar8 <- enzyme_liver_slab8 / (1 + bet8)
    ind8 <- (fimax_mdz - 1) * uM8 * rec50_mdz / (1 + uM8 * rec50_mdz) + (fimax_perp - 1) * uP8 * rec50_perp / (1 + uP8 * rec50_perp)
    mbi8 <- (kinact_mdz * rkii_mdz * uM8 + kinact_perp * rkii_perp * uP8) / (kdeg_liv * (1 + bet8))
    jM8 <- sx8 * perm_mdz * (fu_blood_mdz * cbM8 - uM8)
    jP8 <- sx8 * perm_perp * (fu_blood_perp * cbP8 - uP8)
    rM8 <- vh8 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar8 * uM8 + vmax2_mdz * uM8 / (km2_mdz + uM8))
    rP8 <- vh8 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar8 * uP8 + vmax2_perp * uP8 / (km2_perp + uP8))
    cbM9 <- sinusoid_slab9 / vb9
    chM9 <- hepatocyte_slab9 / vh9
    cbP9 <- sinusoid_perpetrator_slab9 / vb9
    chP9 <- hepatocyte_perpetrator_slab9 / vh9
    uM9 <- fu_hepatocyte_mdz * chM9
    uP9 <- fu_hepatocyte_perp * chP9
    bet9 <- uM9 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP9 * (rkm1_perp + rki_perp + rkii_perp)
    ebar9 <- enzyme_liver_slab9 / (1 + bet9)
    ind9 <- (fimax_mdz - 1) * uM9 * rec50_mdz / (1 + uM9 * rec50_mdz) + (fimax_perp - 1) * uP9 * rec50_perp / (1 + uP9 * rec50_perp)
    mbi9 <- (kinact_mdz * rkii_mdz * uM9 + kinact_perp * rkii_perp * uP9) / (kdeg_liv * (1 + bet9))
    jM9 <- sx9 * perm_mdz * (fu_blood_mdz * cbM9 - uM9)
    jP9 <- sx9 * perm_perp * (fu_blood_perp * cbP9 - uP9)
    rM9 <- vh9 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar9 * uM9 + vmax2_mdz * uM9 / (km2_mdz + uM9))
    rP9 <- vh9 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar9 * uP9 + vmax2_perp * uP9 / (km2_perp + uP9))
    cbM10 <- sinusoid_slab10 / vb10
    chM10 <- hepatocyte_slab10 / vh10
    cbP10 <- sinusoid_perpetrator_slab10 / vb10
    chP10 <- hepatocyte_perpetrator_slab10 / vh10
    uM10 <- fu_hepatocyte_mdz * chM10
    uP10 <- fu_hepatocyte_perp * chP10
    bet10 <- uM10 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP10 * (rkm1_perp + rki_perp + rkii_perp)
    ebar10 <- enzyme_liver_slab10 / (1 + bet10)
    ind10 <- (fimax_mdz - 1) * uM10 * rec50_mdz / (1 + uM10 * rec50_mdz) + (fimax_perp - 1) * uP10 * rec50_perp / (1 + uP10 * rec50_perp)
    mbi10 <- (kinact_mdz * rkii_mdz * uM10 + kinact_perp * rkii_perp * uP10) / (kdeg_liv * (1 + bet10))
    jM10 <- sx10 * perm_mdz * (fu_blood_mdz * cbM10 - uM10)
    jP10 <- sx10 * perm_perp * (fu_blood_perp * cbP10 - uP10)
    rM10 <- vh10 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar10 * uM10 + vmax2_mdz * uM10 / (km2_mdz + uM10))
    rP10 <- vh10 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar10 * uP10 + vmax2_perp * uP10 / (km2_perp + uP10))
    cbM11 <- sinusoid_slab11 / vb11
    chM11 <- hepatocyte_slab11 / vh11
    cbP11 <- sinusoid_perpetrator_slab11 / vb11
    chP11 <- hepatocyte_perpetrator_slab11 / vh11
    uM11 <- fu_hepatocyte_mdz * chM11
    uP11 <- fu_hepatocyte_perp * chP11
    bet11 <- uM11 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP11 * (rkm1_perp + rki_perp + rkii_perp)
    ebar11 <- enzyme_liver_slab11 / (1 + bet11)
    ind11 <- (fimax_mdz - 1) * uM11 * rec50_mdz / (1 + uM11 * rec50_mdz) + (fimax_perp - 1) * uP11 * rec50_perp / (1 + uP11 * rec50_perp)
    mbi11 <- (kinact_mdz * rkii_mdz * uM11 + kinact_perp * rkii_perp * uP11) / (kdeg_liv * (1 + bet11))
    jM11 <- sx11 * perm_mdz * (fu_blood_mdz * cbM11 - uM11)
    jP11 <- sx11 * perm_perp * (fu_blood_perp * cbP11 - uP11)
    rM11 <- vh11 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar11 * uM11 + vmax2_mdz * uM11 / (km2_mdz + uM11))
    rP11 <- vh11 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar11 * uP11 + vmax2_perp * uP11 / (km2_perp + uP11))
    cbM12 <- sinusoid_slab12 / vb12
    chM12 <- hepatocyte_slab12 / vh12
    cbP12 <- sinusoid_perpetrator_slab12 / vb12
    chP12 <- hepatocyte_perpetrator_slab12 / vh12
    uM12 <- fu_hepatocyte_mdz * chM12
    uP12 <- fu_hepatocyte_perp * chP12
    bet12 <- uM12 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP12 * (rkm1_perp + rki_perp + rkii_perp)
    ebar12 <- enzyme_liver_slab12 / (1 + bet12)
    ind12 <- (fimax_mdz - 1) * uM12 * rec50_mdz / (1 + uM12 * rec50_mdz) + (fimax_perp - 1) * uP12 * rec50_perp / (1 + uP12 * rec50_perp)
    mbi12 <- (kinact_mdz * rkii_mdz * uM12 + kinact_perp * rkii_perp * uP12) / (kdeg_liv * (1 + bet12))
    jM12 <- sx12 * perm_mdz * (fu_blood_mdz * cbM12 - uM12)
    jP12 <- sx12 * perm_perp * (fu_blood_perp * cbP12 - uP12)
    rM12 <- vh12 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar12 * uM12 + vmax2_mdz * uM12 / (km2_mdz + uM12))
    rP12 <- vh12 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar12 * uP12 + vmax2_perp * uP12 / (km2_perp + uP12))
    cbM13 <- sinusoid_slab13 / vb13
    chM13 <- hepatocyte_slab13 / vh13
    cbP13 <- sinusoid_perpetrator_slab13 / vb13
    chP13 <- hepatocyte_perpetrator_slab13 / vh13
    uM13 <- fu_hepatocyte_mdz * chM13
    uP13 <- fu_hepatocyte_perp * chP13
    bet13 <- uM13 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP13 * (rkm1_perp + rki_perp + rkii_perp)
    ebar13 <- enzyme_liver_slab13 / (1 + bet13)
    ind13 <- (fimax_mdz - 1) * uM13 * rec50_mdz / (1 + uM13 * rec50_mdz) + (fimax_perp - 1) * uP13 * rec50_perp / (1 + uP13 * rec50_perp)
    mbi13 <- (kinact_mdz * rkii_mdz * uM13 + kinact_perp * rkii_perp * uP13) / (kdeg_liv * (1 + bet13))
    jM13 <- sx13 * perm_mdz * (fu_blood_mdz * cbM13 - uM13)
    jP13 <- sx13 * perm_perp * (fu_blood_perp * cbP13 - uP13)
    rM13 <- vh13 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar13 * uM13 + vmax2_mdz * uM13 / (km2_mdz + uM13))
    rP13 <- vh13 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar13 * uP13 + vmax2_perp * uP13 / (km2_perp + uP13))
    cbM14 <- sinusoid_slab14 / vb14
    chM14 <- hepatocyte_slab14 / vh14
    cbP14 <- sinusoid_perpetrator_slab14 / vb14
    chP14 <- hepatocyte_perpetrator_slab14 / vh14
    uM14 <- fu_hepatocyte_mdz * chM14
    uP14 <- fu_hepatocyte_perp * chP14
    bet14 <- uM14 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP14 * (rkm1_perp + rki_perp + rkii_perp)
    ebar14 <- enzyme_liver_slab14 / (1 + bet14)
    ind14 <- (fimax_mdz - 1) * uM14 * rec50_mdz / (1 + uM14 * rec50_mdz) + (fimax_perp - 1) * uP14 * rec50_perp / (1 + uP14 * rec50_perp)
    mbi14 <- (kinact_mdz * rkii_mdz * uM14 + kinact_perp * rkii_perp * uP14) / (kdeg_liv * (1 + bet14))
    jM14 <- sx14 * perm_mdz * (fu_blood_mdz * cbM14 - uM14)
    jP14 <- sx14 * perm_perp * (fu_blood_perp * cbP14 - uP14)
    rM14 <- vh14 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar14 * uM14 + vmax2_mdz * uM14 / (km2_mdz + uM14))
    rP14 <- vh14 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar14 * uP14 + vmax2_perp * uP14 / (km2_perp + uP14))
    cbM15 <- sinusoid_slab15 / vb15
    chM15 <- hepatocyte_slab15 / vh15
    cbP15 <- sinusoid_perpetrator_slab15 / vb15
    chP15 <- hepatocyte_perpetrator_slab15 / vh15
    uM15 <- fu_hepatocyte_mdz * chM15
    uP15 <- fu_hepatocyte_perp * chP15
    bet15 <- uM15 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP15 * (rkm1_perp + rki_perp + rkii_perp)
    ebar15 <- enzyme_liver_slab15 / (1 + bet15)
    ind15 <- (fimax_mdz - 1) * uM15 * rec50_mdz / (1 + uM15 * rec50_mdz) + (fimax_perp - 1) * uP15 * rec50_perp / (1 + uP15 * rec50_perp)
    mbi15 <- (kinact_mdz * rkii_mdz * uM15 + kinact_perp * rkii_perp * uP15) / (kdeg_liv * (1 + bet15))
    jM15 <- sx15 * perm_mdz * (fu_blood_mdz * cbM15 - uM15)
    jP15 <- sx15 * perm_perp * (fu_blood_perp * cbP15 - uP15)
    rM15 <- vh15 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar15 * uM15 + vmax2_mdz * uM15 / (km2_mdz + uM15))
    rP15 <- vh15 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar15 * uP15 + vmax2_perp * uP15 / (km2_perp + uP15))
    cbM16 <- sinusoid_slab16 / vb16
    chM16 <- hepatocyte_slab16 / vh16
    cbP16 <- sinusoid_perpetrator_slab16 / vb16
    chP16 <- hepatocyte_perpetrator_slab16 / vh16
    uM16 <- fu_hepatocyte_mdz * chM16
    uP16 <- fu_hepatocyte_perp * chP16
    bet16 <- uM16 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP16 * (rkm1_perp + rki_perp + rkii_perp)
    ebar16 <- enzyme_liver_slab16 / (1 + bet16)
    ind16 <- (fimax_mdz - 1) * uM16 * rec50_mdz / (1 + uM16 * rec50_mdz) + (fimax_perp - 1) * uP16 * rec50_perp / (1 + uP16 * rec50_perp)
    mbi16 <- (kinact_mdz * rkii_mdz * uM16 + kinact_perp * rkii_perp * uP16) / (kdeg_liv * (1 + bet16))
    jM16 <- sx16 * perm_mdz * (fu_blood_mdz * cbM16 - uM16)
    jP16 <- sx16 * perm_perp * (fu_blood_perp * cbP16 - uP16)
    rM16 <- vh16 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar16 * uM16 + vmax2_mdz * uM16 / (km2_mdz + uM16))
    rP16 <- vh16 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar16 * uP16 + vmax2_perp * uP16 / (km2_perp + uP16))
    cbM17 <- sinusoid_slab17 / vb17
    chM17 <- hepatocyte_slab17 / vh17
    cbP17 <- sinusoid_perpetrator_slab17 / vb17
    chP17 <- hepatocyte_perpetrator_slab17 / vh17
    uM17 <- fu_hepatocyte_mdz * chM17
    uP17 <- fu_hepatocyte_perp * chP17
    bet17 <- uM17 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP17 * (rkm1_perp + rki_perp + rkii_perp)
    ebar17 <- enzyme_liver_slab17 / (1 + bet17)
    ind17 <- (fimax_mdz - 1) * uM17 * rec50_mdz / (1 + uM17 * rec50_mdz) + (fimax_perp - 1) * uP17 * rec50_perp / (1 + uP17 * rec50_perp)
    mbi17 <- (kinact_mdz * rkii_mdz * uM17 + kinact_perp * rkii_perp * uP17) / (kdeg_liv * (1 + bet17))
    jM17 <- sx17 * perm_mdz * (fu_blood_mdz * cbM17 - uM17)
    jP17 <- sx17 * perm_perp * (fu_blood_perp * cbP17 - uP17)
    rM17 <- vh17 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar17 * uM17 + vmax2_mdz * uM17 / (km2_mdz + uM17))
    rP17 <- vh17 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar17 * uP17 + vmax2_perp * uP17 / (km2_perp + uP17))
    cbM18 <- sinusoid_slab18 / vb18
    chM18 <- hepatocyte_slab18 / vh18
    cbP18 <- sinusoid_perpetrator_slab18 / vb18
    chP18 <- hepatocyte_perpetrator_slab18 / vh18
    uM18 <- fu_hepatocyte_mdz * chM18
    uP18 <- fu_hepatocyte_perp * chP18
    bet18 <- uM18 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP18 * (rkm1_perp + rki_perp + rkii_perp)
    ebar18 <- enzyme_liver_slab18 / (1 + bet18)
    ind18 <- (fimax_mdz - 1) * uM18 * rec50_mdz / (1 + uM18 * rec50_mdz) + (fimax_perp - 1) * uP18 * rec50_perp / (1 + uP18 * rec50_perp)
    mbi18 <- (kinact_mdz * rkii_mdz * uM18 + kinact_perp * rkii_perp * uP18) / (kdeg_liv * (1 + bet18))
    jM18 <- sx18 * perm_mdz * (fu_blood_mdz * cbM18 - uM18)
    jP18 <- sx18 * perm_perp * (fu_blood_perp * cbP18 - uP18)
    rM18 <- vh18 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar18 * uM18 + vmax2_mdz * uM18 / (km2_mdz + uM18))
    rP18 <- vh18 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar18 * uP18 + vmax2_perp * uP18 / (km2_perp + uP18))
    cbM19 <- sinusoid_slab19 / vb19
    chM19 <- hepatocyte_slab19 / vh19
    cbP19 <- sinusoid_perpetrator_slab19 / vb19
    chP19 <- hepatocyte_perpetrator_slab19 / vh19
    uM19 <- fu_hepatocyte_mdz * chM19
    uP19 <- fu_hepatocyte_perp * chP19
    bet19 <- uM19 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP19 * (rkm1_perp + rki_perp + rkii_perp)
    ebar19 <- enzyme_liver_slab19 / (1 + bet19)
    ind19 <- (fimax_mdz - 1) * uM19 * rec50_mdz / (1 + uM19 * rec50_mdz) + (fimax_perp - 1) * uP19 * rec50_perp / (1 + uP19 * rec50_perp)
    mbi19 <- (kinact_mdz * rkii_mdz * uM19 + kinact_perp * rkii_perp * uP19) / (kdeg_liv * (1 + bet19))
    jM19 <- sx19 * perm_mdz * (fu_blood_mdz * cbM19 - uM19)
    jP19 <- sx19 * perm_perp * (fu_blood_perp * cbP19 - uP19)
    rM19 <- vh19 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar19 * uM19 + vmax2_mdz * uM19 / (km2_mdz + uM19))
    rP19 <- vh19 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar19 * uP19 + vmax2_perp * uP19 / (km2_perp + uP19))
    cbM20 <- sinusoid_slab20 / vb20
    chM20 <- hepatocyte_slab20 / vh20
    cbP20 <- sinusoid_perpetrator_slab20 / vb20
    chP20 <- hepatocyte_perpetrator_slab20 / vh20
    uM20 <- fu_hepatocyte_mdz * chM20
    uP20 <- fu_hepatocyte_perp * chP20
    bet20 <- uM20 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP20 * (rkm1_perp + rki_perp + rkii_perp)
    ebar20 <- enzyme_liver_slab20 / (1 + bet20)
    ind20 <- (fimax_mdz - 1) * uM20 * rec50_mdz / (1 + uM20 * rec50_mdz) + (fimax_perp - 1) * uP20 * rec50_perp / (1 + uP20 * rec50_perp)
    mbi20 <- (kinact_mdz * rkii_mdz * uM20 + kinact_perp * rkii_perp * uP20) / (kdeg_liv * (1 + bet20))
    jM20 <- sx20 * perm_mdz * (fu_blood_mdz * cbM20 - uM20)
    jP20 <- sx20 * perm_perp * (fu_blood_perp * cbP20 - uP20)
    rM20 <- vh20 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar20 * uM20 + vmax2_mdz * uM20 / (km2_mdz + uM20))
    rP20 <- vh20 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar20 * uP20 + vmax2_perp * uP20 / (km2_perp + uP20))
    cbM21 <- sinusoid_slab21 / vb21
    chM21 <- hepatocyte_slab21 / vh21
    cbP21 <- sinusoid_perpetrator_slab21 / vb21
    chP21 <- hepatocyte_perpetrator_slab21 / vh21
    uM21 <- fu_hepatocyte_mdz * chM21
    uP21 <- fu_hepatocyte_perp * chP21
    bet21 <- uM21 * (rkm1_mdz + rki_mdz + rkii_mdz) + uP21 * (rkm1_perp + rki_perp + rkii_perp)
    ebar21 <- enzyme_liver_slab21 / (1 + bet21)
    ind21 <- (fimax_mdz - 1) * uM21 * rec50_mdz / (1 + uM21 * rec50_mdz) + (fimax_perp - 1) * uP21 * rec50_perp / (1 + uP21 * rec50_perp)
    mbi21 <- (kinact_mdz * rkii_mdz * uM21 + kinact_perp * rkii_perp * uP21) / (kdeg_liv * (1 + bet21))
    jM21 <- sx21 * perm_mdz * (fu_blood_mdz * cbM21 - uM21)
    jP21 <- sx21 * perm_perp * (fu_blood_perp * cbP21 - uP21)
    rM21 <- vh21 * ((cli3a4mdz + kinact_mdz * rkii_mdz * e0liv) * ebar21 * uM21 + vmax2_mdz * uM21 / (km2_mdz + uM21))
    rP21 <- vh21 * ((cli3a4perp + kinact_perp * rkii_perp * e0liv) * ebar21 * uP21 + vmax2_perp * uP21 / (km2_perp + uP21))

    # =====================================================================
    # 4. GUT WALL (Eq 18) -- one well-stirred enterocyte pool per drug
    ugM <- fu_gut_wall_mdz * cGutM
    ugP <- fu_gut_wall_perp * cGutP
    betg <- ugM * (rkm1_mdz + rki_mdz + rkii_mdz) + ugP * (rkm1_perp + rki_perp + rkii_perp)
    ebarg <- enzyme_gut / (1 + betg)
    indg <- (fimax_mdz - 1) * ugM * rec50_mdz / (1 + ugM * rec50_mdz) + (fimax_perp - 1) * ugP * rec50_perp / (1 + ugP * rec50_perp)
    mbig <- (kinact_mdz * rkii_mdz * ugM + kinact_perp * rkii_perp * ugP) / (kdeg_gut * (1 + betg))
    rgM <- v_gut * ((cli3a4mdz * e0gut / e0liv + kinact_mdz * rkii_mdz * e0gut) * ebarg * ugM + vmax2gmdz * ugM / (km2_mdz + ugM))
    rgP <- v_gut * ((cli3a4perp * e0gut / e0liv + kinact_perp * rkii_perp * e0gut) * ebarg * ugP + vmax2gperp * ugP / (km2_perp + ugP))

    # =====================================================================
    # 5. ODE SYSTEM
    # 5a. Absorption -- the analytical dose sum of Eq 18 written as a depot
    #     state, which is algebraically identical and lets rxode2 handle the
    #     dosing records.
    d/dt(depot) <- -ka_mdz * depot
    d/dt(depot_perpetrator) <- -ka_perp * depot_perpetrator
    f(depot) <- fa_mdz
    f(depot_perpetrator) <- fa_perp

    # 5b. Gut wall and portal vein (Eq 18, Eq 19)
    d/dt(a_gut) <- ka_mdz * depot - rgM - q_enterocyte_portal_vein_mdz * ugM
    d/dt(a_gut_perpetrator) <- ka_perp * depot_perpetrator - rgP - q_enterocyte_portal_vein_perp * ugP
    d/dt(a_portal) <- q_portal_vein * (cArtM - cPorM) + q_enterocyte_portal_vein_mdz * ugM
    d/dt(a_portal_perpetrator) <- q_portal_vein * (cArtP - cPorP) + q_enterocyte_portal_vein_perp * ugP
    d/dt(enzyme_gut) <- kdeg_gut * (1 + indg - enzyme_gut * (1 + mbig))

    # 5c. Liver lobule (Eq 4 blood, Eq 10 hepatocytes, Eq 12 enzyme).
    #     Advection is the upwind scheme of S1 Code f1_Mat; node 1 takes the
    #     inlet boundary condition C_0(t) of Eq 6.
    d/dt(sinusoid_slab1) <- q_liver * (cInM - cbM1) - jM1
    d/dt(sinusoid_perpetrator_slab1) <- q_liver * (cInP - cbP1) - jP1
    d/dt(hepatocyte_slab1) <- jM1 - rM1
    d/dt(hepatocyte_perpetrator_slab1) <- jP1 - rP1
    d/dt(enzyme_liver_slab1) <- kdeg_liv * (1 + ind1 - enzyme_liver_slab1 * (1 + mbi1))
    d/dt(sinusoid_slab2) <- q_liver * (cbM1 - cbM2) - jM2
    d/dt(sinusoid_perpetrator_slab2) <- q_liver * (cbP1 - cbP2) - jP2
    d/dt(hepatocyte_slab2) <- jM2 - rM2
    d/dt(hepatocyte_perpetrator_slab2) <- jP2 - rP2
    d/dt(enzyme_liver_slab2) <- kdeg_liv * (1 + ind2 - enzyme_liver_slab2 * (1 + mbi2))
    d/dt(sinusoid_slab3) <- q_liver * (cbM2 - cbM3) - jM3
    d/dt(sinusoid_perpetrator_slab3) <- q_liver * (cbP2 - cbP3) - jP3
    d/dt(hepatocyte_slab3) <- jM3 - rM3
    d/dt(hepatocyte_perpetrator_slab3) <- jP3 - rP3
    d/dt(enzyme_liver_slab3) <- kdeg_liv * (1 + ind3 - enzyme_liver_slab3 * (1 + mbi3))
    d/dt(sinusoid_slab4) <- q_liver * (cbM3 - cbM4) - jM4
    d/dt(sinusoid_perpetrator_slab4) <- q_liver * (cbP3 - cbP4) - jP4
    d/dt(hepatocyte_slab4) <- jM4 - rM4
    d/dt(hepatocyte_perpetrator_slab4) <- jP4 - rP4
    d/dt(enzyme_liver_slab4) <- kdeg_liv * (1 + ind4 - enzyme_liver_slab4 * (1 + mbi4))
    d/dt(sinusoid_slab5) <- q_liver * (cbM4 - cbM5) - jM5
    d/dt(sinusoid_perpetrator_slab5) <- q_liver * (cbP4 - cbP5) - jP5
    d/dt(hepatocyte_slab5) <- jM5 - rM5
    d/dt(hepatocyte_perpetrator_slab5) <- jP5 - rP5
    d/dt(enzyme_liver_slab5) <- kdeg_liv * (1 + ind5 - enzyme_liver_slab5 * (1 + mbi5))
    d/dt(sinusoid_slab6) <- q_liver * (cbM5 - cbM6) - jM6
    d/dt(sinusoid_perpetrator_slab6) <- q_liver * (cbP5 - cbP6) - jP6
    d/dt(hepatocyte_slab6) <- jM6 - rM6
    d/dt(hepatocyte_perpetrator_slab6) <- jP6 - rP6
    d/dt(enzyme_liver_slab6) <- kdeg_liv * (1 + ind6 - enzyme_liver_slab6 * (1 + mbi6))
    d/dt(sinusoid_slab7) <- q_liver * (cbM6 - cbM7) - jM7
    d/dt(sinusoid_perpetrator_slab7) <- q_liver * (cbP6 - cbP7) - jP7
    d/dt(hepatocyte_slab7) <- jM7 - rM7
    d/dt(hepatocyte_perpetrator_slab7) <- jP7 - rP7
    d/dt(enzyme_liver_slab7) <- kdeg_liv * (1 + ind7 - enzyme_liver_slab7 * (1 + mbi7))
    d/dt(sinusoid_slab8) <- q_liver * (cbM7 - cbM8) - jM8
    d/dt(sinusoid_perpetrator_slab8) <- q_liver * (cbP7 - cbP8) - jP8
    d/dt(hepatocyte_slab8) <- jM8 - rM8
    d/dt(hepatocyte_perpetrator_slab8) <- jP8 - rP8
    d/dt(enzyme_liver_slab8) <- kdeg_liv * (1 + ind8 - enzyme_liver_slab8 * (1 + mbi8))
    d/dt(sinusoid_slab9) <- q_liver * (cbM8 - cbM9) - jM9
    d/dt(sinusoid_perpetrator_slab9) <- q_liver * (cbP8 - cbP9) - jP9
    d/dt(hepatocyte_slab9) <- jM9 - rM9
    d/dt(hepatocyte_perpetrator_slab9) <- jP9 - rP9
    d/dt(enzyme_liver_slab9) <- kdeg_liv * (1 + ind9 - enzyme_liver_slab9 * (1 + mbi9))
    d/dt(sinusoid_slab10) <- q_liver * (cbM9 - cbM10) - jM10
    d/dt(sinusoid_perpetrator_slab10) <- q_liver * (cbP9 - cbP10) - jP10
    d/dt(hepatocyte_slab10) <- jM10 - rM10
    d/dt(hepatocyte_perpetrator_slab10) <- jP10 - rP10
    d/dt(enzyme_liver_slab10) <- kdeg_liv * (1 + ind10 - enzyme_liver_slab10 * (1 + mbi10))
    d/dt(sinusoid_slab11) <- q_liver * (cbM10 - cbM11) - jM11
    d/dt(sinusoid_perpetrator_slab11) <- q_liver * (cbP10 - cbP11) - jP11
    d/dt(hepatocyte_slab11) <- jM11 - rM11
    d/dt(hepatocyte_perpetrator_slab11) <- jP11 - rP11
    d/dt(enzyme_liver_slab11) <- kdeg_liv * (1 + ind11 - enzyme_liver_slab11 * (1 + mbi11))
    d/dt(sinusoid_slab12) <- q_liver * (cbM11 - cbM12) - jM12
    d/dt(sinusoid_perpetrator_slab12) <- q_liver * (cbP11 - cbP12) - jP12
    d/dt(hepatocyte_slab12) <- jM12 - rM12
    d/dt(hepatocyte_perpetrator_slab12) <- jP12 - rP12
    d/dt(enzyme_liver_slab12) <- kdeg_liv * (1 + ind12 - enzyme_liver_slab12 * (1 + mbi12))
    d/dt(sinusoid_slab13) <- q_liver * (cbM12 - cbM13) - jM13
    d/dt(sinusoid_perpetrator_slab13) <- q_liver * (cbP12 - cbP13) - jP13
    d/dt(hepatocyte_slab13) <- jM13 - rM13
    d/dt(hepatocyte_perpetrator_slab13) <- jP13 - rP13
    d/dt(enzyme_liver_slab13) <- kdeg_liv * (1 + ind13 - enzyme_liver_slab13 * (1 + mbi13))
    d/dt(sinusoid_slab14) <- q_liver * (cbM13 - cbM14) - jM14
    d/dt(sinusoid_perpetrator_slab14) <- q_liver * (cbP13 - cbP14) - jP14
    d/dt(hepatocyte_slab14) <- jM14 - rM14
    d/dt(hepatocyte_perpetrator_slab14) <- jP14 - rP14
    d/dt(enzyme_liver_slab14) <- kdeg_liv * (1 + ind14 - enzyme_liver_slab14 * (1 + mbi14))
    d/dt(sinusoid_slab15) <- q_liver * (cbM14 - cbM15) - jM15
    d/dt(sinusoid_perpetrator_slab15) <- q_liver * (cbP14 - cbP15) - jP15
    d/dt(hepatocyte_slab15) <- jM15 - rM15
    d/dt(hepatocyte_perpetrator_slab15) <- jP15 - rP15
    d/dt(enzyme_liver_slab15) <- kdeg_liv * (1 + ind15 - enzyme_liver_slab15 * (1 + mbi15))
    d/dt(sinusoid_slab16) <- q_liver * (cbM15 - cbM16) - jM16
    d/dt(sinusoid_perpetrator_slab16) <- q_liver * (cbP15 - cbP16) - jP16
    d/dt(hepatocyte_slab16) <- jM16 - rM16
    d/dt(hepatocyte_perpetrator_slab16) <- jP16 - rP16
    d/dt(enzyme_liver_slab16) <- kdeg_liv * (1 + ind16 - enzyme_liver_slab16 * (1 + mbi16))
    d/dt(sinusoid_slab17) <- q_liver * (cbM16 - cbM17) - jM17
    d/dt(sinusoid_perpetrator_slab17) <- q_liver * (cbP16 - cbP17) - jP17
    d/dt(hepatocyte_slab17) <- jM17 - rM17
    d/dt(hepatocyte_perpetrator_slab17) <- jP17 - rP17
    d/dt(enzyme_liver_slab17) <- kdeg_liv * (1 + ind17 - enzyme_liver_slab17 * (1 + mbi17))
    d/dt(sinusoid_slab18) <- q_liver * (cbM17 - cbM18) - jM18
    d/dt(sinusoid_perpetrator_slab18) <- q_liver * (cbP17 - cbP18) - jP18
    d/dt(hepatocyte_slab18) <- jM18 - rM18
    d/dt(hepatocyte_perpetrator_slab18) <- jP18 - rP18
    d/dt(enzyme_liver_slab18) <- kdeg_liv * (1 + ind18 - enzyme_liver_slab18 * (1 + mbi18))
    d/dt(sinusoid_slab19) <- q_liver * (cbM18 - cbM19) - jM19
    d/dt(sinusoid_perpetrator_slab19) <- q_liver * (cbP18 - cbP19) - jP19
    d/dt(hepatocyte_slab19) <- jM19 - rM19
    d/dt(hepatocyte_perpetrator_slab19) <- jP19 - rP19
    d/dt(enzyme_liver_slab19) <- kdeg_liv * (1 + ind19 - enzyme_liver_slab19 * (1 + mbi19))
    d/dt(sinusoid_slab20) <- q_liver * (cbM19 - cbM20) - jM20
    d/dt(sinusoid_perpetrator_slab20) <- q_liver * (cbP19 - cbP20) - jP20
    d/dt(hepatocyte_slab20) <- jM20 - rM20
    d/dt(hepatocyte_perpetrator_slab20) <- jP20 - rP20
    d/dt(enzyme_liver_slab20) <- kdeg_liv * (1 + ind20 - enzyme_liver_slab20 * (1 + mbi20))
    d/dt(sinusoid_slab21) <- q_liver * (cbM20 - cbM21) - jM21
    d/dt(sinusoid_perpetrator_slab21) <- q_liver * (cbP20 - cbP21) - jP21
    d/dt(hepatocyte_slab21) <- jM21 - rM21
    d/dt(hepatocyte_perpetrator_slab21) <- jP21 - rP21
    d/dt(enzyme_liver_slab21) <- kdeg_liv * (1 + ind21 - enzyme_liver_slab21 * (1 + mbi21))

    # 5d. Systemic compartments (Eq 13-17). The liver outlet is the blood
    #     concentration at the last lobule node (node 21).
    d/dt(a_arterial) <- q_total * (cLunM * rbp_mdz / kp_lung_mdz - cArtM)
    d/dt(a_arterial_perpetrator) <- q_total * (cLunP * rbp_perp / kp_lung_perp - cArtP)
    d/dt(a_venous) <- q_liver * cbM21 + q_kidney * cKidM * rbp_mdz / kp_kidney_mdz + q_remainder * cRemM * rbp_mdz / kp_remainder_mdz - q_total * cVenM
    d/dt(a_venous_perpetrator) <- q_liver * cbP21 + q_kidney * cKidP * rbp_perp / kp_kidney_perp + q_remainder * cRemP * rbp_perp / kp_remainder_perp - q_total * cVenP
    d/dt(a_kidney) <- q_kidney * (cArtM - cKidM * rbp_mdz / kp_kidney_mdz) - clint_renal_mdz * cKidM
    d/dt(a_kidney_perpetrator) <- q_kidney * (cArtP - cKidP * rbp_perp / kp_kidney_perp) - clint_renal_perp * cKidP
    d/dt(a_lung) <- q_total * (cVenM - cLunM * rbp_mdz / kp_lung_mdz)
    d/dt(a_lung_perpetrator) <- q_total * (cVenP - cLunP * rbp_perp / kp_lung_perp)
    d/dt(a_remainder) <- q_remainder * (cArtM - cRemM * rbp_mdz / kp_remainder_mdz)
    d/dt(a_remainder_perpetrator) <- q_remainder * (cArtP - cRemP * rbp_perp / kp_remainder_perp)

    # 5e. Enzyme states start at their basal level (Eq 12 normalisation)
    enzyme_gut(0) <- 1
    enzyme_liver_slab1(0) <- 1
    enzyme_liver_slab2(0) <- 1
    enzyme_liver_slab3(0) <- 1
    enzyme_liver_slab4(0) <- 1
    enzyme_liver_slab5(0) <- 1
    enzyme_liver_slab6(0) <- 1
    enzyme_liver_slab7(0) <- 1
    enzyme_liver_slab8(0) <- 1
    enzyme_liver_slab9(0) <- 1
    enzyme_liver_slab10(0) <- 1
    enzyme_liver_slab11(0) <- 1
    enzyme_liver_slab12(0) <- 1
    enzyme_liver_slab13(0) <- 1
    enzyme_liver_slab14(0) <- 1
    enzyme_liver_slab15(0) <- 1
    enzyme_liver_slab16(0) <- 1
    enzyme_liver_slab17(0) <- 1
    enzyme_liver_slab18(0) <- 1
    enzyme_liver_slab19(0) <- 1
    enzyme_liver_slab20(0) <- 1
    enzyme_liver_slab21(0) <- 1

    # =====================================================================
    # 6. OBSERVATION -- midazolam PLASMA concentration (umol/L). The
    #    systemic states hold BLOOD concentrations, so divide by R_BP.
    Cpp <- cVenP / rbp_perp
    Cc <- cVenM / rbp_mdz
  })
}
