Shi_2022_methadone_rcyp <- function() {
  description <- paste(
    "PBK (whole-body, flow-limited, Berkeley Madonna). Human",
    "physiologically based kinetic model for the two methadone",
    "enantiomers (R- and S-methadone) dosed orally, predicting the",
    "unbound steady-state Cmax in the heart venous blood that drives",
    "methadone-induced QTc prolongation. This variant (rCYP) builds",
    "hepatic metabolism from recombinant-CYP kinetics for the three",
    "enzymes that metabolise methadone (CYP2B6, CYP2C19, CYP3A4): each",
    "enzyme's Supersome Vmax is scaled to the liver with an inter-system",
    "extrapolation factor (ISEF) and a hepatic CYP abundance, and the two",
    "enantiomers are metabolised by the deposited two-substrate,",
    "two-site enantiomeric-interaction rate law (homotropic and",
    "heterotropic binding), which couples R- and S-methadone in the",
    "liver. The whole-body structure (gut, fat, slowly- and",
    "richly-perfused tissue, liver, kidney, heart, lung, arterial and",
    "venous blood) is identical to its sibling Shi_2022_methadone_hlm,",
    "which instead uses lumped human-liver-microsome Michaelis-Menten",
    "metabolism; the paper reports the two give near-identical blood",
    "kinetics. Default parameters are the average Caucasian with the",
    "extensive-metaboliser CYP2B6 abundance; the Chinese and",
    "poor-metaboliser parameter sets (Tables 1/S4/S8) are ini() overrides",
    "shown in the vignette. Deterministic: the inter-individual and",
    "inter-ethnic variability is carried in a Monte Carlo layer over CYP",
    "abundance, body weight, fraction absorbed and fraction unbound,",
    "reproduced in the vignette rather than as between-subject random",
    "effects.",
    sep = " "
  )
  reference <- paste(
    "Shi M, Dong Y, Bouwmeester H, Rietjens IMCM, Strikwold M. In",
    "vitro-in silico-based prediction of inter-individual and",
    "inter-ethnic variations in the dose-dependent cardiotoxicity of R-",
    "and S-methadone in humans. Arch Toxicol. 2022;96(8):2361-2380.",
    "doi:10.1007/s00204-022-03309-y. PMID:35604418; PMCID:PMC9217890.",
    "Whole-body structure, physiological, physicochemical and absorption",
    "parameters: supplementary materials 1 (Tables S4, S5) and the",
    "deposited Berkeley Madonna code (supplementary materials 2), which",
    "is the authoritative implementation (the active metabolism form is",
    "the enantiomeric-interaction rate law; the commented alternative is",
    "plain Michaelis-Menten) and outranks the printed text where they",
    "differ. Recombinant-CYP Vmax/Km, ISEF, hepatic CYP abundances and",
    "the homotropic/heterotropic interaction factors: Table 1, Tables",
    "S2/S8 and Totah et al. 2007. The PBK backbone was adapted from Shi",
    "et al. 2020a (Arch Toxicol 94:2485-2500).",
    sep = " "
  )
  vignette <- "Shi_2022_methadone"
  paper_specific_parameters <- c(
    "abund_cyp2b6",
    "a2c19",
    "plu_r",
    "rcl_r",
    "vm2b6_r",
    "vm3a4_r",
    "vm2c19_r",
    "km2b6_r",
    "km3a4_r",
    "km2c19_r",
    "isef2b6_r",
    "isef3a4_r",
    "isef2c19_r",
    "plu_s",
    "rcl_s",
    "vm2b6_s",
    "vm3a4_s",
    "vm2c19_s",
    "km2b6_s",
    "km3a4_s",
    "km2c19_s",
    "isef2b6_s",
    "isef3a4_s",
    "isef2c19_s",
    "ah2b6",
    "bh2b6",
    "ah3a4",
    "bh3a4",
    "ah2c19",
    "bh2c19"
  )

  units <- list(
    time = "h (30 once-daily oral doses; steady state reached by day 30 = 720 h)",
    dosing = paste(
      "umol of one enantiomer into the gut lumen (compartment agi_r or",
      "agi_s). A daily oral dose of D mg of the enantiomer is",
      "amt = 1000 * D / MW umol (MW 309.4 g/mol -> 30 mg = 96.96 umol);",
      "the fraction absorbed Fa = 0.88 is applied as bioavailability",
      "f(agi)."
    ),
    concentration = paste(
      "ODE states are amounts in umol; tissue volumes in L (density 1",
      "kg/L), blood flows in L/h. Tissue concentrations are umol/L (uM).",
      "Reported outputs convert to ug/L (= ng/mL) by multiplying by MW:",
      "cvblood_* (venous blood), cheart_* (heart venous-blood effluent,",
      "the cardiotoxicity driver) and fcheart_* (unbound heart venous",
      "blood = cheart * fup / BPr)."
    )
  )

  # Both enantiomers are dosed orally into their own gut-lumen compartment.
  dosing <- c("agi_r", "agi_s")

  compartmentData <- list(
    agi_r = list(
      analyte = "R-methadone in the gut lumen (oral dose compartment)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    slow_r = list(
      analyte = "R-methadone in slowly-perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    rich_r = list(
      analyte = "R-methadone in richly-perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    fat_r = list(analyte = "R-methadone in fat", units = "umol", specimen = "tissue", verified = TRUE),
    liver_r = list(analyte = "R-methadone in liver", units = "umol", specimen = "tissue", verified = TRUE),
    kidney_r = list(analyte = "R-methadone in kidney", units = "umol", specimen = "tissue", verified = TRUE),
    heart_r = list(analyte = "R-methadone in heart", units = "umol", specimen = "tissue", verified = TRUE),
    lung_r = list(analyte = "R-methadone in lung", units = "umol", specimen = "tissue", verified = TRUE),
    art_r = list(analyte = "R-methadone in arterial blood", units = "umol", specimen = "whole blood", verified = TRUE),
    ven_r = list(analyte = "R-methadone in venous blood", units = "umol", specimen = "whole blood", verified = TRUE),
    amet_r = list(
      analyte = "R-methadone cumulatively metabolised in liver to R-EDDP",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    aclr_r = list(
      analyte = "R-methadone cumulatively excreted renally",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    agi_s = list(
      analyte = "S-methadone in the gut lumen (oral dose compartment)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    slow_s = list(
      analyte = "S-methadone in slowly-perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    rich_s = list(
      analyte = "S-methadone in richly-perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    fat_s = list(analyte = "S-methadone in fat", units = "umol", specimen = "tissue", verified = TRUE),
    liver_s = list(analyte = "S-methadone in liver", units = "umol", specimen = "tissue", verified = TRUE),
    kidney_s = list(analyte = "S-methadone in kidney", units = "umol", specimen = "tissue", verified = TRUE),
    heart_s = list(analyte = "S-methadone in heart", units = "umol", specimen = "tissue", verified = TRUE),
    lung_s = list(analyte = "S-methadone in lung", units = "umol", specimen = "tissue", verified = TRUE),
    art_s = list(analyte = "S-methadone in arterial blood", units = "umol", specimen = "whole blood", verified = TRUE),
    ven_s = list(analyte = "S-methadone in venous blood", units = "umol", specimen = "whole blood", verified = TRUE),
    amet_s = list(
      analyte = "S-methadone cumulatively metabolised in liver to S-EDDP",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    aclr_s = list(
      analyte = "S-methadone cumulatively excreted renally",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c(
    "agi_r",
    "slow_r",
    "rich_r",
    "fat_r",
    "liver_r",
    "kidney_r",
    "heart_r",
    "lung_r",
    "art_r",
    "ven_r",
    "amet_r",
    "aclr_r",
    "agi_s",
    "slow_s",
    "rich_s",
    "fat_s",
    "liver_s",
    "kidney_s",
    "heart_s",
    "lung_s",
    "art_s",
    "ven_s",
    "amet_s",
    "aclr_s"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy adults; cardiac-safety (QTc) risk assessment",
    age_range = "adult",
    weight_range = "default 70 kg (average Caucasian, Brown 1997); Chinese 58.5 kg (NHFPC 2007a)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Caucasian (default) and Chinese; the two differ in physiology (Table S4), hepatic CYP abundance (Table 1/S8), ISEF (Table 1) and microsomal protein yield (MPPGL 32 vs 39.46 mg/g)",
    dose_range = "clinically relevant 30 mg/day of each enantiomer for 30 days (evaluated against 20-50 mg/day rac-methadone in vivo studies)",
    notes = paste(
      "NOT a population fit -- a deterministic whole-body PBK model.",
      "Hepatic metabolism is built from recombinant-CYP kinetics (Totah",
      "2007) scaled by an inter-system extrapolation factor (ISEF) and",
      "the hepatic abundance of each enzyme; the default abundances are",
      "the extensive-metaboliser (EM) Caucasian values. The deposited",
      "active rate law is the two-substrate, two-site",
      "enantiomeric-interaction model, which couples R- and S-methadone",
      "through the shared enzyme; the paper reports the plain",
      "Michaelis-Menten alternative gives near-identical blood kinetics.",
      "Inter-individual and inter-ethnic variability is carried in a",
      "separate Monte Carlo layer (lognormal CYP abundance per Table S8;",
      "body weight, fraction absorbed, fraction unbound at CV = 0.3),",
      "summarised in the vignette. Metabolism forms R- and S-EDDP; the",
      "EDDP metabolites are not tracked as states."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- average Caucasian (Table S4; deposited
    # code, which is authoritative). All fixed() -- reference physiology.
    # =====================================================================
    bw <- fixed(70)
    label("Body weight (kg)") # Table S4 BW = 70 (Caucasian; Brown 1997)
    fvol_liver <- fixed(0.0257)
    label("Liver volume fraction of body weight (unitless)") # Table S4 / code VLc = 0.0257
    fvol_fat <- fixed(0.2142)
    label("Fat volume fraction of body weight (unitless)") # Table S4 / code VFc = 0.2142
    fvol_lung <- fixed(0.0076)
    label("Lung volume fraction of body weight (unitless)") # Table S4 / code VLuc = 0.0076
    fvol_arterial <- fixed(0.0198)
    label("Arterial-blood volume fraction of body weight (unitless)") # Table S4 / code VAc = 0.0198
    fvol_venous <- fixed(0.0593)
    label("Venous-blood volume fraction of body weight (unitless)") # Table S4 / code VVc = 0.0593
    fvol_kidney <- fixed(0.004)
    label("Kidney volume fraction of body weight (unitless)") # Table S4 / code VKc = 0.004
    fvol_heart <- fixed(0.0047)
    label("Heart volume fraction of body weight (unitless)") # Table S4 / code VHc = 0.0047
    fvol_richly_perfused <- fixed(0.048)
    label("Richly-perfused-tissue volume fraction of body weight (unitless)") # code VRc = 0.09 - VLc - VLuc - VKc - VHc = 0.048 (Table S4 prints 5.2%; code value used)
    fvol_slowly_perfused <- fixed(0.5318)
    label("Slowly-perfused-tissue volume fraction of body weight (unitless)") # code VSc = 0.746 - VFc = 0.5318 (= Table S4 53.18%)
    fq_liver <- fixed(0.227)
    label("Liver blood-flow fraction of cardiac output (unitless)") # Table S4 / code QLc = 0.227
    fq_fat <- fixed(0.052)
    label("Fat blood-flow fraction of cardiac output (unitless)") # Table S4 / code QFc = 0.052
    fq_kidney <- fixed(0.175)
    label("Kidney blood-flow fraction of cardiac output (unitless)") # Table S4 / code QKc = 0.175
    fq_heart <- fixed(0.04)
    label("Heart blood-flow fraction of cardiac output (unitless)") # Table S4 / code QHc = 0.04
    fq_slowly_perfused <- fixed(0.188)
    label("Slowly-perfused-tissue blood-flow fraction of cardiac output (unitless)") # code QSc = 0.24 - QFc = 0.188 (= Table S4 18.8%)
    fq_richly_perfused <- fixed(0.318)
    label("Richly-perfused-tissue blood-flow fraction of cardiac output (unitless)") # code QRc = 0.76 - QLc - QKc - QHc = 0.318 (= Table S4 31.8%)
    mppgl <- fixed(32)
    label("Microsomal protein per gram of liver (mg/g)") # Methods; Barter 2007 MPPGL = 32 (Caucasian; Chinese 39.46, Zhang 2015b)

    # =====================================================================
    # Absorption -- shared by both enantiomers. code / Table S5.
    # =====================================================================
    ka <- fixed(0.59)
    label("Oral absorption rate constant (1/h)") # Table S5 / code ka = 0.59 (Foster 2000)
    fa <- fixed(0.88)
    label("Fraction absorbed, applied as bioavailability (fraction)") # Table S5 / code Fa = 0.88 (Ke 2014)

    # =====================================================================
    # Hepatic CYP abundances (pmol/mg microsomal protein) -- default EM
    # Caucasian (Table 1 / code aCYP*). CYP2B6 poor-metaboliser abundance
    # is 6 (code comment); Chinese EM values are 5.1 (2B6), 4.4 (2C19),
    # 120 (3A4) per Table 1 -- all ini() overrides.
    # =====================================================================
    abund_cyp2b6 <- fixed(17)
    label("Hepatic CYP2B6 abundance (EM Caucasian) per mg microsomal protein (pmol/mg)") # Table 1 / code aCYP2B6 = 17 (EM; Barter 2013)
    abund_cyp3a4 <- fixed(93)
    label("Hepatic CYP3A4 abundance (Caucasian) per mg microsomal protein (pmol/mg)") # Table 1 / code aCYP3A4 = 93 (Achour 2014)
    a2c19 <- fixed(11)
    label("Hepatic CYP2C19 abundance (Caucasian) per mg microsomal protein (pmol/mg)") # Table 1 / code aCYP2C19 = 11 (Achour 2014)

    # =====================================================================
    # R-methadone -- partition coefficients, renal clearance,
    # physicochemical constants, recombinant-CYP kinetics (Totah 2007),
    # ISEFs (Table 1) and the interaction factors (Totah 2007 / code).
    # =====================================================================
    kp_liver_r_methadone <- fixed(12.53)
    label("R-methadone liver:blood partition coefficient (unitless)") # Table S5 / code PLRmet = 12.53
    kp_fat_r_methadone <- fixed(3.33)
    label("R-methadone fat:blood partition coefficient (unitless)") # Table S5 / code PFRmet = 3.33
    kp_richly_perfused_r_methadone <- fixed(12.53)
    label("R-methadone richly-perfused:blood partition coefficient (unitless)") # Table S5 / code PRRmet = 12.53
    kp_slowly_perfused_r_methadone <- fixed(7.71)
    label("R-methadone slowly-perfused:blood partition coefficient (unitless)") # Table S5 / code PSRmet = 7.71
    plu_r <- fixed(1.77)
    label("R-methadone lung:blood partition coefficient (unitless)") # Table S5 / code PLuRmet = 1.77
    kp_kidney_r_methadone <- fixed(7.6)
    label("R-methadone kidney:blood partition coefficient (unitless)") # Table S5 / code PKRmet = 7.6
    kp_heart_r_methadone <- fixed(4.93)
    label("R-methadone heart:blood partition coefficient (unitless)") # Table S5 / code PHRmet = 4.93
    rcl_r <- fixed(1.8)
    label("R-methadone renal clearance (L/h)") # Table S5 / code RCLRmet = 1.8 (Ke 2014)
    mw_r_methadone <- fixed(309.4)
    label("R-methadone molecular weight (g/mol)") # code MWRmet = 309.4
    fu_plasma_r <- fixed(0.16)
    label("R-methadone fraction unbound in plasma (unitless)") # code fupRmet = 0.16 (Ke 2014)
    bpr_r <- fixed(0.7)
    label("R-methadone blood:plasma ratio (unitless)") # code BPr = 0.7 (Hsu 2013; assumed equal for the enantiomers, Badhan 2019)
    vm2b6_r <- fixed(36)
    label("R-methadone CYP2B6 recombinant Vmax per pmol CYP (pmol/min/pmol)") # Table 1 / code VmaxRmetCYP2B6m = 36 (Totah 2007)
    vm3a4_r <- fixed(43)
    label("R-methadone CYP3A4 recombinant Vmax per pmol CYP (pmol/min/pmol)") # Table 1 / code VmaxRmetCYP3A4m = 43 (Totah 2007)
    vm2c19_r <- fixed(22)
    label("R-methadone CYP2C19 recombinant Vmax per pmol CYP (pmol/min/pmol)") # Table 1 / code VmaxRmetCYP2C19m = 22 (Totah 2007)
    km2b6_r <- fixed(60)
    label("R-methadone CYP2B6 Michaelis constant (uM)") # Table 1 / code KmRmetCYP2B6 = 60
    km3a4_r <- fixed(137)
    label("R-methadone CYP3A4 Michaelis constant (uM)") # Table 1 / code KmRmetCYP3A4 = 137
    km2c19_r <- fixed(97)
    label("R-methadone CYP2C19 Michaelis constant (uM)") # Table 1 / code KmRmetCYP2C19 = 97
    isef2b6_r <- fixed(0.13)
    label("R-methadone CYP2B6 inter-system extrapolation factor, Caucasian (unitless)") # Table 1 / code ISEFCYP2B6R = 0.13
    isef3a4_r <- fixed(0.04)
    label("R-methadone CYP3A4 inter-system extrapolation factor, Caucasian (unitless)") # Table 1 / code ISEFCYP3A4R = 0.04
    isef2c19_r <- fixed(0.1)
    label("R-methadone CYP2C19 inter-system extrapolation factor, Caucasian (unitless)") # Table 1 / code ISEFCYP2C19R = 0.1

    # =====================================================================
    # S-methadone -- partition coefficients, renal clearance, binding,
    # recombinant-CYP kinetics and ISEFs.
    # =====================================================================
    kp_liver_s_methadone <- fixed(11.99)
    label("S-methadone liver:blood partition coefficient (unitless)") # Table S5 / code PLSmet = 11.99
    kp_fat_s_methadone <- fixed(2.54)
    label("S-methadone fat:blood partition coefficient (unitless)") # Table S5 / code PFSmet = 2.54
    kp_richly_perfused_s_methadone <- fixed(11.99)
    label("S-methadone richly-perfused:blood partition coefficient (unitless)") # Table S5 / code PRSmet = 11.99
    kp_slowly_perfused_s_methadone <- fixed(7.39)
    label("S-methadone slowly-perfused:blood partition coefficient (unitless)") # Table S5 / code PSSmet = 7.39
    plu_s <- fixed(1.71)
    label("S-methadone lung:blood partition coefficient (unitless)") # Table S5 / code PLuSmet = 1.71
    kp_kidney_s_methadone <- fixed(7.29)
    label("S-methadone kidney:blood partition coefficient (unitless)") # Table S5 / code PKSmet = 7.29
    kp_heart_s_methadone <- fixed(4.73)
    label("S-methadone heart:blood partition coefficient (unitless)") # Table S5 / code PHSmet = 4.73
    rcl_s <- fixed(1.1)
    label("S-methadone renal clearance (L/h)") # Table S5 / code RCLSmet = 1.1 (Ke 2014)
    mw_s_methadone <- fixed(309.4)
    label("S-methadone molecular weight (g/mol)") # code MWSmet = 309.4
    fu_plasma_s <- fixed(0.12)
    label("S-methadone fraction unbound in plasma (unitless)") # code fupSmet = 0.12 (Ke 2014)
    bpr_s <- fixed(0.7)
    label("S-methadone blood:plasma ratio (unitless)") # code BPr = 0.7 (Hsu 2013; assumed equal for the enantiomers, Badhan 2019)
    vm2b6_s <- fixed(15)
    label("S-methadone CYP2B6 recombinant Vmax per pmol CYP (pmol/min/pmol)") # Table 1 / code VmaxSmetCYP2B6m = 15 (Totah 2007)
    vm3a4_s <- fixed(46)
    label("S-methadone CYP3A4 recombinant Vmax per pmol CYP (pmol/min/pmol)") # Table 1 / code VmaxSmetCYP3A4m = 46 (Totah 2007)
    vm2c19_s <- fixed(8)
    label("S-methadone CYP2C19 recombinant Vmax per pmol CYP (pmol/min/pmol)") # Table 1 / code VmaxSmetCYP2C19m = 8 (Totah 2007)
    km2b6_s <- fixed(16)
    label("S-methadone CYP2B6 Michaelis constant (uM)") # Table 1 / code KmSmetCYP2B6 = 16
    km3a4_s <- fixed(149)
    label("S-methadone CYP3A4 Michaelis constant (uM)") # Table 1 / code KmSmetCYP3A4 = 149
    km2c19_s <- fixed(125)
    label("S-methadone CYP2C19 Michaelis constant (uM)") # Table 1 / code KmSmetCYP2C19 = 125
    isef2b6_s <- fixed(0.13)
    label("S-methadone CYP2B6 inter-system extrapolation factor, Caucasian (unitless)") # Table 1 / code ISEFCYP2B6S = 0.13
    isef3a4_s <- fixed(0.03)
    label("S-methadone CYP3A4 inter-system extrapolation factor, Caucasian (unitless)") # Table 1 / code ISEFCYP3A4S = 0.03
    isef2c19_s <- fixed(0.39)
    label("S-methadone CYP2C19 inter-system extrapolation factor, Caucasian (unitless)") # Table 1 / code ISEFCYP2C19S = 0.39

    # =====================================================================
    # Enantiomeric-interaction factors (two-substrate, two-site model;
    # Totah 2007 / code). ah = homotropic, bh = heterotropic, per CYP.
    # =====================================================================
    ah2b6 <- fixed(5)
    label("CYP2B6 homotropic interaction factor (unitless)") # code ahCYP2B6 = 5 (Totah 2007)
    bh2b6 <- fixed(7)
    label("CYP2B6 heterotropic interaction factor (unitless)") # code bhCYP2B6 = 7 (Totah 2007)
    ah3a4 <- fixed(4)
    label("CYP3A4 homotropic interaction factor (unitless)") # code ahCYP3A4 = 4 (Totah 2007)
    bh3a4 <- fixed(2)
    label("CYP3A4 heterotropic interaction factor (unitless)") # code bhCYP3A4 = 2 (Totah 2007)
    ah2c19 <- fixed(42)
    label("CYP2C19 homotropic interaction factor (unitless)") # code ahCYP2C19 = 42 (Totah 2007)
    bh2c19 <- fixed(3)
    label("CYP2C19 heterotropic interaction factor (unitless)") # code bhCYP2C19 = 3 (Totah 2007)
  })

  model({
    # ==================================================================
    # Cardiac output, tissue volumes (L) and blood flows (L/h).
    # ==================================================================
    qc <- 15 * bw^0.74 # code QC = 15 * BW^0.74 (= 347.9 L/h at 70 kg)
    vl <- fvol_liver * bw
    vf <- fvol_fat * bw
    vlu <- fvol_lung * bw
    va <- fvol_arterial * bw
    vv <- fvol_venous * bw
    vk <- fvol_kidney * bw
    vh <- fvol_heart * bw
    vr <- fvol_richly_perfused * bw
    vs <- fvol_slowly_perfused * bw
    ql <- fq_liver * qc
    qf <- fq_fat * qc
    qk <- fq_kidney * qc
    qh <- fq_heart * qc
    qs <- fq_slowly_perfused * qc
    qr <- fq_richly_perfused * qc

    # ==================================================================
    # Scale each recombinant-CYP Vmax (pmol/min/pmol CYP) to a whole-liver
    # maximum rate (umol/h): Vmax * ISEF * abundance (pmol/mg protein/min)
    # / 1e6 (pmol->umol) * 60 (min->h) * MPPGL (mg protein/g liver) * liver
    # mass (g). code VMax* = Vmax_c / 1000000 * 60 * MPL * L * BW.
    # ==================================================================
    vl_g <- fvol_liver * bw * 1000 # liver mass in g (code L = VLc*1000, * BW)
    vmax2b6_r <- vm2b6_r * isef2b6_r * abund_cyp2b6 / 1e6 * 60 * mppgl * vl_g
    vmax3a4_r <- vm3a4_r * isef3a4_r * abund_cyp3a4 / 1e6 * 60 * mppgl * vl_g
    vmax2c19_r <- vm2c19_r * isef2c19_r * a2c19 / 1e6 * 60 * mppgl * vl_g
    vmax2b6_s <- vm2b6_s * isef2b6_s * abund_cyp2b6 / 1e6 * 60 * mppgl * vl_g
    vmax3a4_s <- vm3a4_s * isef3a4_s * abund_cyp3a4 / 1e6 * 60 * mppgl * vl_g
    vmax2c19_s <- vm2c19_s * isef2c19_s * a2c19 / 1e6 * 60 * mppgl * vl_g

    # ==================================================================
    # R-methadone: tissue amounts -> tissue and venous-effluent
    # concentrations (uM).
    # ==================================================================
    cl_r <- liver_r / vl
    cvl_r <- cl_r / kp_liver_r_methadone
    cf_r <- fat_r / vf
    cvf_r <- cf_r / kp_fat_r_methadone
    cs_r <- slow_r / vs
    cvs_r <- cs_r / kp_slowly_perfused_r_methadone
    crr_r <- rich_r / vr
    cvr_r <- crr_r / kp_richly_perfused_r_methadone
    ck_r <- kidney_r / vk
    cvk_r <- ck_r / kp_kidney_r_methadone
    ch_r <- heart_r / vh
    cvh_r <- ch_r / kp_heart_r_methadone
    c_lung_r <- lung_r / vlu
    calu_r <- c_lung_r / plu_r
    ca_r <- art_r / va
    cv_r <- ven_r / vv

    # ==================================================================
    # S-methadone: concentrations.
    # ==================================================================
    cl_s <- liver_s / vl
    cvl_s <- cl_s / kp_liver_s_methadone
    cf_s <- fat_s / vf
    cvf_s <- cf_s / kp_fat_s_methadone
    cs_s <- slow_s / vs
    cvs_s <- cs_s / kp_slowly_perfused_s_methadone
    crr_s <- rich_s / vr
    cvr_s <- crr_s / kp_richly_perfused_s_methadone
    ck_s <- kidney_s / vk
    cvk_s <- ck_s / kp_kidney_s_methadone
    ch_s <- heart_s / vh
    cvh_s <- ch_s / kp_heart_s_methadone
    c_lung_s <- lung_s / vlu
    calu_s <- c_lung_s / plu_s
    ca_s <- art_s / va
    cv_s <- ven_s / vv

    # ==================================================================
    # Hepatic metabolism: two-substrate, two-site enantiomeric-interaction
    # rate law per CYP, driven by the liver free (venous-effluent)
    # concentrations cvl_r, cvl_s. Each CYP has a shared R/S denominator
    # (code AML*CYP* equations, supplementary materials 2).
    # ==================================================================
    den2b6 <- 1 + cvl_r * cvl_r / (ah2b6 * km2b6_r * km2b6_r) +
      2 * cvl_r / km2b6_r + cvl_s * cvl_s / (ah2b6 * km2b6_s * km2b6_s) +
      2 * cvl_s / km2b6_s +
      2 * cvl_r * cvl_s / (bh2b6 * km2b6_r * km2b6_s)
    den3a4 <- 1 + cvl_r * cvl_r / (ah3a4 * km3a4_r * km3a4_r) +
      2 * cvl_r / km3a4_r + cvl_s * cvl_s / (ah3a4 * km3a4_s * km3a4_s) +
      2 * cvl_s / km3a4_s +
      2 * cvl_r * cvl_s / (bh3a4 * km3a4_r * km3a4_s)
    den2c19 <- 1 + cvl_r * cvl_r / (ah2c19 * km2c19_r * km2c19_r) +
      2 * cvl_r / km2c19_r + cvl_s * cvl_s / (ah2c19 * km2c19_s * km2c19_s) +
      2 * cvl_s / km2c19_s +
      2 * cvl_r * cvl_s / (bh2c19 * km2c19_r * km2c19_s)

    # R-methadone metabolic rates (umol/h). CYP2B6 numerator carries the
    # heterotropic cross-term; CYP3A4 has the homotropic term only; CYP2C19
    # is linear in the numerator (code).
    rate2b6_r <- vmax2b6_r * (cvl_r * cvl_r / (ah2b6 * km2b6_r * km2b6_r) +
      cvl_r / km2b6_r +
      cvl_r * cvl_s / (bh2b6 * km2b6_r * km2b6_s)) / den2b6
    rate3a4_r <- vmax3a4_r * (cvl_r * cvl_r / (ah3a4 * km3a4_r * km3a4_r) +
      cvl_r / km3a4_r) / den3a4
    rate2c19_r <- vmax2c19_r * (cvl_r / km2c19_r) / den2c19
    rate_met_r <- rate2b6_r + rate3a4_r + rate2c19_r
    rate_clr_r <- rcl_r * cvk_r

    # S-methadone metabolic rates (umol/h).
    rate2b6_s <- vmax2b6_s * (cvl_s * cvl_s / (ah2b6 * km2b6_s * km2b6_s) +
      cvl_s / km2b6_s +
      cvl_r * cvl_s / (bh2b6 * km2b6_r * km2b6_s)) / den2b6
    rate3a4_s <- vmax3a4_s * (cvl_s * cvl_s / (ah3a4 * km3a4_s * km3a4_s) +
      cvl_s / km3a4_s) / den3a4
    rate2c19_s <- vmax2c19_s * (cvl_s / km2c19_s) / den2c19
    rate_met_s <- rate2b6_s + rate3a4_s + rate2c19_s
    rate_clr_s <- rcl_s * cvk_s

    # ==================================================================
    # R-methadone ODEs (umol). Oral dose enters agi_r via the event table.
    # ==================================================================
    d/dt(agi_r) <- -ka * agi_r
    d/dt(slow_r) <- qs * (ca_r - cvs_r)
    d/dt(rich_r) <- qr * (ca_r - cvr_r)
    d/dt(fat_r) <- qf * (ca_r - cvf_r)
    d/dt(liver_r) <- ql * (ca_r - cvl_r) + ka * agi_r - rate_met_r
    d/dt(kidney_r) <- qk * (ca_r - cvk_r) - rate_clr_r
    d/dt(heart_r) <- qh * (ca_r - cvh_r)
    d/dt(lung_r) <- qc * (cv_r - calu_r)
    d/dt(art_r) <- qc * (calu_r - ca_r)
    d/dt(ven_r) <- qf * cvf_r + qr * cvr_r + qs * cvs_r + ql * cvl_r +
      qk * cvk_r + qh * cvh_r - qc * cv_r
    d/dt(amet_r) <- rate_met_r
    d/dt(aclr_r) <- rate_clr_r
    f(agi_r) <- fa

    # ==================================================================
    # S-methadone ODEs.
    # ==================================================================
    d/dt(agi_s) <- -ka * agi_s
    d/dt(slow_s) <- qs * (ca_s - cvs_s)
    d/dt(rich_s) <- qr * (ca_s - cvr_s)
    d/dt(fat_s) <- qf * (ca_s - cvf_s)
    d/dt(liver_s) <- ql * (ca_s - cvl_s) + ka * agi_s - rate_met_s
    d/dt(kidney_s) <- qk * (ca_s - cvk_s) - rate_clr_s
    d/dt(heart_s) <- qh * (ca_s - cvh_s)
    d/dt(lung_s) <- qc * (cv_s - calu_s)
    d/dt(art_s) <- qc * (calu_s - ca_s)
    d/dt(ven_s) <- qf * cvf_s + qr * cvr_s + qs * cvs_s + ql * cvl_s +
      qk * cvk_s + qh * cvh_s - qc * cv_s
    d/dt(amet_s) <- rate_met_s
    d/dt(aclr_s) <- rate_clr_s
    f(agi_s) <- fa

    # ==================================================================
    # Outputs (ug/L = ng/mL): venous blood, heart venous-blood effluent
    # (the cardiotoxicity driver) and its unbound value. Deterministic --
    # no residual-error or IIV model.
    # ==================================================================
    cvblood_r <- cv_r * mw_r_methadone
    cheart_r <- cvh_r * mw_r_methadone
    cheart_r_unbound <- cheart_r * fu_plasma_r / bpr_r
    cvblood_s <- cv_s * mw_s_methadone
    cheart_s <- cvh_s * mw_s_methadone
    cheart_s_unbound <- cheart_s * fu_plasma_s / bpr_s
  })
}
