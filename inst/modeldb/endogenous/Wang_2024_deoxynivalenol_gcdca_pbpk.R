Wang_2024_deoxynivalenol_gcdca_pbpk <- function() {
  description <- paste(
    "PBK (whole-body, flow-limited) coupling deoxynivalenol (DON) disposition",
    "to bile-acid (glycochenodeoxycholic acid, GCDCA) homeostasis in the adult",
    "human (Wang 2024). The bile-acid sub-model (adapted from de Bruijn 2022)",
    "circulates a lumped GCDCA pool enterohepatically through nine flow-limited",
    "compartments (gall bladder, liver, ileum lumen, intestinal tissue,",
    "ascending colon, fat, rapidly perfused, slowly perfused, blood): GCDCA is",
    "synthesised de novo in liver, actively effluxed to bile canaliculi by BSEP",
    "(Michaelis-Menten), split 50/50 between the common bile duct (direct to",
    "ileum lumen) and gall-bladder storage, reabsorbed from the ileum lumen, and",
    "lost faecally via the colon; the gall bladder contracts at three simulated",
    "daytime meals (08:00, 12:00, 16:00). The DON sub-model is the standalone",
    "Wang 2024 DON PBK (stomach, jejunum/ileum/colon lumen, intestinal tissue,",
    "liver, fat, rapidly/slowly perfused, blood), dosed as three daily meals.",
    "The coupling is one-way: the DON concentration in the ileum lumen reduces",
    "the GCDCA ileal reabsorption constant through a four-parameter-logistic fit",
    "to a Caco-2 transport-inhibition experiment, so DON raises the GCDCA amount",
    "reaching the colon. With no DON dose the bile-acid sub-model reduces to",
    "healthy GCDCA homeostasis. Deterministic: the publication reports no IIV",
    "and no residual error. Its standalone DON companion is",
    "Wang_2024_deoxynivalenol_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Wang J, de Bruijn V, Rietjens IMCM, Kramer NI, Bouwmeester H. Use of",
    "Physiologically Based Kinetic Modeling to Predict Deoxynivalenol Metabolism",
    "and Its Role in Intestinal Inflammation and Bile Acid Kinetics in Humans.",
    "J Agric Food Chem. 2024;72(1):806-818. doi:10.1021/acs.jafc.3c07137.",
    "PMCID: PMC10786035. The complete combined Berkeley Madonna ODE listing with",
    "all physiological, partition, scaling and kinetic parameters is Supporting",
    "Information Section S3; the GCDCA sub-model derives from de Bruijn et al.",
    "Arch Toxicol 2022 (doi:10.1007/s00204-022-03345-8); the DON-dependent GCDCA",
    "absorption equation is fitted to the Caco-2 transport data in Figure 5A.",
    sep = " "
  )
  vignette <- "Wang_2024_deoxynivalenol"
  units <- list(
    time = "h",
    dosing = paste(
      "umol (DON, into don_stomach as three daily meals; a daily oral dose of",
      "D mg/kg bw is split into amt = D / 3 * BW * 1000 / 296.3 umol per meal",
      "dosed at 08:00, 12:00, 16:00). The gall-bladder GCDCA content is an",
      "initial condition, not a dose."
    ),
    concentration = "umol/L (= uM)"
  )

  # Every ODE state is in amount units (umol). The `*_cleared`, colon and urine
  # states are cumulative integrators (no volume, no concentration). GCDCA
  # states carry the `ba_` prefix and DON states the `don_` prefix; all are
  # paper-mechanistic PBK compartments declared in paper_specific_compartments.
  compartmentData <- list(
    ba_gallbladder = list(
      analyte = "GCDCA stored in the gall bladder",
      units = "umol",
      specimen = "bile",
      verified = TRUE
    ),
    ba_liver = list(analyte = "GCDCA in liver", units = "umol", specimen = "tissue", verified = TRUE),
    ba_lumen = list(
      analyte = "GCDCA in the ileum lumen",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ba_intestine = list(
      analyte = "GCDCA in intestinal tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    ba_colon = list(
      analyte = "GCDCA in the ascending colon lumen (cumulative over a day; reset at 08:00)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ba_fat = list(analyte = "GCDCA in fat tissue", units = "umol", specimen = "tissue", verified = TRUE),
    ba_rapid = list(
      analyte = "GCDCA in rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    ba_slow = list(
      analyte = "GCDCA in slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    ba_blood = list(analyte = "GCDCA in blood", units = "umol", specimen = "whole blood", verified = TRUE),
    don_stomach = list(
      analyte = "DON remaining in the stomach",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    don_jejunum = list(
      analyte = "DON in the jejunum lumen",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    don_ileum = list(
      analyte = "DON in the ileum lumen (drives the GCDCA reabsorption inhibition)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    don_colon = list(
      analyte = "DON in the large-intestine (colon) lumen",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    don_intestine = list(
      analyte = "DON in intestinal tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    don_liver = list(analyte = "DON in liver", units = "umol", specimen = "tissue", verified = TRUE),
    don_cleared = list(
      analyte = "DON eliminated by hepatic metabolism (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    don_fat = list(analyte = "DON in fat tissue", units = "umol", specimen = "tissue", verified = TRUE),
    don_rapid = list(
      analyte = "DON in rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    don_slow = list(
      analyte = "DON in slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    don_blood = list(analyte = "DON in blood", units = "umol", specimen = "whole blood", verified = TRUE),
    don_auc = list(
      analyte = "Time integral of DON blood AMOUNT (deposited code AUC' = ABDON)",
      units = "umol*h",
      specimen = "not applicable",
      verified = TRUE
    ),
    don_urine = list(
      analyte = "Free DON excreted in urine (cumulative)",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c(
    "ba_gallbladder",
    "ba_liver",
    "ba_lumen",
    "ba_intestine",
    "ba_colon",
    "ba_fat",
    "ba_rapid",
    "ba_slow",
    "ba_blood",
    "don_stomach",
    "don_jejunum",
    "don_ileum",
    "don_colon",
    "don_intestine",
    "don_liver",
    "don_cleared",
    "don_fat",
    "don_rapid",
    "don_slow",
    "don_blood",
    "don_auc",
    "don_urine"
  )
  paper_specific_parameters <- c(
    "diameter_intestine",
    "k_ileum_large_intestine",
    "k_jejunum_ileum",
    "kffrac",
    "kmbsep",
    "length_jejunum",
    "length_ileum",
    "length_colon",
    "mwbsep",
    "sf_bile_acid_pool"
  )

  # DON enters don_stomach as three daily meal boluses; the gall-bladder GCDCA
  # content is set as an initial condition in model().
  dosing <- c(
    "don_stomach"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy adults",
    age_range = "adult",
    weight_median = "70 kg (reference body weight)",
    dose_range = paste(
      "GCDCA homeostasis simulated with no DON and with DON 0-84 ug/kg bw/day",
      "split over three meals (08:00, 12:00, 16:00); the ED5 for a 5% increase",
      "in the maximum colon GCDCA amount is 36 ug/kg bw/day."
    ),
    notes = paste(
      "NOT a population fit -- a deterministic in vitro / in silico PBK model.",
      "The GCDCA sub-model is adapted from de Bruijn et al. 2022 (see the",
      "deBruijn_2022_bileacid_bosentan_pbpk model): physiological volumes/flows",
      "are human reference values (Brown et al. 1997; gall-bladder Van Erpecum",
      "1992); GCDCA partition coefficients from a QPPR; BSEP Vmax/Km from an",
      "in vitro vesicular assay (Kis 2009) scaled by an absolute BSEP-abundance",
      "IVIVE (Burt 2016, aBSEP = 0.839 pmol/10^6 hepatocytes); gall-bladder",
      "content 3020 umol (Sips 2018); fasting plasma GCDCA 2.4 umol/L",
      "(Garcia-Canaveras 2012). Wang 2024 changed the faecal excretion to 5% of",
      "the ileum-lumen GCDCA amount per hour with de novo hepatic synthesis set",
      "equal to it (vs the fixed 0.78*60 umol/h in de Bruijn 2022). The DON",
      "sub-model parameters match the standalone Wang 2024 DON PBK. The",
      "DON-dependent GCDCA ileal reabsorption constant is a four-parameter",
      "logistic fit to a Caco-2 transport-inhibition experiment (Figure 5A):",
      "ka = -231.5 + 232.4222 / (1 + 10^((7.360 - Cdon_ileum) * -0.3966)), which",
      "gives ka = 0.64/h at zero DON (vs the 1.047/h of de Bruijn 2022,",
      "explaining the small 4.31 vs 4.36 umol/L peak-plasma difference)."
    )
  )

  ini({
    # =====================================================================
    # Shared physiological parameters -- Supporting Information S3
    # (Brown et al. 1997; gall bladder Van Erpecum 1992). Fractions of body
    # weight and of cardiac output. All fixed.
    # =====================================================================
    bw <- fixed(70)
    label("Body weight (kg)") # S3, BW = 70 {Kg}
    fvol_fat <- fixed(0.214)
    label("Fat tissue volume fraction of BW (unitless)") # S3, VFc
    fvol_liver <- fixed(0.026)
    label("Liver tissue volume fraction of BW (unitless)") # S3, VLc
    fvol_rapidly_perfused <- fixed(0.054)
    label("Rapidly perfused tissue volume fraction of BW (unitless)") # S3, VRc
    fvol_slowly_perfused <- fixed(0.6033)
    label("Slowly perfused tissue volume fraction of BW (unitless)") # S3, VSc
    fvol_blood <- fixed(0.079)
    label("Blood volume fraction of BW (unitless)") # S3, VBc
    fvol_intestine <- fixed(0.009)
    label("Intestinal tissue volume fraction of BW (unitless)") # S3, VIc
    fvol_gallbladder <- fixed(0.0007)
    label("Gall-bladder volume fraction of BW (unitless)") # S3, VGc (Van Erpecum 1992)

    fq_fat <- fixed(0.052)
    label("Fraction of cardiac output to fat (unitless)") # S3, QFc
    fq_liver <- fixed(0.046)
    label("Fraction of cardiac output to liver (unitless)") # S3, QLc
    fq_slowly_perfused <- fixed(0.248)
    label("Fraction of cardiac output to slowly perfused tissue (unitless)") # S3, QSc
    fq_rapidly_perfused <- fixed(0.473)
    label("Fraction of cardiac output to rapidly perfused tissue (unitless)") # S3, QRc
    fq_intestine <- fixed(0.181)
    label("Fraction of cardiac output to intestines (unitless)") # S3, QIc

    v_colon_lumen <- fixed(0.561)
    label("Large-intestine (colon) lumen content volume (L)") # S3, VLUDON = 0.561 {L}

    # =====================================================================
    # GCDCA physicochemical parameters -- S3. Partition coefficients are
    # tissue:plasma numerators divided by the blood:plasma ratio RGCDCA in
    # model() (e.g. PL = 0.09 / RGCDCA).
    # =====================================================================
    bpr_gcdca <- fixed(0.55)
    label("GCDCA blood:plasma ratio; 1 - Hct, assumption (unitless)") # S3, RGCDCA = 0.55
    kp_fat_numerator <- fixed(0.05)
    label("GCDCA fat:plasma partition numerator (unitless)") # S3, PF = 0.05 / RGCDCA
    kp_liver_numerator <- fixed(0.09)
    label("GCDCA liver:plasma partition numerator (unitless)") # S3, PL = 0.09 / RGCDCA
    kp_rapidly_perfused_numerator <- fixed(0.125)
    label("GCDCA rapidly perfused:plasma partition numerator (unitless)") # S3, PR = 0.125 / RGCDCA
    kp_slowly_perfused_numerator <- fixed(0.19)
    label("GCDCA slowly perfused:plasma partition numerator (unitless)") # S3, PS = 0.19 / RGCDCA
    kp_gut_numerator <- fixed(0.16)
    label("GCDCA gut:plasma partition numerator (unitless)") # S3, PG = 0.16 / RGCDCA

    # =====================================================================
    # GCDCA kinetic parameters -- S3.
    # =====================================================================
    kffrac <- fixed(0.05)
    label("GCDCA faecal-escape fraction of the ileum-lumen amount per hour (1/h)") # S3, Kf = 0.05 * ALu (de novo synthesis Ks = Kf)
    vmax_bsepc <- fixed(5.848)
    label("BSEP Vmax for GCDCA efflux; mg BSEP (umol/min/mg)") # S3, VmaxBSEPc (Kis 2009, +cholesterol)
    kmbsep <- fixed(4.3)
    label("BSEP Michaelis constant for GCDCA efflux (umol/L)") # S3, KmBSEP (Kis 2009)
    absep <- fixed(0.839)
    label("BSEP protein abundance; hepatocytes; reference individual (pmol/(10^6 cells))") # S3, deterministic aBSEP = 0.839 (Burt 2016)
    mwbsep <- fixed(140000)
    label("BSEP molecular weight (g/mol)") # S3, 140 kDa
    hepatocellularity <- fixed(99)
    label("Hepatocellularity; hepatocytes, liver (10^6 cells/g)") # S3, Hep (Barter 2007)
    liver_g_per_kg <- fixed(20)
    label("Liver weight per kg body weight (g/kg)") # S3, WL = 20 * BW (Soars 2002)
    qibfrac <- fixed(0.5)
    label("Fraction of biliary GCDCA going directly to ileum lumen (unitless)") # S3, QIb (Molino 1986)
    cbfs0 <- fixed(2.4)
    label("Fasting systemic plasma GCDCA concentration; before sens scaling (umol/L)") # S3, CBfs (Garcia-Canaveras 2012)
    gdose0 <- fixed(3020)
    label("Gall-bladder GCDCA content at start; before sens scaling (umol)") # S3, Gdose = 3020 (Sips 2018)
    sf_bile_acid_pool <- fixed(1)
    label("Empirical individual GCDCA-pool scaling factor (unitless)") # S3, sens (reference individual = 1)

    # =====================================================================
    # DON-dependent GCDCA ileal reabsorption -- S3 four-parameter logistic
    # fitted to the Caco-2 transport data (Figure 5A / main-text equation).
    # ka = kaBottom + (kaTop - kaBottom) / (1 + 10^((kaLogEC50 - Cdon_ileum) * kaHill))
    # =====================================================================
    ka_bottom <- fixed(-231.5)
    label("GCDCA reabsorption logistic bottom asymptote (1/h)") # S3, ka equation constant -231.5
    ka_top <- fixed(0.9222)
    label("GCDCA reabsorption logistic top asymptote; zero-inhibitor ka (1/h)") # S3, ka equation 0.9222
    ka_log_ec50 <- fixed(7.360)
    label("GCDCA reabsorption logistic midpoint on the DON ileum-concentration scale (umol/L)") # S3, ka equation 7.360
    ka_hill <- fixed(-0.3966)
    label("GCDCA reabsorption logistic slope (unitless)") # S3, ka equation -0.3966

    # =====================================================================
    # DON physicochemical parameters -- S3 (DON sub-model). Partition
    # numerators over the blood:plasma ratio RDON; resulting ratios match
    # Table S1.
    # =====================================================================
    bpr_don <- fixed(0.6523)
    label("DON blood:plasma ratio (unitless)") # S3, RDON = 0.6523
    fu_plasma_don <- fixed(0.862)
    label("DON fraction unbound in plasma (unitless)") # S3, FuDON = 0.862
    pc_liver_numerator_don <- fixed(0.76)
    label("DON liver:blood partition numerator (unitless)") # S3, PLDON = 0.76 / RDON (Table S1 1.17)
    pc_rapidly_perfused_numerator_don <- fixed(0.79)
    label("DON rapidly perfused:blood partition numerator (unitless)") # S3, PRDON = 0.79 / RDON (Table S1 1.21)
    pc_slowly_perfused_numerator_don <- fixed(0.64)
    label("DON slowly perfused:blood partition numerator (unitless)") # S3, PSDON = 0.64 / RDON (Table S1 0.99)
    pc_fat_numerator_don <- fixed(0.18)
    label("DON fat:blood partition numerator (unitless)") # S3, PFDON = 0.18 / RDON (Table S1 0.28)
    pc_intestine_numerator_don <- fixed(0.73)
    label("DON intestine:blood partition numerator (unitless)") # S3, PIDON = 0.73 / RDON (Table S1 1.12)

    # =====================================================================
    # DON absorption / transit -- S3 (DON sub-model).
    # =====================================================================
    papp_donc <- fixed(1.2883)
    label("DON in vivo apparent permeability coefficient (10^-4 cm/s)") # S3, PappDONc = 1.2883
    diameter_intestine <- fixed(0.5)
    label("Average diameter of small / large intestine (dm)") # S3, D = 0.5 {dm}
    length_jejunum <- fixed(30.0)
    label("Length of jejunum (dm)") # S3, L1 = 30 {dm}
    length_ileum <- fixed(30.0)
    label("Length of ileum (dm)") # S3, L2 = 30 {dm}
    length_colon <- fixed(18.7)
    label("Length of large intestine (dm)") # S3, L3 = 18.7 {dm}
    kst <- fixed(1.99)
    label("Stomach emptying rate (1/h)") # S3, ksto = 1.99
    k_jejunum_ileum <- fixed(2.17)
    label("DON transfer rate jejunum to ileum lumen (1/h)") # S3, kin1 = 2.17
    k_ileum_large_intestine <- fixed(0.25)
    label("DON transfer rate ileum to large-intestine lumen (1/h)") # S3, kin2 = 0.25

    # =====================================================================
    # DON clearance -- S3 (DON sub-model).
    # =====================================================================
    clint_donc <- fixed(0.008)
    label("Unscaled hepatic intrinsic clearance; per mg microsomal protein (mL/min/mg)") # S3, CLintDONc = 0.008 (Faeste 2018)
    mppgl <- fixed(32)
    label("Hepatic microsomal protein yield per gram liver (mg/g)") # S3, VLM = 32 (Barter 2007)
    gfr <- fixed(1.8)
    label("Glomerular filtration rate per kg body weight (mL/min/kg)") # S3, GFR = 1.8 (Walton 2004)
  })

  model({
    # =====================================================================
    # Scaled volumes (L) and blood flows (L/h). QC = 15 * BW^0.74 (Brown
    # et al. 1997). The DON rapidly perfused volume lumps the gall-bladder
    # fraction (S3 VRDON = (VRc + VGc) * BW).
    # =====================================================================
    VF <- fvol_fat * bw
    VL <- fvol_liver * bw
    VR <- fvol_rapidly_perfused * bw
    VS <- fvol_slowly_perfused * bw
    VB <- fvol_blood * bw
    VI <- fvol_intestine * bw
    VRDON <- (fvol_rapidly_perfused + fvol_gallbladder) * bw

    QC <- 15 * bw^0.74
    QF <- fq_fat * QC
    QL <- fq_liver * QC
    QS <- fq_slowly_perfused * QC
    QR <- fq_rapidly_perfused * QC
    QI <- fq_intestine * QC

    # =====================================================================
    # Partition coefficients (numerator / blood:plasma ratio).
    # =====================================================================
    PF <- kp_fat_numerator / bpr_gcdca
    PL <- kp_liver_numerator / bpr_gcdca
    PR <- kp_rapidly_perfused_numerator / bpr_gcdca
    PS <- kp_slowly_perfused_numerator / bpr_gcdca
    PG <- kp_gut_numerator / bpr_gcdca

    PLDON <- pc_liver_numerator_don / bpr_don
    PRDON <- pc_rapidly_perfused_numerator_don / bpr_don
    PSDON <- pc_slowly_perfused_numerator_don / bpr_don
    PFDON <- pc_fat_numerator_don / bpr_don
    PIDON <- pc_intestine_numerator_don / bpr_don

    # =====================================================================
    # DON intestinal absorption constants (S3). Papp (x10^-4 cm/s) -> dm/h;
    # luminal volumes / surface areas from intestinal geometry.
    # =====================================================================
    PappDON <- papp_donc / 10000 * 3600 / 10 # dm/h
    Vin1 <- 3.14 * (diameter_intestine / 2) * (diameter_intestine / 2) * length_jejunum
    SAin1 <- 3.14 * diameter_intestine * length_jejunum
    kab1 <- PappDON * SAin1 / Vin1
    Vin2 <- 3.14 * (diameter_intestine / 2) * (diameter_intestine / 2) * length_ileum
    SAin2 <- 3.14 * diameter_intestine * length_ileum
    kab2 <- PappDON * SAin2 / Vin2
    SAin3 <- 3.14 * diameter_intestine * length_colon
    kab3 <- PappDON * SAin3 / v_colon_lumen

    # =====================================================================
    # Sens-scaled pool quantities and BSEP Vmax IVIVE (S3). CLint and renal
    # GF for DON.
    # =====================================================================
    CBfs <- cbfs0 * sf_bile_acid_pool # fasting plasma GCDCA (umol/L)
    Gdose <- gdose0 * sf_bile_acid_pool # gall-bladder GCDCA content at start (umol)
    WL <- liver_g_per_kg * bw # liver weight (g)
    SF <- absep * mwbsep * hepatocellularity * WL * 60 * 1e-9 # mg BSEP / entire liver
    VmaxBSEP <- vmax_bsepc * SF # umol/h/entire liver

    CLintDON <- clint_donc * mppgl * (fvol_liver * 1000) * bw * 60 / 1000 # L/h
    GF <- gfr / 1000 * bw * 60 # L/h

    # =====================================================================
    # DON concentrations (umol/L). CV* are venous-equilibrium concentrations.
    # =====================================================================
    Cdon_ileum <- don_ileum / Vin2
    CIDON <- don_intestine / VI
    CVIDON <- CIDON / PIDON
    CLDON <- don_liver / VL
    CVLDON <- CLDON / PLDON
    CFDON <- don_fat / VF
    CVFDON <- CFDON / PFDON
    CRDON <- don_rapid / VRDON
    CVRDON <- CRDON / PRDON
    CSDON <- don_slow / VS
    CVSDON <- CSDON / PSDON
    CBDON <- don_blood / VB
    rclearDON <- CLintDON * CVLDON

    # =====================================================================
    # GCDCA concentrations (umol/L).
    # =====================================================================
    CL <- ba_liver / VL
    CVL <- CL / PL
    CI <- ba_intestine / VI
    CVI <- CI / PG
    CFba <- ba_fat / VF
    CVFba <- CFba / PF
    CRba <- ba_rapid / VR
    CVRba <- CRba / PR
    CSba <- ba_slow / VS
    CVSba <- CSba / PS
    CB <- ba_blood / VB

    # =====================================================================
    # DON-dependent GCDCA ileal reabsorption constant (S3 four-parameter
    # logistic in the DON ileum-lumen concentration). At zero DON this is
    # ~0.64/h.
    # =====================================================================
    ka_gcdca <- ka_bottom + (ka_top - ka_bottom) /
      (1 + 10^((ka_log_ec50 - Cdon_ileum) * ka_hill))

    # =====================================================================
    # GCDCA fluxes. BSEP efflux split 50/50 to gall bladder (QGbfrac) and
    # direct common-bile-duct delivery to ileum lumen (QIbfrac). Faecal
    # escape Kf = KfFrac * ileum-lumen amount; de novo synthesis Ks = Kf.
    # =====================================================================
    bsepEfflux <- VmaxBSEP * CVL / (kmbsep + CVL)
    QGbfrac <- 1 - qibfrac
    Kf <- kffrac * ba_lumen
    Ks <- Kf

    # =====================================================================
    # Gall-bladder contraction at three simulated daytime meals (08:00,
    # 12:00, 16:00). The deposited model empties the entire gall-bladder
    # content instantaneously (a Dirac pulse); rxode2 integrates continuous
    # ODEs, so the maintainers reproduce the full emptying with a short
    # high-rate window (~0.25 h, rate 30/h -> >99.9% emptied) gated to the
    # three daytime meal times via the time-of-day tod (as in the de Bruijn
    # 2022 model). Downstream users must solve on a grid fine enough to
    # resolve the 0.25 h emptying window.
    # =====================================================================
    tod <- t - 24 * floor(t / 24)
    meal1 <- (tod >= 8) * (tod < 8.25)
    meal2 <- (tod >= 12) * (tod < 12.25)
    meal3 <- (tod >= 16) * (tod < 16.25)
    atMeal <- meal1 + meal2 + meal3
    gbEmpty <- atMeal * 30 * ba_gallbladder # umol/h

    # =====================================================================
    # GCDCA sub-model ODEs (S3).
    # =====================================================================
    d/dt(ba_gallbladder) <- -gbEmpty + bsepEfflux * QGbfrac
    d/dt(ba_lumen) <- gbEmpty + bsepEfflux * qibfrac - Kf - ka_gcdca * ba_lumen
    d/dt(ba_liver) <- QL * CB + QI * CVI - (QL + QI) * CVL - bsepEfflux + Ks
    d/dt(ba_intestine) <- QI * (CB - CVI) + ka_gcdca * ba_lumen
    d/dt(ba_colon) <- Kf
    d/dt(ba_fat) <- QF * (CB - CVFba)
    d/dt(ba_rapid) <- QR * (CB - CVRba)
    d/dt(ba_slow) <- QS * (CB - CVSba)
    d/dt(ba_blood) <- QF * CVFba + (QL + QI) * CVL + QS * CVSba + QR * CVRba -
      (QF + QL + QS + QR + QI) * CB
    ba_gallbladder(0) <- Gdose

    # =====================================================================
    # DON sub-model ODEs (S3). DON meal doses enter don_stomach via events.
    # The deposited S3 liver line reads `QL*CB` (GCDCA arterial blood); this
    # is a copy-paste carry-over from the standalone S2 code (where CB was the
    # DON blood) and is inert for the GCDCA outputs because the DON liver does
    # not feed back to the ileum lumen. The physically correct DON arterial
    # term CBDON is used here; see the vignette Errata.
    # =====================================================================
    d/dt(don_stomach) <- -kst * don_stomach
    d/dt(don_jejunum) <- kst * don_stomach - k_jejunum_ileum * don_jejunum - kab1 * don_jejunum
    d/dt(don_ileum) <- k_jejunum_ileum * don_jejunum - k_ileum_large_intestine * don_ileum - kab2 * don_ileum
    d/dt(don_colon) <- k_ileum_large_intestine * don_ileum - kab3 * don_colon
    d/dt(don_intestine) <- QI * (CBDON - CVIDON) + kab1 * don_jejunum +
      kab2 * don_ileum + kab3 * don_colon
    d/dt(don_liver) <- QL * CBDON + QI * CVIDON - (QL + QI) * CVLDON - rclearDON
    d/dt(don_cleared) <- rclearDON
    d/dt(don_fat) <- QF * (CBDON - CVFDON)
    d/dt(don_rapid) <- QR * (CBDON - CVRDON)
    d/dt(don_slow) <- QS * (CBDON - CVSDON)
    d/dt(don_blood) <- (QL + QI) * CVLDON + QF * CVFDON + QS * CVSDON +
      QR * CVRDON - QC * CBDON - GF * CBDON * fu_plasma_don
    d/dt(don_auc) <- don_blood
    d/dt(don_urine) <- GF * CBDON * fu_plasma_don

    # =====================================================================
    # Observations (umol/L = uM). Cc is systemic plasma GCDCA (whole-blood
    # converted to plasma, plus the fasting systemic concentration CBfs, S3
    # CBtot). Cdon_ileum is the DON ileum-lumen concentration driving the
    # reabsorption inhibition. Deterministic: no residual error / IIV.
    # =====================================================================
    Cc <- CB / bpr_gcdca + CBfs # systemic plasma GCDCA
  })
}
