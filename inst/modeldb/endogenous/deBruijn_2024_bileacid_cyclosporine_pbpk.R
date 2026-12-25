deBruijn_2024_bileacid_cyclosporine_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited) coupling a generic 12-tissue drug model",
    "to a bile-acid homeostasis model, used to predict drug-induced",
    "cholestasis from hepatic bile-acid efflux inhibition (de Bruijn 2024,",
    "cyclosporine exemplar). The drug (cyclosporine) is described by a generic",
    "oral PBK model with compartments for adipose, bone, brain, gut, heart,",
    "kidney, liver, lung, muscle, skin, spleen, testes and arterial / venous",
    "blood plus a gut-lumen depot (structure from Punt et al. 2022); its free",
    "intrahepatic concentration competitively inhibits BSEP-mediated efflux of",
    "the exemplary bile acid glycochenodeoxycholic acid (GCDCA). The GCDCA",
    "model (from de Bruijn et al. 2023) circulates GCDCA enterohepatically",
    "through liver extracellular/intracellular water, gall bladder, jejunum,",
    "ileum, colon, portal vein, adipose, gut, rapidly- and slowly-perfused",
    "tissue and blood, with permeability-limited NTCP hepatic uptake,",
    "Michaelis-Menten BSEP canalicular efflux (split QGb / 1-QGb between gall",
    "bladder and duodenum), ASBT ileal reabsorption and de-novo hepatic",
    "synthesis set equal to faecal excretion (fec). Competitive BSEP",
    "inhibition raises the apparent Km by 1 + Cliverfree/Ki, so intrahepatic",
    "GCDCA accumulates under drug exposure; with no drug the model reduces to",
    "healthy GCDCA homeostasis. A single fed period (first 1.5 h) drives gall",
    "bladder emptying and faster intestinal transit. Deterministic: the",
    "publication reports no IIV and no residual error. Two individual",
    "risk-factor scenarios are left as overridable fixed parameters -- a larger",
    "bile-acid pool (sens) and a lower BSEP abundance (aBSEP); see the",
    "validation vignette.",
    sep = " "
  )
  reference <- paste(
    "de Bruijn VMP, Wang Z, Blok S, Rietjens IMCM, Bouwmeester H. From hazard",
    "to risk prioritization: a case study to predict drug-induced cholestasis",
    "using physiologically based kinetic modeling. Arch Toxicol.",
    "2024;98(9):3077-3095. doi:10.1007/s00204-024-03775-6. PMCID: PMC11324677.",
    "The complete deSolve ODE listing and all physiological, partition,",
    "scaling and kinetic parameter values are in the authors' GitHub",
    "repository (https://github.com/Veronique-de-Bruijn/PBK-model-cholestasis:",
    "functions/20230713_cmp_liver_cBA_work.R model equations,",
    "functions/20230714_run_cBA_work.R parameter values,",
    "input/inputDataFile_final.csv compound-specific parameters). The generic",
    "drug PBK structure is from Punt et al. (2022) and the bile-acid PBK model",
    "from de Bruijn et al. (2023); the main-text equations are Eqs. 1-5 and the",
    "cyclosporine summary is Table 2.",
    sep = " "
  )
  vignette <- "deBruijn_2024_cholestasis_prioritization"
  units <- list(
    time = "h",
    dosing = paste(
      "umol (cyclosporine, into drug_depot; an oral dose of D mg is",
      "amt = D * 1000 / 1203 umol, with f(drug_depot) = Fa). The gall-bladder",
      "GCDCA content is an initial condition, not a dose."
    ),
    concentration = "umol/L (= uM)"
  )

  # Every ODE state is in amount units (umol). drug_clmet and drug_clrenal are
  # cumulative clearance integrators (no volume / concentration) kept so the
  # drug mass balance closes. All states are paper-mechanistic PBK compartments
  # outside the canonical register, so each is declared in
  # paper_specific_compartments.
  compartmentData <- list(
    drug_adipose = list(
      analyte = "Cyclosporine in adipose tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    drug_bone = list(analyte = "Cyclosporine in bone", units = "umol", specimen = "tissue", verified = TRUE),
    drug_brain = list(analyte = "Cyclosporine in brain", units = "umol", specimen = "tissue", verified = TRUE),
    drug_gut = list(analyte = "Cyclosporine in gut tissue", units = "umol", specimen = "tissue", verified = TRUE),
    drug_heart = list(analyte = "Cyclosporine in heart", units = "umol", specimen = "tissue", verified = TRUE),
    drug_kidney = list(analyte = "Cyclosporine in kidney", units = "umol", specimen = "tissue", verified = TRUE),
    drug_liver = list(analyte = "Cyclosporine in liver", units = "umol", specimen = "tissue", verified = TRUE),
    drug_lung = list(analyte = "Cyclosporine in lung", units = "umol", specimen = "tissue", verified = TRUE),
    drug_muscle = list(analyte = "Cyclosporine in muscle", units = "umol", specimen = "tissue", verified = TRUE),
    drug_skin = list(analyte = "Cyclosporine in skin", units = "umol", specimen = "tissue", verified = TRUE),
    drug_spleen = list(analyte = "Cyclosporine in spleen", units = "umol", specimen = "tissue", verified = TRUE),
    drug_testes = list(analyte = "Cyclosporine in testes", units = "umol", specimen = "tissue", verified = TRUE),
    drug_venous = list(
      analyte = "Cyclosporine in venous blood",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    drug_arterial = list(
      analyte = "Cyclosporine in arterial blood",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    drug_rest = list(
      analyte = "Cyclosporine in rest-of-body tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    drug_depot = list(
      analyte = "Cyclosporine in the gut lumen (absorption site)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    drug_clmet = list(
      analyte = "Cyclosporine cleared hepatically (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    drug_clrenal = list(
      analyte = "Cyclosporine cleared renally (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ba_adipose = list(analyte = "GCDCA in adipose tissue", units = "umol", specimen = "tissue", verified = TRUE),
    ba_gut = list(analyte = "GCDCA in gut tissue", units = "umol", specimen = "tissue", verified = TRUE),
    ba_liver_iw = list(
      analyte = "GCDCA in liver intracellular water",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    ba_liver_ew = list(
      analyte = "GCDCA in liver extracellular water",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    ba_portal = list(analyte = "GCDCA in portal vein blood", units = "umol", specimen = "whole blood", verified = TRUE),
    ba_slow = list(analyte = "GCDCA in slowly perfused tissue", units = "umol", specimen = "tissue", verified = TRUE),
    ba_rapid = list(analyte = "GCDCA in rapidly perfused tissue", units = "umol", specimen = "tissue", verified = TRUE),
    ba_gallbladder = list(
      analyte = "GCDCA stored in the gall bladder",
      units = "umol",
      specimen = "bile",
      verified = TRUE
    ),
    ba_jejunum = list(
      analyte = "GCDCA in the upper intestinal lumen (jejunum)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ba_ileum = list(
      analyte = "GCDCA in the lower intestinal lumen (ileum, ASBT reabsorption site)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ba_colon = list(analyte = "GCDCA in the colon lumen", units = "umol", specimen = "not applicable", verified = TRUE),
    ba_blood = list(analyte = "GCDCA in systemic blood", units = "umol", specimen = "whole blood", verified = TRUE)
  )

  paper_specific_compartments <- c(
    "drug_adipose",
    "drug_bone",
    "drug_brain",
    "drug_gut",
    "drug_heart",
    "drug_kidney",
    "drug_liver",
    "drug_lung",
    "drug_muscle",
    "drug_skin",
    "drug_spleen",
    "drug_testes",
    "drug_venous",
    "drug_arterial",
    "drug_rest",
    "drug_depot",
    "drug_clmet",
    "drug_clrenal",
    "ba_adipose",
    "ba_gut",
    "ba_liver_iw",
    "ba_liver_ew",
    "ba_portal",
    "ba_slow",
    "ba_rapid",
    "ba_gallbladder",
    "ba_jejunum",
    "ba_ileum",
    "ba_colon",
    "ba_blood"
  )
  paper_specific_parameters <- c(
    "bpr_ba",
    "cbfs_cba",
    "fec",
    "fqad",
    "fqbo",
    "fqbr",
    "fqgu",
    "fqh",
    "fqhe",
    "fqki",
    "fqmu",
    "fqre",
    "fqsk",
    "fqsp",
    "fqte",
    "fuinc",
    "fup",
    "fvol_adipose",
    "fvol_arterial",
    "fvol_bone",
    "fvol_brain",
    "fvol_gut",
    "fvol_heart",
    "fvol_kidney",
    "fvol_liver",
    "fvol_liver_extracellular",
    "fvol_liver_intracellular",
    "fvol_lung",
    "fvol_muscle",
    "fvol_portal_vein",
    "fvol_rest",
    "fvol_skin",
    "fvol_spleen",
    "fvol_testes",
    "fvol_venous",
    "gdose",
    "ge",
    "ki",
    "kmasbt",
    "kmntcp",
    "kp_adipose",
    "kp_adipose_cba",
    "kp_bone",
    "kp_brain",
    "kp_gut",
    "kp_gut_cba",
    "kp_heart",
    "kp_kidney",
    "kp_liver",
    "kp_liver_extracellular_cba",
    "kp_lung",
    "kp_muscle",
    "kp_rapidly_perfused_cba",
    "kp_skin",
    "kp_slowly_perfused_cba",
    "kp_spleen",
    "kti_fasted",
    "kti_fed",
    "ktj_fasted",
    "ktj_fed",
    "qgb",
    "scaling_for_liver",
    "sf_oatp",
    "v_ileum_lumen",
    "vmax_asbtc",
    "vmax_ntcpc",
    "wl"
  )

  # Cyclosporine enters the gut lumen (absorption site) as an oral dose; the
  # gall-bladder GCDCA content is set as an initial condition in model().
  dosing <- c(
    "drug_depot"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy adult reference individual; cholestasis risk factors (increased bile-acid pool, reduced BSEP abundance) explored",
    age_range = "adult",
    weight_median = "70 kg (reference body weight)",
    dose_range = "Cyclosporine 15 mg/kg (maximal prescribed daily oral dose); other drugs in the paper span 0.086-28.6 mg/kg (Table 2).",
    notes = paste(
      "NOT a population fit -- a deterministic in vitro / in silico PBK model.",
      "Physiological volumes and blood flows are human reference values; the",
      "generic drug model structure is from Punt et al. (2022) and the bile-acid",
      "model from de Bruijn et al. (2023). Cyclosporine physicochemical and",
      "kinetic inputs use the combination selected in Table S3 (pkCSM total",
      "clearance, Berezhkovskiy tissue partitioning, Lobell & Sivarajah in-silico",
      "fraction unbound); tissue:plasma partition coefficients were computed",
      "per-tissue by Chemicalize + Berezhkovskiy (2004) and are carried as the",
      "deposited numeric values. The BSEP inhibition constant Ki is derived from",
      "the IC50 for glycocholic-acid efflux in suspension-cultured primary human",
      "hepatocytes (Zhang et al. 2016) via the Cheng-Prusoff relation (Eq. 4)",
      "and non-specific-binding correction (Kilford et al. 2008). BSEP Vmax/Km",
      "are from an Sf9 vesicular transport assay (Kis et al. 2009); NTCP and ASBT",
      "kinetics and the enterohepatic rate constants are from de Bruijn et al.",
      "(2023). Two risk-factor scenarios are left as overridable fixed",
      "parameters: a 1.5-fold larger bile-acid pool (sens = 1.5, scaling the",
      "gall-bladder initial content) and a low BSEP abundance (aBSEP = 0.23 vs",
      "reference 0.839 pmol/10^6 hepatocytes, the Burt et al. 2016 mean - 3 SD)."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- run script (functions/20230714_run_cBA_work.R)
    # pars list. Tissue volumes and blood flows are fractions of body weight
    # and cardiac output; all fixed.
    # =====================================================================
    bw <- fixed(70)
    label("Body weight (kg)") # run script, BW = 70
    fvol_adipose <- fixed(0.21)
    label("Adipose volume fraction of BW (unitless)") # run script, FVad
    fvol_bone <- fixed(0.085629)
    label("Bone volume fraction of BW (unitless)") # run script, FVbo
    fvol_brain <- fixed(0.02)
    label("Brain volume fraction of BW (unitless)") # run script, FVbr
    fvol_gut <- fixed(0.0171)
    label("Gut volume fraction of BW (unitless)") # run script, FVgu
    fvol_heart <- fixed(0.0047)
    label("Heart volume fraction of BW (unitless)") # run script, FVhe
    fvol_kidney <- fixed(0.0044)
    label("Kidney volume fraction of BW (unitless)") # run script, FVki
    fvol_liver <- fixed(0.021)
    label("Liver volume fraction of BW (unitless)") # run script, FVli
    fvol_liver_intracellular <- fixed(0.017535)
    label("Liver intracellular-water volume fraction of BW (unitless)") # run script, FVliw
    fvol_liver_extracellular <- fixed(0.003465)
    label("Liver extracellular-water volume fraction of BW (unitless)") # run script, FVlew
    fvol_lung <- fixed(0.0076)
    label("Lung volume fraction of BW (unitless)") # run script, FVlu
    fvol_muscle <- fixed(0.4)
    label("Muscle volume fraction of BW (unitless)") # run script, FVmu
    fvol_skin <- fixed(0.0371)
    label("Skin volume fraction of BW (unitless)") # run script, FVsk
    fvol_spleen <- fixed(0.0026)
    label("Spleen volume fraction of BW (unitless)") # run script, FVsp
    fvol_testes <- fixed(0.01)
    label("Testes volume fraction of BW (unitless)") # run script, FVte
    fvol_venous <- fixed(0.0514)
    label("Venous blood volume fraction of BW (unitless)") # run script, FVve
    fvol_portal_vein <- fixed(0.0064)
    label("Portal vein volume fraction of BW (unitless)") # run script, FVpv
    fvol_arterial <- fixed(0.0257)
    label("Arterial blood volume fraction of BW (unitless)") # run script, FVar
    fvol_rest <- fixed(0.0997711)
    label("Rest-of-body volume fraction of BW (unitless)") # run script, FVre
    v_ileum_lumen <- fixed(5.9)
    label("Ileum lumen volume (L)") # run script, Vil = 5.9
    qc <- fixed(389.988)
    label("Cardiac output (L/h)") # run script, QC = 389.988
    fqad <- fixed(0.05)
    label("Fraction of cardiac output to adipose (unitless)") # run script, FQad
    fqbo <- fixed(0.05)
    label("Fraction of cardiac output to bone (unitless)") # run script, FQbo
    fqbr <- fixed(0.12)
    label("Fraction of cardiac output to brain (unitless)") # run script, FQbr
    fqgu <- fixed(0.146462)
    label("Fraction of cardiac output to gut (unitless)") # run script, FQgu
    fqhe <- fixed(0.04)
    label("Fraction of cardiac output to heart (unitless)") # run script, FQhe
    fqki <- fixed(0.19)
    label("Fraction of cardiac output to kidney (unitless)") # run script, FQki
    fqh <- fixed(0.215385)
    label("Fraction of cardiac output to liver (total hepatic) (unitless)") # run script, FQh
    fqmu <- fixed(0.17)
    label("Fraction of cardiac output to muscle (unitless)") # run script, FQmu
    fqsk <- fixed(0.05)
    label("Fraction of cardiac output to skin (unitless)") # run script, FQsk
    fqsp <- fixed(0.017231)
    label("Fraction of cardiac output to spleen (unitless)") # run script, FQsp
    fqte <- fixed(0.01076)
    label("Fraction of cardiac output to testes (unitless)") # run script, FQte
    fqre <- fixed(0.103855)
    label("Fraction of cardiac output to rest-of-body (unitless)") # run script, FQre

    # =====================================================================
    # Cyclosporine physicochemical / kinetic parameters -- input row
    # (compound = Cyclosporine, reference = PDD.max, method.BSEP = SHH) with
    # the Table S3 method combination: pkCSM clearance, Berezhkovskiy
    # partitioning, Lobell & Sivarajah in-silico Fup.
    # =====================================================================
    ka <- fixed(0.140096632547727)
    label("Cyclosporine absorption rate, gut lumen to gut tissue (1/h)") # input CSV, Ka (Hou et al. 2004 QSAR)
    fa <- fixed(0.362576026762338)
    label("Cyclosporine fraction absorbed (unitless)") # input CSV, Fa (Hou et al. 2004 QSAR)
    fup <- fixed(0.0839798380440599)
    label("Cyclosporine fraction unbound in plasma (unitless)") # input CSV, Fup (Lobell & Sivarajah 2003, in silico)
    fuinc <- fixed(1)
    label("Cyclosporine fraction unbound in hepatocyte incubation (unitless)") # input CSV, Fuinc (pkCSM path, no hepatocyte-binding correction)
    clint <- fixed(3.655947916)
    label("Cyclosporine clearance input (pkCSM total clearance) (mL/min/kg)") # input CSV, Clint (Pires et al. 2015, pkCSM in silico)
    scaling_for_liver <- fixed(0)
    label("Liver-scaling switch for CLmet; 0 for pkCSM-clearance drugs (unitless)") # run script, scaling.for.liver = 0 (pkCSM path)
    scaling_clearance <- fixed(70)
    label("Clearance scaling factor; = BW for the pkCSM total-clearance path (unitless)") # run script, SF = scaling.factor = 70
    cl_renal <- fixed(6.7)
    label("Renal clearance of free drug (L/h)") # run script, CLrenal = 6.7
    bpr <- fixed(0.55)
    label("Cyclosporine blood:plasma ratio (unitless)") # input CSV, BP = 0.55 (acidic; 1 - hematocrit)
    ki <- fixed(0.00488474278989244)
    label("BSEP inhibition constant for cyclosporine (umol/L)") # Table 2, Ki = 4.88 nM; input CSV Ki (Eq. 4, Zhang 2016 IC50)
    kp_adipose <- fixed(17.5109378335115)
    label("Cyclosporine adipose:plasma partition coefficient (unitless)") # input CSV, Kpad (Berezhkovskiy 2004)
    kp_bone <- fixed(9.11961228874414)
    label("Cyclosporine bone:plasma partition coefficient (unitless)") # input CSV, Kpbo (Berezhkovskiy 2004)
    kp_brain <- fixed(7.73593482427871)
    label("Cyclosporine brain:plasma partition coefficient (unitless)") # input CSV, Kpbr (Berezhkovskiy 2004)
    kp_gut <- fixed(6.71700088594348)
    label("Cyclosporine gut:plasma partition coefficient (unitless)") # input CSV, Kpgu (Berezhkovskiy 2004)
    kp_heart <- fixed(11.5999209295467)
    label("Cyclosporine heart:plasma partition coefficient (unitless)") # input CSV, Kphe (Berezhkovskiy 2004)
    kp_kidney <- fixed(5.17963691437081)
    label("Cyclosporine kidney:plasma partition coefficient (unitless)") # input CSV, Kpki (Berezhkovskiy 2004)
    kp_liver <- fixed(5.61954997602228)
    label("Cyclosporine liver:plasma partition coefficient (unitless)") # input CSV, Kpli (Berezhkovskiy 2004)
    kp_lung <- fixed(0.942568164528311)
    label("Cyclosporine lung:plasma partition coefficient (unitless)") # input CSV, Kplu (Berezhkovskiy 2004)
    kp_muscle <- fixed(2.07367197768149)
    label("Cyclosporine muscle:plasma partition coefficient; also used for testes and rest (unitless)") # input CSV, Kpmu (Berezhkovskiy 2004)
    kp_skin <- fixed(4.96776131623194)
    label("Cyclosporine skin:plasma partition coefficient (unitless)") # input CSV, Kpsk (Berezhkovskiy 2004)
    kp_spleen <- fixed(2.66360288504707)
    label("Cyclosporine spleen:plasma partition coefficient (unitless)") # input CSV, Kpsp (Berezhkovskiy 2004)

    # =====================================================================
    # GCDCA (bile-acid) model parameters -- run script pars list
    # (bile-acid PBK model from de Bruijn et al. 2023).
    # =====================================================================
    gdose <- fixed(3020)
    label("Gall-bladder GCDCA content at start; before sens scaling (umol)") # run script, Gdose = 3020
    kp_adipose_cba <- fixed(0.05)
    label("GCDCA adipose:plasma partition coefficient (unitless)") # run script, Kpad_cBA
    kp_gut_cba <- fixed(0.18)
    label("GCDCA gut:plasma partition coefficient (unitless)") # run script, Kpgu_cBA
    kp_slowly_perfused_cba <- fixed(0.19)
    label("GCDCA slowly-perfused:plasma partition coefficient (unitless)") # run script, Kpslp_cBA
    kp_rapidly_perfused_cba <- fixed(0.136)
    label("GCDCA rapidly-perfused:plasma partition coefficient (unitless)") # run script, Kpra_cBA
    kp_liver_extracellular_cba <- fixed(0.31)
    label("GCDCA liver-extracellular-water:plasma partition coefficient (unitless)") # run script, Kplew_cBA
    bpr_ba <- fixed(0.55)
    label("GCDCA blood:plasma ratio (unitless)") # run script, BP_BA = 0.55
    qgb <- fixed(0.5)
    label("Fraction of biliary GCDCA stored in the gall bladder (unitless)") # run script, QGb = 0.5
    ka_cBA <- fixed(0.09)
    label("GCDCA absorption rate from jejunum and colon (1/h)") # run script, ka_cBA
    ktj_fed <- fixed(2.155)
    label("Jejunal (upper intestinal) transit rate, fed state (1/h)") # run script, ktj_fed
    ktj_fasted <- fixed(2.44)
    label("Jejunal (upper intestinal) transit rate, fasted state (1/h)") # run script, ktj_fasted
    kti_fed <- fixed(1.2)
    label("Ileal (lower intestinal) transit rate, fed state (1/h)") # run script, kti_fed
    kti_fasted <- fixed(2.76)
    label("Ileal (lower intestinal) transit rate, fasted state (1/h)") # run script, kti_fasted
    ge <- fixed(1.2)
    label("Gall-bladder emptying rate during the fed period (1/h)") # run script, ge = 1.2
    fec <- fixed(0.05)
    label("Fraction of colonic GCDCA excreted faecally; equals de-novo synthesis (1/h)") # run script, fec = 0.05
    absep <- fixed(0.839)
    label("BSEP protein abundance; reference individual (pmol/(10^6 cells))") # run script, aBSEP = 0.839 (Burt 2016)
    mwbsep <- fixed(140000)
    label("BSEP molecular weight (g/mol)") # run script, MWBSEP = 140000
    hep <- fixed(99)
    label("Hepatocellularity; liver (10^6 cells/g)") # run script, Hep = 99
    wl <- fixed(1400)
    label("Liver weight (g)") # run script, WL = 1400
    vmax_bsepc <- fixed(5.848)
    label("BSEP Vmax for GCDCA efflux; per mg BSEP (umol/min/mg)") # run script, VmaxBSEPc (Kis 2009)
    kmbsep <- fixed(4.3)
    label("BSEP Michaelis constant for GCDCA efflux (umol/L)") # run script, KmBSEP = 4.3 (Kis 2009)
    vmax_ntcpc <- fixed(510)
    label("NTCP Vmax for GCDCA uptake; per 10^6 hepatocytes (pmol/(10^6 cells)/min)") # run script, VmaxNTCPc = 510
    kmntcp <- fixed(5.284)
    label("NTCP Michaelis constant for GCDCA uptake (umol/L)") # run script, KmNTCP = 5.284
    sf_oatp <- fixed(1.25)
    label("Scaling factor correcting NTCP uptake for OATP contribution (unitless)") # run script, SF_OATP = 1.25
    vmax_asbtc <- fixed(203.2)
    label("ASBT Vmax for GCDCA ileal uptake; per ileal surface area (pmol/cm^2/min)") # run script, VmaxASBTc = 203.2
    kmasbt <- fixed(0.662)
    label("ASBT Michaelis constant for GCDCA ileal uptake (umol/L)") # run script, KmASBT = 0.662
    cbfs_cba <- fixed(0.45)
    label("Fasting systemic plasma GCDCA concentration (umol/L)") # run script, CBfs_cBA = 0.45
    sens <- fixed(1)
    label("Bile-acid-pool scaling factor; scales gall-bladder initial content (unitless)") # run script, AGdose = Gdose * sens (reference individual = 1)
  })

  model({
    # =====================================================================
    # Scaled tissue volumes (L) and blood flows (L/h). Lumped bile-acid
    # tissue groups (slow, rapid) and the blood/portal split follow the
    # deposited code (functions/20230713_cmp_liver_cBA_work.R).
    # =====================================================================
    Vad <- bw * fvol_adipose
    Vbo <- bw * fvol_bone
    Vbr <- bw * fvol_brain
    Vgu <- bw * fvol_gut
    Vhe <- bw * fvol_heart
    Vki <- bw * fvol_kidney
    Vli <- bw * fvol_liver
    Vliw <- bw * fvol_liver_intracellular
    Vlew <- bw * fvol_liver_extracellular
    Vlu <- bw * fvol_lung
    Vmu <- bw * fvol_muscle
    Vsk <- bw * fvol_skin
    Vsp <- bw * fvol_spleen
    Vte <- bw * fvol_testes
    Vve <- bw * fvol_venous
    Var <- bw * fvol_arterial
    Vpv <- bw * fvol_portal_vein
    Vre <- bw * fvol_rest
    Vbl <- bw * (fvol_venous + fvol_arterial - fvol_portal_vein)
    Vslp <- bw * (fvol_bone + fvol_skin + fvol_rest)
    Vra <- bw * (1 - fvol_adipose - fvol_gut - fvol_liver - fvol_venous - fvol_arterial - fvol_bone - fvol_skin - fvol_rest)

    Qad <- qc * fqad
    Qbo <- qc * fqbo
    Qbr <- qc * fqbr
    Qgu <- qc * fqgu
    Qhe <- qc * fqhe
    Qki <- qc * fqki
    Qh <- qc * fqh
    Qmu <- qc * fqmu
    Qsk <- qc * fqsk
    Qsp <- qc * fqsp
    Qte <- qc * fqte
    Qre <- qc * fqre
    Qpv <- qc * fqgu + qc * fqsp
    Qha <- qc * fqh - qc * fqgu - qc * fqsp
    Qslp <- qc * (fqbo + fqsk + fqre)
    Qrp <- qc * (1 - fqad - fqgu - fqh - fqbo - fqsk - fqre)
    # total venous return / lung throughput (Qh = Qha + Qgu + Qsp)
    sumQ <- Qad + Qbo + Qbr + Qhe + Qki + Qha + Qgu + Qsp + Qmu + Qsk + Qte + Qre

    # =====================================================================
    # Cyclosporine tissue concentrations (umol/L) and clearance. CLmet is the
    # Vli-scaled hepatic clearance; for the pkCSM path scaling_for_liver = 0 so
    # CLmet = 0 and systemic clearance is renal only -- this reproduces the
    # deposited parameterization (Table 2 ratio max free hepatic:Ki = 12.9).
    # =====================================================================
    Cadipose <- drug_adipose / Vad
    Cbone <- drug_bone / Vbo
    Cbrain <- drug_brain / Vbr
    Cgut <- drug_gut / Vgu
    Cheart <- drug_heart / Vhe
    Ckidney <- drug_kidney / Vki
    Cliver <- drug_liver / Vli
    Clung <- drug_lung / Vlu
    Cmuscle <- drug_muscle / Vmu
    Cskin <- drug_skin / Vsk
    Cspleen <- drug_spleen / Vsp
    Ctestes <- drug_testes / Vte
    Cvenous <- drug_venous / Vve
    Carterial <- drug_arterial / Var
    Crest <- drug_rest / Vre
    Cplasmavenous <- Cvenous / bpr
    CLmet <- (clint / fuinc) * scaling_clearance * (Vli * scaling_for_liver) * 60 / 1000
    Cliverfree <- (Cliver / kp_liver * bpr) * fup
    Cplasmavenousfree <- Cplasmavenous * fup

    # =====================================================================
    # Generic cyclosporine PBK ODEs (amounts, umol). Gut and spleen drain to
    # the liver via the portal vein; the liver returns to venous blood at Qh.
    # =====================================================================
    d/dt(drug_adipose) <- Qad * (Carterial - Cadipose / kp_adipose * bpr)
    d/dt(drug_bone) <- Qbo * (Carterial - Cbone / kp_bone * bpr)
    d/dt(drug_brain) <- Qbr * (Carterial - Cbrain / kp_brain * bpr)
    d/dt(drug_gut) <- ka * drug_depot + Qgu * (Carterial - Cgut / kp_gut * bpr)
    d/dt(drug_heart) <- Qhe * (Carterial - Cheart / kp_heart * bpr)
    d/dt(drug_kidney) <- Qki * (Carterial - Ckidney / kp_kidney * bpr) - cl_renal * Cplasmavenousfree
    d/dt(drug_liver) <- Qha * Carterial + Qgu * (Cgut / kp_gut * bpr) +
      Qsp * (Cspleen / kp_spleen * bpr) - Qh * (Cliver / kp_liver * bpr) - Cliverfree * CLmet
    d/dt(drug_lung) <- sumQ * Cvenous - sumQ * (Clung / kp_lung * bpr)
    d/dt(drug_muscle) <- Qmu * (Carterial - Cmuscle / kp_muscle * bpr)
    d/dt(drug_skin) <- Qsk * (Carterial - Cskin / kp_skin * bpr)
    d/dt(drug_spleen) <- Qsp * (Carterial - Cspleen / kp_spleen * bpr)
    d/dt(drug_testes) <- Qte * (Carterial - Ctestes / kp_muscle * bpr) # testes uses muscle partition (code)
    d/dt(drug_venous) <- Qad * (Cadipose / kp_adipose * bpr) + Qbo * (Cbone / kp_bone * bpr) +
      Qbr * (Cbrain / kp_brain * bpr) + Qhe * (Cheart / kp_heart * bpr) +
      Qki * (Ckidney / kp_kidney * bpr) + Qh * (Cliver / kp_liver * bpr) +
      Qmu * (Cmuscle / kp_muscle * bpr) + Qsk * (Cskin / kp_skin * bpr) +
      Qte * (Ctestes / kp_muscle * bpr) + Qre * (Crest / kp_muscle * bpr) - sumQ * Cvenous
    d/dt(drug_arterial) <- sumQ * (Clung / kp_lung * bpr) - sumQ * Carterial
    d/dt(drug_rest) <- Qre * (Carterial - Crest / kp_muscle * bpr) # rest uses muscle partition (code)
    d/dt(drug_depot) <- -ka * drug_depot
    d/dt(drug_clmet) <- Cliverfree * CLmet
    d/dt(drug_clrenal) <- cl_renal * Cplasmavenousfree
    f(drug_depot) <- fa

    # =====================================================================
    # GCDCA transporter scaling and competitive BSEP inhibition (Eqs. 3, 5).
    # The apparent Km rises with the free intrahepatic drug concentration, so
    # BSEP efflux falls and intrahepatic GCDCA accumulates. SF_ASBT = ileal
    # surface area 4712 cm2 * 2.8 villous amplification * 1e-6.
    # =====================================================================
    SF_BSEP <- absep * mwbsep * hep * wl * 1e-9
    SF_NTCP <- hep * wl * 1e-6
    SF_ASBT <- 4712 * 2.8 * 1e-6
    VmaxBSEP <- vmax_bsepc * SF_BSEP * 60
    VmaxNTCP <- vmax_ntcpc * SF_NTCP * sf_oatp * 60
    VmaxASBT <- vmax_asbtc * SF_ASBT * 60
    KmBSEPapp <- kmbsep * (1 + Cliverfree / ki)
    QIb <- 1 - qgb

    # fed state = first 1.5 h: faster emptying and transit
    fed <- (t < 1.5)
    kti <- fed * kti_fed + (1 - fed) * kti_fasted
    ktj <- fed * ktj_fed + (1 - fed) * ktj_fasted

    # GCDCA concentrations (umol/L)
    Cadipose_cBA <- ba_adipose / Vad
    Cgut_cBA <- ba_gut / Vgu
    Cileum_cBA <- ba_ileum / v_ileum_lumen
    Cliverew_cBA <- ba_liver_ew / Vlew
    Cliveriw_cBA <- ba_liver_iw / Vliw
    Cslowlyper_cBA <- ba_slow / Vslp
    Crapidlyper_cBA <- ba_rapid / Vra
    Cportal_cBA <- ba_portal / Vpv
    Cblood_cBA <- ba_blood / Vbl

    # transporter fluxes (umol/h)
    bsepEfflux <- VmaxBSEP * Cliveriw_cBA / (KmBSEPapp + Cliveriw_cBA)
    ntcpUptake <- VmaxNTCP * (Cliverew_cBA / kp_liver_extracellular_cba * bpr_ba) /
      (kmntcp + Cliverew_cBA / kp_liver_extracellular_cba * bpr_ba)
    asbtUptake <- VmaxASBT * Cileum_cBA / (kmasbt + Cileum_cBA)

    # =====================================================================
    # GCDCA (bile-acid) ODEs (amounts, umol). De-novo hepatic synthesis is set
    # equal to faecal excretion (fec * ba_colon re-enters liver IW).
    # =====================================================================
    d/dt(ba_adipose) <- Qad * (Cblood_cBA - Cadipose_cBA / kp_adipose_cba * bpr_ba)
    d/dt(ba_gut) <- Qgu * (Cblood_cBA - Cgut_cBA / kp_gut_cba * bpr_ba)
    d/dt(ba_liver_iw) <- ntcpUptake + fec * ba_colon - bsepEfflux
    d/dt(ba_liver_ew) <- Qha * (Cblood_cBA - Cliverew_cBA / kp_liver_extracellular_cba * bpr_ba) +
      Qpv * (Cportal_cBA - Cliverew_cBA / kp_liver_extracellular_cba * bpr_ba) - ntcpUptake
    d/dt(ba_portal) <- ka_cBA * ba_jejunum + asbtUptake + ka_cBA * ba_colon - Qpv * Cportal_cBA
    d/dt(ba_slow) <- Qslp * (Cblood_cBA - Cslowlyper_cBA / kp_slowly_perfused_cba * bpr_ba)
    d/dt(ba_rapid) <- Qrp * (Cblood_cBA - Crapidlyper_cBA / kp_rapidly_perfused_cba * bpr_ba)
    d/dt(ba_gallbladder) <- -ge * fed * ba_gallbladder + bsepEfflux * qgb
    d/dt(ba_jejunum) <- ge * fed * ba_gallbladder + bsepEfflux * QIb -
      ka_cBA * ba_jejunum - ktj * ba_jejunum
    d/dt(ba_ileum) <- ktj * ba_jejunum - kti * ba_ileum - asbtUptake
    d/dt(ba_colon) <- kti * ba_ileum - ka_cBA * ba_colon - fec * ba_colon
    d/dt(ba_blood) <- Qad * Cadipose_cBA / kp_adipose_cba * bpr_ba +
      Qgu * Cgut_cBA / kp_gut_cba * bpr_ba + Qh * Cliverew_cBA / kp_liver_extracellular_cba * bpr_ba +
      Qslp * Cslowlyper_cBA / kp_slowly_perfused_cba * bpr_ba + Qrp * Crapidlyper_cBA / kp_rapidly_perfused_cba * bpr_ba -
      (Qad + Qha + Qslp + Qrp + Qgu) * Cblood_cBA
    ba_gallbladder(0) <- gdose * sens

    # =====================================================================
    # Observations (umol/L = uM). Deterministic model: de Bruijn 2024 reports
    # no residual error / IIV. gcdca_liver is the intrahepatic GCDCA (the
    # cholestasis accumulation marker); cyclosporine_liver_free is the free
    # intrahepatic drug concentration compared with Ki (Fig. 5).
    # =====================================================================
    Cc <- Cblood_cBA / bpr_ba + cbfs_cba # systemic plasma GCDCA
    gcdca_liver <- Cliveriw_cBA # intrahepatic (intracellular-water) GCDCA (cholestasis marker)
    gcdca_liver_ew <- Cliverew_cBA # liver extracellular-water GCDCA (deposited code's mislabeled plotting column)
    Cc_cyclosporine <- Cplasmavenous # plasma cyclosporine
    cyclosporine_liver_free <- Cliverfree # free intrahepatic cyclosporine
  })
}
