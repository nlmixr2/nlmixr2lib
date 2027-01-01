LHostis_2023_gefitinib_qsp <- function() {
  description <- "QSP. In Silico EGFR-mutant Lung Adenocarcinoma (ISELA, V1) knowledge-based mechanistic model of gefitinib (L'Hostis 2023). Multi-scale (in vitro spheroid, mouse PDX xenograft, human clinical) model of tumour-size evolution and time to progression (TTP) under daily oral gefitinib. One-compartment oral gefitinib PK (depot, central) feeds a tumour-tissue drug concentration (cetis) that competitively inhibits EGFR autophosphorylation; the EGFR/MET -> RAS/RAF/MEK/ERK (proliferation) and PI3K/AKT (death-inhibition) signalling cascade is evaluated at its proliferating-cell equilibrium (the submodel ODEs are 0 per Table 2) and drives Hill functions on tumour-cell proliferation and immune killing. Tumour growth is a spherically symmetric living/dead cell-number model with oxygen-diffusion/neoangiogenesis carrying-capacity layers and a constant immune compartment. The jinko.ai platform duplicates the tumour-growth + signalling submodels into 2-16 clones; summing N identical sensitive clones is an exact algebraic reduction to one sensitive pool, so this model carries two living pools (living_sens = sensitive clones; living_res = the clone-0 resistant subclone that acquires a treatment-induced alteration such as EGFR T790M and drives relapse) plus one shared dead pool. tumorRadius (cm) is output continuously; RECIST 1.1 TTP is computed by post-processing tumorRadius(t) (the deposited SBML EventAssignment nadir latches are not integrator-native in rxode2). Deterministic / fully predictive: no between-subject variability or residual error (the virtual population is built by sampling covariates, not etas). Parameters are the deposited Antimony/SBML point estimates."
  reference <- paste(
    "L'Hostis A, Palgen J-L, Perrillat-Mercerot A, Peyronnet E, Jacob E,",
    "Bosley J, Duruisseaux M, Toueg R, Lefevre L, Kahoul R, Ceres N,",
    "Monteiro C. (2023). Knowledge-based mechanistic modeling accurately",
    "predicts disease progression with gefitinib in EGFR-mutant lung",
    "adenocarcinoma. npj Syst Biol Appl 9:37.",
    "doi:10.1038/s41540-023-00292-7. Parameters and equations from the",
    "deposited Supplementary source files (Gefitinib.ant, EgfrPathway.ant,",
    "TumorGrowth.ant, Clinical.ant) and Supplementary Information A."
  )
  vignette <- "LHostis_2023_gefitinib_qsp"
  paper_specific_parameters <- c(
    "ddeath",
    "depthum",
    "dprolif",
    "cov_braf",
    "cov_kras",
    "cov_metamp",
    "cov_metmut",
    "cov_metmutamp",
    "cov_pik3ca",
    "lagpref",
    "lakt_total",
    "legfr_total",
    "lerk_total",
    "lconc_hgf",
    "lkdakt",
    "lkderk",
    "lkdmek",
    "lkdmet",
    "lkdnecr",
    "lkdeact_pi3k",
    "lkdpip3",
    "lkdraf",
    "lkdras",
    "lki_del19",
    "lki_del19t",
    "lki_ex20r",
    "lki_ex20s",
    "lki_l858r",
    "lki_l858rt",
    "lki_wt",
    "lkmis_h",
    "lkmis_x",
    "lkp3eg",
    "lkp3met",
    "lkp3ras",
    "lkpipd",
    "lkpipp",
    "lkraseg",
    "lkrasmet",
    "lmaxvolhuman",
    "lmaxvolinvitro",
    "lmek_total",
    "lmet_total",
    "logangio",
    "logkdis_h",
    "logkdis_x",
    "logkibar_h",
    "logkibar_x",
    "lpi3k_total",
    "lpip_total",
    "lconc_pp2a",
    "lprolivfrac",
    "lpten",
    "lraf_total",
    "lras_total",
    "lrefbw_is",
    "lrefbw_mouse",
    "lrefbw_pk",
    "lresinit",
    "maxdeathinhib"
  )
  units <- list(
    time = "day",
    dosing = "mg (gefitinib, oral)",
    concentration = "ug/mL (plasma gefitinib)"
  )
  dosing <- c("depot")
  # living_sens / living_res / dead hold cell NUMBERS (not a drug amount) and
  # cetis is a tumour-tissue drug concentration; none is a canonical PK
  # compartment, so they are declared paper-specific.
  paper_specific_compartments <- c("living_sens", "living_res", "dead", "cetis")

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      no_reference = paste(
        "Enters a polynomial regression that predicts another covariate rather than scaling a",
        "parameter, so there is no age at which its contribution is a reference."
      ),
      reference_category = NULL,
      notes = "Drives the embedded age-sex-ethnicity body-weight regression and the age>=65 'isOld' step on CL/F; human scale only.",
      source_name = "age"
    ),
    SEXF = list(
      description = "Sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Deposited .ant files encode sex as isMale (1 = male). Canonical is SEXF; the body-weight polynomials use is_male = 1 - SEXF.",
      source_name = "isMale"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator, 1 = Asian, 0 = non-Asian",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = "Deposited .ant uses ethnicity (<1.5 = Asian). Selects the Asian vs non-Asian age-sex body-weight regression.",
      source_name = "ethnicity"
    ),
    AAG = list(
      description = "Serum alpha-1 acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Deposited .ant carries agp in mg/dL with reference 121 mg/dL; passed here as the canonical AAG (g/L) and converted to mg/dL (x100) inside model(). Affects CL/F (power -0.502) and V/F (power -0.447) per the cited gefitinib popPK model.",
      source_name = "agp"
    ),
    CONMED_CYP3A4_IND = list(
      description = "Concomitant CYP3A4 inducer, 1 = coadministered, 0 = none",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no inducer)",
      notes = "Deposited isCYPInducer; multiplies CL/F by 1.82.",
      source_name = "isCYPInducer"
    ),
    TUMSZ = list(
      description = "Baseline tumour radius (model geometry: a perfect sphere)",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Initial tumour radius in cm (the ISELA tumorInitRad). The deposited model derives it from the initial T category (T1 0-1.5 cm radius, ... T4 up to 5 cm radius); passed here directly as a radius so any baseline size can be simulated. Sets the initial living/dead cell split.",
      source_name = "tumorInitRad"
    ),
    SPECIES_MOUSE = list(
      description = "Mouse xenograft indicator, 1 = mouse PDX, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not mouse)",
      notes = "Deposited isXenograft. Selects the mouse PK branch (25 mg/kg oral, reference body weight 23 g) and the mouse immune/carrying-capacity references.",
      source_name = "isXenograft"
    ),
    SETTING_INVITRO = list(
      description = "In vitro tumour-spheroid indicator, 1 = in vitro spheroid, 0 = in vivo",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (in vivo)",
      notes = "Deposited inVitro. Selects the in vitro spheroid geometry/body-weight reference (2.63 g), turns off neoangiogenesis and the immune compartment, and uses the spheroid carrying volume.",
      source_name = "inVitro"
    ),
    TUM_EGFR_DEL19 = list(
      description = "Tumour EGFR exon 19 deletion (sensitising), 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not Del19)",
      notes = "Sensitive-clone EGFR isoform selector; all four TUM_EGFR_* = 0 means EGFR wild type. Sets the sensitive-clone gefitinib Ki and ATP Km (Del19: Ki 8.33e-10, Km 1.29e-4 mol/L).",
      source_name = "mutEGFR (=19)"
    ),
    TUM_EGFR_L858R = list(
      description = "Tumour EGFR exon 21 L858R point mutation (sensitising), 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not L858R)",
      notes = "Sensitive-clone EGFR isoform selector (L858R: Ki 6.4e-9, Km 1.48e-4 mol/L).",
      source_name = "mutEGFR (=21)"
    ),
    TUM_EGFR_EX20_SENS = list(
      description = "Tumour EGFR exon 20 insertion, gefitinib-sensitive variant, 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not exon20-sensitive)",
      notes = "Sensitive-clone EGFR isoform selector (exon20 sensitive: Ki 2.5e-9, Km 1.92e-5 mol/L).",
      source_name = "mutEGFR (=20), isExon20Resistant=0"
    ),
    TUM_EGFR_EX20_RES = list(
      description = "Tumour EGFR exon 20 insertion, gefitinib-resistant variant, 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not exon20-resistant)",
      notes = "Sensitive-clone EGFR isoform selector (generic resistant exon20 insertion: Ki 2.57e-8, Km 3.68e-5 mol/L).",
      source_name = "mutEGFR (=20), isExon20Resistant=1"
    ),
    TUM_KRAS_MUT = list(
      description = "Tumour KRAS mutation (clonal driver), 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (KRAS wild type)",
      notes = "Clonal driver present in all clones. Reduces RAS deactivation rate by the factor impactOfKRAS = 98 (near-constitutive RAS), conferring gefitinib resistance.",
      source_name = "isKRASmutated"
    ),
    TUM_PIK3CA_MUT = list(
      description = "Tumour PIK3CA mutation (clonal driver), 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (PIK3CA wild type)",
      notes = "Clonal driver. Increases PIP2->PIP3 phosphorylation by impactOfPIK3CA = 2.7.",
      source_name = "isPIK3CAmutated"
    ),
    TUM_MET_MUT = list(
      description = "Tumour MET exon 14 mutation (clonal driver), 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (MET wild type)",
      notes = "Clonal driver. Decreases MET deactivation (impactOfMETMutated = 0.87) and raises total MET 3.7-fold (impactOfMETMutatedOnAmplification).",
      source_name = "isMETmutated"
    ),
    TUM_BRAF_MUT = list(
      description = "Tumour BRAF mutation (clonal driver), 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (BRAF wild type)",
      notes = "Clonal driver. Increases MEK activation by impactOfBRAF = 10.",
      source_name = "isBRAFmutated"
    ),
    TUM_RES_T790M = list(
      description = "Clone-0 acquired EGFR T790M resistance alteration, 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no T790M subclone)",
      notes = "Resistant-subclone (clone 0) treatment-induced alteration. All four TUM_RES_* = 0 means no resistant subclone (living_res = 0, 1-clone mode). T790M raises the clone-0 gefitinib Ki (Del19/T790M 4.317e-8, L858R/T790M 2.86e-8 mol/L) and ATP Km (8.4e-6), so gefitinib no longer inhibits the subclone, which drives relapse.",
      source_name = "willEGFRT790MbeTreatmentInduced"
    ),
    TUM_RES_MET_AMP = list(
      description = "Clone-0 acquired MET amplification resistance alteration, 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no MET-amplified subclone)",
      notes = "Resistant-subclone alteration: raises clone-0 total MET by impactOfMETAmplified = 12 (MET bypass).",
      source_name = "treatmentInducedAlteration (MET amplification)"
    ),
    TUM_RES_BRAF = list(
      description = "Clone-0 acquired BRAF resistance alteration, 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no BRAF-mutant subclone)",
      notes = "Resistant-subclone alteration: raises clone-0 MEK activation by impactOfBRAF = 10.",
      source_name = "treatmentInducedAlteration (BRAF)"
    ),
    TUM_RES_PIK3CA = list(
      description = "Clone-0 acquired PIK3CA resistance alteration, 1 = present",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no PIK3CA-mutant subclone)",
      notes = "Resistant-subclone alteration: raises clone-0 PIP2->PIP3 phosphorylation by impactOfPIK3CA = 2.7.",
      source_name = "treatmentInducedAlteration (PIK3CA)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "gefitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "gefitinib", units = "mg", specimen = "plasma", verified = TRUE),
    cetis = list(analyte = "gefitinib (tumour tissue, total)", units = "ug/mL", specimen = "tumor", verified = TRUE),
    living_sens = list(
      analyte = "living sensitive tumour cells (sum of sensitive clones)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    living_res = list(
      analyte = "living resistant tumour cells (clone 0 subclone)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    dead = list(analyte = "dead (necrotic) tumour cells", units = "cells", specimen = "tumor", verified = TRUE)
  )

  population <- list(
    species = "human + mouse (PDX xenograft) + in vitro (tumour spheroid)",
    n_subjects = 159L,
    n_studies = 1L,
    age_range = "36-89 years (Lux-Lung 7 validation cohort)",
    age_median = "63 years",
    sex_female_pct = 66.7,
    race_ethnicity = c(Asian = 55, NonAsian = 45),
    disease_state = "EGFR-mutant (exon 19 deletion or exon 21 L858R) advanced lung adenocarcinoma; clinical stage IIIb-IV",
    dose_range = "250 mg oral gefitinib once daily (human); 25 mg/kg once daily (mouse xenograft)",
    notes = "Human validation cohort is Lux-Lung 7 (Paz-Ares et al.; Table 4). The model was calibrated on in vitro KRAS spheroid, mouse PDX xenograft and human time-to-progression data and validated against Lux-Lung 7 TTP (Table 1 virtual vs real population)."
  )

  ini({
    # ---- Gefitinib PK, human (SI A.6; Gefitinib.ant). F folds into the apparent
    #      CL/F and V/F below; values are the cited oral-gefitinib popPK model. ----
    lka_human <- fixed(log(0.773)); label("Human absorption rate constant kab reference (1/h)") # Gefitinib.ant kabGefitinibHumanRef = 0.773 1/h
    lcl_human <- fixed(log(32.119)); label("Human CL/F reference at 70 kg (L/h)") # Gefitinib.ant clGefitinibHumanBWRef = 32.119 L/h
    lvc_human <- fixed(log(1845.3)); label("Human V/F reference at 70 kg (L)") # Gefitinib.ant appVGefitinibHumanBWRef = 1845.3 L
    lkin_effect_human <- fixed(log(2.4e-5)); label("Human plasma->tumour transfer k1e reference (1/h)") # Gefitinib.ant k1eGefitinibHumanRef = 2.4e-5 1/h
    lkel_tumor_human <- fixed(log(0.049)); label("Human tumour-tissue elimination k0e reference (1/h)") # Gefitinib.ant k0eGefitinibHumanRef = 0.049 1/h
    cov_old_cl <- fixed(0.759); label("CL/F multiplier for age >= 65 years (unitless)") # Gefitinib.ant 0.759^isOld
    cov_cypind_cl <- fixed(1.82); label("CL/F multiplier for concomitant CYP3A4 inducer (unitless)") # Gefitinib.ant 1.82^isCYPInducer
    cov_agp_cl <- fixed(-0.502); label("AAG power exponent on CL/F (unitless)") # Gefitinib.ant (agp/121)^-0.502
    cov_agp_vc <- fixed(-0.447); label("AAG power exponent on V/F (unitless)") # Gefitinib.ant (agp/121)^-0.447
    cov_bw_cl <- fixed(0.5); label("Body-weight power exponent on human CL/F (unitless)") # Gefitinib.ant (bw/70)^0.5
    cov_bw_vc <- fixed(0.75); label("Body-weight power exponent on human V/F (unitless)") # Gefitinib.ant (bw/70)^0.75
    cov_bw_ka <- fixed(-0.25); label("Body-weight power exponent on kab, k1e, k0e (unitless)") # Gefitinib.ant (bw/70)^-0.25
    lfu_tumor_tissue_h <- fixed(log(0.0379840883798)); label("Human unbound fraction in tumour tissue fu,tt (fraction)") # Gefitinib.ant funboundHuman 0.05 x scalingUnboundTumorHuman 0.75968176759654
    lmw <- fixed(log(446.9)); label("Gefitinib molar mass (g/mol)") # Gefitinib.ant mmGefitinib = 446.9 g/mol
    lv_tumor_tissue <- fixed(log(0.0251)); label("Tumour-tissue distribution volume (L)") # Gefitinib.ant TumorTissue = 0.0251 L

    # ---- Gefitinib PK, mouse xenograft (Gefitinib.ant) ----
    lka_mouse <- fixed(log(5.2)); label("Mouse kab reference at 23 g (1/h)") # Gefitinib.ant kabGefitinibXenograftRef = 5.2 1/h
    lcl_mouse <- fixed(log(0.029)); label("Mouse CL/F reference at 23 g (L/h)") # Gefitinib.ant clGefitinibXenograftRef = 0.029 L/h
    lvc_mouse <- fixed(log(0.24)); label("Mouse V/F reference at 23 g (L)") # Gefitinib.ant appVGefitinibXenograftRef = 0.24 L
    lkin_effect_mouse <- fixed(log(0.12)); label("Mouse plasma->tumour transfer k1e reference (1/h)") # Gefitinib.ant k1eGefitinibXenograftRef = 0.12 1/h
    lkel_tumor_mouse <- fixed(log(0.109)); label("Mouse tumour-tissue elimination k0e reference (1/h)") # Gefitinib.ant k0eGefitinibXenograftRef = 0.109 1/h
    lfu_tumor_tissue_x <- fixed(log(0.02406)); label("Mouse unbound fraction in tumour tissue fu,tt (fraction)") # Gefitinib.ant funboundXenograft 0.06 x scalingUnboundTumorXenograft 0.401

    # ---- EGFR/MET signalling equilibrium (EgfrPathway.ant). The allometric
    #      scaling factor shared by every forward and backward rate constant
    #      cancels exactly in each equilibrium ratio, so the *Ref values set the
    #      body-weight-independent proliferating equilibrium directly. ----
    legfr_total <- fixed(log(8e-8)); label("Total EGFR concentration (mol/L)") # EgfrPathway.ant efgrTotal = 8e-8
    lmet_total <- fixed(log(8e-8)); label("Total MET concentration (mol/L)") # EgfrPathway.ant metTotal = 8e-8
    lras_total <- fixed(log(1.89e-5)); label("Total RAS concentration (mol/L)") # EgfrPathway.ant rasTotal = 1.89e-5
    lraf_total <- fixed(log(6.64e-8)); label("Total RAF concentration (mol/L)") # EgfrPathway.ant rafTotal = 6.64e-8
    lmek_total <- fixed(log(3.65e-5)); label("Total MEK concentration (mol/L)") # EgfrPathway.ant mekTotal = 3.65e-5
    lerk_total <- fixed(log(3.49e-5)); label("Total ERK concentration (mol/L)") # EgfrPathway.ant erkTotal = 3.49e-5
    lpi3k_total <- fixed(log(1e-7)); label("Total PI3K concentration (mol/L)") # EgfrPathway.ant pi3kTotal = 1e-7
    lpip_total <- fixed(log(7e-7)); label("Total PIP pool concentration (mol/L)") # EgfrPathway.ant pipTotal = 7e-7
    lakt_total <- fixed(log(1e-7)); label("Total AKT concentration (mol/L)") # EgfrPathway.ant aktTotal = 1e-7
    lconc_hgf <- fixed(log(1.7e-12)); label("HGF concentration driving MET (mol/L)") # EgfrPathway.ant Hgf = 1.7e-24 / TumoralCell 1e-12
    lpten <- fixed(log(2.7e-7)); label("PTEN concentration (mol/L)") # EgfrPathway.ant Pten = 2.7e-19 / TumoralCell 1e-12
    lconc_pp2a <- fixed(log(3e-8)); label("PP2A concentration (mol/L)") # EgfrPathway.ant Pp2a = 3e-20 / TumoralCell 1e-12
    lkon_hgf <- fixed(log(66700000)); label("MET activation rate constant reference (1/(mol/L)/s)") # EgfrPathway.ant kaMetRef = 6.67e7
    lkdmet <- fixed(log(0.0038)); label("MET deactivation rate constant reference (1/s)") # EgfrPathway.ant kdaMetRef = 0.0038
    lkraseg <- fixed(log(1890000)); label("RAS activation by EGFR reference (1/(mol/L)/s)") # EgfrPathway.ant kaRasByEgfrRef = 1.89e6
    lkrasmet <- fixed(log(8520000)); label("RAS activation by MET reference (1/(mol/L)/s)") # EgfrPathway.ant kaRasByMetRef = 8.52e6
    lkdras <- fixed(log(1)); label("RAS deactivation rate constant reference (1/s)") # EgfrPathway.ant kdaRasRef = 1
    lkact_raf <- fixed(log(3640000)); label("RAF activation rate constant reference (1/(mol/L)/s)") # EgfrPathway.ant kaRafRef = 3.64e6
    lkdraf <- fixed(log(7)); label("RAF deactivation rate constant reference (1/s)") # EgfrPathway.ant kdaRafRef = 7
    lkact_mek <- fixed(log(10000000)); label("MEK activation rate constant reference (1/(mol/L)/s)") # EgfrPathway.ant kaMekRef = 1e7
    lkdmek <- fixed(log(1)); label("MEK deactivation rate constant reference (1/s)") # EgfrPathway.ant kdaMekRef = 1
    lkact_erk <- fixed(log(44800)); label("ERK activation rate constant reference (1/(mol/L)/s)") # EgfrPathway.ant kaErkRef = 44800
    lkderk <- fixed(log(0.27)); label("ERK deactivation rate constant reference (1/s)") # EgfrPathway.ant kdaErkRef = 0.27
    lkp3eg <- fixed(log(604000)); label("PI3K activation by EGFR reference (1/(mol/L)/s)") # EgfrPathway.ant kaPi3kByEgfrRef = 604000
    lkp3met <- fixed(log(4390000)); label("PI3K activation by MET reference (1/(mol/L)/s)") # EgfrPathway.ant kaPi3kByMetRef = 4.39e6
    lkp3ras <- fixed(log(39400)); label("PI3K activation by RAS reference (1/(mol/L)/s)") # EgfrPathway.ant kaPi3kByRasRef = 39400
    lkdeact_pi3k <- fixed(log(1)); label("PI3K deactivation rate constant reference (1/s)") # EgfrPathway.ant kdaPi3kRef = 1
    lkpipp <- fixed(log(45300)); label("PIP2 phosphorylation rate constant reference (1/(mol/L)/s)") # EgfrPathway.ant kaPipPhosphorylationRef = 45300
    lkpipd <- fixed(log(33700)); label("PIP3 dephosphorylation (PTEN) rate constant reference (1/(mol/L)/s)") # EgfrPathway.ant kaPipDephosphorylationRef = 33700
    lkdpip3 <- fixed(log(0.02)); label("PIP3 homeostatic dephosphorylation reference (1/s)") # EgfrPathway.ant kdPip3Ref = 0.02
    lkact_akt <- fixed(log(411000)); label("AKT activation rate constant reference (1/(mol/L)/s)") # EgfrPathway.ant kaAktRef = 411000
    lkdakt <- fixed(log(2100000)); label("AKT deactivation rate constant reference (1/(mol/L)/s)") # EgfrPathway.ant kdaAktRef = 2.1e6
    latp <- fixed(log(0.001)); label("ATP concentration (mol/L)") # EgfrPathway.ant atpConc = 0.001
    cov_kras <- fixed(98); label("KRAS-mutation factor reducing RAS deactivation (unitless)") # EgfrPathway.ant impactOfKRASEgfrPathwayMutated = 98
    cov_braf <- fixed(10); label("BRAF-mutation factor on MEK activation (unitless)") # EgfrPathway.ant impactOfBRAFEgfrPathwayMutated = 10
    cov_pik3ca <- fixed(2.7); label("PIK3CA-mutation factor on PIP phosphorylation (unitless)") # EgfrPathway.ant impactOfPIK3CAEgfrPathwayMutated = 2.7
    cov_metmut <- fixed(0.87); label("MET-mutation factor on MET deactivation (unitless)") # EgfrPathway.ant impactOfMETMutated = 0.87
    cov_metmutamp <- fixed(3.7); label("MET-mutation copy-number factor on total MET (unitless)") # EgfrPathway.ant impactOfMETMutatedOnAmplification = 3.7
    cov_metamp <- fixed(12); label("MET-amplification factor on total MET (unitless)") # EgfrPathway.ant impactOfMETAmplified = 12

    # ---- Gefitinib EGFR isoform Ki / ATP Km (mol/L; SI A.6.3, EgfrPathway.ant) ----
    lki_del19 <- fixed(log(8.33e-10)); label("Gefitinib Ki, EGFR Del19 (mol/L)") # EgfrPathway.ant kiGefitinibExon19 = 8.33e-10
    lki_l858r <- fixed(log(6.4e-9)); label("Gefitinib Ki, EGFR L858R exon21 (mol/L)") # EgfrPathway.ant kiGefitinibExon21 = 6.4e-9
    lki_ex20s <- fixed(log(2.5e-9)); label("Gefitinib Ki, EGFR exon20 sensitive (mol/L)") # EgfrPathway.ant kiGefitinibExon20Sensitive = 2.5e-9
    lki_ex20r <- fixed(log(2.57e-8)); label("Gefitinib Ki, EGFR exon20 resistant (mol/L)") # EgfrPathway.ant kiGefitinibExon20Resistant = 2.57e-8
    lki_wt <- fixed(log(1.64e-8)); label("Gefitinib Ki, EGFR wild type (mol/L)") # EgfrPathway.ant kiGefitinib = 1.64e-8
    lki_del19t <- fixed(log(4.317e-8)); label("Gefitinib Ki, EGFR Del19/T790M (mol/L)") # EgfrPathway.ant kiGefitinibExon19T790M = 4.317e-8
    lki_l858rt <- fixed(log(2.86e-8)); label("Gefitinib Ki, EGFR L858R/T790M (mol/L)") # EgfrPathway.ant kiGefitinibExon21T790M = 2.86e-8
    lkm_del19 <- fixed(log(1.29e-4)); label("ATP Km, EGFR Del19 (mol/L)") # EgfrPathway.ant kmatpEgfrExon19 = 1.29e-4
    lkm_l858r <- fixed(log(1.48e-4)); label("ATP Km, EGFR L858R exon21 (mol/L)") # EgfrPathway.ant kmatpEgfrExon21 = 1.48e-4
    lkm_ex20s <- fixed(log(1.92e-5)); label("ATP Km, EGFR exon20 sensitive (mol/L)") # EgfrPathway.ant kmatpEgfrExon20Sensitive = 1.92e-5
    lkm_ex20r <- fixed(log(3.68e-5)); label("ATP Km, EGFR exon20 resistant (mol/L)") # EgfrPathway.ant kmatpEgfrExon20Resistant = 3.68e-5
    lkm_wt <- fixed(log(5.2e-6)); label("ATP Km, EGFR wild type (mol/L)") # EgfrPathway.ant kmatpEgfr = 5.2e-6
    lkm_t790m <- fixed(log(8.4e-6)); label("ATP Km, EGFR T790M double mutant (mol/L)") # EgfrPathway.ant kmatpEgfrDel19T790M = kmatpEgfrL858RT790M = 8.4e-6

    # ---- Tumour growth (TumorGrowth.ant; SI A.1) ----
    lkgrow <- fixed(log(0.0751)); label("Proliferating-cell growth rate reference at 70 kg (1/day)") # TumorGrowth.ant kgProliferatingCellsRef = 0.0751 1/day
    lkdnecr <- fixed(log(0.435)); label("Necrotic death rate reference at 70 kg (1/day)") # TumorGrowth.ant kdDeathNecrosisRef = 0.435 1/day
    hill_proliferation <- fixed(2.95); label("Hill coefficient, proliferation signal (unitless)") # TumorGrowth.ant gammaCellProlifEq = 2.95
    hill_death_inhibition <- fixed(26.3); label("Hill coefficient, death-inhibition signal (unitless)") # TumorGrowth.ant gammaCellDeathInhibEq = 26.3
    dprolif <- fixed(0.506768258246326); label("Proliferation-hallmark threshold (unitless)") # TumorGrowth.ant deltaCellProlifEq
    ddeath <- fixed(0.0728671021433797); label("Death-inhibition-hallmark threshold (unitless)") # TumorGrowth.ant deltaCellDeathInhibEq
    maxdeathinhib <- fixed(0.844401646134458); label("Maximal immune-escape death-inhibition (unitless)") # TumorGrowth.ant maxCellDeathInhibEq
    ldensity <- fixed(log(280000000)); label("Cancer cell density (cells/cm^3)") # TumorGrowth.ant cancerCellDensity = 2.8e8
    depthum <- fixed(111.8); label("Maximal viable-cell depth below surface (um)") # TumorGrowth.ant maxLivingCellDepth = 111.8 um
    lprolivfrac <- fixed(log(4.52)); label("Proliferating/living viable-rim fraction (unitless)") # TumorGrowth.ant livingProlifFraction = 4.52
    logangio <- fixed(11.15186); label("log10 extra living cells with neoangiogenesis at 52.33 kg (log10 cells)") # TumorGrowth.ant logExtraLivingCellsWithAngio = 11.15186
    lmaxvolhuman <- fixed(log(3250)); label("Maximal (carrying-capacity) tumour volume at 70 kg (cm^3)") # TumorGrowth.ant maximalTumorVolumeHumanRef = 3250 cm^3
    lmaxvolinvitro <- fixed(log(550000000)); label("In vitro carrying-capacity volume (um^3)") # TumorGrowth.ant LungVolumeInVitro = 5.5e8 um^3
    logkdis_h <- fixed(9.421277); label("log10 immune killing rate at 52.33 kg, human (log10 1/day)") # TumorGrowth.ant logKdCellsByISHuman = 9.421277
    logkdis_x <- fixed(9.68); label("log10 immune killing rate at 52.33 kg, mouse (log10 1/day)") # TumorGrowth.ant logKdCellsByISMouse = 9.68
    lkmis_h <- fixed(log(6.51e10)); label("Immune-killing half-saturation cells, human (cells)") # TumorGrowth.ant kmKillingCellsByISSmallHuman 6.51 x 1e10
    lkmis_x <- fixed(log(7.393e10)); label("Immune-killing half-saturation cells, mouse (cells)") # TumorGrowth.ant kmKillingCellsByISSmallMouse 7.393 x 1e10
    logkibar_h <- fixed(8.49289); label("log10 immune-barrier cell thickness at 52.33 kg, human (log10 cells)") # TumorGrowth.ant logKiBarrierCellThicknessHuman = 8.49289
    logkibar_x <- fixed(9.27); label("log10 immune-barrier cell thickness at 52.33 kg, mouse (log10 cells)") # TumorGrowth.ant logKiBarrierCellThicknessMouse = 9.27
    lresinit <- fixed(log(1000)); label("Resistant subclone initial cell number at 52.33 kg (cells)") # EgfrPathway.ant 10^logResistantSubCloneInitialSize, logResistantSubCloneInitialSize = 3

    # ---- Reference weights / doses ----
    lrefbw_pk <- fixed(log(70)); label("Human PK reference body weight (kg)") # Gefitinib.ant refBodyWeight 70 kg
    lrefbw_is <- fixed(log(52.33)); label("Immune/carrying-capacity reference body weight (kg)") # TumorGrowth.ant immune reference 52.33 kg
    lrefbw_mouse <- fixed(log(0.023)); label("Mouse PK reference body weight (kg)") # Gefitinib.ant xenograft reference 0.023 kg
    lbw_mouse <- fixed(log(23)); label("Mouse body weight (g)") # Gefitinib.ant bodyWeightMouse = 23 g
    lbw_invitro <- fixed(log(2.63)); label("In vitro spheroid reference mass (g)") # TumorGrowth.ant bodyWeightInVitro = 2.63 g
    lagpref <- fixed(log(121)); label("AAG reference concentration (mg/dL)") # Gefitinib.ant agp reference 121 mg/dL
  })

  model({
    # ================= Covariate / scale resolution =================
    is_male <- 1 - SEXF
    ages <- AGE * AGE
    bw_asian <- is_male * (-0.003 * ages + 0.237 * AGE + 58.65) +
      (1 - is_male) * (-0.008 * ages + 0.748 * AGE + 36.36)
    bw_nonasian <- is_male * (-0.004 * ages + 0.301 * AGE + 67.51) +
      (1 - is_male) * (-0.009 * ages + 0.952 * AGE + 39.8)
    bw_human_kg <- RACE_ASIAN * bw_asian + (1 - RACE_ASIAN) * bw_nonasian
    # body weight in kg for whichever scale is active
    bw_kg <- SETTING_INVITRO * (exp(lbw_invitro) / 1000) +
      (1 - SETTING_INVITRO) * (SPECIES_MOUSE * (exp(lbw_mouse) / 1000) +
        (1 - SPECIES_MOUSE) * bw_human_kg)
    agp_mgdl <- AAG * 100

    # ================= Gefitinib PK (per day) =================
    refbw <- exp(lrefbw_pk)
    # human branch
    ka_human <- exp(lka_human) * (bw_kg / refbw)^cov_bw_ka
    isOld <- (AGE >= 65)
    cl_human <- exp(lcl_human) * (bw_kg / refbw)^cov_bw_cl * cov_old_cl^isOld *
      cov_cypind_cl^CONMED_CYP3A4_IND * (agp_mgdl / exp(lagpref))^cov_agp_cl
    vc_human <- exp(lvc_human) * (bw_kg / refbw)^cov_bw_vc * (agp_mgdl / exp(lagpref))^cov_agp_vc
    kin_effect_human <- exp(lkin_effect_human) * (bw_kg / refbw)^cov_bw_ka
    kel_tumor_human <- exp(lkel_tumor_human) * (bw_kg / refbw)^cov_bw_ka
    # mouse branch
    refbwm <- exp(lrefbw_mouse)
    ka_mouse <- exp(lka_mouse) * (bw_kg / refbwm)^cov_bw_ka
    cl_mouse <- exp(lcl_mouse) * (bw_kg / refbwm)^cov_bw_vc
    vc_mouse <- exp(lvc_mouse) * (bw_kg / refbwm)
    kin_effect_mouse <- exp(lkin_effect_mouse) * (bw_kg / refbwm)^cov_bw_ka
    kel_tumor_mouse <- exp(lkel_tumor_mouse) * (bw_kg / refbwm)^cov_bw_ka
    # pick scale (mouse xenograft vs human; in vitro uses human-type refs but
    # has no systemic PK and is dosed as a tissue concentration directly)
    ka <- (SPECIES_MOUSE * ka_mouse + (1 - SPECIES_MOUSE) * ka_human) * 24
    clg <- (SPECIES_MOUSE * cl_mouse + (1 - SPECIES_MOUSE) * cl_human) * 24
    vg <- SPECIES_MOUSE * vc_mouse + (1 - SPECIES_MOUSE) * vc_human
    k1e <- (SPECIES_MOUSE * kin_effect_mouse + (1 - SPECIES_MOUSE) * kin_effect_human) * 24
    kel_tumor <- (SPECIES_MOUSE * kel_tumor_mouse + (1 - SPECIES_MOUSE) * kel_tumor_human) * 24
    keg <- clg / vg
    fu_tumor_tissue <- SPECIES_MOUSE * exp(lfu_tumor_tissue_x) + (1 - SPECIES_MOUSE) * exp(lfu_tumor_tissue_h)
    mw <- exp(lmw)
    v_tumor_tissue <- exp(lv_tumor_tissue)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - keg * central
    Cp <- central / vg # plasma gefitinib (ug/mL)

    # tumour-tissue total gefitinib concentration (ug/mL), driven by plasma
    d/dt(cetis) <- k1e * Cp * vg / v_tumor_tissue - kel_tumor * cetis
    Ce_unbound <- cetis * fu_tumor_tissue / mw # unbound tumour-tissue gefitinib (micromole/mL)

    # ================= EGFR isoform Ki / Km selection =================
    isEGFRmut <- (TUM_EGFR_DEL19 + TUM_EGFR_L858R + TUM_EGFR_EX20_SENS + TUM_EGFR_EX20_RES) > 0.5
    # sensitive clone isoform (no acquired T790M)
    ki_s <- TUM_EGFR_DEL19 * exp(lki_del19) + TUM_EGFR_L858R * exp(lki_l858r) +
      TUM_EGFR_EX20_SENS * exp(lki_ex20s) + TUM_EGFR_EX20_RES * exp(lki_ex20r) +
      (1 - isEGFRmut) * exp(lki_wt)
    km_s <- TUM_EGFR_DEL19 * exp(lkm_del19) + TUM_EGFR_L858R * exp(lkm_l858r) +
      TUM_EGFR_EX20_SENS * exp(lkm_ex20s) + TUM_EGFR_EX20_RES * exp(lkm_ex20r) +
      (1 - isEGFRmut) * exp(lkm_wt)
    # resistant clone (clone 0): T790M raises Ki/Km; other acquired alterations
    # keep the sensitive EGFR isoform but add a pathway bypass (below).
    ki_t790 <- TUM_EGFR_L858R * exp(lki_l858rt) + (1 - TUM_EGFR_L858R) * exp(lki_del19t)
    ki_r <- TUM_RES_T790M * ki_t790 + (1 - TUM_RES_T790M) * ki_s
    km_r <- TUM_RES_T790M * exp(lkm_t790m) + (1 - TUM_RES_T790M) * km_s

    atp <- exp(latp)
    # EgfrPathway.ant competitive-inhibition form; (uCe/Ki)*0.001 converts the
    # unbound tumour-tissue concentration from micromole/mL to mol/L to match Ki.
    inh_s <- atp / (atp + km_s * (1 + (Ce_unbound / ki_s) * 0.001))
    inh_r <- atp / (atp + km_r * (1 + (Ce_unbound / ki_r) * 0.001))

    # ================= Signalling proliferating equilibrium =================
    egfr_total <- exp(legfr_total)
    egfr_s <- egfr_total * inh_s
    egfr_r <- egfr_total * inh_r
    # MET (clonal driver affects both clones; resistant MET amplification adds to clone 0)
    kmetR <- exp(lkon_hgf)
    kdmetR <- exp(lkdmet)
    conc_hgf <- exp(lconc_hgf)
    metamp_drv <- TUM_MET_MUT * cov_metmutamp + (1 - TUM_MET_MUT) * 1
    met_total_s <- exp(lmet_total) * metamp_drv
    met_total_r <- exp(lmet_total) * (TUM_RES_MET_AMP * cov_metamp + (1 - TUM_RES_MET_AMP) * metamp_drv)
    kdmet_eff <- kdmetR * (TUM_MET_MUT * cov_metmut + (1 - TUM_MET_MUT) * 1)
    metact_s <- met_total_s * kmetR * conc_hgf / (kmetR * conc_hgf + kdmet_eff)
    metact_r <- met_total_r * kmetR * conc_hgf / (kmetR * conc_hgf + kdmet_eff)
    # RAS (KRAS driver reduces deactivation in both clones)
    kraseg <- exp(lkraseg)
    krasmet <- exp(lkrasmet)
    rasdeact <- exp(lkdras) / (TUM_KRAS_MUT * cov_kras + (1 - TUM_KRAS_MUT) * 1)
    ras_total <- exp(lras_total)
    rasact_s <- kraseg * egfr_s + krasmet * metact_s
    rasact_r <- kraseg * egfr_r + krasmet * metact_r
    ras_s <- ras_total * rasact_s / (rasact_s + rasdeact)
    ras_r <- ras_total * rasact_r / (rasact_r + rasdeact)
    # RAF
    kact_raf <- exp(lkact_raf)
    kdraf <- exp(lkdraf)
    raf_total <- exp(lraf_total)
    raf_s <- raf_total * kact_raf * ras_s / (kact_raf * ras_s + kdraf)
    raf_r <- raf_total * kact_raf * ras_r / (kact_raf * ras_r + kdraf)
    # MEK (BRAF driver in both; resistant BRAF adds to clone 0)
    kact_mek <- exp(lkact_mek)
    kdmek <- exp(lkdmek)
    mek_total <- exp(lmek_total)
    braf_s <- TUM_BRAF_MUT * cov_braf + (1 - TUM_BRAF_MUT) * 1
    braf_r <- TUM_RES_BRAF * cov_braf + (1 - TUM_RES_BRAF) * braf_s
    mek_s <- mek_total * kact_mek * raf_s * braf_s / (kact_mek * raf_s * braf_s + kdmek)
    mek_r <- mek_total * kact_mek * raf_r * braf_r / (kact_mek * raf_r * braf_r + kdmek)
    # ERK -> proliferation signal
    kact_erk <- exp(lkact_erk)
    kderk <- exp(lkderk)
    erk_total <- exp(lerk_total)
    erk_s <- erk_total * kact_erk * mek_s / (kact_erk * mek_s + kderk)
    erk_r <- erk_total * kact_erk * mek_r / (kact_erk * mek_r + kderk)
    cp_s <- erk_s / erk_total
    cp_r <- erk_r / erk_total
    # PI3K
    kp3eg <- exp(lkp3eg)
    kp3met <- exp(lkp3met)
    kp3ras <- exp(lkp3ras)
    kdeact_pi3k <- exp(lkdeact_pi3k)
    pi3k_total <- exp(lpi3k_total)
    p3act_s <- kp3eg * egfr_s + kp3met * metact_s + kp3ras * ras_s
    p3act_r <- kp3eg * egfr_r + kp3met * metact_r + kp3ras * ras_r
    pi3k_s <- pi3k_total * p3act_s / (p3act_s + kdeact_pi3k)
    pi3k_r <- pi3k_total * p3act_r / (p3act_r + kdeact_pi3k)
    # PIP3 (PIK3CA driver in both; resistant PIK3CA adds to clone 0)
    kpipp <- exp(lkpipp)
    kpipd <- exp(lkpipd)
    kdpip3 <- exp(lkdpip3)
    pip_total <- exp(lpip_total)
    pten <- exp(lpten)
    pik_s <- TUM_PIK3CA_MUT * cov_pik3ca + (1 - TUM_PIK3CA_MUT) * 1
    pik_r <- TUM_RES_PIK3CA * cov_pik3ca + (1 - TUM_RES_PIK3CA) * pik_s
    pip3_s <- pip_total * kpipp * pi3k_s * pik_s / (kpipp * pi3k_s * pik_s + kpipd * pten + kdpip3)
    pip3_r <- pip_total * kpipp * pi3k_r * pik_r / (kpipp * pi3k_r * pik_r + kpipd * pten + kdpip3)
    # AKT -> death-inhibition signal
    kact_akt <- exp(lkact_akt)
    kdakt <- exp(lkdakt)
    akt_total <- exp(lakt_total)
    conc_pp2a <- exp(lconc_pp2a)
    akt_s <- akt_total * kact_akt * pip3_s / (kact_akt * pip3_s + kdakt * conc_pp2a)
    akt_r <- akt_total * kact_akt * pip3_r / (kact_akt * pip3_r + kdakt * conc_pp2a)
    cdi_s <- akt_s / akt_total
    cdi_r <- akt_r / akt_total

    # ================= Tumour geometry (shared) =================
    density <- exp(ldensity)
    living_total <- living_sens + living_res
    cells_total <- living_total + dead
    tumorVolume <- 0.001 * (cells_total / density) # cm^3-equivalent internal units
    tumorRadius <- (0.238732414637843 * tumorVolume)^(1.0 / 3.0) / 0.1 # cm
    deadVolume <- 0.001 * (dead / density)
    depthcm <- depthum * 0.0001
    rimInner <- tumorRadius - depthcm
    rimInner3 <- (rimInner > 0) * rimInner * rimInner * rimInner
    shellCells <- 4.18879020478639 * (tumorRadius^3 - rimInner3) * density

    # carrying capacity (in vivo: lung-volume cells; in vitro: spheroid volume)
    refbwis <- exp(lrefbw_is)
    maxvol_vivo <- exp(lmaxvolhuman) * (bw_kg / refbw)
    kcc_vivo <- maxvol_vivo * density
    kcc_invitro <- exp(lmaxvolinvitro) * 1e-12 * density
    kcc <- SETTING_INVITRO * kcc_invitro + (1 - SETTING_INVITRO) * kcc_vivo
    cellOcc <- cells_total / kcc

    # neoangiogenesis and immune switches: on in vivo, off in vitro
    isAngio <- 1 - SETTING_INVITRO
    isIS <- 1 - SETTING_INVITRO
    extraAngio <- (10^logangio) * (bw_kg / refbwis)
    prolivfrac <- exp(lprolivfrac)
    # maximal living / proliferating cell numbers
    maxLivingDiff <- shellCells
    maxLiving <- isAngio * extraAngio + (1 - isAngio) * maxLivingDiff
    maxProlif <- isAngio * (extraAngio / prolivfrac) + (1 - isAngio) * (maxLivingDiff / prolivfrac)

    kgrow <- exp(lkgrow) * (bw_kg / refbw)^cov_bw_ka
    kdnecr <- exp(lkdnecr) * (bw_kg / refbw)^cov_bw_ka
    kdis <- (SPECIES_MOUSE * (10^logkdis_x) + (1 - SPECIES_MOUSE) * (10^logkdis_h)) * (bw_kg / refbwis)^0.75
    kmis <- (SPECIES_MOUSE * exp(lkmis_x) + (1 - SPECIES_MOUSE) * exp(lkmis_h)) * (bw_kg / refbwis)
    kibar <- (SPECIES_MOUSE * (10^logkibar_x) + (1 - SPECIES_MOUSE) * (10^logkibar_h)) * (bw_kg / refbwis)

    frac_s <- living_sens / (living_total + (living_total <= 0))
    frac_r <- living_res / (living_total + (living_total <= 0))

    # proliferating fraction per pool (capped at that pool's living cells)
    mpf_s <- maxProlif * frac_s
    mpf_r <- maxProlif * frac_r
    pf_s <- (mpf_s >= living_sens) * living_sens + (mpf_s < living_sens) * mpf_s
    pf_r <- (mpf_r >= living_res) * living_res + (mpf_r < living_res) * mpf_r

    hillP_s <- cp_s^hill_proliferation / (cp_s^hill_proliferation + dprolif^hill_proliferation)
    hillP_r <- cp_r^hill_proliferation / (cp_r^hill_proliferation + dprolif^hill_proliferation)
    prol_s <- hillP_s * kgrow * pf_s * (1 - cellOcc)
    prol_r <- hillP_r * kgrow * pf_r * (1 - cellOcc)

    # necrosis per pool (positive only when the pool exceeds its viable share)
    mla_s <- maxLiving * frac_s
    mla_r <- maxLiving * frac_r
    necr_s0 <- kdnecr * living_sens * (1 - mla_s / (living_sens + (living_sens <= 0)))
    necr_r0 <- kdnecr * living_res * (1 - mla_r / (living_res + (living_res <= 0)))
    necr_s <- (necr_s0 > 0 & living_sens > 0) * necr_s0
    necr_r <- (necr_r0 > 0 & living_res > 0) * necr_r0

    # immune killing per pool, dampened by the death-inhibition signal
    killInhib_s <- 1 - maxdeathinhib * (cdi_s^hill_death_inhibition / (cdi_s^hill_death_inhibition + ddeath^hill_death_inhibition))
    killInhib_r <- 1 - maxdeathinhib * (cdi_r^hill_death_inhibition / (cdi_r^hill_death_inhibition + ddeath^hill_death_inhibition))
    isr_s <- isIS * (living_sens * kdis / (living_total + kmis)) * killInhib_s
    isr_r <- isIS * (living_res * kdis / (living_total + kmis)) * killInhib_r
    deadRemoval <- isIS * (dead >= 1) * kdis * dead / ((dead + kmis) * (living_total / kibar + 1))

    d/dt(living_sens) <- prol_s - necr_s - isr_s
    d/dt(living_res) <- prol_r - necr_r - isr_r
    d/dt(dead) <- necr_s + necr_r - deadRemoval

    # ---- initial conditions (cells), from the baseline tumour radius ----
    cells0 <- 4.18866666666667 * TUMSZ^3 * density
    resInit0 <- exp(lresinit) * (bw_kg / refbwis)
    # with neoangiogenesis the living pool is capped; the rest is dead core
    living0 <- (cells0 <= maxLiving) * cells0 + (cells0 > maxLiving) * maxLiving
    resPresent <- (TUM_RES_T790M + TUM_RES_MET_AMP + TUM_RES_BRAF + TUM_RES_PIK3CA) > 0.5
    living_res(0) <- resPresent * resInit0
    living_sens(0) <- living0 - resPresent * resInit0
    dead(0) <- cells0 - living0

    # ---- outputs ----
    Cc <- Cp # plasma gefitinib (ug/mL)
    tumorDiameter <- 2 * tumorRadius # cm
  })
}
