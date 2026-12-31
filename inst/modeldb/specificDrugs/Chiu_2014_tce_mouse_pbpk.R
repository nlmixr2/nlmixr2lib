Chiu_2014_tce_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse). PBPK (whole-body, multi-metabolite, flow-limited",
    "tissue groups) recoded from the authors' published MCSim model code for",
    "the oral-gavage scenario. Toxicokinetics of trichloroethylene (TCE) and",
    "its oxidative and glutathione-conjugation metabolites after a single oral",
    "gavage dose in the mouse. The parent TCE disposes through stomach and",
    "duodenum absorption into seven flow-limited tissues (rapidly perfused,",
    "slowly perfused, fat, gut, liver, kidney, blood); arterial blood is the",
    "steady-state lung equation, so volatile first-pass pulmonary elimination",
    "is captured without a respiratory-tract compartment. Hepatic TCE is split",
    "by saturable (Michaelis-Menten) CYP oxidation into TCA, trichloroethanol",
    "(TCOH) and a direct-dichloroacetic-acid (DCA) branch, plus a saturable",
    "glutathione(GSH)-conjugation branch producing S-(1,2-dichlorovinyl)-",
    "glutathione (DCVG); renal GSH conjugation adds a parallel kidney source.",
    "TCOH feeds a two-tissue submodel with onward oxidation to TCA and",
    "glucuronidation to trichloroethanol-glucuronide (TCOG, with biliary",
    "recirculation); TCA is a protein-binding three-tissue submodel; DCA is a",
    "two-compartment submodel; DCVG converts to S-(1,2-dichlorovinyl)-cysteine",
    "(DCVC). Deterministic typical-value replication of the B6C3F1/J index",
    "strain (posterior-median population parameters); the paper's hierarchical",
    "Bayesian interstrain variability and parameter uncertainty are documented",
    "but not carried as a random-effects layer.",
    sep = " "
  )
  reference <- paste(
    "Chiu WA, Campbell JL Jr, Clewell HJ 3rd, Zhou YH, Wright FA, Guyton KZ,",
    "Rusyn I. Physiologically based pharmacokinetic (PBPK) modeling of",
    "interstrain variability in trichloroethylene metabolism in the mouse.",
    "Environ Health Perspect. 2014;122(5):456-463. doi:10.1289/ehp.1307623.",
    "PMID:24518055. PMCID:PMC4014769.",
    "Model structure and ODEs from the authors' MCSim code (Supplemental",
    "Material -- PBPK Model Code, TCE.risk.2.0.gamma.IS.pop.model), itself a",
    "modification of Hack et al. 2006 and Evans et al. 2009. Physiologic",
    "baselines and scaling relationships Supplemental Table S3; posterior-median",
    "scaling parameters Supplemental Table S6; key B6C3F1/J metabolism estimates",
    "main-text Table 2.",
    sep = " "
  )
  vignette <- "Chiu_2014_tce_mouse_pbpk"
  dosing <- c("AStom")

  units <- list(
    time = "h",
    dosing = "single oral gavage of TCE into the stomach compartment (amt in mg)",
    concentration = paste(
      "TCE (Cc) mg/L in venous blood; the four metabolite outputs match",
      "Figure 4 ('in blood'): TCA (Cc_tca), DCA (Cc_dca), DCVG (Cc_dcvg) and",
      "DCVC (Cc_dcvc) in mmol/L"
    ),
    amount = "mg (DCVG amount is carried in mmol)",
    weight = "kg"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Mouse body weight. Every tissue volume is linear in WT; cardiac output,",
        "alveolar ventilation and the TCOH/TCOG/TCA/DCA/DCVG/DCVC rate constants",
        "are allometric (WT^0.75 for capacities, WT^-0.25 for first-order rate",
        "constants, per Supplemental Table S3). The default 0.0364 kg reproduces",
        "the main-text Table 2 total dose of 76.4 mg at the 2,100 mg/kg gavage",
        "('Dose (mg) [fixed] 76.4'); set the gavage amt to 2100 * WT.",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  # Every ODE state is a paper-mechanistic PBPK amount (mg, except ADCVGmol in
  # mmol) outside the canonical register: per-tissue TCE amounts, per-tissue
  # metabolite amounts, and metabolite distribution compartments. Names follow
  # the authors' MCSim state variables.
  compartmentData <- list(
    AStom = list(analyte = "Trichloroethylene", units = "mg", specimen = "tissue", verified = TRUE),
    ADuod = list(analyte = "Trichloroethylene", units = "mg", specimen = "tissue", verified = TRUE),
    ARap = list(analyte = "Trichloroethylene", units = "mg", specimen = "tissue", verified = TRUE),
    ASlw = list(analyte = "Trichloroethylene", units = "mg", specimen = "tissue", verified = TRUE),
    AFat = list(analyte = "Trichloroethylene", units = "mg", specimen = "tissue", verified = TRUE),
    AGut = list(analyte = "Trichloroethylene", units = "mg", specimen = "tissue", verified = TRUE),
    ALiv = list(analyte = "Trichloroethylene", units = "mg", specimen = "tissue", verified = TRUE),
    AKid = list(analyte = "Trichloroethylene", units = "mg", specimen = "tissue", verified = TRUE),
    ABld = list(analyte = "Trichloroethylene", units = "mg", specimen = "whole blood", verified = TRUE),
    ABodTCOH = list(analyte = "Trichloroethanol (TCOH)", units = "mg", specimen = "tissue", verified = TRUE),
    ALivTCOH = list(analyte = "Trichloroethanol (TCOH)", units = "mg", specimen = "tissue", verified = TRUE),
    ABodTCOG = list(
      analyte = "Trichloroethanol glucuronide (TCOG)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    ALivTCOG = list(
      analyte = "Trichloroethanol glucuronide (TCOG)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    ABileTCOG = list(
      analyte = "Trichloroethanol glucuronide (TCOG)",
      units = "mg",
      specimen = "bile",
      verified = TRUE
    ),
    APlasTCA = list(
      analyte = "Trichloroacetic acid (TCA)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    ABodTCA = list(
      analyte = "Trichloroacetic acid (TCA)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    ALivTCA = list(
      analyte = "Trichloroacetic acid (TCA)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    ADCA = list(
      analyte = "Dichloroacetic acid (DCA)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    ADCAper = list(
      analyte = "Dichloroacetic acid (DCA)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    ADCVGmol = list(
      analyte = "S-(1,2-dichlorovinyl)glutathione (DCVG)",
      units = "mmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ADCVC = list(
      analyte = "S-(1,2-dichlorovinyl)-L-cysteine (DCVC)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    AMetOx = list(
      analyte = "Trichloroethylene, cumulative oxidative (CYP450) metabolism",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    AMetGSH = list(
      analyte = "Trichloroethylene, cumulative glutathione conjugation",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    AMetTCAprod = list(
      analyte = "Trichloroacetic acid, cumulative production",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    AMetDCAprod = list(
      analyte = "Dichloroacetic acid, cumulative production",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c(
    "AStom",
    "ADuod",
    "ARap",
    "ASlw",
    "AFat",
    "AGut",
    "ALiv",
    "AKid",
    "ABld",
    "ABodTCOH",
    "ALivTCOH",
    "ABodTCOG",
    "ALivTCOG",
    "ABileTCOG",
    "APlasTCA",
    "ABodTCA",
    "ALivTCA",
    "ADCA",
    "ADCAper",
    "ADCVGmol",
    "ADCVC",
    "AMetOx",
    "AMetGSH",
    "AMetTCAprod",
    "AMetDCAprod"
  )
  paper_specific_parameters <- c(
    "fvc_rap",
    "fvc_perf",
    "lk_stomach_duodenum",
    "lsf_cardiac_output",
    "lnvprc",
    "lnvmaxc",
    "lsf_km_oxidation_tce",
    "ln_frac_other_c",
    "ln_frac_tcac",
    "lnvmaxdcvgc",
    "lncldcvgc",
    "lnvmaxtcohc",
    "lnkmtcoh",
    "lnvmax_gluc_c",
    "lnkmgluc",
    "lnk_met_tcohc",
    "lnk_urn_tcac",
    "lnk_met_tcac",
    "ln_prbc_plas_tcac",
    "lnk_dissoc_c",
    "lnbmaxkdc",
    "lnk_bile_c",
    "lnk_ehrc",
    "lnk_urn_tcogc",
    "lnk_dcvgc",
    "lnk_elimdcvcc",
    "lnk_clear_dcac",
    "lnk_dcacen_perc",
    "lnk_dcaper_cenc",
    "ln_peff_dcvg",
    "ln_peff_dcvc",
    "ln_peff_dca",
    "vmaxkid0",
    "frackiddcvc"
  )

  population <- list(
    species = "mouse (B6C3F1/J; one hybrid plus 16 inbred strains in the full analysis)",
    n_subjects = 17L,
    n_studies = 2L,
    age_range = "7-9 weeks (male)",
    weight_range = "~0.03-0.04 kg (default 0.0364 kg reproduces the 76.4 mg Table 2 dose)",
    sex_female_pct = 0,
    race_ethnicity = NA_character_,
    disease_state = "healthy (TCE metabolism / risk-assessment study)",
    dose_range = "single oral gavage of TCE 2,100 mg/kg in corn oil (10 mL/kg); serum metabolites at 2, 8 and 24 h",
    regions = "United States (toxicokinetic / risk-assessment study)",
    notes = paste(
      "This file is a deterministic typical-value replication of the B6C3F1/J",
      "index strain (the strain shown in Figure 4 and summarised in Table 2),",
      "for the oral-gavage route the mouse data use. Parameter values are the",
      "posterior medians of the population means (Supplemental Table S6); all",
      "interstrain scaling parameters (lnIS*, which are 0 for the B6C3F1/J",
      "reference) are held at 0. The authors fitted a hierarchical Bayesian",
      "population model (8 MCMC chains, 160,000 iterations) estimating both",
      "parameter uncertainty and interstrain variability (Tables S4-S6); those",
      "random-effects and uncertainty layers are documented but not carried",
      "here. The inhalation / closed-chamber / intravenous routes and the",
      "respiratory-tract and lung-oxidation compartments present in the full",
      "MCSim model are omitted because they are inactive for oral gavage.",
      "Renal GSH-conjugation parameters (VMaxKidDCVG, KMKidDCVG, FracKidDCVC)",
      "were fixed, not estimated, in the paper and are kept at their coded",
      "mouse defaults.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Fractional blood flows (fraction of cardiac output) -- mouse baselines
    # from the MCSim code (Species == 3 branch) / Supplemental Table S3. The
    # per-flow scaling parameters QFatC..QKidC are fixed at 1 (Table S3 note
    # e), so only cardiac output and the ventilation-perfusion ratio carry an
    # estimated scaling parameter (below).
    # =====================================================================
    fq_fat <- fixed(0.07)
    label("Blood flow to fat, fraction of cardiac output (unitless)") # code Species==3 QFatCtmp 0.07; Table S3 QFatC0
    fq_gut <- fixed(0.141)
    label("Blood flow to gut, fraction of cardiac output (unitless)") # code Species==3 QGutCtmp 0.141; Table S3 QGutC0
    fq_hepatic_artery <- fixed(0.02)
    label("Hepatic-artery blood flow, fraction of cardiac output (unitless)") # code Species==3 QLivCtmp 0.02; Table S3 QLivC0
    fq_slowly_perfused <- fixed(0.217)
    label("Blood flow to slowly perfused tissue, fraction of cardiac output (unitless)") # code Species==3 QSlwCtmp 0.217; Table S3 QSlwC0
    fq_kidney <- fixed(0.091)
    label("Blood flow to kidney, fraction of cardiac output (unitless)") # code Species==3 QKidCtmp 0.091; Table S3 QKidC0

    # =====================================================================
    # Fractional tissue volumes (fraction of body weight) -- mouse baselines
    # (code Species == 3 branch / Table S3). All ViC scaling parameters are
    # fixed at 1 (Table S3 note g). The perfused-volume fraction (0.8897) sets
    # the slowly perfused tissue as the residual.
    # =====================================================================
    fvol_fat <- fixed(0.07)
    label("Fat volume, fraction of body weight (unitless)") # code Species==3 VFat 0.07; Table S3 VFatC0
    fvol_gut <- fixed(0.049)
    label("Gut volume, fraction of body weight (unitless)") # code Species==3 VGut 0.049; Table S3 VGutC0
    fvol_liver <- fixed(0.055)
    label("Liver volume, fraction of body weight (unitless)") # code Species==3 VLiv 0.055; Table S3 VLivC0
    fvc_rap <- fixed(0.100)
    label("Rapidly perfused volume, fraction of body weight (unitless)") # code Species==3 VRap 0.100; Table S3 VRapC0
    fvol_kidney <- fixed(0.017)
    label("Kidney volume, fraction of body weight (unitless)") # code Species==3 VKid 0.017; Table S3 VKidC0
    fvol_blood <- fixed(0.049)
    label("Blood volume, fraction of body weight (unitless)") # code Species==3 VBld 0.049; Table S3 VBldC0
    fvc_perf <- fixed(0.8897)
    label("Total perfused volume, fraction of body weight (unitless)") # code Species==3 VSlw total 0.8897; Table S3 VperfC0
    frac_plas <- fixed(0.52)
    label("Fraction of blood that is plasma (1 - hematocrit) (unitless)") # code Species==3 FracPlas 0.52; Table S3 FracPlas0

    # =====================================================================
    # TCE partition coefficients (tissue:blood, blood:air) -- mouse baselines
    # (code Species == 3). All TCE partition scaling parameters are fixed at
    # their defaults (Table S3 notes k-r), so these equal the coded baselines.
    # =====================================================================
    pc_blood_air_tce <- fixed(15.0)
    label("TCE blood/air partition coefficient (unitless)") # code Species==3 PB 15; Table S3 PB0
    pc_fat_tce <- fixed(36.0)
    label("TCE fat/blood partition coefficient (unitless)") # code Species==3 PFat 36; Table S3 PFatC0
    pc_gut_tce <- fixed(1.9)
    label("TCE gut/blood partition coefficient (unitless)") # code Species==3 PGut 1.9; Table S3 PGutC0
    pc_liver_tce <- fixed(1.7)
    label("TCE liver/blood partition coefficient (unitless)") # code Species==3 PLiv 1.7; Table S3 PLivC0
    pc_rapidly_perfused_tce <- fixed(1.9)
    label("TCE rapidly perfused/blood partition coefficient (unitless)") # code Species==3 PRap 1.9; Table S3 PRapC0
    pc_kidney_tce <- fixed(2.1)
    label("TCE kidney/blood partition coefficient (unitless)") # code Species==3 PKid 2.1; Table S3 PKidC0
    pc_slowly_perfused_tce <- fixed(2.4)
    label("TCE slowly perfused/blood partition coefficient (unitless)") # code Species==3 PSlw 2.4; Table S3 PSlwC0

    # =====================================================================
    # Oral absorption rate constants (/h). Estimated log-scaling parameters;
    # posterior medians from Table S6. kTD (fecal transfer) is 0 in the code
    # (100% absorption), so it is not carried.
    # =====================================================================
    lk_stomach_duodenum <- fixed(1.36)
    label("ln scaling for TCE stomach->duodenum transfer; kTSD = exp(lkTSD) (1/h)") # Table S6 lnkTSD posterior median 1.36
    lka_stomach <- fixed(-0.0762)
    label("ln scaling for TCE stomach absorption; kAS = exp(lkAS) (1/h)") # Table S6 lnkAS posterior median -0.0762
    lka_duodenum <- fixed(-1.34)
    label("ln scaling for TCE duodenum absorption; kAD = exp(lkAD) (1/h)") # Table S6 lnkAD posterior median -1.34

    # =====================================================================
    # Cardiac output and ventilation-perfusion scaling (Table S6 posterior
    # medians). QC = exp(lnQCC) * 11.6 * WT^0.75; VPR = exp(lnVPRC) * 2.5.
    # =====================================================================
    lsf_cardiac_output <- fixed(0.152)
    label("ln scaling for cardiac output; QC = exp(lnQCC) * 11.6 * WT^0.75 (L/h)") # Table S6 lnQCC posterior median 0.152 (baseline QCC0 11.6)
    lnvprc <- fixed(-0.319)
    label("ln scaling for ventilation-perfusion ratio; VPR = exp(lnVPRC) * 2.5 (unitless)") # Table S6 lnVPRC posterior median -0.319 (baseline VPR0 2.5)

    # =====================================================================
    # TCE hepatic oxidation (Michaelis-Menten). VMax = exp(lnVMaxC) * 2700 *
    # VLiv (mouse VMAX0 2700 mg/h/kg liver); KM = exp(lnKMC) * 36.
    # =====================================================================
    lnvmaxc <- fixed(-0.633)
    label("ln scaling for hepatic TCE oxidation VMax; VMax = exp(lnVMaxC) * 2700 * VLiv (mg/h)") # Table S6 lnVMaxC posterior median -0.633 (baseline 2700 mg/h/kg liver)
    lsf_km_oxidation_tce <- fixed(-2.44)
    label("ln scaling for hepatic TCE oxidation KM; KM = exp(lnKMC) * 36 (mg/L)") # Table S6 lnKMC posterior median -2.44 (baseline KM0 36 mg/L)

    # Oxidation splits. FracOther = expit(lnFracOtherC) is the fraction of
    # oxidation going to the direct-DCA branch; FracTCA (below) is the fraction
    # to TCA; the remainder goes to TCOH.
    ln_frac_other_c <- fixed(-4.16)
    label("logit of oxidation fraction to the direct-DCA branch; FracOther = expit(lnFracOtherC) (unitless)") # Table S6 lnFracOtherC posterior median -4.16
    ln_frac_tcac <- fixed(-1.43)
    label("ln scaling for the TCA:TCOH oxidation split; baseline ratio 0.32 (unitless)") # Table S6 lnFracTCAC posterior median -1.43 (logitFracTCA0 0.32)

    # =====================================================================
    # TCE hepatic GSH conjugation (to DCVG). VMaxDCVG = exp(lnVMaxDCVGC) * 300
    # * VLiv; the clearance scaling lnClDCVGC sets KMDCVG via VMaxDCVG / (VLiv
    # * 1.53 * exp(lnClDCVGC)).
    # =====================================================================
    lnvmaxdcvgc <- fixed(-4.96)
    label("ln scaling for hepatic GSH-conjugation VMax; VMaxDCVG = exp(lnVMaxDCVGC) * 300 * VLiv (mg/h)") # Table S6 lnVMaxDCVGC posterior median -4.96 (baseline 300 mg/h/kg liver)
    lncldcvgc <- fixed(-3.63)
    label("ln scaling for hepatic GSH-conjugation clearance; baseline 1.53 L/h/kg liver (unitless)") # Table S6 lnClDCVGC posterior median -3.63 (ClDCVG0 1.53)

    # =====================================================================
    # TCOH submodel (oxidation to TCA, glucuronidation to TCOG, other loss).
    # VMaxTCOH = exp(lnVMaxTCOHC) * WT^0.75; etc.
    # =====================================================================
    lnvmaxtcohc <- fixed(1.14)
    label("ln scaling for TCOH->TCA VMax; VMaxTCOH = exp(lnVMaxTCOHC) * WT^0.75 (mg/h)") # Table S6 lnVMaxTCOHC posterior median 1.14
    lnkmtcoh <- fixed(-0.0643)
    label("ln of TCOH->TCA KM; KMTCOH = exp(lnKMTCOH) (mg/L)") # Table S6 lnKMTCOH posterior median -0.0643
    lnvmax_gluc_c <- fixed(4.63)
    label("ln scaling for TCOH glucuronidation VMax; VMaxGluc = exp(lnVMaxGlucC) * WT^0.75 (mg/h)") # Table S6 lnVMaxGlucC posterior median 4.63
    lnkmgluc <- fixed(3.41)
    label("ln of TCOH glucuronidation KM; KMGluc = exp(lnKMGluc) (mg/L)") # Table S6 lnKMGluc posterior median 3.41
    lnk_met_tcohc <- fixed(1.98)
    label("ln scaling for TCOH other-clearance; kMetTCOH = exp(lnkMetTCOHC) * WT^-0.25 (1/h)") # Table S6 lnkMetTCOHC posterior median 1.98

    # =====================================================================
    # TCA submodel (urinary excretion, hepatic metabolism, plasma binding).
    # =====================================================================
    lnk_urn_tcac <- fixed(-2.11)
    label("ln scaling for TCA urinary excretion; kUrnTCA = exp(lnkUrnTCAC) * 0.6 * WT / VPlas (1/h)") # Table S6 lnkUrnTCAC posterior median -2.11 (GFR_BW 0.6 L/h/kg)
    lnk_met_tcac <- fixed(-0.698)
    label("ln scaling for TCA hepatic metabolism; kMetTCA = exp(lnkMetTCAC) * WT^-0.25 (1/h)") # Table S6 lnkMetTCAC posterior median -0.698
    ln_prbc_plas_tcac <- fixed(0.889)
    label("ln of the TCA red-blood-cell:plasma partition; sets blood:plasma ratio TCAPlas (unitless)") # Table S6 lnPRBCPlasTCAC posterior median 0.889 (PRBCPlasTCA0 0.5)
    lnk_dissoc_c <- fixed(0.467)
    label("ln scaling for the TCA-protein dissociation constant; kDissoc = exp(lnkDissocC) * 107 (umol/L)") # Table S6 lnkDissocC posterior median 0.467 (kDissoc0 107)
    lnbmaxkdc <- fixed(0.421)
    label("ln scaling for the TCA binding-site:dissociation ratio; BMax = exp(lnBMaxkDC) * 0.88 * kDissoc (umol/L)") # Table S6 lnBMaxkDC posterior median 0.421 (BMaxkD0 0.88)

    # =====================================================================
    # TCOG submodel (biliary excretion, enterohepatic recirculation, urinary
    # excretion).
    # =====================================================================
    lnk_bile_c <- fixed(0.863)
    label("ln scaling for TCOG liver->bile; kBile = exp(lnkBileC) * WT^-0.25 (1/h)") # Table S6 lnkBileC posterior median 0.863
    lnk_ehrc <- fixed(-3.25)
    label("ln scaling for TCOG bile->TCOH recirculation; kEHR = exp(lnkEHRC) * WT^-0.25 (1/h)") # Table S6 lnkEHRC posterior median -3.25
    lnk_urn_tcogc <- fixed(2.33)
    label("ln scaling for TCOG urinary excretion; kUrnTCOG = exp(lnkUrnTCOGC) * 0.6 * WT / (VBodTCOH * PBodTCOG) (1/h)") # Table S6 lnkUrnTCOGC posterior median 2.33 (GFR_BW 0.6)

    # =====================================================================
    # DCVG -> DCVC and DCVC elimination.
    # =====================================================================
    lnk_dcvgc <- fixed(2.19)
    label("ln scaling for DCVG->DCVC; kDCVG = exp(lnkDCVGC) * WT^-0.25 (1/h)") # Table S6 lnkDCVGC posterior median 2.19
    lnk_elimdcvcc <- fixed(-1.14)
    label("ln scaling for DCVC elimination; kElimDCVC = exp(lnkElimDCVCC) * WT^-0.25 (1/h)") # Table S6 lnkElimDCVCC posterior median -1.14

    # =====================================================================
    # DCA two-compartment submodel (clearance, central<->peripheral transfer).
    # =====================================================================
    lnk_clear_dcac <- fixed(-2.57)
    label("ln scaling for DCA clearance; kClearDCA = exp(lnkClearDCAC) * WT^-0.25 (1/h)") # Table S6 lnkClearDCAC posterior median -2.57
    lnk_dcacen_perc <- fixed(1.25)
    label("ln scaling for DCA central->peripheral; kDCAcen_per = exp(lnkDCAcen_perC) * WT^-0.25 (1/h)") # Table S6 lnkDCAcen_perC posterior median 1.25
    lnk_dcaper_cenc <- fixed(-2.14)
    label("ln scaling for DCA peripheral->central; kDCAper_cen = exp(lnkDCAper_cenC) * WT^-0.25 (1/h)") # Table S6 lnkDCAper_cenC posterior median -2.14

    # =====================================================================
    # Effective-partition scaling for the DCVG, DCVC and DCA distribution
    # volumes: V_X = VBld + exp(lnPeff_X) * (VBod + VLiv) (Table S3 note x).
    # =====================================================================
    ln_peff_dcvg <- fixed(0.0903)
    label("ln effective body:blood partition for the DCVG distribution volume (unitless)") # Table S6 lnPeffDCVG posterior median 0.0903
    ln_peff_dcvc <- fixed(5.98)
    label("ln effective body:blood partition for the DCVC distribution volume (unitless)") # Table S6 lnPeffDCVC posterior median 5.98
    ln_peff_dca <- fixed(3.67)
    label("ln effective body:blood partition for the DCA distribution volume (unitless)") # Table S6 lnPeffDCA posterior median 3.67

    # =====================================================================
    # Partition / metabolism constants held FIXED (not estimated) in the
    # paper. TCOH/TCOG tissue partitions (code Species == 3; Table S3 notes
    # v,w: scaling fixed at 0). Renal GSH conjugation parameters (Table S3;
    # not in Tables S4/S6, so fixed at their coded mouse defaults). Free-TCA
    # tissue partitions (Table S3 note t: scaling fixed at 0).
    # =====================================================================
    pc_body_tcoh <- fixed(1.11)
    label("TCOH body/blood partition coefficient (unitless)") # code Species==3 PBodTCOH 1.11; Table S3 PBodTCOH0
    pc_liver_tcoh <- fixed(1.3)
    label("TCOH liver/blood partition coefficient (unitless)") # code Species==3 PLivTCOH 1.3; Table S3 PLivTCOH0
    pc_body_tcog <- fixed(1.11)
    label("TCOG body/blood partition coefficient (unitless)") # code Species==3 PBodTCOG 1.11; Table S3 PBodTCOG0
    pc_liver_tcog <- fixed(1.3)
    label("TCOG liver/blood partition coefficient (unitless)") # code Species==3 PLivTCOG 1.3; Table S3 PLivTCOG0
    pc_body_tca_baseline <- fixed(0.88)
    label("Free-TCA body/blood baseline partition (multiplied by TCAPlas) (unitless)") # code Species==3 PBodTCA 0.88; Table S3 PBodTCAC0
    pc_liver_tca_baseline <- fixed(1.18)
    label("Free-TCA liver/blood baseline partition (multiplied by TCAPlas) (unitless)") # code Species==3 PLivTCA 1.18; Table S3 PLivTCAC0
    vmaxkid0 <- fixed(60.0)
    label("Renal GSH-conjugation VMax per kg kidney (mg/h/kg)") # code Species==3 VMaxKidDCVG baseline 60 (scaling fixed; not in Table S6)
    cl_renal_gsh_conjugation <- fixed(0.34)
    label("Renal GSH-conjugation clearance per kg kidney (L/h/kg)") # code Species==3 KMKidDCVG via Cl 0.34 (scaling fixed; not in Table S6)
    frackiddcvc <- fixed(0.5)
    label("Fraction of renal GSH conjugation going directly (first-pass) to DCVC (unitless)") # code FracKidDCVC = expit(0) = 0.5 (lnFracKidDCVCC FIXED)
  })

  model({
    # -------------------------------------------------------------------
    # Allometric body-size terms and molecular weights (g/mol; code
    # "Molecular Weights" block). Stoichiometry converts a mass rate of the
    # precursor into a mass rate of the product.
    # -------------------------------------------------------------------
    BW75 <- WT^0.75
    BW25 <- WT^0.25

    mwTCE <- 131.39
    mwTCA <- 163.5
    mwTCOH <- 149.5
    mwTCOHGluc <- 325.53
    mwDCA <- 129.0
    mwDCVC <- 216.1

    stochDCATCE <- mwDCA / mwTCE
    stochTCATCE <- mwTCA / mwTCE
    stochTCATCOH <- mwTCA / mwTCOH
    stochTCOHTCE <- mwTCOH / mwTCE
    stochGlucTCOH <- mwTCOHGluc / mwTCOH
    stochTCOHGluc <- mwTCOH / mwTCOHGluc
    stochDCVCTCE <- mwDCVC / mwTCE

    # -------------------------------------------------------------------
    # Tissue volumes (L). VSlw is the perfused residual; VBod (TCA body) and
    # VBodTCOH (TCOH/TCOG body) are lumped sums (Table S3 notes g,i,j).
    # -------------------------------------------------------------------
    VFat <- fvol_fat * WT
    VGut <- fvol_gut * WT
    VLiv <- fvol_liver * WT
    VRap <- fvc_rap * WT
    VKid <- fvol_kidney * WT
    VBld <- fvol_blood * WT
    VSlw <- fvc_perf * WT - (VFat + VGut + VLiv + VRap + VKid + VBld)
    VPlas <- frac_plas * VBld
    VBod <- VFat + VGut + VRap + VKid + VSlw
    VBodTCOH <- VBod + VBld

    # -------------------------------------------------------------------
    # Cardiac output (L/h), tissue blood flows, and plasma flows. QRap is the
    # flow residual; QBod is cardiac output minus the gut+liver (portal+
    # arterial) flow (code "Blood Flows to Tissues").
    # -------------------------------------------------------------------
    QC <- exp(lsf_cardiac_output) * 11.6 * BW75
    VPR <- exp(lnvprc) * 2.5
    QP <- QC * VPR
    QFat <- fq_fat * QC
    QGut <- fq_gut * QC
    QLiv <- fq_hepatic_artery * QC
    QSlw <- fq_slowly_perfused * QC
    QKid <- fq_kidney * QC
    QRap <- QC - (QFat + QGut + QLiv + QSlw + QKid)
    QGutLiv <- QGut + QLiv
    QBod <- QC - QGutLiv
    QCPlas <- frac_plas * QC
    QBodPlas <- frac_plas * QBod
    QGutLivPlas <- frac_plas * QGutLiv

    # -------------------------------------------------------------------
    # Partition coefficients for the metabolite submodels.
    # -------------------------------------------------------------------
    TCAPlas <- frac_plas + (1 - frac_plas) * 0.5 * exp(ln_prbc_plas_tcac)
    PBodTCA <- TCAPlas * pc_body_tca_baseline
    PLivTCA <- TCAPlas * pc_liver_tca_baseline
    kDissoc <- exp(lnk_dissoc_c) * 107
    BMax <- kDissoc * exp(lnbmaxkdc) * 0.88

    # Effective distribution volumes for DCVG, DCVC, DCA (Table S3 note x).
    VDCVG <- VBld + exp(ln_peff_dcvg) * (VBod + VLiv)
    VDCVC <- VBld + exp(ln_peff_dcvc) * (VBod + VLiv)
    VDCA <- VBld + exp(ln_peff_dca) * (VBod + VLiv)

    # -------------------------------------------------------------------
    # Metabolic capacities and rate constants (code "TCE ... Metabolism
    # Constants"). Interstrain scaling is 1 for the B6C3F1/J index strain.
    # -------------------------------------------------------------------
    VMax <- VLiv * exp(lnvmaxc) * 2700
    KM <- 36 * exp(lsf_km_oxidation_tce)
    FracOther <- expit(ln_frac_other_c)
    FracTCA <- 0.32 * exp(ln_frac_tcac) * (1 - FracOther) / (1 + 0.32 * exp(ln_frac_tcac))

    VMaxDCVG <- VLiv * 300 * exp(lnvmaxdcvgc)
    KMDCVG <- VMaxDCVG / (VLiv * 1.53 * exp(lncldcvgc))
    VMaxKidDCVG <- VKid * vmaxkid0
    KMKidDCVG <- VMaxKidDCVG / (VKid * cl_renal_gsh_conjugation)

    VMaxTCOH <- BW75 * exp(lnvmaxtcohc)
    KMTCOH <- exp(lnkmtcoh)
    VMaxGluc <- BW75 * exp(lnvmax_gluc_c)
    KMGluc <- exp(lnkmgluc)
    kMetTCOH <- exp(lnk_met_tcohc) / BW25

    kUrnTCA <- exp(lnk_urn_tcac) * 0.6 * WT / VPlas
    kMetTCA <- exp(lnk_met_tcac) / BW25
    kBile <- exp(lnk_bile_c) / BW25
    kEHR <- exp(lnk_ehrc) / BW25
    kUrnTCOG <- exp(lnk_urn_tcogc) * 0.6 * WT / (VBodTCOH * pc_body_tcog)
    kDCVG <- exp(lnk_dcvgc) / BW25
    kElimDCVC <- exp(lnk_elimdcvcc) / BW25
    kClearDCA <- exp(lnk_clear_dcac) / BW25
    kDCAcen_per <- exp(lnk_dcacen_perc) / BW25
    kDCAper_cen <- exp(lnk_dcaper_cenc) / BW25

    kTSD <- exp(lk_stomach_duodenum)
    kAS <- exp(lka_stomach)
    kAD <- exp(lka_duodenum)

    # -------------------------------------------------------------------
    # TCE tissue concentrations and venous effluents (C / partition).
    # -------------------------------------------------------------------
    CRap <- ARap / VRap
    CSlw <- ASlw / VSlw
    CFat <- AFat / VFat
    CGut <- AGut / VGut
    CLiv <- ALiv / VLiv
    CKid <- AKid / VKid
    CVRap <- CRap / pc_rapidly_perfused_tce
    CVSlw <- CSlw / pc_slowly_perfused_tce
    CVFat <- CFat / pc_fat_tce
    CVGut <- CGut / pc_gut_tce
    CVLiv <- CLiv / pc_liver_tce
    CVKid <- CKid / pc_kidney_tce
    CVen <- ABld / VBld

    # Steady-state lung: arterial TCE is reduced from mixed-venous by volatile
    # first-pass pulmonary exhalation (the QP/PB term); no inhalation source
    # for oral gavage.
    CArt <- QC * CVen / (QC + QP / pc_blood_air_tce)

    # -------------------------------------------------------------------
    # Oral absorption of TCE (stomach -> duodenum -> gut compartment). kTD
    # (fecal) is 0 so 100% is absorbed.
    # -------------------------------------------------------------------
    RAO <- kAS * AStom + kAD * ADuod
    d/dt(AStom) <- -AStom * (kAS + kTSD)
    d/dt(ADuod) <- kTSD * AStom - kAD * ADuod

    # -------------------------------------------------------------------
    # TCE saturable hepatic oxidation and GSH conjugation, and renal GSH
    # conjugation.
    # -------------------------------------------------------------------
    RAMetLiv1 <- VMax * CVLiv / (KM + CVLiv)
    RAMetLiv2 <- VMaxDCVG * CVLiv / (KMDCVG + CVLiv)
    RAMetKid <- VMaxKidDCVG * CVKid / (KMKidDCVG + CVKid)

    # -------------------------------------------------------------------
    # TCE flow-limited tissue ODEs (mg). Blood collects the venous effluents;
    # gut receives the oral absorption; liver carries both metabolism routes;
    # kidney carries the renal GSH conjugation.
    # -------------------------------------------------------------------
    d/dt(ABld) <- QFat * CVFat + QGutLiv * CVLiv + QSlw * CVSlw +
      QRap * CVRap + QKid * CVKid - CVen * QC
    d/dt(ARap) <- QRap * (CArt - CVRap)
    d/dt(ASlw) <- QSlw * (CArt - CVSlw)
    d/dt(AFat) <- QFat * (CArt - CVFat)
    d/dt(AGut) <- QGut * (CArt - CVGut) + RAO
    d/dt(ALiv) <- QLiv * (CArt - CVLiv) + QGut * (CVGut - CVLiv) -
      RAMetLiv1 - RAMetLiv2
    d/dt(AKid) <- QKid * (CArt - CVKid) - RAMetKid

    # -------------------------------------------------------------------
    # TCOH submodel. Produced from the non-TCA, non-other fraction of hepatic
    # oxidation; cleared by onward oxidation to TCA, glucuronidation to TCOG,
    # and a lumped "other" route; receives recirculated TCOG from bile.
    # -------------------------------------------------------------------
    CVBodTCOH <- ABodTCOH / VBodTCOH / pc_body_tcoh
    CVLivTCOH <- ALivTCOH / VLiv / pc_liver_tcoh
    CTCOH <- (QBod * CVBodTCOH + QGutLiv * CVLivTCOH) / QC
    RAMetTCOHTCA <- VMaxTCOH * CVLivTCOH / (KMTCOH + CVLivTCOH)
    RAMetTCOHGluc <- VMaxGluc * CVLivTCOH / (KMGluc + CVLivTCOH)
    RAMetTCOH <- kMetTCOH * ALivTCOH
    RARecircTCOG <- kEHR * ABileTCOG
    d/dt(ABodTCOH) <- QBod * (CTCOH - CVBodTCOH)
    d/dt(ALivTCOH) <- QGutLiv * (CTCOH - CVLivTCOH) - RAMetTCOH -
      RAMetTCOHTCA - RAMetTCOHGluc +
      (1 - FracOther - FracTCA) * stochTCOHTCE * RAMetLiv1 +
      stochTCOHGluc * RARecircTCOG

    # -------------------------------------------------------------------
    # DCA two-compartment submodel. Produced from the "other" oxidation
    # fraction; cleared from the central compartment; exchanges with a
    # peripheral compartment.
    # -------------------------------------------------------------------
    d/dt(ADCA) <- FracOther * stochDCATCE * RAMetLiv1 - kClearDCA * ADCA -
      kDCAcen_per * ADCA + kDCAper_cen * ADCAper
    d/dt(ADCAper) <- kDCAcen_per * ADCA - kDCAper_cen * ADCAper

    # -------------------------------------------------------------------
    # TCA protein-binding submodel. Free plasma TCA from the binding
    # quadratic; tissue venous concentrations are bound (in equilibrium with
    # plasma) plus free (in equilibrium with tissue).
    # -------------------------------------------------------------------
    CPlasTCA <- APlasTCA / VPlas
    CPlasTCAMole <- CPlasTCA / mwTCA * 1000
    aTCA <- kDissoc + BMax - CPlasTCAMole
    bTCA <- 4 * kDissoc * CPlasTCAMole
    CPlasTCAMole_unbound <- 0.5 * (sqrt(aTCA * aTCA + bTCA) - aTCA)
    CPlasTCA_unbound <- CPlasTCAMole_unbound * mwTCA / 1000
    APlasTCA_unbound <- CPlasTCA_unbound * VPlas
    CPlasTCA_bound <- CPlasTCA - CPlasTCA_unbound
    CBodTCA <- ABodTCA / VBod
    CLivTCA <- ALivTCA / VLiv
    CVBodTCA_unbound <- CBodTCA / PBodTCA
    CVBodTCA <- CPlasTCA_bound + CVBodTCA_unbound
    CVLivTCA_unbound <- CLivTCA / PLivTCA
    CVLivTCA <- CPlasTCA_bound + CVLivTCA_unbound
    RUrnTCA <- kUrnTCA * APlasTCA_unbound
    RAMetTCA <- kMetTCA * ALivTCA
    d/dt(APlasTCA) <- QBodPlas * CVBodTCA + QGutLivPlas * CVLivTCA -
      QCPlas * CPlasTCA - RUrnTCA
    d/dt(ABodTCA) <- QBodPlas * (CPlasTCA_unbound - CVBodTCA_unbound)
    d/dt(ALivTCA) <- QGutLivPlas * (CPlasTCA_unbound - CVLivTCA_unbound) - RAMetTCA +
      FracTCA * stochTCATCE * RAMetLiv1 + stochTCATCOH * RAMetTCOHTCA

    # -------------------------------------------------------------------
    # TCOG submodel. Produced in liver by glucuronidation of TCOH; excreted
    # in urine from the body, in bile from the liver; bile recirculates to
    # hepatic TCOH.
    # -------------------------------------------------------------------
    CVBodTCOG <- ABodTCOG / VBodTCOH / pc_body_tcog
    CVLivTCOG <- ALivTCOG / VLiv / pc_liver_tcog
    CTCOG <- (QBod * CVBodTCOG + QGutLiv * CVLivTCOG) / QC
    RUrnTCOG <- kUrnTCOG * ABodTCOG
    RBileTCOG <- kBile * ALivTCOG
    d/dt(ABodTCOG) <- QBod * (CTCOG - CVBodTCOG) - RUrnTCOG
    d/dt(ALivTCOG) <- QGutLiv * (CTCOG - CVLivTCOG) +
      stochGlucTCOH * RAMetTCOHGluc - RBileTCOG
    d/dt(ABileTCOG) <- RBileTCOG - RARecircTCOG

    # -------------------------------------------------------------------
    # DCVG submodel (amount in mmol). Produced from hepatic GSH conjugation
    # and the systemic part of renal GSH conjugation; converted to DCVC.
    # -------------------------------------------------------------------
    RAMetDCVGmol <- kDCVG * ADCVGmol
    d/dt(ADCVGmol) <- (RAMetLiv2 + RAMetKid * (1 - frackiddcvc)) / mwTCE -
      RAMetDCVGmol

    # -------------------------------------------------------------------
    # DCVC submodel (amount in mg). Produced from DCVG conversion and the
    # first-pass renal GSH fraction; cleared by a lumped elimination route.
    # -------------------------------------------------------------------
    d/dt(ADCVC) <- RAMetDCVGmol * mwDCVC +
      RAMetKid * frackiddcvc * stochDCVCTCE - kElimDCVC * ADCVC

    # -------------------------------------------------------------------
    # Cumulative metabolism dose-metrics (mg), the published code's AMetOX,
    # AMetGSH, TotTCAProd and TotDCAProd outputs (Table 2). Pure accumulators
    # (lung oxidation is zero for oral gavage, so AMetOX is hepatic only).
    # -------------------------------------------------------------------
    d/dt(AMetOx) <- RAMetLiv1
    d/dt(AMetGSH) <- RAMetLiv2 + RAMetKid
    d/dt(AMetTCAprod) <- FracTCA * stochTCATCE * RAMetLiv1 +
      stochTCATCOH * RAMetTCOHTCA
    d/dt(AMetDCAprod) <- FracOther * stochDCATCE * RAMetLiv1

    # -------------------------------------------------------------------
    # Observations. Cc is venous blood TCE (mg/L). The four metabolite
    # outputs replicate Figure 4, all "in blood (mmol/L)": TCA in blood is
    # the plasma concentration times the blood:plasma ratio (TCAPlas),
    # converted to mmol/L; DCA, DCVG and DCVC are blood molar concentrations.
    # -------------------------------------------------------------------
    CDCAmol <- ADCA / mwDCA / VDCA
    CDCVGmol <- ADCVGmol / VDCVG
    CDCVCmol <- ADCVC / mwDCVC / VDCVC

    Cc <- CVen
    Cc_tca <- CPlasTCA * TCAPlas / mwTCA
    Cc_dca <- CDCAmol
    Cc_dcvg <- CDCVGmol
    Cc_dcvc <- CDCVCmol
  })
}
