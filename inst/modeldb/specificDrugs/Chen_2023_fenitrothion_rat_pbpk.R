Chen_2023_fenitrothion_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat, mixed gender). PBK (whole-body, flow-limited)",
    "toxicokinetic model for the organophosphate insecticide FENITROTHION",
    "(FNT) and its two major metabolites fenitrooxon (FNO, the proximate",
    "acetylcholinesterase inhibitor) and 3-methyl-4-nitrophenol (MNP),",
    "the kinetic engine of the Chen 2023 PBK-facilitated QIVIVE approach",
    "for predicting acute erythrocyte AChE inhibition. The structure is a",
    "parent model (needle/IV, two-compartment gastrointestinal tract",
    "[stomach + intestine], liver, kidney, fat, rapidly- and",
    "slowly-perfused tissue, and blood) coupled to an FNO submodel and an",
    "MNP submodel, each with liver, kidney, fat, rapidly-perfused,",
    "slowly-perfused and blood compartments. FNT is bioactivated to FNO",
    "and dealkylated to MNP by hepatic CYP450s (saturable Michaelis-Menten",
    "kinetics on the unbound liver concentration); FNO is detoxified to MNP",
    "by PON1 in liver and in blood/plasma. Elimination of all three species",
    "is renal, as glomerular filtration of the venous blood leaving the",
    "kidney. Only the unbound fraction is available for hepatic/blood",
    "metabolism. Started from the Zhao 2021 diazinon PBK model. Adapted for",
    "rat with in-silico physicochemistry and in-vitro-derived enzyme",
    "kinetics; parameterised entirely from the deposited Berkeley Madonna",
    "code. Deterministic: no between-subject variability and no residual",
    "error are reported. AChE inhibition itself is not a dynamic state here",
    "- it is applied externally via in vitro IC50 reverse dosimetry on the",
    "maximum blood FNO concentration (see the vignette).",
    sep = " "
  )
  reference <- paste(
    "Chen J, Zhao S, Wesseling S, Kramer NI, Rietjens IMCM, Bouwmeester H.",
    "Acetylcholinesterase Inhibition in Rats and Humans Following Acute",
    "Fenitrothion Exposure Predicted by Physiologically Based Kinetic",
    "Modeling-Facilitated Quantitative In Vitro to In Vivo Extrapolation.",
    "Environ Sci Technol. 2023;57(48):19518-19528.",
    "doi:10.1021/acs.est.3c07077. PMID:38008925. PMCID:PMC10720383.",
    "Physiological and physicochemical parameters: Supporting Information",
    "Table S1. In vitro kinetic parameters: Table S4. ODE structure and all",
    "fixed constants: the deposited Berkeley Madonna rat model code",
    "(Supporting Information, 'PBK model code - Rat model'), which is the",
    "authoritative implementation and outranks the printed text where they",
    "differ. PBK structure started from Zhao et al. (2021) Arch Toxicol",
    "95:1573-1593 (diazinon).",
    sep = " "
  )
  vignette <- "Chen_2023_fenitrothion_pbpk"
  units <- list(
    time = "h",
    dosing = paste(
      "umol into compartment 'stomach' (oral) or 'needle' (iv). An oral",
      "dose of D mg/kg BW is amt = D * 1e-3 / MWFNT * 1e6 * BW umol with a",
      "bioavailable fraction f(stomach) = Fa = 0.9; the deposited rat code",
      "also carries an iv route (0.94 mg/kg BW validation) dosed into the",
      "needle compartment, which transfers to blood near-instantly",
      "(kn = 1e6 /h)."
    ),
    concentration = paste(
      "ODE states are amounts in umol; tissue volumes in L (density 1",
      "kg/L). Blood-concentration outputs Cfnt / Cfno / Cmnp are in umol/L",
      "(= uM) = amount in the blood compartment / blood volume. Cumulative",
      "urinary amounts (urine_fnt / urine_fno / urine_mnp) are in umol."
    )
  )

  # Oral dose enters the stomach lumen; the iv-route validation doses the
  # needle compartment. All other states start at zero.
  dosing <- c("stomach", "needle")

  # Every ODE state. Amounts are in umol. The met_* and urine_* states are
  # cumulative-amount integrators (metabolised / renally excreted) kept so
  # the per-species mass balance closes in the vignette.
  compartmentData <- list(
    needle = list(analyte = "fenitrothion", units = "umol", specimen = "administration site", verified = TRUE),
    stomach = list(analyte = "fenitrothion", units = "umol", specimen = "administration site", verified = TRUE),
    intestine = list(analyte = "fenitrothion", units = "umol", specimen = "administration site", verified = TRUE),
    liver_fnt = list(analyte = "fenitrothion", units = "umol", specimen = "tissue", verified = TRUE),
    kidney_fnt = list(analyte = "fenitrothion", units = "umol", specimen = "tissue", verified = TRUE),
    fat_fnt = list(analyte = "fenitrothion", units = "umol", specimen = "tissue", verified = TRUE),
    rapid_fnt = list(analyte = "fenitrothion", units = "umol", specimen = "tissue", verified = TRUE),
    slow_fnt = list(analyte = "fenitrothion", units = "umol", specimen = "tissue", verified = TRUE),
    blood_fnt = list(analyte = "fenitrothion", units = "umol", specimen = "whole blood", verified = TRUE),
    met_fno = list(
      analyte = "fenitrothion",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    met_mnp_fnt = list(
      analyte = "fenitrothion",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    urine_fnt = list(analyte = "fenitrothion", units = "umol", specimen = "not applicable", verified = TRUE),
    liver_fno = list(analyte = "fenitrooxon", units = "umol", specimen = "tissue", verified = TRUE),
    kidney_fno = list(analyte = "fenitrooxon", units = "umol", specimen = "tissue", verified = TRUE),
    fat_fno = list(analyte = "fenitrooxon", units = "umol", specimen = "tissue", verified = TRUE),
    rapid_fno = list(analyte = "fenitrooxon", units = "umol", specimen = "tissue", verified = TRUE),
    slow_fno = list(analyte = "fenitrooxon", units = "umol", specimen = "tissue", verified = TRUE),
    blood_fno = list(analyte = "fenitrooxon", units = "umol", specimen = "whole blood", verified = TRUE),
    met_mnp_fno_liver = list(
      analyte = "fenitrooxon",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    met_mnp_fno_blood = list(
      analyte = "fenitrooxon",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    urine_fno = list(analyte = "fenitrooxon", units = "umol", specimen = "not applicable", verified = TRUE),
    liver_mnp = list(analyte = "3-methyl-4-nitrophenol", units = "umol", specimen = "tissue", verified = TRUE),
    kidney_mnp = list(analyte = "3-methyl-4-nitrophenol", units = "umol", specimen = "tissue", verified = TRUE),
    fat_mnp = list(analyte = "3-methyl-4-nitrophenol", units = "umol", specimen = "tissue", verified = TRUE),
    rapid_mnp = list(analyte = "3-methyl-4-nitrophenol", units = "umol", specimen = "tissue", verified = TRUE),
    slow_mnp = list(analyte = "3-methyl-4-nitrophenol", units = "umol", specimen = "tissue", verified = TRUE),
    blood_mnp = list(analyte = "3-methyl-4-nitrophenol", units = "umol", specimen = "whole blood", verified = TRUE),
    urine_mnp = list(
      analyte = "3-methyl-4-nitrophenol",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # None of the ODE states are canonical PK compartments; declare them all so
  # checkModelConventions() treats them as paper-specific mechanistic states
  # (same mechanism as Scholze_2020_linuron_pbpk / Wang_2022_daidzein_equol_pbpk).
  paper_specific_compartments <- c(
    "needle",
    "stomach",
    "intestine",
    "liver_fnt",
    "kidney_fnt",
    "fat_fnt",
    "rapid_fnt",
    "slow_fnt",
    "blood_fnt",
    "met_fno",
    "met_mnp_fnt",
    "urine_fnt",
    "liver_fno",
    "kidney_fno",
    "fat_fno",
    "rapid_fno",
    "slow_fno",
    "blood_fno",
    "met_mnp_fno_liver",
    "met_mnp_fno_blood",
    "urine_fno",
    "liver_mnp",
    "kidney_mnp",
    "fat_mnp",
    "rapid_mnp",
    "slow_mnp",
    "blood_mnp",
    "urine_mnp"
  )
  paper_specific_parameters <- c(
    "fu_liver_fno",
    "fu_liver_fnt",
    "mpb",
    "mppgl"
  )

  population <- list(
    species = "rat (Sprague-Dawley; gender-mixed)",
    n_subjects = NA_integer_,
    disease_state = "healthy; acute organophosphate (fenitrothion) exposure",
    dose_range = paste(
      "oral 2.5-50 mg/kg BW single dose in the validation/QIVIVE range; iv",
      "0.94 mg/kg BW single dose; the deposited code default is 15 mg/kg BW",
      "oral"
    ),
    sex_female_pct = NA_real_,
    notes = paste(
      "NOT a population fit -- a deterministic whole-body PBK model.",
      "Physiological parameters (body weight 0.25 kg, tissue-volume",
      "fractions, cardiac output 15 * BW^0.74 L/h and blood-flow fractions)",
      "are rat reference values from Brown 1997 and Gearhart 1990 (Table",
      "S1). Tissue:blood partition coefficients were predicted with the",
      "QIVIVE tool v2.0 (Punt 2021) from MolGpKa logP/pKa and divided by an",
      "assumed blood:plasma ratio of 0.55. CYP450 (FNT->FNO, FNT->MNP) and",
      "PON1 (FNO->MNP, liver and plasma) Michaelis-Menten parameters are",
      "from in vitro incubations with gender-mixed rat liver microsomes or",
      "plasma (Table S4), scaled with a liver microsomal protein yield of 35",
      "mg/g liver and a plasma protein concentration of 59 mg/mL. Absorption",
      "rate constants were set equal to those of diazinon (Zhao 2021). GFR",
      "5.2 mL/min/kg (Walton 2004). Evaluated against in vivo rat blood FNT",
      "(Miyamoto 1976, 1977) and cumulative urinary MNP (Hladka and Nosal",
      "1967)."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters (Table S1; Brown 1997, Gearhart 1990). All
    # fixed() -- a deterministic PBK, no uncertainty reported for any value.
    # =====================================================================
    bw <- fixed(0.25)
    label("Body weight (kg)") # code BW = 0.25 (Table S1)
    fvol_fat <- fixed(0.070)
    label("Fat volume fraction of body weight (unitless)") # code VFc = 0.070 (Table S1 7.0%)
    fvol_liver <- fixed(0.034)
    label("Liver volume fraction of body weight (unitless)") # code VLc = 0.034 (Table S1 3.4%)
    fvol_kidney <- fixed(0.007)
    label("Kidney volume fraction of body weight (unitless)") # code VKc = 0.007 (Table S1 0.7%)
    fvol_blood <- fixed(0.074)
    label("Blood volume fraction of body weight (unitless)") # code VBc = 0.074 (Table S1 7.4%)
    fvol_rapidly_perfused <- fixed(0.091)
    label("Rapidly-perfused-tissue volume fraction of body weight (unitless)") # code VRc = 0.091 (Table S1 9.1%)
    fvol_slowly_perfused <- fixed(0.724)
    label("Slowly-perfused-tissue volume fraction of body weight (unitless)") # code VSc = 0.724 (Table S1 72.4%)
    qc_coef <- fixed(15.0)
    label("Cardiac-output scaling coefficient; QC = qc_coef * BW^0.74 (L/h/kg^0.74)") # code QC = 15*BW^0.74 (Table S1)
    fq_fat <- fixed(0.090)
    label("Fraction of cardiac output to fat (unitless)") # code QFc = 0.090 (Table S1 9.0%)
    fq_liver <- fixed(0.250)
    label("Fraction of cardiac output to liver (unitless)") # code QLc = 0.250 (Table S1 25.0%)
    fq_kidney <- fixed(0.200)
    label("Fraction of cardiac output to kidney (unitless)") # code QKc = 0.200 (Table S1 20%)
    fq_rapidly_perfused <- fixed(0.316)
    label("Fraction of cardiac output to rapidly-perfused tissue (unitless)") # code QRc = 0.316 (Table S1 31.6%)
    fq_slowly_perfused <- fixed(0.144)
    label("Fraction of cardiac output to slowly-perfused tissue (unitless)") # code QSc = 0.144 (Table S1 14.4%)

    # =====================================================================
    # Blood:plasma ratio (assumed; Badhan 2014). Used to correct the
    # adjusted liver unbound fraction and to take the plasma volume as 0.55
    # of blood for the plasma PON1 scaling.
    # =====================================================================
    bpr <- fixed(0.55)
    label("Blood:plasma ratio; assumed for FNT, FNO, MNP (unitless)") # code 0.55 (Badhan 2014)

    # =====================================================================
    # Tissue:blood partition coefficients (Table S1). Predicted with QIVIVE
    # tool v2.0 (Punt 2021) and divided by the blood:plasma ratio.
    # =====================================================================
    pc_fat_fnt <- fixed(13.58)
    label("FNT fat:blood partition coefficient (unitless)") # code PFFNT = 13.58 (Table S1)
    pc_liver_fnt <- fixed(4.02)
    label("FNT liver:blood partition coefficient (unitless)") # code PLFNT = 4.02 (Table S1)
    pc_kidney_fnt <- fixed(3.78)
    label("FNT kidney:blood partition coefficient (unitless)") # code PKFNT = 3.78 (Table S1)
    pc_rapidly_perfused_fnt <- fixed(5.78)
    label("FNT rapidly-perfused:blood partition coefficient (unitless)") # code PRFNT = 5.78 (Table S1)
    pc_slowly_perfused_fnt <- fixed(3.45)
    label("FNT slowly-perfused:blood partition coefficient (unitless)") # code PSFNT = 3.45 (Table S1)
    pc_fat_fno <- fixed(11.22)
    label("FNO fat:blood partition coefficient (unitless)") # code PFFNO = 11.22 (Table S1)
    pc_liver_fno <- fixed(3.60)
    label("FNO liver:blood partition coefficient (unitless)") # code PLFNO = 3.60 (Table S1)
    pc_kidney_fno <- fixed(3.40)
    label("FNO kidney:blood partition coefficient (unitless)") # code PKFNO = 3.40 (Table S1)
    pc_rapidly_perfused_fno <- fixed(5.13)
    label("FNO rapidly-perfused:blood partition coefficient (unitless)") # code PRFNO = 5.13 (Table S1)
    pc_slowly_perfused_fno <- fixed(3.10)
    label("FNO slowly-perfused:blood partition coefficient (unitless)") # code PSFNO = 3.10 (Table S1)
    pc_fat_mnp <- fixed(0.15)
    label("MNP fat:blood partition coefficient (unitless)") # code PFMNP = 0.15 (Table S1)
    pc_liver_mnp <- fixed(0.29)
    label("MNP liver:blood partition coefficient (unitless)") # code PLMNP = 0.29 (Table S1)
    pc_kidney_mnp <- fixed(0.36)
    label("MNP kidney:blood partition coefficient (unitless)") # code PKMNP = 0.36 (Table S1)
    pc_rapidly_perfused_mnp <- fixed(0.45)
    label("MNP rapidly-perfused:blood partition coefficient (unitless)") # code PRMNP = 0.45 (Table S1)
    pc_slowly_perfused_mnp <- fixed(0.38)
    label("MNP slowly-perfused:blood partition coefficient (unitless)") # code PSMNP = 0.38 (Table S1)

    # =====================================================================
    # Absorption / transfer (set equal to diazinon; Zhao 2021) and the
    # fast iv needle transfer.
    # =====================================================================
    fa <- fixed(0.9)
    label("Fraction of the oral dose absorbed (fraction)") # code Fa = 0.9 (EFSA 2006)
    ka_stomach <- fixed(0.1)
    label("Stomach-to-liver absorption rate constant (1/h)") # code kaS = 0.1 (diazinon, Zhao 2021)
    ka_intestine <- fixed(0.59)
    label("Intestine-to-liver absorption rate constant (1/h)") # code kaI = 0.59 (diazinon, Zhao 2021)
    kst <- fixed(0.48)
    label("Stomach-to-intestine transfer rate constant (1/h)") # code ksI = 0.48 (diazinon, Zhao 2021)
    k_iv_needle <- fixed(1000000)
    label("Needle-to-blood iv transfer rate constant (1/h)") # code kn = 1000000 (near-instant iv bolus)

    # =====================================================================
    # Hepatic and plasma metabolism (Table S4; in vitro, scaled in model()).
    # Vmax*c are per-mg-protein in-vitro rates; MPL/MPB are the protein
    # yields used to scale them to in vivo umol/h.
    # =====================================================================
    mppgl <- fixed(35)
    label("Liver microsomal protein yield; mg microsomal protein per g liver (mg/g)") # code MPL = 35 (Medinsky 1994)
    mpb <- fixed(59)
    label("Plasma total protein concentration; mg protein per mL plasma (mg/mL)") # code MPB = 59 (measured)
    vmax_fnt_fno <- fixed(4.113)
    label("In vitro Vmax, FNT->FNO (CYP450), per mg microsomal protein (nmol/min/mg)") # code VMax1c = 4.113 (Table S4)
    km_fnt_fno <- fixed(8.28)
    label("Km, FNT->FNO (CYP450) (umol/L)") # code Km1 = 8.28 (Table S4)
    vmax_fnt_mnp <- fixed(0.7612)
    label("In vitro Vmax, FNT->MNP (CYP450), per mg microsomal protein (nmol/min/mg)") # code VMax2c = 0.7612 (Table S4)
    km_fnt_mnp <- fixed(20.51)
    label("Km, FNT->MNP (CYP450) (umol/L)") # code Km2 = 20.51 (Table S4)
    vmax_fno_mnp_liver <- fixed(25.38)
    label("In vitro Vmax, FNO->MNP liver (PON1), per mg microsomal protein (nmol/min/mg)") # code VMax3c = 25.38 (Table S4)
    km_fno_mnp_liver <- fixed(4528)
    label("Km, FNO->MNP liver (PON1) (umol/L)") # code Km3 = 4528 (Table S4)
    vmax_fno_mnp_plasma <- fixed(19.26)
    label("In vitro Vmax, FNO->MNP plasma (PON1), per mg plasma protein (nmol/min/mg)") # code VMax4c = 19.26 (Table S4)
    km_fno_mnp_plasma <- fixed(4075)
    label("Km, FNO->MNP plasma (PON1) (umol/L)") # code Km4 = 4075 (Table S4)

    # =====================================================================
    # Unbound fractions (QIVIVE tool, Punt 2021; liver adjusted per Poulin
    # and Haddad 2021). Same values for rat and human in the deposited code.
    # =====================================================================
    fu_fno <- fixed(0.158)
    label("Fraction unbound of FNO in plasma (fraction)") # code FupFNO = 0.158 (Punt 2021)
    fu_liver_fnt <- fixed(0.643)
    label("Adjusted unbound fraction of FNT for hepatic metabolism (fraction)") # code FupliverFNT = 0.643 (Poulin and Haddad 2021)
    fu_liver_fno <- fixed(0.670)
    label("Adjusted unbound fraction of FNO for hepatic metabolism (fraction)") # code FupliverFNO = 0.670 (Poulin and Haddad 2021)

    # =====================================================================
    # Renal elimination and molecular weights.
    # =====================================================================
    gfr <- fixed(5.2)
    label("Glomerular filtration rate; per kg body weight (mL/min/kg)") # code GFR = 5.2 (Walton 2004)
    mw_fnt <- fixed(277.23)
    label("FNT molecular weight (g/mol)") # code MWFNT = 277.23
    mw_fno <- fixed(261.17)
    label("FNO molecular weight (g/mol)") # code MWFNO = 261.17
    mw_mnp <- fixed(153.14)
    label("MNP molecular weight (g/mol)") # code MWMNP = 153.14
  })

  model({
    # ==================================================================
    # Derived physiological volumes (L) and flows (L/h). Tissue density 1.
    # ==================================================================
    v_fat <- fvol_fat * bw
    v_liver <- fvol_liver * bw
    v_kidney <- fvol_kidney * bw
    v_blood <- fvol_blood * bw
    v_rapid <- fvol_rapidly_perfused * bw
    v_slow <- fvol_slowly_perfused * bw

    qc <- qc_coef * bw^0.74 # cardiac output (L/h)
    q_fat <- fq_fat * qc
    q_liver <- fq_liver * qc
    q_kidney <- fq_kidney * qc
    q_rapid <- fq_rapidly_perfused * qc
    q_slow <- fq_slowly_perfused * qc
    q_sum <- q_fat + q_liver + q_kidney + q_slow + q_rapid # = qc (fractions sum to 1)

    # ==================================================================
    # Scaled in vivo maximum metabolic rates (umol/h). The /1000 * 1000
    # factors (nmol->umol and kg->g or L->mL) are kept as written in the
    # deposited code so the scaling is auditable. Plasma PON1 uses the
    # plasma fraction of blood (bpr).
    # ==================================================================
    vmax1 <- vmax_fnt_fno / 1000 * 60 * mppgl * 1000 * v_liver # FNT->FNO (code VMax1)
    vmax2 <- vmax_fnt_mnp / 1000 * 60 * mppgl * 1000 * v_liver # FNT->MNP (code VMax2)
    vmax3 <- vmax_fno_mnp_liver / 1000 * 60 * mppgl * 1000 * v_liver # FNO->MNP liver (code VMax3)
    vmax4 <- vmax_fno_mnp_plasma / 1000 * 60 * mpb * 1000 * v_blood * bpr # FNO->MNP plasma (code VMax4)
    gf <- gfr / 1000 * bw * 60 # glomerular filtration (L/h) (code GF)

    # ==================================================================
    # FENITROTHION (FNT): tissue and effluent-blood concentrations (uM).
    # cv_* is the venous blood concentration leaving the tissue (C/P).
    # ==================================================================
    c_liver_fnt <- liver_fnt / v_liver
    cv_liver_fnt <- c_liver_fnt / pc_liver_fnt
    c_kidney_fnt <- kidney_fnt / v_kidney
    cv_kidney_fnt <- c_kidney_fnt / pc_kidney_fnt
    c_fat_fnt <- fat_fnt / v_fat
    cv_fat_fnt <- c_fat_fnt / pc_fat_fnt
    c_rapid_fnt <- rapid_fnt / v_rapid
    cv_rapid_fnt <- c_rapid_fnt / pc_rapidly_perfused_fnt
    c_slow_fnt <- slow_fnt / v_slow
    cv_slow_fnt <- c_slow_fnt / pc_slowly_perfused_fnt
    cb_fnt <- blood_fnt / v_blood

    # FENITROOXON (FNO): concentrations (uM).
    c_liver_fno <- liver_fno / v_liver
    cv_liver_fno <- c_liver_fno / pc_liver_fno
    c_kidney_fno <- kidney_fno / v_kidney
    cv_kidney_fno <- c_kidney_fno / pc_kidney_fno
    c_fat_fno <- fat_fno / v_fat
    cv_fat_fno <- c_fat_fno / pc_fat_fno
    c_rapid_fno <- rapid_fno / v_rapid
    cv_rapid_fno <- c_rapid_fno / pc_rapidly_perfused_fno
    c_slow_fno <- slow_fno / v_slow
    cv_slow_fno <- c_slow_fno / pc_slowly_perfused_fno
    cb_fno <- blood_fno / v_blood

    # 3-METHYL-4-NITROPHENOL (MNP): concentrations (uM).
    c_liver_mnp <- liver_mnp / v_liver
    cv_liver_mnp <- c_liver_mnp / pc_liver_mnp
    c_kidney_mnp <- kidney_mnp / v_kidney
    cv_kidney_mnp <- c_kidney_mnp / pc_kidney_mnp
    c_fat_mnp <- fat_mnp / v_fat
    cv_fat_mnp <- c_fat_mnp / pc_fat_mnp
    c_rapid_mnp <- rapid_mnp / v_rapid
    cv_rapid_mnp <- c_rapid_mnp / pc_rapidly_perfused_mnp
    c_slow_mnp <- slow_mnp / v_slow
    cv_slow_mnp <- c_slow_mnp / pc_slowly_perfused_mnp
    cb_mnp <- blood_mnp / v_blood

    # ==================================================================
    # Saturable metabolism (umol/h). Only the unbound liver concentration
    # drives hepatic metabolism; FupliverX/bpr converts the adjusted liver
    # unbound fraction to a blood-referenced one. Blood PON1 uses the
    # unbound blood FNO concentration (FupFNO/bpr).
    # ==================================================================
    rate_fnt_fno <- vmax1 * cv_liver_fnt * (fu_liver_fnt / bpr) /
      (km_fnt_fno + cv_liver_fnt * (fu_liver_fnt / bpr)) # AMFO'
    rate_fnt_mnp <- vmax2 * cv_liver_fnt * (fu_liver_fnt / bpr) /
      (km_fnt_mnp + cv_liver_fnt * (fu_liver_fnt / bpr)) # AMFT1'
    rate_fno_mnp_liver <- vmax3 * cv_liver_fno * (fu_liver_fno / bpr) /
      (km_fno_mnp_liver + cv_liver_fno * (fu_liver_fno / bpr)) # AMFT2'
    rate_fno_mnp_blood <- vmax4 * cb_fno * (fu_fno / bpr) /
      (km_fno_mnp_plasma + cb_fno * (fu_fno / bpr)) # AMFT3'

    # Renal elimination rates (umol/h): GFR times venous kidney concentration.
    rate_urine_fnt <- gf * cv_kidney_fnt
    rate_urine_fno <- gf * cv_kidney_fno
    rate_urine_mnp <- gf * cv_kidney_mnp

    # ==================================================================
    # FNT ODEs (umol). Oral dose enters stomach (f = Fa); iv enters needle.
    # ==================================================================
    d/dt(needle) <- -k_iv_needle * needle
    d/dt(stomach) <- -ka_stomach * stomach - kst * stomach
    d/dt(intestine) <- kst * stomach - ka_intestine * intestine
    d/dt(liver_fnt) <- ka_stomach * stomach + ka_intestine * intestine +
      q_liver * (cb_fnt - cv_liver_fnt) - rate_fnt_fno - rate_fnt_mnp
    d/dt(kidney_fnt) <- q_kidney * (cb_fnt - cv_kidney_fnt) - rate_urine_fnt
    d/dt(fat_fnt) <- q_fat * (cb_fnt - cv_fat_fnt)
    d/dt(rapid_fnt) <- q_rapid * (cb_fnt - cv_rapid_fnt)
    d/dt(slow_fnt) <- q_slow * (cb_fnt - cv_slow_fnt)
    d/dt(blood_fnt) <- k_iv_needle * needle + q_fat * cv_fat_fnt + q_liver * cv_liver_fnt +
      q_kidney * cv_kidney_fnt + q_slow * cv_slow_fnt + q_rapid * cv_rapid_fnt -
      q_sum * cb_fnt
    d/dt(met_fno) <- rate_fnt_fno
    d/dt(met_mnp_fnt) <- rate_fnt_mnp
    d/dt(urine_fnt) <- rate_urine_fnt

    # ==================================================================
    # FNO submodel ODEs (umol). Formed in liver (rate_fnt_fno); detoxified
    # to MNP in liver (rate_fno_mnp_liver) and in blood (rate_fno_mnp_blood).
    # ==================================================================
    d/dt(liver_fno) <- q_liver * (cb_fno - cv_liver_fno) + rate_fnt_fno - rate_fno_mnp_liver
    d/dt(kidney_fno) <- q_kidney * (cb_fno - cv_kidney_fno) - rate_urine_fno
    d/dt(fat_fno) <- q_fat * (cb_fno - cv_fat_fno)
    d/dt(rapid_fno) <- q_rapid * (cb_fno - cv_rapid_fno)
    d/dt(slow_fno) <- q_slow * (cb_fno - cv_slow_fno)
    d/dt(blood_fno) <- q_fat * cv_fat_fno + q_liver * cv_liver_fno +
      q_kidney * cv_kidney_fno + q_slow * cv_slow_fno + q_rapid * cv_rapid_fno -
      q_sum * cb_fno - rate_fno_mnp_blood
    d/dt(met_mnp_fno_liver) <- rate_fno_mnp_liver
    d/dt(met_mnp_fno_blood) <- rate_fno_mnp_blood
    d/dt(urine_fno) <- rate_urine_fno

    # ==================================================================
    # MNP submodel ODEs (umol). Formed from FNT (rate_fnt_mnp) and FNO
    # (liver + blood PON1 routes); eliminated renally.
    # ==================================================================
    d/dt(liver_mnp) <- q_liver * (cb_mnp - cv_liver_mnp) + rate_fnt_mnp + rate_fno_mnp_liver
    d/dt(kidney_mnp) <- q_kidney * (cb_mnp - cv_kidney_mnp) - rate_urine_mnp
    d/dt(fat_mnp) <- q_fat * (cb_mnp - cv_fat_mnp)
    d/dt(rapid_mnp) <- q_rapid * (cb_mnp - cv_rapid_mnp)
    d/dt(slow_mnp) <- q_slow * (cb_mnp - cv_slow_mnp)
    d/dt(blood_mnp) <- q_fat * cv_fat_mnp + q_liver * cv_liver_mnp +
      q_kidney * cv_kidney_mnp + q_slow * cv_slow_mnp + q_rapid * cv_rapid_mnp +
      rate_fno_mnp_blood - q_sum * cb_mnp
    d/dt(urine_mnp) <- rate_urine_mnp

    # Oral bioavailability: only the absorbed fraction enters the stomach.
    f(stomach) <- fa

    # ==================================================================
    # Blood-concentration outputs (uM). The maximum of Cfno over an acute
    # oral exposure is the QIVIVE dose metric for AChE inhibition.
    # Deterministic model: no residual-error or IIV component is reported.
    # ==================================================================
    Cfnt <- cb_fnt
    Cfno <- cb_fno
    Cmnp <- cb_mnp
    # Mass-concentration equivalents (ng/mL): uM * MW[g/mol] = ug/L = ng/mL.
    Cfnt_ngml <- cb_fnt * mw_fnt
    Cfno_ngml <- cb_fno * mw_fno
    Cmnp_ngml <- cb_mnp * mw_mnp
  })
}
