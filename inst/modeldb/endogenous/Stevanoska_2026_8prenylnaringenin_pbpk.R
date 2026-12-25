Stevanoska_2026_8prenylnaringenin_pbpk <- function() {
  description <- paste(
    "PBK (whole-body, flow-limited, microbiome-competent) for the hop",
    "polyphenol isoxanthohumol (iXN) and its potent phytoestrogen metabolite",
    "8-prenylnaringenin (8-PN) in an average adult human female. Thirteen",
    "flow-limited tissues (gut, liver, portal-vein-perfused/spleen, blood,",
    "fat, rapidly perfused, slowly perfused, kidney, uterus, breast) plus a",
    "small-intestine lumen and a large-intestine lumen are modelled for four",
    "species: iXN, iXN-glucuronide, 8-PN and 8-PN-glucuronide (49 ODE states).",
    "iXN is converted to 8-PN by capacity-limited (Michaelis-Menten) gut",
    "microbial metabolism in both intestinal lumina and by hepatic CYP1A2;",
    "iXN and 8-PN undergo capacity-limited intestinal and hepatic phase-II",
    "glucuronidation. Renal elimination of all four species is glomerular",
    "filtration of the unbound plasma fraction. All physiological parameters",
    "are ICRP reference values for a 60 kg female (Valentin 2002); partition",
    "coefficients and unbound fractions come from the QIVIVE toolbox; hepatic",
    "and intestinal kinetic constants are in vitro S9 values scaled to the",
    "whole body; the microbial Vmax/Km come from ex vivo anaerobic human",
    "fecal incubations. Deterministic: the publication reports no IIV and no",
    "residual error. iXN and 8-PN enter as oral doses into the small-intestine",
    "lumen.",
    sep = " "
  )
  reference <- paste(
    "Stevanoska M, Cremona M, Beekmann K, Sturla SJ, Aichinger G.",
    "Interindividual variability in gut microbial formation of the hop",
    "phytoestrogen 8-prenylnaringenin results in elevated but sub-toxic",
    "internal exposures. Arch Toxicol. 2026. doi:10.1007/s00204-026-04329-8.",
    "PMID:41807782. PMCID:PMC13658542. Microbial Vmax/Km Results (pooled",
    "fecal slurry, Fig. 2); the complete Berkeley Madonna ODE listing with all",
    "physiological, partition, scaling and kinetic parameters is Supplementary",
    "Material 2. The structural backbone follows Stevanoska et al. 2025",
    "(Arch Toxicol) and the gut-microbial scaling follows Wang et al. 2022",
    "(J Agric Food Chem 70:343-352).",
    sep = " "
  )
  vignette <- "Stevanoska_2026_8prenylnaringenin"
  units <- list(
    time = "h",
    dosing = paste(
      "umol (iXN into ASIIXN and 8-PN into ASI8PN, both the small-intestine",
      "lumen; an oral dose of D mg of iXN is amt = D * 1000 / 354.39 umol, and",
      "of 8-PN is amt = D * 1000 / 340.375 umol)"
    ),
    concentration = "umol/L (= uM; blood concentration, blood-to-plasma ratio 1)"
  )

  # iXN enters the small-intestine lumen (ASIIXN) and 8-PN enters the
  # small-intestine lumen (ASI8PN) as oral doses (the deposited code sets
  # INIT ASIIXN = AODOSEIXN and INIT ASI8PN = AODOSE8PN). All other states
  # start at zero.
  dosing <- c(
    "ASIIXN", # oral iXN into the small-intestine lumen
    "ASI8PN" # oral 8-PN into the small-intestine lumen
  )

  # Every ODE state is in amount units (umol). The `*ExUr` / `IXex` /
  # `PNGlucEx` states are cumulative excreted amounts (integrators) carrying no
  # volume; they exist so the mass balance closes.
  compartmentData <- list(
    ASIIXN = list(
      analyte = "iXN in small-intestine lumen (unabsorbed)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ALIIXN = list(
      analyte = "iXN in large-intestine lumen (microbiota compartment)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    AGIXN = list(analyte = "iXN in gut tissue", units = "umol", specimen = "tissue", verified = TRUE),
    ALIXN = list(analyte = "iXN in liver", units = "umol", specimen = "tissue", verified = TRUE),
    APIXN = list(
      analyte = "iXN in portal-vein-perfused tissue (spleen)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    ABIXN = list(analyte = "iXN in blood", units = "umol", specimen = "whole blood", verified = TRUE),
    AFIXN = list(analyte = "iXN in fat tissue", units = "umol", specimen = "tissue", verified = TRUE),
    ARIXN = list(
      analyte = "iXN in rapidly perfused tissue (heart, brain, lung)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    ASIXN = list(
      analyte = "iXN in slowly perfused tissue (skin, bone, muscle)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    AKIXN = list(analyte = "iXN in kidney", units = "umol", specimen = "tissue", verified = TRUE),
    IXNExUr = list(
      analyte = "iXN excreted in urine (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    IXex = list(
      analyte = "iXN excreted via large intestine / feces (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    AUIXN = list(analyte = "iXN in uterus", units = "umol", specimen = "tissue", verified = TRUE),
    ABrIXN = list(analyte = "iXN in breast tissue", units = "umol", specimen = "tissue", verified = TRUE),
    ALIXNGluc = list(analyte = "iXN-glucuronide in liver", units = "umol", specimen = "tissue", verified = TRUE),
    AGIXNGluc = list(analyte = "iXN-glucuronide in gut tissue", units = "umol", specimen = "tissue", verified = TRUE),
    APIXNGluc = list(
      analyte = "iXN-glucuronide in portal-vein-perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    ABIXNGluc = list(analyte = "iXN-glucuronide in blood", units = "umol", specimen = "whole blood", verified = TRUE),
    AFIXNGluc = list(analyte = "iXN-glucuronide in fat tissue", units = "umol", specimen = "tissue", verified = TRUE),
    ARIXNGluc = list(
      analyte = "iXN-glucuronide in rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    ASIXNGluc = list(
      analyte = "iXN-glucuronide in slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    AKIXNGluc = list(analyte = "iXN-glucuronide in kidney", units = "umol", specimen = "tissue", verified = TRUE),
    IXNGlucExUr = list(
      analyte = "iXN-glucuronide excreted in urine (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    AUIXNGluc = list(analyte = "iXN-glucuronide in uterus", units = "umol", specimen = "tissue", verified = TRUE),
    ABrIXNGluc = list(
      analyte = "iXN-glucuronide in breast tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    AL8PN = list(analyte = "8-PN in liver", units = "umol", specimen = "tissue", verified = TRUE),
    AG8PN = list(analyte = "8-PN in gut tissue", units = "umol", specimen = "tissue", verified = TRUE),
    AB8PN = list(analyte = "8-PN in blood", units = "umol", specimen = "whole blood", verified = TRUE),
    AP8PN = list(analyte = "8-PN in portal-vein-perfused tissue", units = "umol", specimen = "tissue", verified = TRUE),
    AR8PN = list(analyte = "8-PN in rapidly perfused tissue", units = "umol", specimen = "tissue", verified = TRUE),
    AS8PN = list(analyte = "8-PN in slowly perfused tissue", units = "umol", specimen = "tissue", verified = TRUE),
    AK8PN = list(analyte = "8-PN in kidney", units = "umol", specimen = "tissue", verified = TRUE),
    AF8PN = list(analyte = "8-PN in fat tissue", units = "umol", specimen = "tissue", verified = TRUE),
    IXN8PNExUr = list(
      analyte = "8-PN excreted in urine (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ALI8PN = list(
      analyte = "8-PN in large-intestine lumen",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ASI8PN = list(
      analyte = "8-PN in small-intestine lumen",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    AU8PN = list(analyte = "8-PN in uterus", units = "umol", specimen = "tissue", verified = TRUE),
    ABr8PN = list(analyte = "8-PN in breast tissue", units = "umol", specimen = "tissue", verified = TRUE),
    AP8PNGluc = list(
      analyte = "8-PN-glucuronide in portal-vein-perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    AL8PNGluc = list(analyte = "8-PN-glucuronide in liver", units = "umol", specimen = "tissue", verified = TRUE),
    AG8PNGluc = list(analyte = "8-PN-glucuronide in gut tissue", units = "umol", specimen = "tissue", verified = TRUE),
    AF8PNGluc = list(analyte = "8-PN-glucuronide in fat tissue", units = "umol", specimen = "tissue", verified = TRUE),
    AR8PNGluc = list(
      analyte = "8-PN-glucuronide in rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    AU8PNGluc = list(analyte = "8-PN-glucuronide in uterus", units = "umol", specimen = "tissue", verified = TRUE),
    AS8PNGluc = list(
      analyte = "8-PN-glucuronide in slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    AK8PNGluc = list(analyte = "8-PN-glucuronide in kidney", units = "umol", specimen = "tissue", verified = TRUE),
    AB8PNGluc = list(analyte = "8-PN-glucuronide in blood", units = "umol", specimen = "whole blood", verified = TRUE),
    PNGlucEx = list(
      analyte = "8-PN-glucuronide excreted in urine (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ABr8PNGluc = list(
      analyte = "8-PN-glucuronide in breast tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # All ODE states are paper-mechanistic PBK compartments. `ALIXN` etc. are the
  # deposited Berkeley Madonna state names, kept verbatim for auditability.
  paper_specific_compartments <- c(
    "ASIIXN",
    "ALIIXN",
    "AGIXN",
    "ALIXN",
    "APIXN",
    "ABIXN",
    "AFIXN",
    "ARIXN",
    "ASIXN",
    "AKIXN",
    "IXNExUr",
    "IXex",
    "AUIXN",
    "ABrIXN",
    "ALIXNGluc",
    "AGIXNGluc",
    "APIXNGluc",
    "ABIXNGluc",
    "AFIXNGluc",
    "ARIXNGluc",
    "ASIXNGluc",
    "AKIXNGluc",
    "IXNGlucExUr",
    "AUIXNGluc",
    "ABrIXNGluc",
    "AL8PN",
    "AG8PN",
    "AB8PN",
    "AP8PN",
    "AR8PN",
    "AS8PN",
    "AK8PN",
    "AF8PN",
    "IXN8PNExUr",
    "ALI8PN",
    "ASI8PN",
    "AU8PN",
    "ABr8PN",
    "AP8PNGluc",
    "AL8PNGluc",
    "AG8PNGluc",
    "AF8PNGluc",
    "AR8PNGluc",
    "AU8PNGluc",
    "AS8PNGluc",
    "AK8PNGluc",
    "AB8PNGluc",
    "PNGlucEx",
    "ABr8PNGluc"
  )
  paper_specific_parameters <- c(
    "area_li",
    "area_si",
    "ccyp1a2",
    "fu8pn",
    "fu8pngluc",
    "fuixn",
    "fuixngluc",
    "isef",
    "kmg8pn",
    "kmgixngluc",
    "kml8pn",
    "kmlixn8pn",
    "kmlixngluc",
    "kmm8pn",
    "log_papp_8pn",
    "log_papp_ixn",
    "pc_breast_8pn",
    "pc_breast_8pngluc",
    "pc_breast_ixn",
    "pc_breast_ixngluc",
    "pc_fat_8pn",
    "pc_fat_8pngluc",
    "pc_fat_ixn",
    "pc_fat_ixngluc",
    "pc_gut_8pn",
    "pc_gut_8pngluc",
    "pc_gut_ixn",
    "pc_gut_ixngluc",
    "pc_kidney_8pn",
    "pc_kidney_8pngluc",
    "pc_kidney_ixn",
    "pc_kidney_ixngluc",
    "pc_liver_8pn",
    "pc_liver_8pngluc",
    "pc_liver_ixn",
    "pc_liver_ixngluc",
    "pc_portal_vein_perfused_8pn",
    "pc_portal_vein_perfused_8pngluc",
    "pc_portal_vein_perfused_ixn",
    "pc_portal_vein_perfused_ixngluc",
    "pc_rapidly_perfused_8pn",
    "pc_rapidly_perfused_8pngluc",
    "pc_rapidly_perfused_ixn",
    "pc_rapidly_perfused_ixngluc",
    "pc_slowly_perfused_8pn",
    "pc_slowly_perfused_8pngluc",
    "pc_slowly_perfused_ixn",
    "pc_slowly_perfused_ixngluc",
    "pc_uterus_8pn",
    "pc_uterus_8pngluc",
    "pc_uterus_ixn",
    "pc_uterus_ixngluc",
    "sfmprot",
    "tpass_li",
    "tpass_si",
    "v_large_intestine_lumen",
    "v_small_intestine_lumen",
    "vgs9",
    "vmax_g8pn",
    "vmax_gixngluc",
    "vmax_l8pn",
    "vmax_lixn8pnc",
    "vmax_lixngluc",
    "vmax_m8pn"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy adults (reference average female)",
    sex_female_pct = 100,
    age_range = "adult",
    weight_median = "60 kg (ICRP reference adult female, Valentin 2002)",
    dose_range = paste(
      "Model predictions for a hop dietary supplement (3.2 mg iXN + 1 mg 8-PN)",
      "and for daily beer intake (iXN 0.55-4.15 uM, 8-PN 0.015-0.068 uM in",
      "beer; supplementary Table 2) once daily for 7 days"
    ),
    notes = paste(
      "NOT a population fit -- a deterministic in vitro-in silico PBK model.",
      "Physiological parameters are ICRP reference values for a 60 kg adult",
      "female (Valentin 2002). Tissue/blood partition coefficients and unbound",
      "plasma fractions were computed with the QIVIVE toolbox (Punt et al.",
      "2021) from LogP/pKa (Rodgers-Rowland for partitions; Lobell-Sivarajah",
      "for unbound fraction). Hepatic and intestinal phase-II (glucuronidation)",
      "and hepatic CYP1A2 iXN-to-8-PN kinetics are in vitro S9/microsomal",
      "values scaled to the whole body (CYP1A2 via the intersystem",
      "extrapolation factor; Chen et al. 2011). The microbial 8-PN formation",
      "Vmax (0.00051 umol/h/g feces) and Km (30.59 uM) come from ex vivo",
      "anaerobic fermentation of pooled fecal slurry from 12 donors (Fig. 2).",
      "The default ini() is the pooled-slurry (average-metabolizer) parameter",
      "set; donor-specific metabolizers are reproduced by scaling VmaxM8PN",
      "(e.g. ~13x for the highest producer, donor ID 17; see the vignette)."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Supplement 2 'Physiological parameters'
    # (ICRP reference adult female, Valentin 2002, reference 1 in SI2)
    # =====================================================================
    bw <- fixed(60)
    label("Body weight (kg)") # SI2, BW = 60 (mean Caucasian female)
    fvol_gut <- fixed(0.014666)
    label("Gut (small-intestine) tissue volume, fraction of BW (unitless)") # SI2, VGc
    fvol_liver <- fixed(0.02333)
    label("Liver tissue volume, fraction of BW (unitless)") # SI2, VLc
    fvol_portal_perfused <- fixed(0.0216666)
    label("Portal-vein-perfused tissue volume, fraction of BW (unitless)") # SI2, VPc (stomach, spleen, pancreas, large intestine)
    fvol_rapidly_perfused <- fixed(0.033283)
    label("Rapidly perfused tissue volume, fraction of BW (unitless)") # SI2, VRc (heart, lungs, brain)
    fvol_slowly_perfused <- fixed(0.456666)
    label("Slowly perfused tissue volume, fraction of BW (unitless)") # SI2, VSc (bone, skin, muscle)
    fvol_fat <- fixed(0.31666)
    label("Fat (adipose) tissue volume, fraction of BW (unitless)") # SI2, VFc
    fvol_kidney <- fixed(0.004583)
    label("Kidney tissue volume, fraction of BW (unitless)") # SI2, VKc
    fvol_uterus <- fixed(0.001333)
    label("Uterus tissue volume, fraction of BW (unitless)") # SI2, VUc
    fvol_blood <- fixed(0.068333)
    label("Blood volume, fraction of BW (unitless)") # SI2, VBc
    fvol_breast <- fixed(0.0083333)
    label("Breast tissue volume, fraction of BW (unitless)") # SI2, VBrc
    v_small_intestine_lumen <- fixed(9.03)
    label("Small-intestine lumen volume (L)") # SI2, VSI (reference 2)
    v_large_intestine_lumen <- fixed(2.9)
    label("Large-intestine lumen volume (L)") # SI2, VLI (reference 2)

    # ---- blood flows (SI2 'Blood flow rates, human female') -------------
    qc <- fixed(354)
    label("Cardiac output, resting human female (L/h)") # SI2, QC
    fq_gut <- fixed(0.11)
    label("Fraction of cardiac output to gut / small intestine (unitless)") # SI2, QGc
    fq_portal_perfused <- fixed(0.1)
    label("Fraction of cardiac output to portal-vein-perfused tissues (unitless)") # SI2, QPc
    fq_hepatic_artery <- fixed(0.065)
    label("Fraction of cardiac output to liver via hepatic artery (unitless)") # SI2, QLAc
    fq_liver <- fixed(0.27)
    label("Fraction of cardiac output to liver in total (unitless)") # SI2, QLc
    fq_rapidly_perfused <- fixed(0.195)
    label("Fraction of cardiac output to rapidly perfused tissue (unitless)") # SI2, QRc
    fq_slowly_perfused <- fixed(0.22)
    label("Fraction of cardiac output to slowly perfused tissue (unitless)") # SI2, QSc
    fq_fat <- fixed(0.085)
    label("Fraction of cardiac output to fat (unitless)") # SI2, QFc
    fq_kidney <- fixed(0.17)
    label("Fraction of cardiac output to kidneys (unitless)") # SI2, QKc
    fq_uterus <- fixed(0.0004)
    label("Fraction of cardiac output to uterus (unitless)") # SI2, QUc
    fq_breast <- fixed(0.004)
    label("Fraction of cardiac output to breast (unitless)") # SI2, QBrc
    gfr <- fixed(125)
    label("Glomerular filtration rate (mL/min)") # SI2, GFR = 125 (reference 3)

    # =====================================================================
    # Partition coefficients and unbound plasma fractions -- SI2
    # 'Physicochemical parameters' (QIVIVE toolbox, reference 4)
    # =====================================================================
    # ---- iXN ------------------------------------------------------------
    pc_gut_ixn <- fixed(8.35)
    label("iXN gut/blood partition coefficient (unitless)") # SI2, PGIXN
    pc_portal_vein_perfused_ixn <- fixed(2.12)
    label("iXN portal-vein-perfused/blood partition coefficient (unitless)") # SI2, PPIXN
    pc_liver_ixn <- fixed(4.19)
    label("iXN liver/blood partition coefficient (unitless)") # SI2, PLIXN
    pc_rapidly_perfused_ixn <- fixed(5.52)
    label("iXN rapidly perfused/blood partition coefficient (unitless)") # SI2, PRIXN
    pc_slowly_perfused_ixn <- fixed(6.2)
    label("iXN slowly perfused/blood partition coefficient (unitless)") # SI2, PSIXN
    pc_fat_ixn <- fixed(13.93)
    label("iXN fat/blood partition coefficient (unitless)") # SI2, PFIXN
    pc_kidney_ixn <- fixed(3.94)
    label("iXN kidney/blood partition coefficient (unitless)") # SI2, PKIXN
    pc_uterus_ixn <- fixed(2.48)
    label("iXN uterus/blood partition coefficient (unitless)") # SI2, PUIXN (same as muscle)
    pc_breast_ixn <- fixed(5.154)
    label("iXN breast/blood partition coefficient (unitless)") # SI2, PBrIXN
    fuixn <- fixed(0.026)
    label("iXN fraction unbound in plasma (unitless)") # SI2, FUIXN (Lobell-Sivarajah)
    # ---- iXN-glucuronide ------------------------------------------------
    pc_gut_ixngluc <- fixed(0.93)
    label("iXN-glucuronide gut/blood partition coefficient (unitless)") # SI2, PGIXNGluc
    pc_portal_vein_perfused_ixngluc <- fixed(0.40)
    label("iXN-glucuronide portal-vein-perfused/blood partition coefficient (unitless)") # SI2, PPIXNGluc
    pc_liver_ixngluc <- fixed(0.57)
    label("iXN-glucuronide liver/blood partition coefficient (unitless)") # SI2, PLIXNGluc
    pc_rapidly_perfused_ixngluc <- fixed(0.68)
    label("iXN-glucuronide rapidly perfused/blood partition coefficient (unitless)") # SI2, PRIXNGluc
    pc_slowly_perfused_ixngluc <- fixed(0.72)
    label("iXN-glucuronide slowly perfused/blood partition coefficient (unitless)") # SI2, PSIXNGluc
    pc_fat_ixngluc <- fixed(0.84)
    label("iXN-glucuronide fat/blood partition coefficient (unitless)") # SI2, PFIXNGluc
    pc_kidney_ixngluc <- fixed(0.59)
    label("iXN-glucuronide kidney/blood partition coefficient (unitless)") # SI2, PKIXNGluc
    pc_uterus_ixngluc <- fixed(0.46)
    label("iXN-glucuronide uterus/blood partition coefficient (unitless)") # SI2, PUIXNGluc
    pc_breast_ixngluc <- fixed(0.3108)
    label("iXN-glucuronide breast/blood partition coefficient (unitless)") # SI2, PBrIXNGluc
    fuixngluc <- fixed(0.363)
    label("iXN-glucuronide fraction unbound in plasma (unitless)") # SI2, FUIXNGluc
    # ---- 8-PN (LogP 4.3, pKa 7.7) ---------------------------------------
    pc_gut_8pn <- fixed(12.62)
    label("8-PN gut/blood partition coefficient (unitless)") # SI2, PG8PN
    pc_portal_vein_perfused_8pn <- fixed(3.18)
    label("8-PN portal-vein-perfused/blood partition coefficient (unitless)") # SI2, PP8PN
    pc_liver_8pn <- fixed(6.33)
    label("8-PN liver/blood partition coefficient (unitless)") # SI2, PL8PN
    pc_rapidly_perfused_8pn <- fixed(8.32)
    label("8-PN rapidly perfused/blood partition coefficient (unitless)") # SI2, PR8PN
    pc_slowly_perfused_8pn <- fixed(9.36)
    label("8-PN slowly perfused/blood partition coefficient (unitless)") # SI2, PS8PN
    pc_fat_8pn <- fixed(24.25)
    label("8-PN fat/blood partition coefficient (unitless)") # SI2, PF8PN
    pc_kidney_8pn <- fixed(5.93)
    label("8-PN kidney/blood partition coefficient (unitless)") # SI2, PK8PN
    pc_uterus_8pn <- fixed(3.74)
    label("8-PN uterus/blood partition coefficient (unitless)") # SI2, PU8PN (same as muscle)
    pc_breast_8pn <- fixed(8.9725)
    label("8-PN breast/blood partition coefficient (unitless)") # SI2, PBr8PN
    fu8pn <- fixed(0.023)
    label("8-PN fraction unbound in plasma (unitless)") # SI2, FU8PN (Lobell-Sivarajah)
    # ---- 8-PN-glucuronide -----------------------------------------------
    pc_gut_8pngluc <- fixed(0.54)
    label("8-PN-glucuronide gut/blood partition coefficient (unitless)") # SI2, PG8PNGluc
    pc_portal_vein_perfused_8pngluc <- fixed(0.28)
    label("8-PN-glucuronide portal-vein-perfused/blood partition coefficient (unitless)") # SI2, PP8PNGluc
    pc_liver_8pngluc <- fixed(0.35)
    label("8-PN-glucuronide liver/blood partition coefficient (unitless)") # SI2, PL8PNGluc
    pc_rapidly_perfused_8pngluc <- fixed(0.42)
    label("8-PN-glucuronide rapidly perfused/blood partition coefficient (unitless)") # SI2, PR8PNGluc
    pc_slowly_perfused_8pngluc <- fixed(0.43)
    label("8-PN-glucuronide slowly perfused/blood partition coefficient (unitless)") # SI2, PS8PNGluc
    pc_fat_8pngluc <- fixed(0.29)
    label("8-PN-glucuronide fat/blood partition coefficient (unitless)") # SI2, PF8PNGluc
    pc_kidney_8pngluc <- fixed(0.39)
    label("8-PN-glucuronide kidney/blood partition coefficient (unitless)") # SI2, PK8PNGluc
    pc_uterus_8pngluc <- fixed(0.31)
    label("8-PN-glucuronide uterus/blood partition coefficient (unitless)") # SI2, PU8PNGluc
    pc_breast_8pngluc <- fixed(0.1073)
    label("8-PN-glucuronide breast/blood partition coefficient (unitless)") # SI2, PBr8PNGluc
    fu8pngluc <- fixed(0.323)
    label("8-PN-glucuronide fraction unbound in plasma (unitless)") # SI2, FU8PNGluc

    # =====================================================================
    # Gastrointestinal transit and absorption (SI2 'gastrointestinal tract'
    # and 'absorption/transfer rates')
    # =====================================================================
    tpass_si <- fixed(4.3)
    label("Small-intestine lumen passage time (h)") # SI2, tpassSI (reference 6)
    tpass_li <- fixed(24.2)
    label("Large-intestine lumen passage time (h)") # SI2, tpassLI (reference 6)
    area_si <- fixed(72.1)
    label("Small-intestine lumen surface area (dm^2)") # SI2, areaSI (reference 2)
    area_li <- fixed(47.12)
    label("Large-intestine lumen surface area (dm^2)") # SI2, areaLI (reference 2)
    log_papp_ixn <- fixed(-5.217090041)
    label("iXN log10 apparent permeability across intestinal barrier (unitless)") # SI2, logPappIXN
    log_papp_8pn <- fixed(-5.140978035)
    label("8-PN log10 apparent permeability across intestinal barrier (unitless)") # SI2, logPapp8PN

    # =====================================================================
    # Hepatic / intestinal metabolism scaling factors (SI2 'Kinetic
    # parameters')
    # =====================================================================
    vls9 <- fixed(107.3)
    label("Liver S9 protein yield (mg/g)") # SI2, VLS9 (reference 8)
    sfmprot <- fixed(40)
    label("Liver microsomal protein yield (mg/g)") # SI2, SFmprot (reference 8)
    ccyp1a2 <- fixed(52)
    label("CYP1A2 abundance (pmol/mg)") # SI2, cCYP1A2 (reference 9)
    isef <- fixed(0.17)
    label("Intersystem extrapolation factor for CYP1A2 (unitless)") # SI2, ISEF (reference 9)
    vgs9 <- fixed(35.2)
    label("Small-intestine S9 protein yield (mg/g)") # SI2, VGS9 (reference 11)

    # ---- iXN hepatic glucuronidation (unscaled; SI2, experimental) ------
    vmax_lixngluc <- fixed(1.615)
    label("Unscaled Vmax, hepatic iXN glucuronidation (nmol/min/mg)") # SI2, VmaxLIXNGluc
    kmlixngluc <- fixed(6.33)
    label("Km, hepatic iXN glucuronidation (umol/L)") # SI2, KmLIXNGluc
    # ---- iXN -> 8-PN hepatic CYP1A2 (SI2, reference 10) -----------------
    vmax_lixn8pnc <- fixed(5.47)
    label("Unscaled Vmax, hepatic CYP1A2 iXN-to-8-PN conversion (pmol/min/pmol)") # SI2, VmaxLiXN8PNc
    kmlixn8pn <- fixed(17.8)
    label("Km, hepatic CYP1A2 iXN-to-8-PN conversion (umol/L)") # SI2, KmLiXN8PN
    # ---- iXN intestinal glucuronidation (unscaled; SI2, experimental) ---
    vmax_gixngluc <- fixed(0.7983)
    label("Unscaled Vmax, intestinal iXN glucuronidation (nmol/min/mg)") # SI2, VmaxGIXNGluc
    kmgixngluc <- fixed(6.068)
    label("Km, intestinal iXN glucuronidation (umol/L)") # SI2, KmGIXNGluc
    # ---- 8-PN hepatic glucuronidation (unscaled; SI2, experimental) -----
    vmax_l8pn <- fixed(0.7927)
    label("Unscaled Vmax, hepatic 8-PN glucuronidation (nmol/min/mg)") # SI2, VmaxL8PN
    kml8pn <- fixed(0.7658)
    label("Km, hepatic 8-PN glucuronidation (umol/L)") # SI2, KmL8PN
    # ---- 8-PN intestinal glucuronidation (unscaled; SI2, experimental) --
    vmax_g8pn <- fixed(1.25)
    label("Unscaled Vmax, intestinal 8-PN glucuronidation (nmol/min/mg)") # SI2, VmaxG8PN
    kmg8pn <- fixed(0.3241)
    label("Km, intestinal 8-PN glucuronidation (umol/L)") # SI2, KmG8PN

    # ---- microbial 8-PN formation (Results Fig. 2 / SI2) ----------------
    vmax_m8pn <- fixed(0.00051)
    label("Unscaled Vmax, microbial 8-PN formation (umol/h/g)") # SI2, VmaxM8PN (Results: 0.0005 rounded); scale VmaxM8PN for donor-specific metabolizers
    kmm8pn <- fixed(30.59)
    label("Km, microbial 8-PN formation (umol/L)") # SI2, KmM8PN (Results Fig. 2)
    fvol_gut_lumen <- fixed(0.0140)
    label("Gastrointestinal-tract (feces) contents, fraction of BW (unitless)") # SI2, VMB (reference 12, Wang 2022)
  })

  model({
    # =====================================================================
    # Derived physiological quantities (SI2 'calculated' lines)
    # =====================================================================
    # ---- tissue volumes (L) ---------------------------------------------
    VG <- fvol_gut * bw
    VL <- fvol_liver * bw
    VP <- fvol_portal_perfused * bw
    VR <- fvol_rapidly_perfused * bw
    VS <- fvol_slowly_perfused * bw
    VF <- fvol_fat * bw
    VK <- fvol_kidney * bw
    VB <- fvol_blood * bw
    VU <- fvol_uterus * bw
    VBr <- fvol_breast * bw
    # ---- blood flows (L/h) ----------------------------------------------
    QG <- fq_gut * qc
    QP <- fq_portal_perfused * qc
    QLA <- fq_hepatic_artery * qc
    QL <- fq_liver * qc
    QR <- fq_rapidly_perfused * qc
    QS <- fq_slowly_perfused * qc
    QF <- fq_fat * qc
    QK <- fq_kidney * qc
    QU <- fq_uterus * qc
    QBr <- fq_breast * qc
    # ---- GI transit rate constants (1/h) --------------------------------
    Ksi <- 1 / tpass_si
    Kli <- 1 / tpass_li
    # ---- gram-of-tissue-per-kg factors used in S9 Vmax scaling ----------
    L <- fvol_liver * 1000
    G <- fvol_gut * 1000
    # ---- effective permeabilities and lumen-to-tissue transfer (L/h) ----
    # Peff scaled from Papp per Sun et al. 2002 (SI2 reference 7).
    PeffIXN <- (3600 / 10) * (10^(0.6836 * log_papp_ixn - 0.5579))
    KaIXN <- PeffIXN * area_si
    KbIXN <- PeffIXN * area_li
    Peff8PN <- (3600 / 10) * (10^(0.6836 * log_papp_8pn - 0.5579))
    Ka8PN <- Peff8PN * area_si
    Kb8PN <- Peff8PN * area_li

    # ---- scaled Vmax values (umol/h) ------------------------------------
    # Liver / SI S9: nmol/min/mg -> umol/h over the whole tissue S9 pool.
    VmaxLIXNGlucs <- vmax_lixngluc / 1000 * 60 * vls9 * L * bw
    VmaxGIXNGlucs <- vmax_gixngluc / 1000 * 60 * vgs9 * G * bw
    VmaxL8PNs <- vmax_l8pn / 1000 * 60 * vls9 * L * bw
    VmaxG8PNs <- vmax_g8pn / 1000 * 60 * vgs9 * G * bw
    # Hepatic CYP1A2: pmol/min/pmol CYP1A2 -> umol/h via ISEF and abundance.
    VmaxLiXN8PNs <- (vmax_lixn8pnc * ccyp1a2 * sfmprot * isef) / 1000000 * 60 * L * bw
    # Microbial: umol/h/g feces -> umol/h over total fecal mass.
    VmaxM8PNs <- vmax_m8pn * 1000 * fvol_gut_lumen * bw

    # =====================================================================
    # Concentrations (umol/L). C* = amount / volume; CV* = venous-equilibrium
    # concentration leaving a tissue (C / partition); blood CVB* = C * fu.
    # =====================================================================
    # ---- iXN ------------------------------------------------------------
    CSIIXN <- ASIIXN / v_small_intestine_lumen
    CLIIXN <- ALIIXN / v_large_intestine_lumen
    CGIXN <- AGIXN / VG
    CVGIXN <- CGIXN / pc_gut_ixn
    CLIXN <- ALIXN / VL
    CVLIXN <- CLIXN / pc_liver_ixn
    CPIXN <- APIXN / VP
    CVPIXN <- CPIXN / pc_portal_vein_perfused_ixn
    CBIXN <- ABIXN / VB
    CVBIXN <- CBIXN * fuixn
    CFIXN <- AFIXN / VF
    CVFIXN <- CFIXN / pc_fat_ixn
    CRIXN <- ARIXN / VR
    CVRIXN <- CRIXN / pc_rapidly_perfused_ixn
    CSIXN <- ASIXN / VS
    CVSIXN <- CSIXN / pc_slowly_perfused_ixn
    CKIXN <- AKIXN / VK
    CVKIXN <- CKIXN / pc_kidney_ixn
    CUIXN <- AUIXN / VU
    CVUIXN <- CUIXN / pc_uterus_ixn
    CBrIXN <- ABrIXN / VBr
    CVBrIXN <- CBrIXN / pc_breast_ixn
    # ---- iXN-glucuronide ------------------------------------------------
    CGIXNGluc <- AGIXNGluc / VG
    CVGIXNGluc <- CGIXNGluc / pc_gut_ixngluc
    CLIXNGluc <- ALIXNGluc / VL
    CVLIXNGluc <- CLIXNGluc / pc_liver_ixngluc
    CPIXNGluc <- APIXNGluc / VP
    CVPIXNGluc <- CPIXNGluc / pc_portal_vein_perfused_ixngluc
    CBIXNGluc <- ABIXNGluc / VB
    CVBIXNGluc <- CBIXNGluc * fuixngluc
    CFIXNGluc <- AFIXNGluc / VF
    CVFIXNGluc <- CFIXNGluc / pc_fat_ixngluc
    CRIXNGluc <- ARIXNGluc / VR
    CVRIXNGluc <- CRIXNGluc / pc_rapidly_perfused_ixngluc
    CSIXNGluc <- ASIXNGluc / VS
    CVSIXNGluc <- CSIXNGluc / pc_slowly_perfused_ixngluc
    CKIXNGluc <- AKIXNGluc / VK
    CVKIXNGluc <- CKIXNGluc / pc_kidney_ixngluc
    CUIXNGluc <- AUIXNGluc / VU
    CVUIXNGluc <- CUIXNGluc / pc_uterus_ixngluc
    CBrIXNGluc <- ABrIXNGluc / VBr
    CVBrIXNGluc <- CBrIXNGluc / pc_breast_ixngluc
    # ---- 8-PN -----------------------------------------------------------
    CL8PN <- AL8PN / VL
    CVL8PN <- CL8PN / pc_liver_8pn
    CG8PN <- AG8PN / VG
    CVG8PN <- CG8PN / pc_gut_8pn
    CB8PN <- AB8PN / VB
    CVB8PN <- CB8PN * fu8pn
    CP8PN <- AP8PN / VP
    CVP8PN <- CP8PN / pc_portal_vein_perfused_8pn
    CF8PN <- AF8PN / VF
    CVF8PN <- CF8PN / pc_fat_8pn
    CR8PN <- AR8PN / VR
    CVR8PN <- CR8PN / pc_rapidly_perfused_8pn
    CS8PN <- AS8PN / VS
    CVS8PN <- CS8PN / pc_slowly_perfused_8pn
    CK8PN <- AK8PN / VK
    CVK8PN <- CK8PN / pc_kidney_8pn
    CLI8PN <- ALI8PN / v_large_intestine_lumen
    CSI8PN <- ASI8PN / v_small_intestine_lumen
    CU8PN <- AU8PN / VU
    CVU8PN <- CU8PN / pc_uterus_8pn
    CBr8PN <- ABr8PN / VBr
    CVBr8PN <- CBr8PN / pc_breast_8pn
    # ---- 8-PN-glucuronide -----------------------------------------------
    CL8PNGluc <- AL8PNGluc / VL
    CVL8PNGluc <- CL8PNGluc / pc_liver_8pngluc
    CG8PNGluc <- AG8PNGluc / VG
    CVG8PNGluc <- CG8PNGluc / pc_gut_8pngluc
    CB8PNGluc <- AB8PNGluc / VB
    CVB8PNGluc <- CB8PNGluc * fu8pngluc
    CP8PNGluc <- AP8PNGluc / VP
    CVP8PNGluc <- CP8PNGluc / pc_portal_vein_perfused_8pngluc
    CF8PNGluc <- AF8PNGluc / VF
    CVF8PNGluc <- CF8PNGluc / pc_fat_8pngluc
    CR8PNGluc <- AR8PNGluc / VR
    CVR8PNGluc <- CR8PNGluc / pc_rapidly_perfused_8pngluc
    CS8PNGluc <- AS8PNGluc / VS
    CVS8PNGluc <- CS8PNGluc / pc_slowly_perfused_8pngluc
    CK8PNGluc <- AK8PNGluc / VK
    CVK8PNGluc <- CK8PNGluc / pc_kidney_8pngluc
    CU8PNGluc <- AU8PNGluc / VU
    CVU8PNGluc <- CU8PNGluc / pc_uterus_8pngluc
    CBr8PNGluc <- ABr8PNGluc / VBr
    CVBr8PNGluc <- CBr8PNGluc / pc_breast_8pngluc

    # =====================================================================
    # Capacity-limited (Michaelis-Menten) rates and renal filtration
    # (umol/h). SI2 'Flows'. GFR*60/1000 converts 125 mL/min to 7.5 L/h.
    # =====================================================================
    FLIXNGluc <- VmaxLIXNGlucs * CVLIXN / (kmlixngluc + CVLIXN)
    FGIXNGluc <- VmaxGIXNGlucs * CVGIXN / (kmgixngluc + CVGIXN)
    FLiXN8PNc <- VmaxLiXN8PNs * CVLIXN / (kmlixn8pn + CVLIXN)
    FL8PN <- VmaxL8PNs * CVL8PN / (kml8pn + CVL8PN)
    FG8PN <- VmaxG8PNs * CVG8PN / (kmg8pn + CVG8PN)
    FMSI8PN <- VmaxM8PNs * CSIIXN / (kmm8pn + CSIIXN)
    FMLI8PN <- VmaxM8PNs * CLIIXN / (kmm8pn + CLIIXN)
    urineiXN <- gfr * CVBIXN * 60 / 1000
    urineiXNGluc <- gfr * CVBIXNGluc * 60 / 1000
    urine8PN <- gfr * CVB8PN * 60 / 1000
    urine8PNGluc <- gfr * CVB8PNGluc * 60 / 1000

    # =====================================================================
    # iXN main-model ODEs (SI2 'Main model calculations/dynamics')
    # Peripheral tissues reduce to QX*(CBIXN - CVxIXN) (= artX - venX).
    # =====================================================================
    d/dt(ASIIXN) <- -ASIIXN * Ksi - KaIXN * CSIIXN - FMSI8PN
    d/dt(ALIIXN) <- ASIIXN * Ksi - KbIXN * CLIIXN - ALIIXN * Kli - FMLI8PN
    d/dt(AGIXN) <- QG * (CBIXN - CVGIXN) + KaIXN * CSIIXN - FGIXNGluc
    d/dt(ALIXN) <- KbIXN * CLIIXN + QP * CVPIXN + QG * CVGIXN + QLA * CBIXN -
      QL * CVLIXN - FLIXNGluc - FLiXN8PNc
    d/dt(APIXN) <- QP * (CBIXN - CVPIXN)
    d/dt(ABIXN) <- QL * CVLIXN + QF * CVFIXN + QR * CVRIXN + QS * CVSIXN +
      QK * CVKIXN + QU * CVUIXN + QBr * CVBrIXN -
      (QP + QG + QF + QR + QS + QK + QLA + QU + QBr) * CBIXN
    d/dt(AFIXN) <- QF * (CBIXN - CVFIXN)
    d/dt(ARIXN) <- QR * (CBIXN - CVRIXN)
    d/dt(ASIXN) <- QS * (CBIXN - CVSIXN)
    d/dt(AKIXN) <- QK * (CBIXN - CVKIXN) - urineiXN
    d/dt(IXNExUr) <- urineiXN
    d/dt(IXex) <- ALIIXN * Kli
    d/dt(AUIXN) <- QU * (CBIXN - CVUIXN)
    d/dt(ABrIXN) <- QBr * (CBIXN - CVBrIXN)

    # =====================================================================
    # iXN-glucuronide sub-model ODEs (SI2 'Sub-model: iXN glucuronide')
    # =====================================================================
    d/dt(ALIXNGluc) <- FLIXNGluc + QP * CVPIXNGluc + QG * CVGIXNGluc -
      QL * CVLIXNGluc + QLA * CBIXNGluc
    d/dt(AGIXNGluc) <- FGIXNGluc + QG * (CBIXNGluc - CVGIXNGluc)
    d/dt(APIXNGluc) <- QP * (CBIXNGluc - CVPIXNGluc)
    d/dt(ABIXNGluc) <- QF * CVFIXNGluc + QR * CVRIXNGluc + QS * CVSIXNGluc +
      QK * CVKIXNGluc + QL * CVLIXNGluc + QU * CVUIXNGluc + QBr * CVBrIXNGluc -
      (QP + QG + QF + QR + QS + QK + QLA + QU + QBr) * CBIXNGluc
    d/dt(AFIXNGluc) <- QF * (CBIXNGluc - CVFIXNGluc)
    d/dt(ARIXNGluc) <- QR * (CBIXNGluc - CVRIXNGluc)
    d/dt(ASIXNGluc) <- QS * (CBIXNGluc - CVSIXNGluc)
    d/dt(AKIXNGluc) <- QK * (CBIXNGluc - CVKIXNGluc) - urineiXNGluc
    d/dt(IXNGlucExUr) <- urineiXNGluc
    d/dt(AUIXNGluc) <- QU * (CBIXNGluc - CVUIXNGluc)
    d/dt(ABrIXNGluc) <- QBr * (CBIXNGluc - CVBrIXNGluc)

    # =====================================================================
    # 8-PN sub-model ODEs (SI2 'Sub-model: PN'). Sources of 8-PN: hepatic
    # CYP1A2 (FLiXN8PNc, into liver) and microbial formation in the SI lumen
    # (FMSI8PN) and LI lumen (FMLI8PN).
    # =====================================================================
    d/dt(AL8PN) <- FLiXN8PNc + QG * CVG8PN + QLA * CB8PN - QL * CVL8PN +
      QP * CVP8PN - FL8PN + Kb8PN * CLI8PN
    d/dt(AG8PN) <- QG * (CB8PN - CVG8PN) - FG8PN
    d/dt(AB8PN) <- QL * CVL8PN + QR * CVR8PN + QS * CVS8PN + QK * CVK8PN +
      QF * CVF8PN + QU * CVU8PN + QBr * CVBr8PN -
      (QLA + QG + QP + QR + QS + QK + QF + QU + QBr) * CB8PN
    d/dt(AP8PN) <- QP * (CB8PN - CVP8PN)
    d/dt(AR8PN) <- QR * (CB8PN - CVR8PN)
    d/dt(AS8PN) <- QS * (CB8PN - CVS8PN)
    d/dt(AK8PN) <- QK * (CB8PN - CVK8PN) - urine8PN
    d/dt(AF8PN) <- QF * (CB8PN - CVF8PN)
    d/dt(IXN8PNExUr) <- urine8PN
    d/dt(ALI8PN) <- -Kb8PN * CLI8PN + Ka8PN * CSI8PN + FMLI8PN
    d/dt(ASI8PN) <- -Ka8PN * CSI8PN + FMSI8PN
    d/dt(AU8PN) <- QU * (CB8PN - CVU8PN)
    d/dt(ABr8PN) <- QBr * (CB8PN - CVBr8PN)

    # =====================================================================
    # 8-PN-glucuronide sub-model ODEs (SI2 'Sub-model: PNGluc'). The liver
    # 8-PN-glucuronide state has no hepatic-artery inflow in the deposited
    # code (venous portal + gut inflow and FL8PN only).
    # =====================================================================
    d/dt(AP8PNGluc) <- QP * (CB8PNGluc - CVP8PNGluc)
    d/dt(AL8PNGluc) <- QP * CVP8PNGluc + QG * CVG8PNGluc - QL * CVL8PNGluc +
      FL8PN
    d/dt(AG8PNGluc) <- QG * (CB8PNGluc - CVG8PNGluc) + FG8PN
    d/dt(AF8PNGluc) <- QF * (CB8PNGluc - CVF8PNGluc)
    d/dt(AR8PNGluc) <- QR * (CB8PNGluc - CVR8PNGluc)
    d/dt(AU8PNGluc) <- QU * (CB8PNGluc - CVU8PNGluc)
    d/dt(AS8PNGluc) <- QS * (CB8PNGluc - CVS8PNGluc)
    d/dt(AK8PNGluc) <- QK * (CB8PNGluc - CVK8PNGluc) - urine8PNGluc
    d/dt(AB8PNGluc) <- QL * CVL8PNGluc + QF * CVF8PNGluc + QR * CVR8PNGluc +
      QS * CVS8PNGluc + QU * CVU8PNGluc + QK * CVK8PNGluc + QBr * CVBr8PNGluc -
      (QP + QG + QF + QR + QS + QU + QK + QBr) * CB8PNGluc
    d/dt(PNGlucEx) <- urine8PNGluc
    d/dt(ABr8PNGluc) <- QBr * (CB8PNGluc - CVBr8PNGluc)

    # =====================================================================
    # Observations (umol/L = uM). Blood is the central observation; uterine
    # concentrations are the toxicologically relevant xenoestrogen readouts.
    # No residual error or IIV: the publication is a deterministic in
    # vitro-in silico PBK model and reports neither.
    # =====================================================================
    Cc <- CBIXN
    Cc_8pn <- CB8PN
    Cuterus_ixn <- CUIXN
    Cuterus_8pn <- CU8PN
  })
}
