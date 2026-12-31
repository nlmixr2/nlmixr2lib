Cheng_2021_paclitaxel_nanoMSC_mouse <- function() {
  description <- "Preclinical (mouse, SCID beige with orthotopic A549 lung tumors). Top layer of the Cheng 2021 layer-by-layer PK model: paclitaxel (PTX) given as nano-engineered mesenchymal stem cells (nano-MSCs) loaded with PTX-PLGA nanoparticles. Three parallel three-compartment layers (central, peripheral, tumor-bearing lung): MSC-carried PTX with unidirectional first-order extravasation from central to tumor (Kct) and to peripheral (Kcp); NP-encapsulated PTX and free PTX with linear elimination and Krogh-cylinder vascular plus tumor surface exchange (Shah et al.). MSCs exocytose NPs (Kexo) and release free PTX (Krel) in every compartment; NPs release free PTX (Krel). NP and free-PTX layers fixed from the earlier fits. Naive-pooled fit: no IIV; proportional residual error per matrix (plasma, lung) on total PTX."
  reference <- "Cheng S, Nethi SK, Al-Kofahi M, Prabha S. Pharmacokinetic-Pharmacodynamic Modeling of Tumor Targeted Drug Delivery Using Nano-Engineered Mesenchymal Stem Cells. Pharmaceutics. 2021;13(1):92. doi:10.3390/pharmaceutics13010092. Equations 10-18 and Table 1; as-run structure and constants from the supplement control stream 'nano-MSCs PK Model NONMEM code'."
  vignette <- "Cheng_2021_paclitaxel_nanoMSC"
  units <- list(time = "h", dosing = "ng", concentration = "ng/mL")
  dosing <- "central_msc"

  # The MSC-carried layer and the drug amounts in the tumor-bearing lung
  # (Eqs 10-18) have no canonical compartments; `tumor` is reserved for
  # tumor size.
  paper_specific_compartments <- c(
    "central_msc",
    "tumor_ptx_msc",
    "peripheral1_msc",
    "tumor_ptx_np",
    "tumor_ptx"
  )
  paper_specific_parameters <- c(
    "lkexocytosis_msc",
    "lperm_np",
    "ldif_np",
    "lpermeability_ptx",
    "ldiffusivity_ptx",
    "lrtumor"
  )

  compartmentData <- list(
    central_msc = list(
      analyte = "paclitaxel (carried by nano-MSCs)",
      units = "ng",
      specimen = "plasma",
      verified = TRUE
    ),
    tumor_ptx_msc = list(
      analyte = "paclitaxel (carried by nano-MSCs)",
      units = "ng",
      specimen = "tumor",
      verified = TRUE
    ),
    peripheral1_msc = list(
      analyte = "paclitaxel (carried by nano-MSCs)",
      units = "ng",
      specimen = "tissue",
      verified = TRUE
    ),
    central_np = list(
      analyte = "paclitaxel (PLGA-NP encapsulated)",
      units = "ng",
      specimen = "plasma",
      verified = TRUE
    ),
    tumor_ptx_np = list(
      analyte = "paclitaxel (PLGA-NP encapsulated)",
      units = "ng",
      specimen = "tumor",
      verified = TRUE
    ),
    peripheral1_np = list(
      analyte = "paclitaxel (PLGA-NP encapsulated)",
      units = "ng",
      specimen = "tissue",
      verified = TRUE
    ),
    central = list(analyte = "paclitaxel (free drug)", units = "ng", specimen = "plasma", verified = TRUE),
    tumor_ptx = list(analyte = "paclitaxel (free drug)", units = "ng", specimen = "tumor", verified = TRUE),
    peripheral1 = list(analyte = "paclitaxel (free drug)", units = "ng", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "mouse (female Fox Chase SCID beige, orthotopic A549-luc lung tumor)",
    n_subjects = 15,
    n_studies = 1,
    age_range = "6-8 weeks at purchase",
    weight_range = "about 20 g (5 ug PTX stated as 0.25 mg/kg)",
    sex_female_pct = 100,
    disease_state = "Orthotopic human A549 lung carcinoma (tail-vein A549-luc inoculation)",
    dose_range = "Single 5 ug (0.25 mg/kg) PTX-equivalent IV bolus of nano-MSCs",
    notes = "Destructive sampling, n = 3 mice per time point at 2 h and 1, 2, 5 and 12 days (Methods 2.1.1); total PTX measured by LC/MS/MS in blood/plasma and lung (tumor-bearing site); tissue ng/g converted to ng/mL assuming 1 g/mL. Concentrations recorded as 0 were excluded."
  )

  ini({
    # MSC-carried PTX layer, estimated (Table 1, nano-MSC data)
    lk_central_tumor_msc <- log(1.45); label("Central-to-tumor transfer rate of MSC-carried PTX Kct (1/h)") # Table 1: 1.45 (22%)
    lk12 <- log(10.2); label("Central-to-peripheral transfer rate of MSC-carried PTX Kcp (1/h)") # Table 1: 10.2 (2%)
    lvc_msc <- log(7.15e-8); label("Central volume of MSC-carried PTX VMSCcentral (mL)") # Table 1: 7.15e-8 (30%)
    lvp_msc <- log(15021); label("Peripheral volume of MSC-carried PTX VMSCperipheral (mL)") # Table 1: 15021 (55%)
    lkexocytosis_msc <- fixed(log(0.081)); label("First-order exocytosis rate of PTX-PLGA NPs from MSCs Kexo (1/h)") # Table 1: 0.081; Results 3.2

    # NP-encapsulated PTX layer, fixed at the PTX-PLGA NP estimates (control stream $PK constants)
    lcl_np <- fixed(log(0.241)); label("Clearance of NP-encapsulated PTX CLNP (mL/h)") # Table 1: 0.241
    lq_nanoparticle <- fixed(log(0.0627)); label("Distribution clearance of NP-encapsulated PTX CLDNP (mL/h)") # Table 1: 0.0627
    lvc_np <- fixed(log(1.32)); label("Central volume of NP-encapsulated PTX VNPcentral (mL)") # Table 1: 1.32
    lvp_np <- fixed(log(43.2)); label("Peripheral volume of NP-encapsulated PTX VNPperipheral (mL)") # Table 1: 43.2
    lfu_np <- fixed(log(0.003)); label("Plasma-to-blood scaling factor of NP-encapsulated PTX fuNP (unitless)") # control stream FUPLNP = 0.003 (Table 1 prints 0.00302)
    lperm_np <- fixed(log(0.00035)); label("Permeability of PTX-PLGA NPs PNP (cm/h)") # Table 1: 0.00035, literature [43]
    ldif_np <- fixed(log(3.6e-6)); label("Diffusion coefficient of PTX-PLGA NPs DNP (cm^2/h)") # Table 1: 3.6e-6, literature [44]
    lvoid_frac_np <- fixed(log(0.055)); label("Tumor fraction accessible by PTX-PLGA NPs ENP (unitless)") # Table 1: 0.055, literature [33]
    lkrel <- fixed(log(0.0085)); label("First-order free-PTX release rate from NPs and MSCs Krel (1/h)") # Table 1: 0.0085; Results 3.2

    # Free-PTX layer, fixed at the PTX-solution estimates (control stream $PK constants)
    lcl <- fixed(log(0.909)); label("Clearance of free PTX CLPTX (mL/h)") # Table 1: 0.909
    lq <- fixed(log(0.336)); label("Distribution clearance of free PTX CLDPTX (mL/h)") # Table 1: 0.336
    lvc <- fixed(log(6.64)); label("Central volume of free PTX VPTXcentral (mL)") # Table 1: 6.64
    lvp <- fixed(log(18.5)); label("Peripheral volume of free PTX VPTXperipheral (mL)") # Table 1: 18.5
    lfu <- fixed(log(0.0237)); label("Plasma-to-blood scaling factor of free PTX fuPTX (unitless)") # Table 1: 0.0237
    lpermeability_ptx <- fixed(log(0.0875)); label("Permeability of free PTX PPTX (cm/h)") # Table 1: 0.0875, literature [31,33]
    ldiffusivity_ptx <- fixed(log(0.01)); label("Diffusion coefficient of free PTX DPTX (cm^2/h)") # Table 1: 0.01, literature [31,33]
    lvoid_frac <- fixed(log(0.44)); label("Tumor fraction accessible by free PTX EPTX (unitless)") # Table 1: 0.44, literature [31,33]

    # Tumor geometry, fixed (Table 1; control stream $PK constants)
    lr_krogh <- fixed(log(0.0008)); label("Inter-capillary (Krogh) distance Rkrogh, as coded (cm)") # Table 1: 0.0008; control stream RKROGH = 0.0008
    lr_capillary <- fixed(log(0.0075)); label("Tumor capillary radius Rcap, as coded (cm)") # Table 1: 0.0075; control stream RCAP = 0.0075
    lv_tumor <- fixed(log(0.3)); label("Tumor volume VT (mL)") # Table 1: 0.3 (PK), assumed
    lrtumor <- fixed(log(0.42)); label("Tumor radius Rtumor (cm)") # Table 1: 0.42 (PK), calculated from VT

    # Residual error on total PTX (naive pooled; Table 1 RUV CV% = 100 * SD)
    propSd <- 0.873; label("Proportional residual SD, plasma total PTX (fraction)") # Table 1: 'epsMSC_plasma' 87.3% (26%)
    propSd_Clung <- 0.581; label("Proportional residual SD, tumor-bearing lung total PTX (fraction)") # Table 1: 'epsMSC_tumor' 58.1% (22%)
  })

  model({
    k_central_tumor_msc <- exp(lk_central_tumor_msc)
    k12 <- exp(lk12)
    vc_msc <- exp(lvc_msc)
    vp_msc <- exp(lvp_msc)
    kexocytosis_msc <- exp(lkexocytosis_msc)

    cl_np <- exp(lcl_np)
    q_nanoparticle <- exp(lq_nanoparticle)
    vc_np <- exp(lvc_np)
    vp_np <- exp(lvp_np)
    fu_np <- exp(lfu_np)
    perm_np <- exp(lperm_np)
    dif_np <- exp(ldif_np)
    void_frac_np <- exp(lvoid_frac_np)
    krel <- exp(lkrel)

    cl <- exp(lcl)
    q <- exp(lq)
    vc <- exp(lvc)
    vp <- exp(lvp)
    fu <- exp(lfu)
    permeability_ptx <- exp(lpermeability_ptx)
    diffusivity_ptx <- exp(ldiffusivity_ptx)
    void_frac <- exp(lvoid_frac)

    r_krogh <- exp(lr_krogh)
    r_capillary <- exp(lr_capillary)
    v_tumor <- exp(lv_tumor)
    rtumor <- exp(lrtumor)

    # Vascular (2 P Rcap / Rkrogh^2) plus surface (6 D / Rtumor^2) exchange, 1/h
    kx_np <- 2 * perm_np * r_capillary / (r_krogh * r_krogh) + 6 * dif_np / (rtumor * rtumor)
    kx <- 2 * permeability_ptx * r_capillary / (r_krogh * r_krogh) + 6 * diffusivity_ptx / (rtumor * rtumor)

    cc_np <- central_np / vc_np
    ct_np <- tumor_ptx_np / v_tumor
    cp_np <- peripheral1_np / vp_np
    cc_blood <- central / vc
    ct <- tumor_ptx / v_tumor
    cp <- peripheral1 / vp

    flux_tumor_np <- kx_np * v_tumor * (cc_np * void_frac_np - ct_np)
    flux_tumor <- kx * v_tumor * (cc_blood * void_frac - ct)

    # MSC-carried PTX (Eqs 10-12). The control stream writes each loss as
    # rate * concentration * volume, which reduces to rate * amount, so the
    # MSC volumes do not enter the dynamics.
    d/dt(central_msc) <- -(k_central_tumor_msc + k12 + kexocytosis_msc + krel) * central_msc
    d/dt(tumor_ptx_msc) <- k_central_tumor_msc * central_msc - (kexocytosis_msc + krel) * tumor_ptx_msc
    d/dt(peripheral1_msc) <- k12 * central_msc - (kexocytosis_msc + krel) * peripheral1_msc
    # NP-encapsulated PTX (Eqs 13-15)
    d/dt(central_np) <- q_nanoparticle * (cp_np - cc_np) - cl_np * cc_np - flux_tumor_np - krel * central_np +
      kexocytosis_msc * central_msc
    d/dt(tumor_ptx_np) <- flux_tumor_np - krel * tumor_ptx_np + kexocytosis_msc * tumor_ptx_msc
    d/dt(peripheral1_np) <- q_nanoparticle * (cc_np - cp_np) - krel * peripheral1_np + kexocytosis_msc * peripheral1_msc
    # Free PTX (Eqs 16-18)
    d/dt(central) <- q * (cp - cc_blood) - cl * cc_blood - flux_tumor + krel * central_np +
      krel * central_msc
    d/dt(tumor_ptx) <- flux_tumor + krel * tumor_ptx_np + krel * tumor_ptx_msc
    d/dt(peripheral1) <- q * (cc_blood - cp) + krel * peripheral1_np + krel * peripheral1_msc

    # Per-form concentrations (control stream S1 = VPLMSC, S4 = VPLNP / FUPLNP,
    # S7 = VPL / FUPL; the MSC-carried form has no plasma-to-blood factor)
    Cc_msc <- central_msc / vc_msc
    Cc_np <- cc_np * fu_np
    Cc_unencapsulated <- cc_blood * fu
    Clung_msc <- tumor_ptx_msc / v_tumor
    Clung_np <- ct_np
    Clung_unencapsulated <- ct
    # MSC-carried PTX concentration in the peripheral compartment (not observed)
    Cperipheral_msc <- peripheral1_msc / vp_msc

    # Observed total PTX (control stream $ERROR, CMT 10 and 11)
    Cc <- Cc_msc + Cc_np + Cc_unencapsulated
    Clung <- Clung_msc + Clung_np + Clung_unencapsulated

    Cc ~ prop(propSd)
    Clung ~ prop(propSd_Clung)
  })
}
