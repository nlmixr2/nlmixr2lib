Cheng_2021_paclitaxel_nanoMSC_tgi_mouse <- function() {
  description <- "Preclinical (mouse, SCID beige with orthotopic A549 lung tumors). Cheng 2021 mechanism-based PK-PD (tumor growth inhibition) model of paclitaxel (PTX) given as solution, as PTX-PLGA nanoparticles (NPs) or as nano-engineered mesenchymal stem cells (nano-MSCs). The full three-layer PK model (MSC-carried, NP-encapsulated and free PTX, each in central, peripheral and tumor-bearing-lung compartments, Krogh-cylinder vascular plus tumor surface exchange) is fixed at the PK estimates, with tumor volume and radius now driven by the predicted tumor bioluminescence. Tumor bioluminescence grows exponentially and is killed by free PTX (Emax), NP-encapsulated PTX (Emax) and MSC-carried PTX (linear), each driven by its tumor concentration. Growth rate, baseline and proportional residual error are arm-specific; IIV on baseline only."
  reference <- "Cheng S, Nethi SK, Al-Kofahi M, Prabha S. Pharmacokinetic-Pharmacodynamic Modeling of Tumor Targeted Drug Delivery Using Nano-Engineered Mesenchymal Stem Cells. Pharmaceutics. 2021;13(1):92. doi:10.3390/pharmaceutics13010092. Equations 10-23 and Tables 1-2; as-run structure and constants from the supplement control stream 'PK-PD Model NONMEM code'."
  vignette <- "Cheng_2021_paclitaxel_nanoMSC"
  units <- list(time = "h", dosing = "ng", concentration = "ng/mL", tumor = "10^6 photon/s")
  dosing <- c("central", "central_np", "central_msc")

  covariateData <- list(
    FORM_PACLITAXEL_SOLUTION = list(
      description = "Animal is in the PTX-solution treatment arm",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (another arm; all three FORM_PACLITAXEL_* = 0 is the no-treatment control arm)",
      notes = "Selects the arm-specific tumor growth rate, baseline and residual error (NONMEM TYPE = 2). Doses for this arm go to `central`.",
      source_name = "TYPE == 2"
    ),
    FORM_PACLITAXEL_NANOPARTICLE = list(
      description = "Animal is in the PTX-PLGA nanoparticle treatment arm",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (another arm; all three FORM_PACLITAXEL_* = 0 is the no-treatment control arm)",
      notes = "Selects the arm-specific tumor growth rate, baseline and residual error (NONMEM TYPE = 3). Doses for this arm go to `central_np`.",
      source_name = "TYPE == 3"
    ),
    FORM_PACLITAXEL_MESENCHYMAL_STEM_CELL = list(
      description = "Animal is in the nano-engineered mesenchymal stem cell (nano-MSC) treatment arm",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (another arm; all three FORM_PACLITAXEL_* = 0 is the no-treatment control arm)",
      notes = "Selects the arm-specific tumor growth rate, baseline and residual error (NONMEM TYPE = 4). Doses for this arm go to `central_msc`.",
      source_name = "TYPE == 4"
    )
  )

  # The MSC-carried layer, the drug amounts in the tumor-bearing lung and
  # the tumor bioluminescence state have no canonical compartments.
  paper_specific_compartments <- c(
    "central_msc",
    "tumor_ptx_msc",
    "peripheral1_msc",
    "tumor_ptx_np",
    "tumor_ptx"
  )
  paper_specific_parameters <- c(
    "lvt_coef",
    "vt_exp",
    "lkexocytosis_msc",
    "lperm_np",
    "ldif_np",
    "lpermeability_ptx",
    "ldiffusivity_ptx"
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
    peripheral1 = list(analyte = "paclitaxel (free drug)", units = "ng", specimen = "tissue", verified = TRUE),
    tumor = list(
      analyte = "tumor bioluminescence",
      units = "10^6 photon/s",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female Fox Chase SCID beige, orthotopic A549-luc lung tumor)",
    n_subjects = 38,
    n_studies = 1,
    age_range = "6-8 weeks at purchase",
    weight_range = "about 20 g (25 ug PTX stated as 1.25 mg/kg)",
    sex_female_pct = 100,
    disease_state = "Orthotopic human A549 lung carcinoma (tail-vein A549-luc inoculation); treatment started at 10^5-10^6 photon/s",
    dose_range = "PTX solution or PTX-PLGA NPs 40 mg/kg IV on days 0, 4 and 8; nano-MSCs 1e6 cells (25 ug PTX) on day 0 then 0.5e6 cells every 14 days",
    notes = "Arms (Supplementary Figure S1): no treatment n = 18 (saline, untreated MSCs and MSCs with blank NPs pooled), PTX solution n = 6, PTX-PLGA NPs n = 7, nano-MSCs n = 7. Tumor burden followed by in vivo bioluminescence (IVIS Spectrum)."
  )

  ini({
    # Tumor growth, arm-specific (Table 2; NONMEM THETA 4-7)
    lkge_ctrl <- log(0.00339); label("Exponential tumor growth rate, no-treatment arm Kg0CTR (1/h)") # Table 2: 0.00339 (6%)
    lkge_solution <- log(0.00372); label("Exponential tumor growth rate, PTX-solution arm Kg0PTX (1/h)") # Table 2: 0.00372 (9%)
    lkge_np <- log(0.00417); label("Exponential tumor growth rate, PTX-PLGA NP arm Kg0PTXNP (1/h)") # Table 2: 0.00417 (5%)
    lkge_msc <- log(0.00588); label("Exponential tumor growth rate, nano-MSC arm Kg0MSC (1/h)") # Table 2: 0.00588 (11%)

    # Baseline tumor bioluminescence, arm-specific (Table 2; NONMEM THETA 8-11)
    lrbase_ctrl <- log(0.360); label("Baseline tumor bioluminescence, no-treatment arm TVBLCTR (10^6 photon/s)") # Table 2: 0.360 (16%)
    lrbase_solution <- log(0.376); label("Baseline tumor bioluminescence, PTX-solution arm TVBLPTX (10^6 photon/s)") # Table 2: 0.376 (43%)
    lrbase_np <- log(0.539); label("Baseline tumor bioluminescence, PTX-PLGA NP arm TVBLPTXNP (10^6 photon/s)") # Table 2: 0.539 (18%)
    lrbase_msc <- log(0.227); label("Baseline tumor bioluminescence, nano-MSC arm TVBLMSC (10^6 photon/s)") # Table 2: 0.227 (14%)

    # Tumor kill (Table 2; NONMEM THETA 1-3 and fixed IC50s)
    lkkill <- log(0.00343); label("Maximal kill rate by free PTX KmaxPTX (1/h)") # Table 2: 0.00343 (26%)
    lkkill_np <- log(0.000427); label("Maximal kill rate by NP-encapsulated PTX KmaxNP (1/h)") # Table 2: 0.000427 (372%)
    lkkill_msc <- log(4.35e-6); label("Linear kill rate constant of MSC-carried PTX KMSC (1/h/(ng/mL))") # Table 2: 4.35e-6 (30%)
    lic50 <- fixed(log(1.5)); label("Free PTX tumor concentration for half-maximal kill IC50PTX (ng/mL)") # Table 2: 1.5, literature [16]
    lic50_np <- fixed(log(5.7)); label("NP-encapsulated PTX tumor concentration for half-maximal kill IC50NP (ng/mL)") # Table 2: 5.7, literature [16]

    # Tumor volume from bioluminescence, VT = a * TV^b (Eq 23; Figure 4C; control stream $DES)
    lvt_coef <- fixed(log(0.2749)); label("Coefficient a of VT = a * TV^b; mL per (10^6 photon/s)^b (not stated)") # control stream: VT = 0.2749 * (TV ** 0.2722)
    vt_exp <- fixed(0.2722); label("Exponent b of VT = a * TV^b (unitless)") # control stream: VT = 0.2749 * (TV ** 0.2722)

    # MSC-carried PTX, fixed at the nano-MSC PK estimates (control stream $PK)
    lk_central_tumor_msc <- fixed(log(1.45)); label("Central-to-tumor transfer rate of MSC-carried PTX Kct (1/h)") # Table 1: 1.45
    lk12 <- fixed(log(10.2)); label("Central-to-peripheral transfer rate of MSC-carried PTX Kcp (1/h)") # Table 1: 10.2
    lkexocytosis_msc <- fixed(log(0.081)); label("First-order exocytosis rate of PTX-PLGA NPs from MSCs Kexo (1/h)") # Table 1: 0.081
    lvc_msc <- fixed(log(7.1e-8)); label("Central volume of MSC-carried PTX VMSCcentral (mL)") # control stream VPLMSC = 0.000000071 (Table 1 prints 7.15e-8)

    # NP-encapsulated PTX, fixed at the PTX-PLGA NP PK estimates (control stream $PK)
    lcl_np <- fixed(log(0.241)); label("Clearance of NP-encapsulated PTX CLNP (mL/h)") # Table 1: 0.241
    lq_nanoparticle <- fixed(log(0.0627)); label("Distribution clearance of NP-encapsulated PTX CLDNP (mL/h)") # Table 1: 0.0627
    lvc_np <- fixed(log(1.32)); label("Central volume of NP-encapsulated PTX VNPcentral (mL)") # Table 1: 1.32
    lvp_np <- fixed(log(43.2)); label("Peripheral volume of NP-encapsulated PTX VNPperipheral (mL)") # Table 1: 43.2
    lfu_np <- fixed(log(0.003)); label("Plasma-to-blood scaling factor of NP-encapsulated PTX fuNP (unitless)") # control stream FUPLNP = 0.003 (Table 1 prints 0.00302)
    lperm_np <- fixed(log(0.00035)); label("Permeability of PTX-PLGA NPs PNP (cm/h)") # Table 1: 0.00035, literature [43]
    ldif_np <- fixed(log(3.6e-6)); label("Diffusion coefficient of PTX-PLGA NPs DNP (cm^2/h)") # Table 1: 3.6e-6, literature [44]
    lvoid_frac_np <- fixed(log(0.055)); label("Tumor fraction accessible by PTX-PLGA NPs ENP (unitless)") # Table 1: 0.055, literature [33]
    lkrel <- fixed(log(0.0085)); label("First-order free-PTX release rate from NPs and MSCs Krel (1/h)") # Table 1: 0.0085

    # Free PTX, fixed at the PTX-solution PK estimates (control stream $PK)
    lcl <- fixed(log(0.909)); label("Clearance of free PTX CLPTX (mL/h)") # Table 1: 0.909
    lq <- fixed(log(0.336)); label("Distribution clearance of free PTX CLDPTX (mL/h)") # Table 1: 0.336
    lvc <- fixed(log(6.64)); label("Central volume of free PTX VPTXcentral (mL)") # Table 1: 6.64
    lvp <- fixed(log(18.5)); label("Peripheral volume of free PTX VPTXperipheral (mL)") # Table 1: 18.5
    lfu <- fixed(log(0.0237)); label("Plasma-to-blood scaling factor of free PTX fuPTX (unitless)") # Table 1: 0.0237
    lpermeability_ptx <- fixed(log(0.0875)); label("Permeability of free PTX PPTX (cm/h)") # Table 1: 0.0875, literature [31,33]
    ldiffusivity_ptx <- fixed(log(0.01)); label("Diffusion coefficient of free PTX DPTX (cm^2/h)") # Table 1: 0.01, literature [31,33]
    lvoid_frac <- fixed(log(0.44)); label("Tumor fraction accessible by free PTX EPTX (unitless)") # Table 1: 0.44, literature [31,33]

    # Krogh-cylinder geometry, fixed (Table 1; control stream $PK)
    lr_krogh <- fixed(log(0.0008)); label("Inter-capillary (Krogh) distance Rkrogh, as coded (cm)") # Table 1: 0.0008; control stream RKROGH = 0.0008
    lr_capillary <- fixed(log(0.0075)); label("Tumor capillary radius Rcap, as coded (cm)") # Table 1: 0.0075; control stream RCAP = 0.0075

    # IIV on baseline (Table 2 BSV CV% read as 100 * omega, the convention of Table 1)
    etalrbase ~ 0.929 # Table 2: 'etaTVBL' 96.4% (9%) -> 0.964^2

    # Proportional residual error, arm-specific (Table 2; NONMEM THETA 12-15 with SIGMA 1 FIX)
    propSd_ctrl <- 0.493; label("Proportional residual SD, no-treatment arm (fraction)") # Table 2 RUV row 1: 49.3% (5%)
    propSd_solution <- 0.668; label("Proportional residual SD, PTX-solution arm (fraction)") # Table 2 RUV row 2: 66.8% (7%)
    propSd_np <- 0.624; label("Proportional residual SD, PTX-PLGA NP arm (fraction)") # Table 2 RUV row 3: 62.4% (8%)
    propSd_msc <- 0.622; label("Proportional residual SD, nano-MSC arm (fraction)") # Table 2 RUV row 4: 62.2% (10%)
  })

  model({
    # Arm indicators (all zero = no-treatment control arm)
    arm_ctrl <- 1 - FORM_PACLITAXEL_SOLUTION - FORM_PACLITAXEL_NANOPARTICLE - FORM_PACLITAXEL_MESENCHYMAL_STEM_CELL

    lkge_arm <- lkge_ctrl * arm_ctrl + lkge_solution * FORM_PACLITAXEL_SOLUTION +
      lkge_np * FORM_PACLITAXEL_NANOPARTICLE + lkge_msc * FORM_PACLITAXEL_MESENCHYMAL_STEM_CELL
    lrbase_arm <- lrbase_ctrl * arm_ctrl + lrbase_solution * FORM_PACLITAXEL_SOLUTION +
      lrbase_np * FORM_PACLITAXEL_NANOPARTICLE + lrbase_msc * FORM_PACLITAXEL_MESENCHYMAL_STEM_CELL

    kge <- exp(lkge_arm)
    rbase <- exp(lrbase_arm + etalrbase)
    kmax <- exp(lkkill)
    kkill_np <- exp(lkkill_np)
    kkill_msc <- exp(lkkill_msc)
    ic50 <- exp(lic50)
    ic50_np <- exp(lic50_np)
    vt_coef <- exp(lvt_coef)

    k_central_tumor_msc <- exp(lk_central_tumor_msc)
    k12 <- exp(lk12)
    kexocytosis_msc <- exp(lkexocytosis_msc)
    vc_msc <- exp(lvc_msc)
    fu_np <- exp(lfu_np)
    fu <- exp(lfu)
    cl_np <- exp(lcl_np)
    q_nanoparticle <- exp(lq_nanoparticle)
    vc_np <- exp(lvc_np)
    vp_np <- exp(lvp_np)
    perm_np <- exp(lperm_np)
    dif_np <- exp(ldif_np)
    void_frac_np <- exp(lvoid_frac_np)
    krel <- exp(lkrel)
    cl <- exp(lcl)
    q <- exp(lq)
    vc <- exp(lvc)
    vp <- exp(lvp)
    permeability_ptx <- exp(lpermeability_ptx)
    diffusivity_ptx <- exp(ldiffusivity_ptx)
    void_frac <- exp(lvoid_frac)
    r_krogh <- exp(lr_krogh)
    r_capillary <- exp(lr_capillary)

    # Tumor volume (mL) and radius (cm) follow the predicted bioluminescence.
    # The control stream floors a non-positive TV at 0.001, so VT jumps from
    # near 0 to 0.04 mL when TV crosses 0 and the integrator stops there. A
    # continuous floor at 1e-12 keeps VT positive and changes no TV above it.
    tv <- max(tumor, 1e-12)
    vtumor <- vt_coef * tv^vt_exp
    rtumor <- vtumor^(1 / 3) / 1.6

    # Vascular (2 P Rcap / Rkrogh^2) plus surface (6 D / Rtumor^2) exchange, 1/h
    kx_np <- 2 * perm_np * r_capillary / (r_krogh * r_krogh) + 6 * dif_np / (rtumor * rtumor)
    kx <- 2 * permeability_ptx * r_capillary / (r_krogh * r_krogh) + 6 * diffusivity_ptx / (rtumor * rtumor)

    cc_np <- central_np / vc_np
    ct_np <- tumor_ptx_np / vtumor
    cp_np <- peripheral1_np / vp_np
    cc_blood <- central / vc
    ct <- tumor_ptx / vtumor
    cp <- peripheral1 / vp
    ct_msc <- tumor_ptx_msc / vtumor

    flux_tumor_np <- kx_np * vtumor * (cc_np * void_frac_np - ct_np)
    flux_tumor <- kx * vtumor * (cc_blood * void_frac - ct)

    # MSC-carried PTX (Eqs 10-12)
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

    # Tumor growth and kill (Eqs 19-22)
    kill_unencapsulated <- kmax * ct / (ic50 + ct)
    kill_np <- kkill_np * ct_np / (ic50_np + ct_np)
    kill_msc <- kkill_msc * ct_msc
    d/dt(tumor) <- kge * tumor - (kill_unencapsulated + kill_np + kill_msc) * tumor
    tumor(0) <- rbase

    # Plasma and tumor-bearing-lung PTX as observed in the PK models (the
    # PK-PD fit carries no PK observations; for simulation only)
    Cc_msc <- central_msc / vc_msc
    Cc_np <- cc_np * fu_np
    Cc_unencapsulated <- cc_blood * fu
    Cc <- Cc_msc + Cc_np + Cc_unencapsulated
    Clung <- ct + ct_np + ct_msc

    sd_tumor <- propSd_ctrl * arm_ctrl + propSd_solution * FORM_PACLITAXEL_SOLUTION +
      propSd_np * FORM_PACLITAXEL_NANOPARTICLE + propSd_msc * FORM_PACLITAXEL_MESENCHYMAL_STEM_CELL
    tumor ~ prop(sd_tumor)
  })
}
