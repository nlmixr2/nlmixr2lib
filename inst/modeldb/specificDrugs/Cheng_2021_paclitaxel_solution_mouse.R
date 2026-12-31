Cheng_2021_paclitaxel_solution_mouse <- function() {
  description <- "Preclinical (mouse, SCID beige with orthotopic A549 lung tumors). Bottom layer of the Cheng 2021 layer-by-layer PK model: paclitaxel (PTX) given as an IV solution. Three compartments (central, peripheral, tumor-bearing lung) with linear elimination from central and central-to-tumor exchange by Krogh-cylinder vascular exchange plus tumor surface exchange (Shah et al.). Naive-pooled fit (destructive sampling): no IIV; proportional residual error per matrix (plasma, lung)."
  reference <- "Cheng S, Nethi SK, Al-Kofahi M, Prabha S. Pharmacokinetic-Pharmacodynamic Modeling of Tumor Targeted Drug Delivery Using Nano-Engineered Mesenchymal Stem Cells. Pharmaceutics. 2021;13(1):92. doi:10.3390/pharmaceutics13010092. Equations 1-3 and Table 1; as-run structure and constants from the supplement control stream 'PTX Solution PK Model NONMEM code'."
  vignette <- "Cheng_2021_paclitaxel_nanoMSC"
  units <- list(time = "h", dosing = "ng", concentration = "ng/mL")
  dosing <- "central"

  # The drug amount in the tumor-bearing lung (Eq 2, PTXtumor) has no
  # canonical compartment; `tumor` is reserved for tumor size.
  paper_specific_compartments <- "tumor_ptx"

  compartmentData <- list(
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
    dose_range = "Single 5 ug (0.25 mg/kg) IV bolus of PTX solution",
    notes = "Destructive sampling, n = 3 mice per time point at 2 h and 1, 2, 5 and 12 days (Methods 2.1.1); PTX measured by LC/MS/MS in blood/plasma and lung (tumor-bearing site); tissue ng/g converted to ng/mL assuming 1 g/mL. Concentrations recorded as 0 were excluded."
  )

  paper_specific_parameters <- c("lpermeability_ptx", "ldiffusivity_ptx", "lrtumor")

  ini({
    # Estimated, Table 1 (PTX solution data)
    lcl <- log(0.909); label("Clearance of free PTX CLPTX (mL/h)") # Table 1: 0.909 (23%)
    lq <- log(0.336); label("Distribution clearance of free PTX CLDPTX (mL/h)") # Table 1: 0.336 (68%)
    lvc <- log(6.64); label("Central volume of free PTX VPTXcentral (mL)") # Table 1: 6.64 (30%)
    lvp <- log(18.5); label("Peripheral volume of free PTX VPTXperipheral (mL)") # Table 1: 18.5 (53%)
    lfu <- log(0.0237); label("Plasma-to-blood scaling factor of free PTX fuPTX (unitless)") # Table 1: 0.0237 (46%)

    # Literature / assumed, fixed (Table 1; control stream $THETA FIX and $PK constants)
    lpermeability_ptx <- fixed(log(0.0875)); label("Permeability of free PTX PPTX (cm/h)") # Table 1: 0.0875, literature [31,33]
    ldiffusivity_ptx <- fixed(log(0.01)); label("Diffusion coefficient of free PTX DPTX (cm^2/h)") # Table 1: 0.01, literature [31,33]
    lvoid_frac <- fixed(log(0.44)); label("Tumor fraction accessible by free PTX EPTX (unitless)") # Table 1: 0.44, literature [31,33]
    lr_krogh <- fixed(log(0.0008)); label("Inter-capillary (Krogh) distance Rkrogh, as coded (cm)") # Table 1: 0.0008; control stream RKROGH = 0.0008
    lr_capillary <- fixed(log(0.0075)); label("Tumor capillary radius Rcap, as coded (cm)") # Table 1: 0.0075; control stream RCAP = 0.0075
    lv_tumor <- fixed(log(0.3)); label("Tumor volume VT (mL)") # Table 1: 0.3 (PK), assumed
    lrtumor <- fixed(log(0.42)); label("Tumor radius Rtumor (cm)") # Table 1: 0.42 (PK), calculated from VT

    # Residual error (naive pooled; Table 1 RUV CV% = 100 * SD, see vignette)
    propSd <- 1.16; label("Proportional residual SD, plasma (fraction)") # Table 1: 'epsPTX_plasma' 116% (20%)
    propSd_Clung <- 0.649; label("Proportional residual SD, tumor-bearing lung (fraction)") # Table 1: 'epsPTX_tumor' 64.9% (25%)
  })

  model({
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
    kx <- 2 * permeability_ptx * r_capillary / (r_krogh * r_krogh) + 6 * diffusivity_ptx / (rtumor * rtumor)

    cc_blood <- central / vc
    ct <- tumor_ptx / v_tumor
    cp <- peripheral1 / vp
    flux_tumor <- kx * v_tumor * (cc_blood * void_frac - ct)

    d/dt(central) <- q * (cp - cc_blood) - cl * cc_blood - flux_tumor
    d/dt(tumor_ptx) <- flux_tumor
    d/dt(peripheral1) <- q * (cc_blood - cp)

    # Plasma PTX = central amount / ((1 / FUPL) * VPL) (control stream S1)
    Cc <- cc_blood * fu
    # Lung (tumor-bearing site) PTX = tumor amount / VT (control stream S2)
    Clung <- ct

    Cc ~ prop(propSd)
    Clung ~ prop(propSd_Clung)
  })
}
