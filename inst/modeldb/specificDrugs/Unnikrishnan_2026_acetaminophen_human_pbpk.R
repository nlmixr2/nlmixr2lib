Unnikrishnan_2026_acetaminophen_human_pbpk <- function() {
  description <- paste(
    "PBTK (whole-body, httk extension). Human. The U.S. EPA httk 'pbtk'",
    "physiologically based toxicokinetic model (Pearce 2017) extended by",
    "Unnikrishnan et al. (2026) with an explicit adipose compartment and a",
    "diffusion-limited brain compartment carrying a blood-brain barrier, so",
    "that bioaccumulation of lipophilic chemicals and central-nervous-system",
    "exposure can be predicted. Thirteen states: an oral gut-lumen depot, gut,",
    "liver (hepatic metabolism), venous and arterial blood, lung, kidney (with",
    "glomerular filtration), a perfusion-limited adipose and lumped",
    "rest-of-body, the two coupled brain states (brain_vascular capillary blood",
    "and brain_extravascular tissue) exchanging across the BBB at a fraction",
    "kpbbb of brain blood flow, and two sink accumulators (a_urine, a_metabolized).",
    "Parameterised here for acetaminophen (paracetamol) in a 70 kg human; the",
    "tissue-to-plasma partition coefficients, blood flows, tissue volumes,",
    "clearance and unbound fraction are the httk-resolved values tabulated in",
    "the paper's supplement. Deterministic typical-value model: the source",
    "reports no between-subject variability and no residual-error model.",
    sep = " "
  )
  reference <- paste(
    "Unnikrishnan A, et al. Extending the high-throughput toxicokinetics R",
    "package to include brain and adipose compartments. Front Pharmacol.",
    "2026;17:1895108. doi:10.3389/fphar.2026.1895108. PMID 43016822.",
    "PMCID PMC13752131. The brain/adipose ODE forms are the paper's Equations",
    "1-4; the full compartment mass balance is the authors' deposited model",
    "code modelpbtk_adipose_complexbrain.c (Zenodo doi:10.5281/zenodo.22149600),",
    "which was followed for the gut/liver/kidney/lung/rest structure the main",
    "text does not print. Chemical- and species-specific parameters are the",
    "acetaminophen (human) rows of Supplementary Data Tables S1 (adipose) and",
    "S2 (brain), which are identical. Base model: Pearce RG, et al. J Stat",
    "Softw. 2017;79(4):1. doi:10.18637/jss.v079.i04.",
    sep = " "
  )
  vignette <- "Unnikrishnan_2026_httk_brain_adipose"
  units <- list(time = "day", dosing = "umol", concentration = "uM")

  # No covariates: a single 70 kg reference human carrying acetaminophen's
  # httk-resolved physicochemical parameters. Body weight is the fixed system
  # constant `bw`; standard allometric scaling (BW^0.75 for flows/clearance,
  # BW for volumes) is written into model().
  covariateData <- list()

  paper_specific_parameters <- c(
    "kpbbb",
    "lkgutabs",
    "qcardiacc",
    "qgfrc"
  )

  compartmentData <- list(
    depot = list(analyte = "acetaminophen", units = "umol", specimen = "administration site", verified = TRUE),
    gut = list(analyte = "acetaminophen", units = "umol", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "acetaminophen", units = "umol", specimen = "tissue", verified = TRUE),
    venous = list(analyte = "acetaminophen", units = "umol", specimen = "whole blood", verified = TRUE),
    lung = list(analyte = "acetaminophen", units = "umol", specimen = "tissue", verified = TRUE),
    arterial = list(analyte = "acetaminophen", units = "umol", specimen = "whole blood", verified = TRUE),
    brain_vascular = list(analyte = "acetaminophen", units = "umol", specimen = "whole blood", verified = TRUE),
    brain_extravascular = list(analyte = "acetaminophen", units = "umol", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "acetaminophen", units = "umol", specimen = "tissue", verified = TRUE),
    other = list(analyte = "acetaminophen", units = "umol", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "acetaminophen", units = "umol", specimen = "tissue", verified = TRUE),
    a_urine = list(analyte = "acetaminophen", units = "umol", specimen = "not applicable", verified = TRUE),
    a_metabolized = list(analyte = "acetaminophen", units = "umol", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "N/A (deterministic forward-simulation PBTK template; not a fit of individual data).",
    dose_range = paste(
      "Demonstration dosing from the paper: single oral 14.2857 mg/kg (1000 mg",
      "in the 70 kg reference adult; acetaminophen MW 151.2 g/mol gives 6613.8",
      "umol into the depot), Figure 3A adipose profile (Muller 1995 data)."
    ),
    regions = "N/A",
    notes = paste(
      "Default httk human physiology (70 kg). Chemical parameters are the",
      "acetaminophen httk-resolved values from Supplementary Data Tables S1/S2.",
      "Acetaminophen is not a BBB active-transporter substrate, so it is inside",
      "the model's passive-permeability applicability domain. To dose in mg/kg,",
      "convert to umol with amount_umol = dose_mgkg * 70 / 151.2 * 1000."
    )
  )

  ini({
    # ================= System physiology (human, httk defaults) =================
    # Body weight and the two allometric rate coefficients (per kg BW^0.75,
    # httk units are 1/h and L/h/kg^0.75; the 24x conversion to days is applied
    # in model()).
    bw <- fixed(70) # httk human default body weight (kg)
    label("Body weight (kg)")
    qcardiacc <- fixed(13.88) # Suppl. Table S1/S2 (acetaminophen, human) Qcardiacc
    label("Cardiac output coefficient (L/h/kg^0.75)")
    qgfrc <- fixed(0.3099) # Suppl. Table S1/S2 (acetaminophen, human) Qgfrc
    label("Glomerular filtration coefficient (L/h/kg^0.75)")

    # Fractions of cardiac output to each perfused tissue (rest-of-body flow is
    # the remainder, matching the deposited code's Qrest = Qcardiac - sum).
    fq_gut <- fixed(0.2054) # Suppl. Table S1/S2 (acetaminophen, human) Qgutf
    label("Fractional blood flow, gut (fraction)")
    fq_kidney <- fixed(0.2214) # Suppl. Table S1/S2 (acetaminophen, human) Qkidneyf
    label("Fractional blood flow, kidney (fraction)")
    fq_liver <- fixed(0.0535) # Suppl. Table S1/S2 (acetaminophen, human) Qliverf (hepatic artery)
    label("Fractional blood flow, hepatic artery (fraction)")
    fq_adipose <- fixed(0.04641) # Suppl. Table S1/S2 (acetaminophen, human) Qadiposef
    label("Fractional blood flow, adipose (fraction)")
    fq_brain <- fixed(0.125) # Suppl. Table S1/S2 (acetaminophen, human) Qbrainf
    label("Fractional blood flow, brain (fraction)")

    # Fractional tissue volumes (L per kg body weight).
    fvol_arterial <- fixed(0.03827) # Suppl. Table S1/S2 (acetaminophen, human) Vartc
    label("Fractional volume, arterial blood (L/kg)")
    fvol_venous <- fixed(0.03827) # Suppl. Table S1/S2 (acetaminophen, human) Vvenc
    label("Fractional volume, venous blood (L/kg)")
    fvol_gut <- fixed(0.0158) # Suppl. Table S1/S2 (acetaminophen, human) Vgutc
    label("Fractional volume, gut (L/kg)")
    fvol_kidney <- fixed(0.00419) # Suppl. Table S1/S2 (acetaminophen, human) Vkidneyc
    label("Fractional volume, kidney (L/kg)")
    fvol_liver <- fixed(0.02448) # Suppl. Table S1/S2 (acetaminophen, human) Vliverc
    label("Fractional volume, liver (L/kg)")
    fvol_lung <- fixed(0.007235) # Suppl. Table S1/S2 (acetaminophen, human) Vlungc
    label("Fractional volume, lung (L/kg)")
    fvol_adipose <- fixed(0.2086) # Suppl. Table S1/S2 (acetaminophen, human) Vadiposec
    label("Fractional volume, adipose (L/kg)")
    fvol_brain_extravascular <- fixed(0.01931) # Suppl. Table S1/S2 (acetaminophen, human) Vbrainc
    label("Fractional volume, brain tissue (L/kg)")
    fvol_brain_vascular <- fixed(0.01931) # Suppl. Table S1/S2 (acetaminophen, human) Vbrain_bc
    label("Fractional volume, brain capillary blood (L/kg)")
    fvol_other <- fixed(0.5486) # Suppl. Table S1/S2 (acetaminophen, human) Vrestc
    label("Fractional volume, rest of body (L/kg)")

    # ================= Chemical-specific (acetaminophen, human) =================
    fup <- fixed(0.9218) # Suppl. Table S1/S2 (acetaminophen, human) Funbound.plasma
    label("Fraction unbound in plasma (fraction)")
    bpr <- fixed(1) # Suppl. Table S1/S2 (acetaminophen, human) Rblood2plasma
    label("Blood-to-plasma concentration ratio (unitless)")
    lkgutabs <- fixed(log(2.18)) # Suppl. Table S1/S2 (acetaminophen, human) kgutabs = 2.18 /h
    label("Oral absorption rate constant (1/h)")
    lcl_hepatic <- fixed(log(0.06421)) # Suppl. Table S1/S2 (acetaminophen, human) Clmetabolismc = 0.06421 L/h/kg
    label("Hepatic metabolic clearance coefficient (L/h/kg)")
    kpbbb <- fixed(0.1491) # Suppl. Table S1/S2 (acetaminophen, human) kpbbb (Eq. 4; Figure 3A rounds to 0.14)
    label("BBB flow-limiting fraction (unitless)")

    # Tissue:plasma partition coefficients = httk Ktissue2pu x Funbound.plasma
    # (the tabulated K are tissue:unbound-plasma; the register kp_<tissue> is
    # tissue:plasma, so each is multiplied by fup = 0.9218).
    lkp_gut <- fixed(log(1.983 * 0.9218)) # Suppl. Table S1/S2 Kgut2pu=1.983 x fup
    label("Tissue-to-plasma partition coefficient, gut (unitless)")
    lkp_liver <- fixed(log(4.07 * 0.9218)) # Suppl. Table S1/S2 Kliver2pu=4.07 x fup
    label("Tissue-to-plasma partition coefficient, liver (unitless)")
    lkp_kidney <- fixed(log(3.871 * 0.9218)) # Suppl. Table S1/S2 Kkidney2pu=3.871 x fup
    label("Tissue-to-plasma partition coefficient, kidney (unitless)")
    lkp_lung <- fixed(log(1.398 * 0.9218)) # Suppl. Table S1/S2 Klung2pu=1.398 x fup
    label("Tissue-to-plasma partition coefficient, lung (unitless)")
    lkp_adipose <- fixed(log(1.041 * 0.9218)) # Suppl. Table S1/S2 Kadipose2pu=1.041 x fup
    label("Tissue-to-plasma partition coefficient, adipose (unitless)")
    lkp_brain <- fixed(log(1.253 * 0.9218)) # Suppl. Table S1/S2 Kbrain2pu=1.253 x fup
    label("Tissue-to-plasma partition coefficient, brain tissue (unitless)")
    lkp_other <- fixed(log(1.195 * 0.9218)) # Suppl. Table S1/S2 Krest2pu=1.195 x fup
    label("Tissue-to-plasma partition coefficient, rest of body (unitless)")
  })

  model({
    # ================= Scaling to day^-1 (httk runs in days) =================
    # The tabulated rate coefficients are hourly; the deposited code multiplies
    # each by 24 and scales to the individual's body weight.
    qc <- qcardiacc * 24 * bw^0.75 # cardiac output (L/day)
    qgf <- qgfrc * 24 * bw^0.75 # glomerular filtration (L/day)
    cl_hep <- exp(lcl_hepatic) * 24 * bw # hepatic metabolic clearance (L/day)
    kga <- exp(lkgutabs) * 24 # oral absorption rate (1/day)

    kp_gut <- exp(lkp_gut)
    kp_liver <- exp(lkp_liver)
    kp_kidney <- exp(lkp_kidney)
    kp_lung <- exp(lkp_lung)
    kp_adipose <- exp(lkp_adipose)
    kp_brain <- exp(lkp_brain)
    kp_other <- exp(lkp_other)

    # Blood flows (L/day); rest-of-body is the remainder of cardiac output.
    q_gut <- qc * fq_gut
    q_kidney <- qc * fq_kidney
    q_liver <- qc * fq_liver
    q_adipose <- qc * fq_adipose
    q_brain <- qc * fq_brain
    q_other <- qc - (q_gut + q_kidney + q_liver + q_brain + q_adipose)

    # Tissue volumes (L).
    v_arterial <- bw * fvol_arterial
    v_venous <- bw * fvol_venous
    v_gut <- bw * fvol_gut
    v_kidney <- bw * fvol_kidney
    v_liver <- bw * fvol_liver
    v_lung <- bw * fvol_lung
    v_adipose <- bw * fvol_adipose
    v_brain_ev <- bw * fvol_brain_extravascular
    v_brain_vas <- bw * fvol_brain_vascular
    v_other <- bw * fvol_other

    # Concentrations (uM).
    c_gut <- gut / v_gut
    c_liver <- liver / v_liver
    c_art <- arterial / v_arterial
    c_lung <- lung / v_lung
    c_kidney <- kidney / v_kidney
    c_adipose <- adipose / v_adipose
    c_other <- other / v_other
    c_brain_vas <- brain_vascular / v_brain_vas
    c_brain_ev <- brain_extravascular / v_brain_ev
    c_venous <- venous / v_venous

    # ================= Mass balance (umol/day) =================
    # Perfusion-limited tissues follow Eq. 1; the diffusion-limited brain is
    # Eqs. 2-3; the venous-return, liver, lung and kidney balances follow the
    # deposited modelpbtk_adipose_complexbrain.c. The blood concentration
    # leaving a perfused tissue is c_tissue * bpr / kp_tissue.
    d / dt(depot) <- -kga * depot
    d / dt(gut) <- kga * depot + q_gut * (c_art - c_gut * bpr / kp_gut)
    d / dt(liver) <- q_liver * c_art + q_gut * c_gut * bpr / kp_gut -
      (q_liver + q_gut) * c_liver * bpr / kp_liver -
      cl_hep * c_liver * fup / kp_liver
    d / dt(venous) <- q_brain * c_brain_vas +
      (q_liver + q_gut) * c_liver * bpr / kp_liver +
      q_kidney * c_kidney * bpr / kp_kidney +
      q_adipose * c_adipose * bpr / kp_adipose +
      q_other * c_other * bpr / kp_other -
      qc * c_venous
    d / dt(lung) <- qc * (c_venous - c_lung * bpr / kp_lung)
    d / dt(arterial) <- qc * (c_lung * bpr / kp_lung - c_art)
    d / dt(brain_vascular) <- q_brain * (c_art - c_brain_vas) -
      kpbbb * q_brain * (c_brain_vas - c_brain_ev * bpr / kp_brain)
    d / dt(brain_extravascular) <-
      kpbbb * q_brain * (c_brain_vas - c_brain_ev * bpr / kp_brain)
    d / dt(adipose) <- q_adipose * (c_art - c_adipose * bpr / kp_adipose)
    d / dt(other) <- q_other * (c_art - c_other * bpr / kp_other)
    d / dt(kidney) <- q_kidney * c_art -
      q_kidney * c_kidney * bpr / kp_kidney -
      qgf * c_kidney * fup / kp_kidney
    d / dt(a_urine) <- qgf * c_kidney * fup / kp_kidney
    d / dt(a_metabolized) <- cl_hep * c_liver * fup / kp_liver

    # ================= Observations =================
    # Venous plasma concentration and the two added-compartment outputs. The
    # source reports no residual-error model: a deterministic PBTK template.
    Cc <- c_venous / bpr
    Cadipose <- c_adipose
    Cbrain <- c_brain_ev
  })
}
