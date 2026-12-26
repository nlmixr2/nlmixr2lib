Unnikrishnan_2026_acetaminophen_rat_pbpk <- function() {
  description <- paste(
    "PBTK (whole-body, httk extension). Preclinical (rat). The U.S. EPA httk",
    "'pbtk' physiologically based toxicokinetic model (Pearce 2017) extended by",
    "Unnikrishnan et al. (2026) with an explicit adipose compartment and a",
    "diffusion-limited brain compartment carrying a blood-brain barrier, so",
    "that bioaccumulation of lipophilic chemicals and central-nervous-system",
    "exposure can be predicted. Thirteen states: an oral gut-lumen depot, gut,",
    "liver (hepatic metabolism), venous and arterial blood, lung, kidney (with",
    "glomerular filtration), a perfusion-limited adipose and lumped",
    "rest-of-body, the two coupled brain states (brain_vascular capillary blood",
    "and brain_extravascular tissue) exchanging across the BBB at a fraction",
    "kpbbb of brain blood flow, and two sink accumulators (a_urine, a_metabolized).",
    "Parameterised here for acetaminophen (paracetamol) in a 0.25 kg rat; the",
    "tissue-to-plasma partition coefficients, blood flows, tissue volumes,",
    "clearance and unbound fraction are the httk-resolved values tabulated in",
    "the paper's supplement. This is the parameterisation behind the paper's",
    "rat brain demonstration (Figure 3C). Deterministic typical-value model:",
    "the source reports no between-subject variability and no residual-error model.",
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
    "acetaminophen (rat) row of Supplementary Data Table S2 (brain). Base",
    "model: Pearce RG, et al. J Stat Softw. 2017;79(4):1.",
    "doi:10.18637/jss.v079.i04.",
    sep = " "
  )
  vignette <- "Unnikrishnan_2026_httk_brain_adipose"
  units <- list(time = "day", dosing = "umol", concentration = "uM")
  dosing <- "venous"

  # No covariates: a single 0.25 kg reference rat carrying acetaminophen's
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
    species = "rat",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "N/A (deterministic forward-simulation PBTK template; not a fit of individual data).",
    dose_range = paste(
      "Demonstration dosing from the paper: single intravenous 16 mg/kg (in the",
      "0.25 kg rat; acetaminophen MW 151.2 g/mol gives 26.46 umol into venous",
      "blood), Figure 3C diffusion-limited brain profile."
    ),
    regions = "N/A",
    notes = paste(
      "Default httk rat physiology (0.25 kg). Chemical parameters are the",
      "acetaminophen httk-resolved values from Supplementary Data Table S2",
      "(brain, rat row). Acetaminophen is not a BBB active-transporter",
      "substrate, so it is inside the model's passive-permeability",
      "applicability domain. To dose in mg/kg, convert to umol with",
      "amount_umol = dose_mgkg * 0.25 / 151.2 * 1000."
    )
  )

  ini({
    # ================= System physiology (rat, httk defaults) =================
    bw <- fixed(0.25) # httk rat default body weight (kg)
    label("Body weight (kg)")
    qcardiacc <- fixed(12.56) # Suppl. Table S2 (acetaminophen, rat) Qcardiacc
    label("Cardiac output coefficient (L/h/kg^0.75)")
    qgfrc <- fixed(0.2223) # Suppl. Table S2 (acetaminophen, rat) Qgfrc
    label("Glomerular filtration coefficient (L/h/kg^0.75)")

    # Fractions of cardiac output (rest-of-body flow is the remainder).
    fq_gut <- fixed(0.1324) # Suppl. Table S2 (acetaminophen, rat) Qgutf
    label("Fractional blood flow, gut (fraction)")
    fq_kidney <- fixed(0.1243) # Suppl. Table S2 (acetaminophen, rat) Qkidneyf
    label("Fractional blood flow, kidney (fraction)")
    fq_liver <- fixed(0.0271) # Suppl. Table S2 (acetaminophen, rat) Qliverf (hepatic artery)
    label("Fractional blood flow, hepatic artery (fraction)")
    fq_adipose <- fixed(0.005404) # Suppl. Table S2 (acetaminophen, rat) Qadiposef
    label("Fractional blood flow, adipose (fraction)")
    fq_brain <- fixed(0.01757) # Suppl. Table S2 (acetaminophen, rat) Qbrainf
    label("Fractional blood flow, brain (fraction)")

    # Fractional tissue volumes (L per kg body weight).
    fvol_arterial <- fixed(0.02889) # Suppl. Table S2 (acetaminophen, rat) Vartc
    label("Fractional volume, arterial blood (L/kg)")
    fvol_venous <- fixed(0.02889) # Suppl. Table S2 (acetaminophen, rat) Vvenc
    label("Fractional volume, venous blood (L/kg)")
    fvol_gut <- fixed(0.02585) # Suppl. Table S2 (acetaminophen, rat) Vgutc
    label("Fractional volume, gut (L/kg)")
    fvol_kidney <- fixed(0.006952) # Suppl. Table S2 (acetaminophen, rat) Vkidneyc
    label("Fractional volume, kidney (L/kg)")
    fvol_liver <- fixed(0.03486) # Suppl. Table S2 (acetaminophen, rat) Vliverc
    label("Fractional volume, liver (L/kg)")
    fvol_lung <- fixed(0.00476) # Suppl. Table S2 (acetaminophen, rat) Vlungc
    label("Fractional volume, lung (L/kg)")
    fvol_adipose <- fixed(0.0726) # Suppl. Table S2 (acetaminophen, rat) Vadiposec
    label("Fractional volume, adipose (L/kg)")
    fvol_brain_extravascular <- fixed(0.005505) # Suppl. Table S2 (acetaminophen, rat) Vbrainc
    label("Fractional volume, brain tissue (L/kg)")
    fvol_brain_vascular <- fixed(0.005505) # Suppl. Table S2 (acetaminophen, rat) Vbrain_bc
    label("Fractional volume, brain capillary blood (L/kg)")
    fvol_other <- fixed(0.6531) # Suppl. Table S2 (acetaminophen, rat) Vrestc
    label("Fractional volume, rest of body (L/kg)")

    # ================= Chemical-specific (acetaminophen, rat) =================
    fu <- fixed(0.8062) # Suppl. Table S2 (acetaminophen, rat) Funbound.plasma
    label("Fraction unbound in plasma (fraction)")
    bpr <- fixed(1) # Suppl. Table S2 (acetaminophen, rat) Rblood2plasma
    label("Blood-to-plasma concentration ratio (unitless)")
    lkgutabs <- fixed(log(2.18)) # Suppl. Table S2 (acetaminophen, rat) kgutabs = 2.18 /h
    label("Oral absorption rate constant (1/h)")
    lcl_hepatic <- fixed(log(4.022)) # Suppl. Table S2 (acetaminophen, rat) Clmetabolismc = 4.022 L/h/kg
    label("Hepatic metabolic clearance coefficient (L/h/kg)")
    kpbbb <- fixed(0.1239) # Suppl. Table S2 (acetaminophen, rat) kpbbb (Eq. 4; Figure 3C rounds to 0.12)
    label("BBB flow-limiting fraction (unitless)")

    # Tissue:plasma partition coefficients = httk Ktissue2pu x Funbound.plasma
    # (tabulated K are tissue:unbound-plasma; the register kp_<tissue> is
    # tissue:plasma, so each is multiplied by fup = 0.8062).
    lkp_gut <- fixed(log(2.053 * 0.8062)) # Suppl. Table S2 Kgut2pu=2.053 x fup
    label("Tissue-to-plasma partition coefficient, gut (unitless)")
    lkp_liver <- fixed(log(4.874 * 0.8062)) # Suppl. Table S2 Kliver2pu=4.874 x fup
    label("Tissue-to-plasma partition coefficient, liver (unitless)")
    lkp_kidney <- fixed(log(4.543 * 0.8062)) # Suppl. Table S2 Kkidney2pu=4.543 x fup
    label("Tissue-to-plasma partition coefficient, kidney (unitless)")
    lkp_lung <- fixed(log(1.955 * 0.8062)) # Suppl. Table S2 Klung2pu=1.955 x fup
    label("Tissue-to-plasma partition coefficient, lung (unitless)")
    lkp_adipose <- fixed(log(0.8792 * 0.8062)) # Suppl. Table S2 Kadipose2pu=0.8792 x fup
    label("Tissue-to-plasma partition coefficient, adipose (unitless)")
    lkp_brain <- fixed(log(0.8577 * 0.8062)) # Suppl. Table S2 Kbrain2pu=0.8577 x fup
    label("Tissue-to-plasma partition coefficient, brain tissue (unitless)")
    lkp_other <- fixed(log(1.177 * 0.8062)) # Suppl. Table S2 Krest2pu=1.177 x fup
    label("Tissue-to-plasma partition coefficient, rest of body (unitless)")
  })

  model({
    # ================= Scaling to day^-1 (httk runs in days) =================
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
    d / dt(depot) <- -kga * depot
    d / dt(gut) <- kga * depot + q_gut * (c_art - c_gut * bpr / kp_gut)
    d / dt(liver) <- q_liver * c_art + q_gut * c_gut * bpr / kp_gut -
      (q_liver + q_gut) * c_liver * bpr / kp_liver -
      cl_hep * c_liver * fu / kp_liver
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
      qgf * c_kidney * fu / kp_kidney
    d / dt(a_urine) <- qgf * c_kidney * fu / kp_kidney
    d / dt(a_metabolized) <- cl_hep * c_liver * fu / kp_liver

    # ================= Observations =================
    Cc <- c_venous / bpr
    Cadipose <- c_adipose
    Cbrain <- c_brain_ev
  })
}
