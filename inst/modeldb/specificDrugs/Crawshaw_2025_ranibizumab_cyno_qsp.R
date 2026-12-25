Crawshaw_2025_ranibizumab_cyno_qsp <- function() {
  description <- "Preclinical (cynomolgus macaque). QSP. Two-compartment (vitreous, aqueous) ocular PK/PD model of intravitreal ranibizumab and free VEGF suppression with bivalent VEGF-ranibizumab binding (V, R, VR, RVR species per compartment; 8 ODEs), estimated via Bayesian DEMCMC on pooled aqueous humor ranibizumab and VEGF profiles from 3 healthy cynomolgus macaques (Niwa 2015)."
  reference <- "Crawshaw JR, Gaffney EA, Gertz M, Maini PK, Caruso A. Modeling the Ocular Pharmacokinetics and Pharmacodynamics of Ranibizumab for Improved Understanding and Data Collection Strategies in Ocular Diseases. Invest Ophthalmol Vis Sci. 2025;66(6):20. doi:10.1167/iovs.66.6.20. PMID: 40478563. PMCID: PMC12155695."
  vignette <- "Crawshaw_2025_ranibizumab_cyno_qsp"

  paper_specific_compartments <- c(
    "vegf_vit",
    "ranib_vit",
    "vr_vit",
    "rvr_vit",
    "vegf_aq",
    "ranib_aq",
    "vr_aq",
    "rvr_aq"
  )
  paper_specific_parameters <- c(
    "lv_aqueous_humor",
    "lv_vitreous_humor"
  )

  units <- list(time = "day", dosing = "mg", concentration = "pM")
  dosing <- "ranib_vit"

  # Verified against Crawshaw 2025 Figure 1 and Supplementary Table S1.1
  # (two-compartment ocular model: vitreous chamber and aqueous humor chamber,
  # each carrying V, R, VR, and RVR; state units in fmol so 1 fmol / 1 mL = 1 pM).
  compartmentData <- list(
    vegf_vit = list(analyte = "VEGF (free)", units = "fmol", specimen = "vitreous", verified = TRUE),
    ranib_vit = list(analyte = "ranibizumab (free)", units = "fmol", specimen = "vitreous", verified = TRUE),
    vr_vit = list(analyte = "VEGF-ranibizumab complex", units = "fmol", specimen = "vitreous", verified = TRUE),
    rvr_vit = list(
      analyte = "ranibizumab-VEGF-ranibizumab complex",
      units = "fmol",
      specimen = "vitreous",
      verified = TRUE
    ),
    vegf_aq = list(analyte = "VEGF (free)", units = "fmol", specimen = "aqueous humour", verified = TRUE),
    ranib_aq = list(analyte = "ranibizumab (free)", units = "fmol", specimen = "aqueous humour", verified = TRUE),
    vr_aq = list(analyte = "VEGF-ranibizumab complex", units = "fmol", specimen = "aqueous humour", verified = TRUE),
    rvr_aq = list(
      analyte = "ranibizumab-VEGF-ranibizumab complex",
      units = "fmol",
      specimen = "aqueous humour",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cynomolgus macaque (Macaca fascicularis)",
    n_subjects = 3L,
    n_studies = 1L,
    age_range = NULL,
    weight_range = NULL,
    sex_female_pct = NA_real_,
    disease_state = "Healthy (intact, nonvitrectomized eyes)",
    dose_range = "Single intravitreal bolus injection of 0.5 mg (in 50 uL) ranibizumab into the right eye",
    regions = NULL,
    notes = "Averaged aqueous humor free VEGF and ranibizumab time-series data from 3 healthy cynomolgus macaques (Niwa et al. 2015, Invest Ophthalmol Vis Sci 56(11):6501-6505, Figures 1 and 3; digitized via WebPlotDigitizer in Supplementary Table S5.1). Sampled at days 0, 1, 3, 7, 14, 21, 28, 35, 42, 49, and 56 by ELISA (LLQ 9.0 pg/mL for VEGF and 0.156 ng/mL for ranibizumab; BLQ values set to 0 via M7). Parameter estimates are marginal posterior means from Bayesian DEMCMC inference (Table 2); posterior SDs reflect parameter uncertainty on the pooled profile, not inter-individual variability."
  )

  ini({
    # ------------------------------------------------------------------------
    # Structural PK/PD parameters: marginal posterior means from Bayesian
    # DEMCMC inference on the M7-preprocessed Niwa et al. 2015 cynomolgus
    # macaque aqueous humor dataset (Crawshaw 2025 Table 2). Because the data
    # are a single averaged profile across 3 macaques, no inter-individual
    # variability (eta) terms were estimated.
    # ------------------------------------------------------------------------
    lkel_r <- log(0.293); label("Vitreous-to-aqueous elimination rate constant of ranibizumab (1/day)") # Table 2: kelr = 0.293 +/- 0.007 day^-1 (IQR [0.288, 0.293, 0.297])
    lkel_v <- log(0.575); label("Vitreous-to-aqueous elimination rate constant of free VEGF (1/day)")   # Table 2: kelv = 0.575 +/- 0.188 day^-1 (IQR [0.413, 0.548, 0.717])
    lkel_c <- log(0.259); label("Vitreous-to-aqueous elimination rate constant of VR complex (1/day)")  # Table 2: kelc = 0.259 +/- 0.030 day^-1 (IQR [0.244, 0.266, 0.281])
    lkel_h <- log(0.176); label("Vitreous-to-aqueous elimination rate constant of RVR complex (1/day)") # Table 2: kelh = 0.176 +/- 0.055 day^-1 (IQR [0.136, 0.179, 0.219])
    lkoff  <- log(1.669); label("Single-site VEGF-ranibizumab dissociation rate constant (1/day)")      # Table 2: koff = 1.669 +/- 1.174 day^-1 (IQR [0.716, 1.448, 2.392])
    lkd    <- log(1459);  label("VEGF-ranibizumab equilibrium dissociation constant (pM)")              # Table 2: KD = 1459 +/- 98 pM (IQR [1393, 1459, 1525])
    lcl    <- log(2.505); label("Aqueous humor outflow clearance (mL/day)")                             # Table 2: CL = 2.505 +/- 0.382 mL/day (IQR [2.474, 2.731, 3.351])
    lvin   <- log(5.408); label("Retinal VEGF zero-order production rate (fmol/day)")                   # Table 2: Vin = 5.408 +/- 0.856 pM*mL/day (1 pM*mL = 1 fmol; IQR [4.825, 5.332, 5.921])

    # ------------------------------------------------------------------------
    # Anatomic ocular volumes excluded from Bayesian inference (Methods:
    # 'Ocular volumes have been excluded from the inference due to the
    # consistent literature values for these parameters and the low model
    # sensitivity to these parameters'). Table 1 tabulates literature ranges
    # only (Vvit = 1.8-2.3 mL; Vaq = 0.101-0.109 mL) and the cited GitHub
    # repository was unavailable. Vvit = 1.8 mL is digitized from Figure 5A-D
    # (within Table 1 range); Vaq = 0.105 mL is the midpoint of Table 1 range
    # (<0.1% sensitivity on all outputs across 0.101-0.109 mL).
    # ------------------------------------------------------------------------
    lv_vitreous_humor <- fixed(log(1.8));   label("Vitreous humor volume; figure-derived within Table 1 range 1.8-2.3 mL (mL)") # Digitized from Figure 5A-D (reproduces vvit* = 5.24 pM, VR peak = 6.22 pM, RVR peak = 16.78 pM) within Table 1 range 1.8-2.3 mL
    lv_aqueous_humor  <- fixed(log(0.105)); label("Aqueous humor volume; midpoint of Table 1 range 0.101-0.109 mL (mL)")        # Midpoint of Table 1 range 0.101-0.109 mL

    # ------------------------------------------------------------------------
    # Residual error parameters on the two fitted aqueous humor endpoints
    # (Crawshaw 2025 Table 2). Aqueous free VEGF was fit on the linear pM
    # scale (M7 replaces BLQ with 0). Aqueous free ranibizumab was fit on the
    # log10(pM) scale (sigma_2 = 0.143 log10 units, confirmed by residual SD
    # 0.141 and Figure 7B profile log-likelihood ~9.5 at gamma = 0); converted
    # to natural-log SD for nlmixr2 lnorm() via 0.143 * log(10) = 0.3293.
    # ------------------------------------------------------------------------
    addSd_Cc_vegf_aq  <- 0.198;  label("Additive residual SD on aqueous humor free VEGF (pM)") # Table 2: sigma_1 = 0.198 +/- 0.059 pM (IQR [0.187, 0.225, 0.344])
    expSd_Cc_ranib_aq <- 0.3293; label("Log-normal residual SD on aqueous humor free ranibizumab; converted from 0.143 log10 units (unitless)") # Table 2: sigma_2 = 0.143 +/- 0.040 on log10(pM) scale; 0.143 * ln(10) = 0.3293
  })

  model({
    # ------------------------------------------------------------------------
    # Molecular weight of ranibizumab (Supplementary Table S1.1: 48.35 kDa).
    # Used to convert intravitreal dose (mg) to state amount (fmol).
    # ------------------------------------------------------------------------
    mw_ranib <- 48350  # g/mol  # Supplementary Table S1.1: 48.35 kDa

    # ------------------------------------------------------------------------
    # Back-transformed structural parameters and volumes.
    # Time in days, concentrations in pM (pmol/L), volumes in mL, amounts in
    # fmol (1 pM * 1 mL = 1 fmol).
    # ------------------------------------------------------------------------
    kel_r   <- exp(lkel_r)   # 1/day
    kel_v   <- exp(lkel_v)   # 1/day
    kel_c   <- exp(lkel_c)   # 1/day
    kel_h   <- exp(lkel_h)   # 1/day
    koff    <- exp(lkoff)    # 1/day
    kd      <- exp(lkd)      # pM
    kon     <- koff / kd     # 1/(pM*day)  # Methods: KD = koff / kon
    cl      <- exp(lcl)      # mL/day
    vin     <- exp(lvin)     # fmol/day (pM*mL/day)
    v_vitreous_humor <- exp(lv_vitreous_humor) # mL
    v_aqueous_humor  <- exp(lv_aqueous_humor)  # mL

    # ------------------------------------------------------------------------
    # Compartment concentrations (pM = fmol/mL).
    # ------------------------------------------------------------------------
    vegf_vit_c  <- vegf_vit  / v_vitreous_humor
    ranib_vit_c <- ranib_vit / v_vitreous_humor
    vr_vit_c    <- vr_vit    / v_vitreous_humor
    rvr_vit_c   <- rvr_vit   / v_vitreous_humor

    vegf_aq_c   <- vegf_aq   / v_aqueous_humor
    ranib_aq_c  <- ranib_aq  / v_aqueous_humor
    vr_aq_c     <- vr_aq     / v_aqueous_humor
    rvr_aq_c    <- rvr_aq    / v_aqueous_humor

    # ------------------------------------------------------------------------
    # Net forward bivalent binding reaction rates per compartment (pM/day).
    #   r1: V + R  <-> VR   (2*kon forward due to two identical VEGF sites)
    #   r2: R + VR <-> RVR  (2*koff reverse due to two bound ranibizumab sites)
    # Crawshaw 2025 Methods, Figure 1, and Supplementary Equation S1.1.
    # ------------------------------------------------------------------------
    r1_vit <- 2 * kon * vegf_vit_c * ranib_vit_c - koff * vr_vit_c
    r2_vit <- kon * ranib_vit_c * vr_vit_c - 2 * koff * rvr_vit_c

    r1_aq  <- 2 * kon * vegf_aq_c  * ranib_aq_c  - koff * vr_aq_c
    r2_aq  <- kon * ranib_aq_c * vr_aq_c - 2 * koff * rvr_aq_c

    # ------------------------------------------------------------------------
    # Two-compartment ocular ODE system (Supplementary Equation S1.1),
    # written in amount form (fmol; LHS in fmol/day) by multiplying vitreous
    # concentration equations by vol_vit and aqueous equations by vol_aq.
    # ------------------------------------------------------------------------

    # Vitreous chamber
    d/dt(vegf_vit)  <- -v_vitreous_humor * r1_vit            - kel_v * vegf_vit + vin
    d/dt(ranib_vit) <- -v_vitreous_humor * (r1_vit + r2_vit) - kel_r * ranib_vit
    d/dt(vr_vit)    <-  v_vitreous_humor * (r1_vit - r2_vit) - kel_c * vr_vit
    d/dt(rvr_vit)   <-  v_vitreous_humor * r2_vit            - kel_h * rvr_vit

    # Aqueous humor chamber
    d/dt(vegf_aq)   <- -v_aqueous_humor * r1_aq            + kel_v * vegf_vit  - cl * vegf_aq_c
    d/dt(ranib_aq)  <- -v_aqueous_humor * (r1_aq + r2_aq)  + kel_r * ranib_vit - cl * ranib_aq_c
    d/dt(vr_aq)     <-  v_aqueous_humor * (r1_aq - r2_aq)  + kel_c * vr_vit    - cl * vr_aq_c
    d/dt(rvr_aq)    <-  v_aqueous_humor * r2_aq            + kel_h * rvr_vit   - cl * rvr_aq_c

    # ------------------------------------------------------------------------
    # Initial conditions: pre-dose VEGF steady state (Supplementary Eq S1.3:
    # v_vit* = Vin / (kel_v * V_vit), v_aq* = Vin / CL); ranibizumab and
    # complexes start at zero until the intravitreal bolus at t = 0.
    # ------------------------------------------------------------------------
    vegf_vit(0) <- vin / kel_v
    vegf_aq(0)  <- (vin / cl) * v_aqueous_humor

    # ------------------------------------------------------------------------
    # Intravitreal dose unit conversion: amt (mg) -> fmol via
    # amt * 1e-3 g/mg * 1e15 fmol/mol / mw_ranib (g/mol) = amt * 1e12 / 48350.
    # A 0.5 mg bolus delivers 1.0341e7 fmol (r_vit(0) = 5.745e6 pM at 1.8 mL).
    # ------------------------------------------------------------------------
    f(ranib_vit) <- 1e12 / mw_ranib

    # ------------------------------------------------------------------------
    # Observation variables (concentrations in pM). Cc_vegf_aq and Cc_ranib_aq
    # are the two fitted aqueous humor endpoints; the remaining species are
    # exposed for simulation and replication of Figure 5A-H.
    # ------------------------------------------------------------------------
    Cc_vegf_aq   <- vegf_aq_c
    Cc_ranib_aq  <- ranib_aq_c
    Cc_vegf_vit  <- vegf_vit_c
    Cc_ranib_vit <- ranib_vit_c
    Cc_vr_vit    <- vr_vit_c
    Cc_rvr_vit   <- rvr_vit_c
    Cc_vr_aq     <- vr_aq_c
    Cc_rvr_aq    <- rvr_aq_c

    # Residual error on the two fitted endpoints
    Cc_vegf_aq  ~ add(addSd_Cc_vegf_aq)
    Cc_ranib_aq ~ lnorm(expSd_Cc_ranib_aq)
  })
}
