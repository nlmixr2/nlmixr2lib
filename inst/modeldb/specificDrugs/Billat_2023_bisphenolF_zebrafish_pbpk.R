Billat_2023_bisphenolF_zebrafish_pbpk <- function() {
  description <- paste(
    "Preclinical (zebrafish eleutheroembryo). PBPK (whole-body; GNU MCSim).",
    "Physiologically based pharmacokinetic model for bisphenol F (BPF) in",
    "zebrafish (Danio rerio) eleutheroembryos from fertilization to 144 hpf",
    "(Billat et al. 2023). Shares the 12-compartment zebrafish PBPK structure",
    "and pre-/post-hatch exchange rates calibrated on bisphenol A (fixed to",
    "0.495 uL/h and 8.00 uL/h/mm^2, respectively), with BPF-specific VIVD",
    "QSAR tissue:water partition coefficients (Table S6) scaled by a",
    "calibrated factor fpc = 1.70 and log-normal residual error (geometric SD",
    "sigma = 1.14, Table 2). Dosing is an initial water amount (nmol) into",
    "the water compartment; primary output Cc is whole-body concentration",
    "including yolk (nmol/mg wet body weight). Companion models:",
    "Billat_2023_bisphenolA_zebrafish_pbpk,",
    "Billat_2023_bisphenolAF_zebrafish_pbpk,",
    "Billat_2023_bisphenolS_zebrafish_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Billat PA, Brochot C, Brion F, Beaudouin R.",
    "A PBPK model to evaluate zebrafish eleutheroembryos' actual exposure:",
    "bisphenol A and analogs' (AF, F, and S) case studies.",
    "Environ Sci Pollut Res Int. 2023;30(3):7640-7653.",
    "doi:10.1007/s11356-022-22741-2. PMID:36044144. PMCID:PMC9894996.",
    "Correction (Open Choice license update only; no model changes):",
    "Environ Sci Pollut Res Int. 2023;30(3):7654.",
    "doi:10.1007/s11356-022-22994-x. PMID:36085227. PMCID:PMC9894944.",
    "Complete MCSim model code and parameter tables in Supporting Information",
    "(ESM 1, Tables S1-S10 and Section 8).",
    sep = " "
  )
  vignette <- "Billat_2023_bisphenols_zebrafish_pbpk"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/mg")
  dosing <- c("water")

  paper_specific_compartments <- c("water", "polymer", "yolk", "eye")
  paper_specific_parameters <- c(
    "lf_embryo",
    "lf_chorion",
    "f_polymer",
    "temp_arrhenius",
    "temp_ref",
    "k_yolk_decay",
    "k_growth_liver",
    "k_growth_gut",
    "k_growth_bone",
    "k_growth_eye",
    "k_growth_brain",
    "k_growth_heart",
    "k_growth_skin",
    "k_growth_muscle",
    "k_growth_other",
    "d_well",
    "n_embryo",
    "t_hatch",
    "t_fec"
  )

  covariateData <- list(
    BODYTEMP = list(
      description = "Experimental water temperature, taken as the body temperature of the poikilothermic zebrafish eleutheroembryo",
      units = "degC",
      type = "continuous",
      reference_category = NULL,
      default_value = 28,
      notes = paste(
        "Converted to Kelvin inside model() as temp_k = BODYTEMP + 273.15.",
        "Drives the Arrhenius temperature scaling factor on organ growth",
        "initiation times, organ growth rates, and yolk consumption.",
        "Moreman et al. (2017) BPF calibration assay was conducted at 28 degC",
        "(301.15 K, Table S1).",
        sep = " "
      ),
      source_name = "Temperature (K = BODYTEMP + 273.15)"
    )
  )

  compartmentData <- list(
    water = list(analyte = "Bisphenol F", units = "nmol", specimen = "culture medium", verified = TRUE),
    polymer = list(analyte = "Bisphenol F", units = "nmol", specimen = "not applicable", verified = TRUE),
    yolk = list(analyte = "Bisphenol F", units = "nmol", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "Bisphenol F", units = "nmol", specimen = "tissue", verified = TRUE),
    gut = list(analyte = "Bisphenol F", units = "nmol", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "Bisphenol F", units = "nmol", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "Bisphenol F", units = "nmol", specimen = "tissue", verified = TRUE),
    eye = list(analyte = "Bisphenol F", units = "nmol", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "Bisphenol F", units = "nmol", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "Bisphenol F", units = "nmol", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "Bisphenol F", units = "nmol", specimen = "tissue", verified = TRUE),
    other = list(analyte = "Bisphenol F", units = "nmol", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "zebrafish (Danio rerio) eleutheroembryo",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "3 hpf at dosing for 117 h exposure (120 hpf end; Table S1)",
    weight_median = "0.33 mg conversion mass per eleutheroembryo when weight unreported (Methods, p. 7641); dynamic volume 0.212 uL at 0 hpf to 0.53 uL at 120 hpf (28 degC)",
    sex_female_pct = NA_real_,
    disease_state = "healthy wild-type zebrafish eleutheroembryos (waterborne toxicokinetic assay)",
    dose_range = "4,990 nM nominal waterborne BPF (Moreman et al. 2017 calibration; Gibert et al. 2011 50,000 nM excluded from calibration due to potential spine-deformation toxicity above 25 uM; Table S1)",
    water_temperature_range = "28 degC (301.15 K; Table S1)",
    regions = "Literature compilation (1 included BPF study, Moreman et al. 2017); model developed at INERIS, Verneuil-en-Halatte, France",
    notes = paste(
      "Bayesian MCMC calibration (GNU MCSim 6.1.0) of fpc and sigma on",
      "Moreman et al. (2017) pooled whole-embryo data (20 eleutheroembryos per",
      "timepoint, 1 timepoint; Table S1) with pre- and post-hatch exchange",
      "rates fixed to BPA Maximum Posterior Values (Table 1, Results p. 7650).",
      "An exploratory saturation-uptake fit on the excluded high-dose Gibert",
      "et al. (2011) 50 uM dataset yielded Sat50 = 19.0 uM (Figure S7), while",
      "the final generalized BPF model (Table 2, Figure 8, Table S10) is linear.",
      sep = " "
    )
  )

  ini({
    # Calibrated BPF scaling factor and BPA-inherited flow rates -- Table 2 & Results p. 7650
    lsf_kp <- log(1.70); label("Scaling factor correcting VIVD QSAR partition coefficients (unitless)") # Table 2, BPF 'fpc' MPV = 1.70 (median 2.24, 95% CI [1.19; 8.09])
    lf_embryo <- fixed(log(8.00)); label("Post-hatch water-to-embryo exchange rate per body surface area, from BPA (uL/h/mm^2)") # Results p. 7650 & Table 1, BPA MPV = 8.00 uL/h/mm2
    lf_chorion <- fixed(log(0.495)); label("Pre-hatch water-to-embryo exchange rate through chorion, from BPA (uL/h)") # Results p. 7650 & Table 1, BPA MPV = 0.495 uL/h

    # Unbound tissue:water QSAR partition coefficients before fpc scaling -- Table S6 (VIVD model, BPF column)
    pc_yolk <- fixed(162); label("Yolk-to-water QSAR partition coefficient before fpc scaling (unitless)") # Table S6, BPF 'yolk / water' = 162 (VIVD QSAR)
    pc_liver <- fixed(31.5); label("Liver-to-water QSAR partition coefficient before fpc scaling (unitless)") # Table S6, BPF 'liver / water' = 31.5 (VIVD QSAR)
    pc_gut <- fixed(17.1); label("Gut-to-water QSAR partition coefficient before fpc scaling (unitless)") # Table S6, BPF 'gut / water' = 17.1 (VIVD QSAR)
    pc_muscle <- fixed(25.3); label("Muscle-to-water QSAR partition coefficient before fpc scaling (unitless)") # Table S6, BPF 'muscle / water' = 25.3 (VIVD QSAR)
    pc_bone <- fixed(25.3); label("Bone (skeleton)-to-water QSAR partition coefficient before fpc scaling (unitless)") # Table S6, BPF 'skeleton / water' = 25.3 (VIVD QSAR)
    pc_eye <- fixed(18.1); label("Eye-to-water QSAR partition coefficient before fpc scaling (unitless)") # Table S6, BPF 'eyes / water' = 18.1 (VIVD QSAR)
    pc_brain <- fixed(28.8); label("Brain-to-water QSAR partition coefficient before fpc scaling (unitless)") # Table S6, BPF 'brain / water' = 28.8 (VIVD QSAR)
    pc_heart <- fixed(25.3); label("Heart-to-water QSAR partition coefficient before fpc scaling (unitless)") # Table S6, BPF 'heart / water' = 25.3 (VIVD QSAR)
    pc_skin <- fixed(18.1); label("Skin-to-water QSAR partition coefficient before fpc scaling (unitless)") # Table S6, BPF 'skin / water' = 18.1 (VIVD QSAR)
    pc_other <- fixed(26.0); label("Other-tissues-to-water QSAR partition coefficient before fpc scaling (unitless)") # Table S6, BPF 'other tissues / water' = 26.0 (VIVD QSAR)

    # Non-specific polymer well-wall binding -- Table S3 & Table S5
    pc_polymer <- fixed(1e-6); label("Polymer-to-water partition coefficient, low-binding plate default (mm)") # Table S3, row 'polymer / water' = 1.00E-6 low-binding plate (1.74E-3 plastic device)
    f_polymer <- fixed(1000); label("Water-to-polymer exchange rate per surface area (uL/h/mm^2)") # Table S3, row 'Flow Medium/Plastic' = 1.00E3 uL/h/mm2

    # Arrhenius temperature scaling -- SI Section 1, Table S2, Section 8 MCSim code
    temp_arrhenius <- fixed(6930); label("Arrhenius temperature for zebrafish embryonic development (K)") # Table S2 & SI Section 1, TA = 6930 K
    temp_ref <- fixed(298.15); label("Reference temperature for organ growth calibration, 25 degC (K)") # SI Section 1 & MCSim code, TR = 298.15 K

    # Embryo biometric constants -- Table S2 & Section 8 MCSim code (Simeon et al. 2020)
    v_embryo_init <- fixed(0.005); label("Initial embryo volume without yolk at 0 hpf (uL)") # MCSim code, V_embryo_0 = 0.005 uL
    v_embryo_120 <- fixed(0.371); label("Embryo volume without yolk at 120 hpf at reference temperature (uL)") # MCSim code, V_embryo_120 = 0.371 uL
    v_yolk_init <- fixed(0.207); label("Initial yolk sac volume at 0 hpf (uL)") # MCSim code, V_yolk_0 = 0.207 uL
    k_yolk_decay <- fixed(0.000313 * 60); label("Yolk consumption rate constant at reference temperature (1/h)") # MCSim code, 0.000313 * 60 = 0.01878 /h

    # Organ growth initiation times at reference temperature 25 degC -- Table S2 & MCSim code
    tdelay_growth_liver <- fixed(16); label("Liver growth initiation time at 25 degC (h)") # Table S2 & MCSim code, tau_liver = 16 h
    tdelay_growth_gut <- fixed(10); label("Gut growth initiation time at 25 degC (h)") # Table S2 & MCSim code, tau_gut = 10 h
    tdelay_growth_bone <- fixed(48); label("Bone (skeleton) growth initiation time at 25 degC (h)") # Table S2 & MCSim code, tau_skeleton = 48 h
    tdelay_growth_eye <- fixed(11); label("Eye growth initiation time at 25 degC (h)") # Table S2 & MCSim code, tau_eyes = 11 h
    tdelay_growth_brain <- fixed(9); label("Brain growth initiation time at 25 degC (h)") # Table S2 & MCSim code, tau_brain = 9 h
    tdelay_growth_heart <- fixed(30); label("Heart growth initiation time at 25 degC (h)") # Table S2 & MCSim code, tau_heart = 30 h
    tdelay_growth_skin <- fixed(24); label("Skin growth initiation time at 25 degC (h)") # Table S2 & MCSim code, tau_skin = 24 h
    tdelay_growth_muscle <- fixed(60); label("Muscle growth initiation time at 25 degC (h)") # Table S2 & MCSim code, tau_muscle = 60 h
    tdelay_growth_other <- fixed(0); label("Other tissues growth initiation time at 25 degC (h)") # Table S2 & MCSim code, tau_others = 0 h

    # Organ exponential growth rates at reference temperature 25 degC -- MCSim code (Simeon et al. 2020)
    k_growth_liver <- fixed(60 * 5.29509e-6); label("Liver growth rate constant at 25 degC (1/h)") # MCSim code, 60 * 5.29509e-6 /h
    k_growth_gut <- fixed(60 * 2.2779e-5); label("Gut growth rate constant at 25 degC (1/h)") # MCSim code, 60 * 2.2779e-5 /h
    k_growth_bone <- fixed(60 * 1.82294e-5); label("Bone (skeleton) growth rate constant at 25 degC (1/h)") # MCSim code, 60 * 1.82294e-5 /h
    k_growth_eye <- fixed(60 * 1.20414e-5); label("Eye growth rate constant at 25 degC (1/h)") # MCSim code, 60 * 1.20414e-5 /h
    k_growth_brain <- fixed(60 * 2.22253e-6); label("Brain growth rate constant at 25 degC (1/h)") # MCSim code, 60 * 2.22253e-6 /h
    k_growth_heart <- fixed(60 * 3.01003e-6); label("Heart growth rate constant at 25 degC (1/h)") # MCSim code, 60 * 3.01003e-6 /h
    k_growth_skin <- fixed(60 * 1.3672e-5); label("Skin growth rate constant at 25 degC (1/h)") # MCSim code, 60 * 1.3672e-5 /h
    k_growth_muscle <- fixed(60 * 5.07074e-5); label("Muscle growth rate constant at 25 degC (1/h)") # MCSim code, 60 * 5.07074e-5 /h
    k_growth_other <- fixed(60 * 3.92738e-5); label("Other tissues growth rate constant at 25 degC (1/h)") # MCSim code, 60 * 3.92738e-5 /h

    # Experimental assay defaults -- OECD FET 24-well plate (SI Section 5 & MCSim code)
    v_water <- fixed(2000); label("Exposure medium volume per well, 2 mL OECD FET default (uL)") # SI Section 5, 2 mL exposure solution = 2000 uL
    d_well <- fixed(20); label("Internal diameter of culture well, 24-well plate default (mm)") # SI Section 5, 24-well plate internal diameter = 20 mm
    n_embryo <- fixed(1); label("Number of zebrafish eleutheroembryos per well (unitless)") # SI Section 5, 1 eleutheroembryo per well
    t_hatch <- fixed(48); label("Hatching or dechorionation time, 48 hpf intact default (h)") # Methods p. 7643 (48 hpf, Kimmel et al. 1995)
    t_fec <- fixed(0); label("Time of egg fertilization offset (h)") # MCSim code, T_fec = 0 h

    # Residual error -- Table 2 & SI Section 4 (log-normal with geometric SD sigma = 1.14)
    expSd <- log(1.14); label("Log-normal residual error SD; log of geometric SD sigma = 1.14 (unitless)") # Table 2, BPF 'sigma' MPV = 1.14 (median 1.64, 95% CI [1.12; 3.56])
  })

  model({
    # 1. Calibrated parameters and scaled tissue:water partition coefficients
    sf_kp <- exp(lsf_kp)
    f_embryo <- exp(lf_embryo)
    f_chorion <- exp(lf_chorion)

    p_yolk_water <- pc_yolk * sf_kp
    p_liver_water <- pc_liver * sf_kp
    p_gut_water <- pc_gut * sf_kp
    p_muscle_water <- pc_muscle * sf_kp
    p_bone_water <- pc_bone * sf_kp
    p_eye_water <- pc_eye * sf_kp
    p_brain_water <- pc_brain * sf_kp
    p_heart_water <- pc_heart * sf_kp
    p_skin_water <- pc_skin * sf_kp
    p_other_water <- pc_other * sf_kp

    # 2. Arrhenius temperature scaling (Eqs. 4-5, SI Section 1)
    temp_k <- BODYTEMP + 273.15
    a_fc <- exp((temp_arrhenius / temp_ref) - (temp_arrhenius / temp_k))
    k_d_yolk_t <- k_yolk_decay * a_fc

    tau_liver_t <- tdelay_growth_liver / a_fc
    tau_gut_t <- tdelay_growth_gut / a_fc
    tau_bone_t <- tdelay_growth_bone / a_fc
    tau_eye_t <- tdelay_growth_eye / a_fc
    tau_brain_t <- tdelay_growth_brain / a_fc
    tau_heart_t <- tdelay_growth_heart / a_fc
    tau_skin_t <- tdelay_growth_skin / a_fc
    tau_muscle_t <- tdelay_growth_muscle / a_fc
    tau_other_t <- tdelay_growth_other / a_fc

    # 3. Time-varying organ and yolk volumes in uL = mm^3 (Eq. 3 & MCSim code)
    if (t < tau_liver_t + t_fec) {
      sc_liver <- 0
    } else {
      sc_liver <- exp(k_growth_liver * a_fc * (t - tau_liver_t - t_fec)) - 1
    }
    if (t < tau_gut_t + t_fec) {
      sc_gut <- 0
    } else {
      sc_gut <- exp(k_growth_gut * a_fc * (t - tau_gut_t - t_fec)) - 1
    }
    if (t < tau_bone_t + t_fec) {
      sc_bone <- 0
    } else {
      sc_bone <- exp(k_growth_bone * a_fc * (t - tau_bone_t - t_fec)) - 1
    }
    if (t < tau_eye_t + t_fec) {
      sc_eye <- 0
    } else {
      sc_eye <- exp(k_growth_eye * a_fc * (t - tau_eye_t - t_fec)) - 1
    }
    if (t < tau_brain_t + t_fec) {
      sc_brain <- 0
    } else {
      sc_brain <- exp(k_growth_brain * a_fc * (t - tau_brain_t - t_fec)) - 1
    }
    if (t < tau_heart_t + t_fec) {
      sc_heart <- 0
    } else {
      sc_heart <- exp(k_growth_heart * a_fc * (t - tau_heart_t - t_fec)) - 1
    }
    if (t < tau_skin_t + t_fec) {
      sc_skin <- 0
    } else {
      sc_skin <- exp(k_growth_skin * a_fc * (t - tau_skin_t - t_fec)) - 1
    }
    if (t < tau_muscle_t + t_fec) {
      sc_muscle <- 0
    } else {
      sc_muscle <- exp(k_growth_muscle * a_fc * (t - tau_muscle_t - t_fec)) - 1
    }
    if (t < tau_other_t + t_fec) {
      sc_other <- 0
    } else {
      sc_other <- exp(k_growth_other * a_fc * (t - tau_other_t - t_fec)) - 1
    }

    v_liver <- v_embryo_120 * sc_liver
    v_gut <- v_embryo_120 * sc_gut
    v_bone <- v_embryo_120 * sc_bone
    v_eye <- v_embryo_120 * sc_eye
    v_brain <- v_embryo_120 * sc_brain
    v_heart <- v_embryo_120 * sc_heart
    v_skin <- v_embryo_120 * sc_skin
    v_muscle <- v_embryo_120 * sc_muscle
    if (t < t_fec) {
      v_other <- 0
      v_yolk <- 0
    } else {
      v_other <- v_embryo_120 * sc_other + v_embryo_init
      v_yolk <- v_yolk_init * exp(-k_d_yolk_t * (t - t_fec))
    }

    v_embryo <- v_liver + v_gut + v_bone + v_eye + v_brain + v_heart + v_skin + v_muscle + v_other
    v_embryo_total <- v_yolk + v_embryo

    # 4. Dynamic water-to-embryo exchange flow (uL/h; Eqs. 6-9 & MCSim code)
    if (t >= t_hatch + t_fec) {
      f_embryo_dyn <- f_embryo * v_embryo_total^0.667
    } else {
      f_embryo_dyn <- f_chorion
    }

    # Per-organ exchange flows proportional to volume fraction Vi / V_embryo_total (Eq. 7)
    if (v_yolk > 1e-12) {
      f_yolk <- f_embryo_dyn * v_yolk / v_embryo_total
      c_yolk <- yolk / v_yolk
    } else {
      f_yolk <- 0
      c_yolk <- 0
    }
    if (v_liver > 1e-12) {
      f_liver <- f_embryo_dyn * v_liver / v_embryo_total
      c_liver <- liver / v_liver
    } else {
      f_liver <- 0
      c_liver <- 0
    }
    if (v_gut > 1e-12) {
      f_gut <- f_embryo_dyn * v_gut / v_embryo_total
      c_gut <- gut / v_gut
    } else {
      f_gut <- 0
      c_gut <- 0
    }
    if (v_muscle > 1e-12) {
      f_muscle <- f_embryo_dyn * v_muscle / v_embryo_total
      c_muscle <- muscle / v_muscle
    } else {
      f_muscle <- 0
      c_muscle <- 0
    }
    if (v_bone > 1e-12) {
      f_bone <- f_embryo_dyn * v_bone / v_embryo_total
      c_bone <- bone / v_bone
    } else {
      f_bone <- 0
      c_bone <- 0
    }
    if (v_eye > 1e-12) {
      f_eye <- f_embryo_dyn * v_eye / v_embryo_total
      c_eye <- eye / v_eye
    } else {
      f_eye <- 0
      c_eye <- 0
    }
    if (v_brain > 1e-12) {
      f_brain <- f_embryo_dyn * v_brain / v_embryo_total
      c_brain <- brain / v_brain
    } else {
      f_brain <- 0
      c_brain <- 0
    }
    if (v_heart > 1e-12) {
      f_heart <- f_embryo_dyn * v_heart / v_embryo_total
      c_heart <- heart / v_heart
    } else {
      f_heart <- 0
      c_heart <- 0
    }
    if (v_skin > 1e-12) {
      f_skin <- f_embryo_dyn * v_skin / v_embryo_total
      c_skin <- skin / v_skin
    } else {
      f_skin <- 0
      c_skin <- 0
    }
    if (v_other > 1e-12) {
      f_other <- f_embryo_dyn * v_other / v_embryo_total
      c_other <- other / v_other
    } else {
      f_other <- 0
      c_other <- 0
    }

    # 5. Water concentration and polymer wall contact area (Eq. 1 & MCSim code)
    v_content <- v_water + v_embryo_total * n_embryo
    s_pw <- 4 * v_content / d_well + 3.14159265358979323846 * 0.25 * d_well * d_well
    c_water <- water / v_water

    # 6. Fluxes (nmol/h; Eqs. 1, 7)
    flux_polymer <- f_polymer * (s_pw * c_water - polymer / pc_polymer)
    flux_yolk <- f_yolk * (c_water - c_yolk / p_yolk_water)
    flux_liver <- f_liver * (c_water - c_liver / p_liver_water)
    flux_gut <- f_gut * (c_water - c_gut / p_gut_water)
    flux_muscle <- f_muscle * (c_water - c_muscle / p_muscle_water)
    flux_bone <- f_bone * (c_water - c_bone / p_bone_water)
    flux_eye <- f_eye * (c_water - c_eye / p_eye_water)
    flux_brain <- f_brain * (c_water - c_brain / p_brain_water)
    flux_heart <- f_heart * (c_water - c_heart / p_heart_water)
    flux_skin <- f_skin * (c_water - c_skin / p_skin_water)
    flux_other <- f_other * (c_water - c_other / p_other_water)

    # 7. ODE system (amounts in nmol)
    d/dt(water) <- -flux_polymer - n_embryo * (
      flux_yolk + flux_liver + flux_gut + flux_muscle + flux_bone +
        flux_eye + flux_brain + flux_heart + flux_skin + flux_other
    )
    d/dt(polymer) <- flux_polymer
    d/dt(yolk) <- flux_yolk
    d/dt(liver) <- flux_liver
    d/dt(gut) <- flux_gut
    d/dt(muscle) <- flux_muscle
    d/dt(bone) <- flux_bone
    d/dt(eye) <- flux_eye
    d/dt(brain) <- flux_brain
    d/dt(heart) <- flux_heart
    d/dt(skin) <- flux_skin
    d/dt(other) <- flux_other

    # 8. Observations (nmol/mg wet BW assuming tissue density 1 mg/mm^3; Cwater in nmol/uL)
    q_embryo <- liver + gut + muscle + bone + eye + brain + heart + skin + other
    if (v_embryo_total > 1e-12) {
      Cc <- (q_embryo + yolk) / v_embryo_total
    } else {
      Cc <- 0
    }
    if (v_embryo > 1e-12) {
      Cembryo <- q_embryo / v_embryo
    } else {
      Cembryo <- 0
    }
    Cwater <- c_water
    Cyolk <- c_yolk
    Cliver <- c_liver
    Cbrain <- c_brain
    Cc ~ lnorm(expSd)
  })
}
