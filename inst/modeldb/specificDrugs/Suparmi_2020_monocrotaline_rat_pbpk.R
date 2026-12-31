Suparmi_2020_monocrotaline_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (whole-body, flow-limited; recoded from Berkeley",
    "Madonna 9.1.14) for the pyrrolizidine alkaloid monocrotaline in male",
    "Sprague-Dawley rats (Suparmi et al. 2020, Arch Toxicol 94:3281-3295).",
    "Seven flow-limited compartments (GI tract depot, small intestine tissue,",
    "liver, fat, richly perfused tissue, slowly perfused tissue, and a single",
    "well-mixed blood pool) plus a cumulative metabolism integrator.",
    "First-order oral uptake from the GI tract into small-intestine tissue",
    "(Ka = 1.16/h, combining passive diffusion and OCT1 active uptake) and",
    "saturable Michaelis-Menten metabolic clearance in small intestine and",
    "liver scaled from rat microsomal substrate-depletion assays. Urinary",
    "excretion of parent monocrotaline is neglected. Supports both oral",
    "dosing (into depot) and intravenous bolus dosing (into a_blood, replacing",
    "the Berkeley Madonna needle transfer approximation). Deterministic",
    "typical-value model (no IIV, no residual error). Outputs include whole",
    "blood concentration Cc (umol/L) and Cc_ngmL (ng/mL), liver tissue",
    "(Cliver) and liver venous blood (Cliver_venous) concentrations, and",
    "unbound concentrations scaled by rat serum fub = 0.53 for reverse",
    "dosimetry.",
    sep = " "
  )
  reference <- paste(
    "Suparmi S, Wesseling S, Rietjens IMCM. (2020).",
    "Monocrotaline-induced liver toxicity in rat predicted by a combined in",
    "vitro physiologically based kinetic modeling approach.",
    "Arch Toxicol 94(9):3281-3295.",
    "doi:10.1007/s00204-020-02798-z. PMID: 32518961. PMCID: PMC7415757.",
    "Physiological and partition parameters: Table 1 (from Brown et al. 1997",
    "and DeJongh et al. 1997). In vitro microsomal depletion kinetics: Table 2.",
    "Complete Berkeley Madonna PBK model code: Supplementary materials 1.",
    "IV validation dataset (Estep et al. 1991) and model predictions:",
    "Supplementary materials 2 (Table S1).",
    sep = " "
  )
  vignette <- "Suparmi_2020_monocrotaline"

  paper_specific_parameters <- c("microsomal_protein_per_g_intestine")
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L",
    amount = "umol",
    weight = "kg"
  )

  # Oral dosing enters depot (GI tract, AGI in Supplement 1); IV bolus dosing
  # enters a_blood (blood pool, AB in Supplement 1). For a dose of D mg/kg bw
  # in a rat of weight WT kg, amt = D * WT * 1000 / 325.36 umol.
  dosing <- c("depot", "a_blood")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference male Sprague-Dawley rat body weight is 0.250 kg (Table 1;",
        "Supplement 1 notes 'variable, dependent on study'). Scales tissue",
        "volumes and organ metabolic capacities linearly and cardiac output",
        "allometrically as 15 * WT^0.74 L/h (Brown et al. 1997).",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "monocrotaline",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    a_gut = list(
      analyte = "monocrotaline",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_liver = list(
      analyte = "monocrotaline",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_slowly_perfused = list(
      analyte = "monocrotaline",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_rapidly_perfused = list(
      analyte = "monocrotaline",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_fat = list(
      analyte = "monocrotaline",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_blood = list(
      analyte = "monocrotaline",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    a_metabolized = list(
      analyte = "monocrotaline",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult (reference 0.25 kg male Sprague-Dawley rat)",
    weight_range = "0.25 kg reference (Table 1); in vivo toxicity comparison studies 0.09-0.25 kg (Table 4)",
    sex_female_pct = 0,
    disease_state = "healthy reference rat (in vitro-in silico acute hepatotoxicity PBK model)",
    dose_range = paste(
      "IV evaluation: 60 mg/kg bw [14C]-monocrotaline (Estep et al. 1991,",
      "Supplement 2 Table S1). Sensitivity analysis: 1 and 3 mg/kg bw single",
      "oral dose (Figure 5). Reverse dosimetry: oral doses spanning ~0.1-250",
      "mg/kg bw corresponding to 0-600 uM in vitro hepatocyte concentrations",
      "(Figure 6; predicted BMD10 = 2.8, BMDL10-BMDU10 = 1.1-4.9 mg/kg bw/day,",
      "Table 3).",
      sep = " "
    ),
    regions = "The Netherlands (Wageningen University and Research)",
    notes = paste(
      "Deterministic in vitro-in silico PBK model (not a population fit, so",
      "n_subjects = 0). Physiological parameters for a 0.25 kg rat come from",
      "Brown et al. (1997) (Table 1); tissue:blood partition coefficients from",
      "DeJongh et al. (1997) using ChemDraw 18.1 log Kow = -0.65 (Table 1);",
      "hepatic and intestinal microsomal depletion Vmax/Km from pooled male",
      "Sprague-Dawley rat microsomes (3 independent replicates, Table 2 and",
      "Supplement 1); rat serum unbound fraction fub = 0.53 +/- 0.12 from",
      "rapid equilibrium dialysis (triplicate, Results p. 3288). No IIV or",
      "residual error is reported.",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # Physiological parameters -- Table 1 and Supplement 1 (Brown et al. 1997).
    # All values are literature/in vitro inputs held constant in the PBK model.
    # =========================================================================
    qc_per_kg <- fixed(15) ; label("Cardiac output allometric coefficient (L/h/kg^0.74)") # Table 1 QC; Supplement 1 QC = 15*BW^0.74
    cov_wt_qc <- fixed(0.74) ; label("Allometric exponent on cardiac output (unitless)") # Table 1 QC units L/h/kg^0.74; Supplement 1 BW^0.74

    # Tissue volume fractions of body weight (Brown et al. 1997).
    # Richly and slowly perfused tissue fractions are derived in model() via
    # the Supplement 1 carve-outs: VRc = 0.09 - VLc - VSic (= 0.042) and
    # VSc = 0.82 - VFc (= 0.75).
    fvol_fat <- fixed(0.07) ; label("Fat tissue volume, fraction of body weight (fraction)") # Table 1 VFc; Supplement 1 VFc = 0.07
    fvol_liver <- fixed(0.034) ; label("Liver tissue volume, fraction of body weight (fraction)") # Table 1 VLc; Supplement 1 VLc = 0.034
    fvol_intestine <- fixed(0.014) ; label("Small-intestine tissue volume, fraction of body weight (fraction)") # Table 1 VSic; Supplement 1 VSic = 0.014
    fvol_blood <- fixed(0.074) ; label("Total blood volume, fraction of body weight (fraction)") # Table 1 VBc; Supplement 1 VBc = 0.074
    fvol_rapidly_perfused_total <- fixed(0.09) ; label("Total richly perfused group volume including liver and small intestine, fraction of body weight (fraction)") # Supplement 1 VRc = 0.09 - VLc - VSic
    fvol_slowly_perfused_total <- fixed(0.82) ; label("Total slowly perfused group volume including fat, fraction of body weight (fraction)") # Supplement 1 VSc = 0.82 - VFc

    # Blood flow fractions of cardiac output (Brown et al. 1997).
    # Supplement 1 defines: QSic = 0.76 * 0.014 / 0.09 (= 0.11822; Table 1 rounds to 0.118),
    # QLc = 0.25 - QSic (= 0.13178; Table 1 rounds to 0.132),
    # QRc = 0.76 - QLc - QSic (= 0.51), and QSc = 0.24 - QFc (= 0.17).
    fq_fat <- fixed(0.07) ; label("Fat blood flow, fraction of cardiac output (fraction)") # Table 1 QFc; Supplement 1 QFc = 0.07
    fq_splanchnic_total <- fixed(0.25) ; label("Total splanchnic (liver plus small intestine) blood flow, fraction of cardiac output (fraction)") # Supplement 1 QLc = 0.25 - QSic
    fq_rapidly_perfused_total <- fixed(0.76) ; label("Total richly perfused group blood flow including liver and small intestine, fraction of cardiac output (fraction)") # Supplement 1 QSic = 0.76*0.014/0.09 and QRc = 0.76 - QLc - QSic
    fq_slowly_perfused_total <- fixed(0.24) ; label("Total slowly perfused group blood flow including fat, fraction of cardiac output (fraction)") # Supplement 1 QSc = 0.24 - QFc

    # =========================================================================
    # Physicochemical partition coefficients -- Table 1 and Supplement 1
    # (DeJongh et al. 1997 QPPR from ChemDraw 18.1 log Kow = -0.65).
    # =========================================================================
    lkp_liver <- fixed(log(0.77)) ; label("Liver:blood partition coefficient (unitless)") # Table 1 PL; Supplement 1 PL = 0.77
    lkp_fat <- fixed(log(0.46)) ; label("Fat:blood partition coefficient (unitless)") # Table 1 PF; Supplement 1 PF = 0.46
    lkp_rapidly_perfused <- fixed(log(0.77)) ; label("Richly perfused tissue:blood partition coefficient (unitless)") # Table 1 PR; Supplement 1 PR = 0.77
    lkp_slowly_perfused <- fixed(log(0.42)) ; label("Slowly perfused tissue:blood partition coefficient (unitless)") # Table 1 PS; Supplement 1 PS = 0.42
    lkp_intestine <- fixed(log(0.77)) ; label("Small intestine:blood partition coefficient (unitless)") # Table 1 PI; Supplement 1 PSi = 0.77

    # =========================================================================
    # Absorption, metabolic scaling, and biochemical parameters -- Methods,
    # Table 2, Results, and Supplement 1.
    # =========================================================================
    lka <- fixed(log(1.16)) ; label("First-order GI absorption rate constant, passive plus OCT1 active uptake (1/h)") # Methods p. 3285; Supplement 1 Ka = 1.16 (0.58 * 2)

    mppgl <- fixed(35) ; label("Rat liver microsomal protein yield (mg/g)") # Methods, Table 2 footnote a, Supplement 1 MPL = 35
    vmax_liver_c <- fixed(0.06) ; label("Unscaled liver microsomal Vmax for monocrotaline depletion (nmol/min/mg)") # Table 2 Liver Vmax; Supplement 1 VmaxLM1c = 0.06
    km_liver <- fixed(9.22) ; label("Liver microsomal Km for monocrotaline depletion (umol/L)") # Supplement 1 KmLM1 = 9.22 (Table 2 rounds to 9.2)

    microsomal_protein_per_g_intestine <- fixed(20.6) ; label("Rat small-intestine microsomal protein yield (mg/g)") # Methods, Table 2 footnote a, Supplement 1 MPSi = 20.6
    vmax_intestine_c <- fixed(0.02) ; label("Unscaled small-intestine microsomal Vmax for monocrotaline depletion (nmol/min/mg)") # Table 2 Intestine Vmax; Supplement 1 VmaxSiM2c = 0.02
    km_intestine <- fixed(13.39) ; label("Small-intestine microsomal Km for monocrotaline depletion (umol/L)") # Supplement 1 KmSiM2 = 13.39 (Table 2 rounds to 13.4)

    mw <- fixed(325.36) ; label("Monocrotaline molecular weight (g/mol)") # Supplement 1 MW = 325.36
    fu_serum <- fixed(0.53) ; label("Fraction unbound of monocrotaline in rat serum (unitless)") # Results p. 3288 (RED assay, 0.53 +/- 0.12); Eq. 3

    # Deterministic in vitro-in silico PBK model: no IIV (eta) and no residual
    # error are reported in Suparmi et al. (2020).
  })

  model({
    # -------------------------------------------------------------------------
    # 1. Tissue volumes (L; tissue density assumed 1 kg/L) and blood flows (L/h)
    #    Supplement 1 lines 40-98.
    # -------------------------------------------------------------------------
    fv_rapidly_perfused <- fvol_rapidly_perfused_total - fvol_liver - fvol_intestine
    fv_slowly_perfused <- fvol_slowly_perfused_total - fvol_fat

    v_fat <- fvol_fat * WT
    v_liver <- fvol_liver * WT
    v_intestine <- fvol_intestine * WT
    v_rapidly_perfused <- fv_rapidly_perfused * WT
    v_slowly_perfused <- fv_slowly_perfused * WT
    v_blood <- fvol_blood * WT

    qc <- qc_per_kg * WT^cov_wt_qc
    fq_intestine <- fq_rapidly_perfused_total * fvol_intestine / fvol_rapidly_perfused_total
    fq_liver <- fq_splanchnic_total - fq_intestine
    fq_rapidly_perfused <- fq_rapidly_perfused_total - fq_liver - fq_intestine
    fq_slowly_perfused <- fq_slowly_perfused_total - fq_fat

    q_fat <- fq_fat * qc
    q_liver <- fq_liver * qc
    q_intestine <- fq_intestine * qc
    q_rapidly_perfused <- fq_rapidly_perfused * qc
    q_slowly_perfused <- fq_slowly_perfused * qc

    # -------------------------------------------------------------------------
    # 2. Absorption rate constant (1/h), partition coefficients, and scaled
    #    whole-organ Vmax (umol/h); Supplement 1 lines 106-170.
    #    nmol/min/mg * (1 umol / 1000 nmol) * (60 min/h) * (mg/g) * (g/kg) * kg
    #    = umol/h.
    # -------------------------------------------------------------------------
    ka <- exp(lka)
    kp_liver <- exp(lkp_liver)
    kp_fat <- exp(lkp_fat)
    kp_rapidly_perfused <- exp(lkp_rapidly_perfused)
    kp_slowly_perfused <- exp(lkp_slowly_perfused)
    kp_intestine <- exp(lkp_intestine)

    liver_g_per_kg <- fvol_liver * 1000
    intestine_g_per_kg <- fvol_intestine * 1000
    vmax_liver <- vmax_liver_c / 1000 * 60 * mppgl * liver_g_per_kg * WT
    vmax_intestine <- vmax_intestine_c / 1000 * 60 * microsomal_protein_per_g_intestine * intestine_g_per_kg * WT

    # -------------------------------------------------------------------------
    # 3. Tissue and venous-effluent blood concentrations (umol/L = uM)
    #    Supplement 1 lines 256-346.
    # -------------------------------------------------------------------------
    c_blood <- a_blood / v_blood
    c_intestine <- a_gut / v_intestine
    cv_intestine <- c_intestine / kp_intestine
    c_liver <- a_liver / v_liver
    cv_liver <- c_liver / kp_liver
    c_slowly_perfused <- a_slowly_perfused / v_slowly_perfused
    cv_slowly_perfused <- c_slowly_perfused / kp_slowly_perfused
    c_rapidly_perfused <- a_rapidly_perfused / v_rapidly_perfused
    cv_rapidly_perfused <- c_rapidly_perfused / kp_rapidly_perfused
    c_fat <- a_fat / v_fat
    cv_fat <- c_fat / kp_fat

    # -------------------------------------------------------------------------
    # 4. Saturable Michaelis-Menten metabolic clearance rates (umol/h)
    #    Supplement 1 lines 262 and 282.
    # -------------------------------------------------------------------------
    r_met_intestine <- vmax_intestine * cv_intestine / (km_intestine + cv_intestine)
    r_met_liver <- vmax_liver * cv_liver / (km_liver + cv_liver)

    # -------------------------------------------------------------------------
    # 5. Mass-balance ODE system (umol; Supplement 1 lines 242-346).
    #    Oral dose enters depot; IV bolus enters a_blood directly.
    # -------------------------------------------------------------------------
    d/dt(depot) <- -ka * depot
    d/dt(a_gut) <- q_intestine * (c_blood - cv_intestine) + ka * depot - r_met_intestine
    d/dt(a_liver) <- q_liver * c_blood + q_intestine * cv_intestine -
      (q_liver + q_intestine) * cv_liver - r_met_liver
    d/dt(a_slowly_perfused) <- q_slowly_perfused * (c_blood - cv_slowly_perfused)
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused * (c_blood - cv_rapidly_perfused)
    d/dt(a_fat) <- q_fat * (c_blood - cv_fat)
    d/dt(a_blood) <- q_fat * cv_fat + (q_liver + q_intestine) * cv_liver +
      q_rapidly_perfused * cv_rapidly_perfused +
      q_slowly_perfused * cv_slowly_perfused - qc * c_blood
    d/dt(a_metabolized) <- r_met_liver + r_met_intestine

    # -------------------------------------------------------------------------
    # 6. Observations
    #    Cc            -- total monocrotaline in whole blood (umol/L = uM; CB)
    #    Cc_ngmL       -- total monocrotaline in whole blood (ng/mL; CB * MW)
    #    Cliver        -- total monocrotaline in liver tissue (umol/L; CL)
    #    Cliver_venous -- total monocrotaline in liver venous blood (umol/L; CVL)
    #    Cu_blood      -- unbound monocrotaline in blood (umol/L; CB * fub)
    #    Cu_liver      -- unbound-scaled liver concentration (umol/L; CL * fub)
    #    Cu_liver_venous -- unbound liver venous blood concentration (umol/L; CVL * fub)
    #    Amass         -- total mass balance sum across all states (umol)
    # -------------------------------------------------------------------------
    Cc <- c_blood
    Cc_ngmL <- c_blood * mw
    Cliver <- c_liver
    Cliver_venous <- cv_liver
    c_blood_unbound <- c_blood * fu_serum
    c_liver_unbound <- c_liver * fu_serum
    c_liver_venous_unbound <- cv_liver * fu_serum
    Amass <- depot + a_gut + a_liver + a_slowly_perfused +
      a_rapidly_perfused + a_fat + a_blood + a_metabolized
  })
}
