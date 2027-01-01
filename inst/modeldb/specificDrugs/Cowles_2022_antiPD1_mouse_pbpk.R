Cowles_2022_antiPD1_mouse_pbpk <- function() {
  description <- paste(
    "PBPK (minimal two-compartment). Preclinical (mouse, female C57BL/6NTac,",
    "MC38 subcutaneous adenocarcinoma). Mechanistic two-compartment",
    "physiologically based pharmacokinetic and tumor PD-1 target-engagement",
    "model for a panel of affinity-engineered monovalent murine anti-PD-1",
    "monoclonal antibodies (29F.1A12 lineage, mIgG2c LALA-PG, 100 kDa; KD",
    "ranging from 19 pM to 15.9 nM; default parameters set to parental 29F",
    "Octet KD = 0.296 nM at the nominal baseline kon = 1e5 1/(M*s)). Couples",
    "plasma disposition, Krogh-cylinder transcapillary diffusion into tumor",
    "interstitial space, reversible mAb binding to cell-surface PD-1, receptor",
    "internalization and logistic regrowth, and competing endogenous PD-1:PD-L1",
    "binding (Cowles 2022 mAbs). Deterministic forward-simulation model; no",
    "between-subject variability or residual-error model.",
    sep = " "
  )
  reference <- paste(
    "Cowles SC, Sheen A, Santollani L, Lutz EA, Lax BM, Palmeri JR,",
    "Freeman GJ, Wittrup KD (2022). An affinity threshold for maximum",
    "efficacy in anti-PD-1 immunotherapy. mAbs 14(1):2088454.",
    "doi:10.1080/19420862.2022.2088454. PMID 35924382. PMCID PMC9354768.",
    "Correction: mAbs 2024;16(1):2364972, doi:10.1080/19420862.2024.2364972",
    "(Figure 1a CDRH1 sequence only; no model equations or parameters changed).",
    "ODEs and parameters: Supplemental Files.docx Supplementary Tables 1-3,",
    "reconciled against published simulation outputs in",
    "Cowles_Source_Data_rev.xlsx (Figures 3-5 and Supplemental Figure 9).",
    sep = " "
  )
  vignette <- "Cowles_2022_antiPD1_mouse_pbpk"

  # Bolus doses (e.g., 100 ug = 1 nmol for a 100 kDa monovalent antibody) enter
  # the central blood compartment directly as an instantaneous bolus (Figure 3a:
  # IP bolus mapped directly to plasma C0 = Dose / V_blood). Working units are
  # seconds, nmol (central amount), and nM (tumor species concentrations).
  paper_specific_parameters <- c(
    "r_cap",
    "k_clear_fast",
    "k_clear_slow",
    "pd1_ss",
    "k_growth_pd1",
    "pdl1_ss",
    "permeability_vascular_antibody"
  )

  units <- list(
    time = "s",
    dosing = "nmol",
    concentration = "nM"
  )

  # Endogenous tumor PD-1:PD-L1 complex and free PD-L1 ligand are paper-specific
  # mechanistic states alongside canonical central, is_tumor, target (free PD-1)
  # and complex (mAb-bound PD-1).
  paper_specific_compartments <- c("pd1_pdl1", "pdl1")

  compartmentData <- list(
    central = list(
      analyte = "anti-PD-1 monovalent mAb (29F.1A12 lineage)",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    is_tumor = list(
      analyte = "free anti-PD-1 monovalent mAb (total-tumor concentration)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    complex = list(
      analyte = "PD-1:anti-PD-1 mAb complex (total-tumor concentration)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target = list(
      analyte = "free PD-1 receptor (total-tumor concentration)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    pd1_pdl1 = list(
      analyte = "endogenous PD-1:PD-L1 complex",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    pdl1 = list(
      analyte = "free endogenous PD-L1 ligand",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (female C57BL/6NTac, MC38 subcutaneous flank adenocarcinoma; plus non-tumor-bearing C57BL/6 PK control)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6-8 weeks at tumor inoculation",
    sex_female_pct = 100,
    disease_state = "Established subcutaneous MC38 colon adenocarcinoma (1e6 cells inoculated Day 0; ~50 mm^3 / ~100 uL at treatment initiation Day 6)",
    dose_range = paste(
      "In vivo PK: IV retro-orbital single dose (n = 3-7 mice/group, Fig 2c & Fig S8).",
      "In vivo efficacy (n = 10-15/group): 10, 50, 100, 134.5 (135), or 600 ug IP",
      "every 3 or 7 days starting Day 6 (for 100 kDa monovalent mAb, 100 ug = 1 nmol,",
      "giving initial plasma concentration 500 nM in V_blood = 2 mL; Fig 3b, Figs 4-5)."
    ),
    regions = "USA (Massachusetts Institute of Technology; Taconic mice)",
    notes = paste(
      "Deterministic mechanistic PBPK/target-engagement model solved in MATLAB R2019b",
      "(ode15s). Clearance and internalization rates were experimentally determined",
      "across the monovalent panel (29FeL2, 29FeL1, 29F, 29Fe1.3, 29Fe2.13) and",
      "parental bivalent 29F (Fig 2); tumor geometry and PD-1/PD-L1 parameters were",
      "taken from literature (Supplementary Table 1, refs 30, 33, 56-63)."
    )
  )

  ini({
    # =========================================================================
    # Physiological and tumor geometry parameters (Supplementary Table 1)
    # =========================================================================
    v_blood   <- fixed(2);    label("Mouse blood volume V_blood (mL)")                                # Sup Table 1: ~2 mL (refs 56, 57)
    v_tumor   <- fixed(100);  label("MC38 tumor volume V_tumor (uL)")                                 # Sup Table 1: ~100 uL (refs 56, 57)
    r_cap     <- fixed(8);    label("Average tumor capillary radius R_cap (um)")                      # Sup Table 1: 8 um, range 5-15 um (ref 58)
    r_krogh   <- fixed(75);   label("Krogh cylinder tissue radius R_krogh (um)")                      # Sup Table 1: 75 um, range 20-150 um (ref 58)
    void_frac <- fixed(0.24); label("Tumor interstitial void fraction epsilon (unitless)")            # Sup Table 1: 0.24 (refs 33, 56)
    permeability_vascular_antibody    <- fixed(3e-9); label("Tumor capillary permeability P (m/s)")                           # Sup Table 1: 3 x 10^-9 m/s (ref 58)

    # =========================================================================
    # Experimentally determined antibody PK, binding, and internalization
    # (Supplementary Table 1 and Main Paper Table 1)
    # =========================================================================
    k_clear_fast <- fixed(3.089e-5); label("Fast plasma clearance rate constant k_clear,fast (1/s)")  # Sup Table 1: 3.089 x 10^-5 1/s (median from Fig 2c)
    k_clear_slow <- fixed(1.964e-6); label("Slow plasma clearance rate constant k_clear,slow (1/s)")  # Sup Table 1: 1.964 x 10^-6 1/s (median from Fig 2c)
    # Weighting fraction combining fast and slow clearance rates into the
    # effective plasma elimination rate k_clear = frac_fast*k_clear_fast +
    # (1 - frac_fast)*k_clear_slow = 7.7492e-6 1/s. Not printed in Sup Table 3
    # (which sums the two rates unweighted), but uniquely determined to 4 sig
    # figs by Cowles_Source_Data_rev.xlsx Figure 3 (reproducing all 4 trough
    # plasma concentrations 67.15, 76.60, 77.97, 78.18 nM within 0.0002 nM).
    frac_fast    <- fixed(0.2);      label("Fast-phase clearance weight; from Fig 3 Source Data (fraction)") # Reconciled from Cowles_Source_Data_rev.xlsx Fig 3
    kon          <- fixed(1e5);      label("Antibody-PD-1 association rate constant k_on (1/(M*s))")  # Sup Table 1 range 1e4-1e6; Fig 3/4/5/S9 baseline 1e5 1/(M*s)
    koff         <- fixed(2.96e-5);  label("Antibody-PD-1 dissociation rate constant k_off (1/s)")    # Parental 29F Octet KD = 0.296 nM (Table 1) at kon = 1e5 1/(M*s)
    kint         <- fixed(1.236e-5); label("Internalization rate of free and mAb-bound PD-1 k_int (1/s)") # Sup Table 1: 1.236 x 10^-5 1/s (median from Fig 2a)

    # =========================================================================
    # Literature-based PD-1 and PD-L1 target parameters (Sup Tables 1 and 2)
    # =========================================================================
    pd1_ss       <- fixed(7.141e-11); label("Peak steady-state tumor PD-1 concentration PD1_SS (M)")  # Sup Table 1: 7.141 x 10^-11 M (ref 30)
    k_growth_pd1 <- fixed(1);         label("Logistic growth rate constant of tumor PD-1 (1/s)")      # Sup Table 3: implicit multiplier 1 1/s (confirmed by Fig 3 Source Data)
    pdl1_ss      <- fixed(9.091e-11); label("Steady-state tumor PD-L1 concentration PDL1_SS (M)")     # Sup Table 1: 9.091 x 10^-11 M (refs 59, 60)
    kd_pdl1      <- fixed(4e-6);      label("Equilibrium dissociation constant of PD-L1 for PD-1 K_D,PD-L1 (M)") # Sup Table 1: 4 x 10^-6 M (ref 61)
    koff_pdl1    <- fixed(0.5);       label("Dissociation rate constant of PD-L1 from PD-1 k_off,PD-L1 (1/s)") # Sup Table 1: 0.5 1/s (ref 62)
    kint_pdl1    <- fixed(2.561e-5);  label("Internalization rate constant of PD-L1 k_int,PD-L1 (1/s)") # Sup Table 1: 2.561 x 10^-5 1/s (ref 63)

    # Initial-condition fractions at t = 0 (Supplementary Table 2 Notes & Fig 3 Source Data)
    frac_pd1_init       <- fixed(0.1);  label("Initial total tumor PD-1 as fraction of PD1_SS (fraction)")       # Sup Table 2 Notes: 10% of steady-state value
    frac_pd1_init_bound <- fixed(0.95); label("Initial fraction of tumor PD-1 bound to PD-L1 (fraction)")        # Sup Table 2 Notes: 95% bound by PD-L1 at t = 0
  })

  model({
    # -------------------------------------------------------------------------
    # 1. Unit conversions to consistent working units (s, L, m, nmol, nM)
    # -------------------------------------------------------------------------
    v_blood_l <- v_blood * 1e-3
    v_tumor_l <- v_tumor * 1e-6
    r_cap_m   <- r_cap * 1e-6
    r_krogh_m <- r_krogh * 1e-6

    # Krogh cylinder vascular permeability-surface rate constant (1/s):
    # S/V = 2 * R_cap / R_krogh^2; k_perm = P * (S/V) = 8.5333e-6 1/s
    k_perm <- 2 * permeability_vascular_antibody * r_cap_m / (r_krogh_m * r_krogh_m)

    # Effective plasma clearance rate constant (1/s)
    k_clear <- frac_fast * k_clear_fast + (1 - frac_fast) * k_clear_slow

    # Scale Molar quantities to nM (1 M = 1e9 nM) so ODE states stay well
    # above default solver absolute tolerances
    kon_nm       <- kon * 1e-9
    pd1_ss_nm    <- pd1_ss * 1e9
    pdl1_ss_nm   <- pdl1_ss * 1e9
    kd_pdl1_nm   <- kd_pdl1 * 1e9
    kon_pdl1_nm  <- koff_pdl1 / kd_pdl1_nm
    # Sup Table 1 Notes formula: k_syn,PDL1 = k_int,PD-L1 * PDL1_SS (2.328e-15 M/s
    # = 2.328e-6 nM/s; corrects the table cell typo 3.550e-6 M/s = PDL1_SS/k_int)
    ksyn_pdl1_nm <- kint_pdl1 * pdl1_ss_nm

    # -------------------------------------------------------------------------
    # 2. Initial conditions at t = 0 (Sup Table 2 Notes & Fig 3 Source Data)
    # -------------------------------------------------------------------------
    pd1_init_total <- frac_pd1_init * pd1_ss_nm
    target(0)    <- (1 - frac_pd1_init_bound) * pd1_init_total
    pd1_pdl1(0)  <- frac_pd1_init_bound * pd1_init_total
    pdl1(0)      <- pdl1_ss_nm - frac_pd1_init_bound * pd1_init_total

    # -------------------------------------------------------------------------
    # 3. Concentrations and binding fluxes
    # -------------------------------------------------------------------------
    Cc          <- central / v_blood_l
    Ctumor_unbound <- is_tumor / void_frac
    bind_mab    <- kon_nm * Ctumor_unbound * target
    bind_pdl1   <- kon_pdl1_nm * (target / void_frac) * pdl1
    pd1_total     <- target + complex

    # -------------------------------------------------------------------------
    # 4. Six-ODE system (Sup Table 3, reconciled with Fig 3 Source Data)
    # -------------------------------------------------------------------------
    # Plasma mAb amount (nmol); dividing by v_blood_l yields Sup Table 3 Eq 1
    d/dt(central) <- -k_clear * central +
      k_perm * (Ctumor_unbound - Cc) * v_tumor_l * void_frac

    # Tumor free mAb total concentration (nM); Sup Table 3 Eq 2 (with target factor)
    d/dt(is_tumor) <- k_perm * (Cc * void_frac - is_tumor) -
      bind_mab + koff * complex

    # Tumor mAb-bound PD-1 complex total concentration (nM); Sup Table 3 Eq 3
    d/dt(complex) <- bind_mab - koff * complex - kint * complex

    # Tumor free PD-1 total concentration (nM); Sup Table 3 Eq 4
    d/dt(target) <- -bind_mab + koff * complex - kint * target -
      bind_pdl1 + koff_pdl1 * pd1_pdl1 +
      k_growth_pd1 * pd1_total * (1 - pd1_total / pd1_ss_nm)

    # Tumor endogenous PD-1:PD-L1 complex concentration (nM); Sup Table 3 Eq 5
    d/dt(pd1_pdl1) <- bind_pdl1 - koff_pdl1 * pd1_pdl1

    # Tumor free PD-L1 concentration (nM); Sup Table 3 Eq 6
    d/dt(pdl1) <- -bind_pdl1 + koff_pdl1 * pd1_pdl1 -
      kint_pdl1 * pdl1 + ksyn_pdl1_nm

    # -------------------------------------------------------------------------
    # 5. Derived observables (Figure 3c-e and Figures 4-5)
    # -------------------------------------------------------------------------
    Cpd1_unbound     <- target / void_frac
    Cpd1_bound    <- complex / void_frac
    pd1_occupancy <- complex / (target + complex + pd1_pdl1)
  })
}
