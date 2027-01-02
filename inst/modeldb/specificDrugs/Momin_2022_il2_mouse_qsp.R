Momin_2022_il2_mouse_qsp <- function() {
  description <- paste(
    "QSP (preclinical, mouse). Mechanistic pharmacokinetic and target-engagement",
    "model of intratumorally injected collagen-binding interleukin-2 (IL-2)",
    "fusion proteins in subcutaneous B16F10 melanoma flank tumors in female",
    "C57BL/6 mice (Momin et al. 2022). Captures molecular-weight-dependent",
    "diffusive exchange across tumor capillaries via the Schmidt and Wittrup",
    "(2009) two-pore permeability and interstitial void-fraction relationships,",
    "molecular-weight-dependent systemic blood clearance, serum proteolysis,",
    "reversible binding of the fusion protein to intratumoral collagen and",
    "IL-2 receptor (IL-2R) including ternary collagen-drug-IL-2R complexes,",
    "IL-2R-mediated internalization, and logistic proliferation of IL-2R+",
    "immune cells. Deterministic mechanistic model with no IIV and no residual",
    "error; default biophysical inputs represent the lead construct",
    "LAIR-LAIR-MSAH464Q-IL2 (Mw = 137 kDa, Kd,col = 14 nM). Time in s,",
    "concentrations in M."
  )
  reference <- paste(
    "Momin N, Palmeri JR, Lutz EA, Jailkhani N, Mak H, Tabet A, Chinn MM,",
    "Kang BH, Spanoudaki V, Hynes RO, Wittrup KD. Maximizing response to",
    "intratumoral immunotherapy in mice by tuning local retention.",
    "Nat Commun. 2022;13:109. doi:10.1038/s41467-021-27390-6.",
    "Model variables, initial conditions, and ODEs: Supplementary Tables 1-3;",
    "published MATLAB implementation: doi:10.5281/zenodo.5546653",
    "(noormomin/Intratumoral-Immunotherapy-PK v1.0: Inputs.m, Momin2021.m,",
    "SchmidtPerm.m, SchmidtVoid.m). Two-pore permeability, void-fraction, and",
    "blood-clearance sub-models from Schmidt MM, Wittrup KD.",
    "Mol Cancer Ther. 2009;8(10):2861-2871. doi:10.1158/1535-7163.MCT-09-0195.",
    sep = " "
  )
  vignette <- "Momin_2022_il2_mouse_qsp"

  # Paper-mechanistic intratumoral states; `central` is canonical for the blood
  # compartment (`[L_blood]` / `Lesc`).
  paper_specific_compartments <- c(
    "tumor_unbound",
    "collagen",
    "complex_col",
    "complex_il2r",
    "complex_col_il2r",
    "il2r_internalized",
    "il2r"
  )

  paper_specific_parameters <- c(
    "col_turn_on",
    "lkprolif_il2r",
    "lconc_col0",
    "lconc_tumor0",
    "lconc_blood0",
    "lcells_il2r",
    "lrec_per_cell",
    "il2r_on"
  )

  units <- list(
    time = "s",
    dosing = paste(
      "M (initial intratumoral concentration conc_tumor0 = 1e-6 M and initial",
      "blood concentration conc_blood0 = 2.5e-8 M from a 0.1 nmol intratumoral",
      "injection in 20 uL with 10 uL held up in a 50 mm^3 tumor and 10 uL",
      "escaping immediately to 2 mL blood)",
      sep = " "
    ),
    concentration = "M"
  )

  compartmentData <- list(
    tumor_unbound = list(
      analyte = "IL-2 fusion protein (unbound)",
      units = "M",
      specimen = "tumor",
      verified = TRUE
    ),
    collagen = list(
      analyte = "collagen LAIR-binding sites (unbound)",
      units = "M",
      specimen = "tumor",
      verified = TRUE
    ),
    complex_col = list(
      analyte = "IL-2 fusion protein:collagen complex",
      units = "M",
      specimen = "tumor",
      verified = TRUE
    ),
    central = list(
      analyte = "IL-2 fusion protein",
      units = "M",
      specimen = "whole blood",
      verified = TRUE
    ),
    complex_il2r = list(
      analyte = "IL-2 fusion protein:IL-2R complex",
      units = "M",
      specimen = "tumor",
      verified = TRUE
    ),
    complex_col_il2r = list(
      analyte = "collagen:IL-2 fusion protein:IL-2R ternary complex",
      units = "M",
      specimen = "tumor",
      verified = TRUE
    ),
    il2r_internalized = list(
      analyte = "IL-2 fusion protein internalized via IL-2R (cumulative)",
      units = "M",
      specimen = "tumor",
      verified = TRUE
    ),
    il2r = list(
      analyte = "IL-2 receptor (unbound)",
      units = "M",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (female C57BL/6NTac, subcutaneous B16F10 melanoma flank tumor)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6-8 weeks at arrival",
    sex_female_pct = 100,
    disease_state = "established subcutaneous B16F10 melanoma flank tumors (~50 mm^3 in model; ~25 mm^2 area at treatment start day 6)",
    dose_range = "0.1 nmol intratumoral bolus in 20 uL sterile PBS (days 6 and 12 in efficacy studies; single dose in 72 h PET imaging and model simulations)",
    regions = "Preclinical (Massachusetts Institute of Technology, USA)",
    notes = paste(
      "Mechanistic QSP/PK model built from literature vascular-transport and",
      "IL-2R kinetic parameters plus measured B16F10 tumor collagen content",
      "(hydroxyproline assay, Supplementary Fig. 11 and Supplementary Table 2)",
      "and day-6 B16F10 immune-cell infiltration (flow cytometry,",
      "Supplementary Fig. 6 and Supplementary Table 2). Validated against",
      "in vivo survival (Fig. 1h-i, n = 7-10/group; Fig. 2d-e) and 89Zr-PET/CT",
      "biodistribution of five IL-2-free fusion proteins (Fig. 3, n = 4-5/group;",
      "Supplementary Figs. 13-16).",
      sep = " "
    )
  )

  ini({
    # Construct-specific biophysical inputs (override via ini() or rxSolve(params=)
    # to simulate other fusion proteins or sweep the Mw x Kd space of Fig. 2c).
    # Defaults: lead construct LAIR-LAIR-MSAH464Q-IL2.
    lmw <- fixed(log(137))
    label("Molecular weight of the IL-2 fusion protein Mw (kDa)") # Fig. 1e & Momin2021.m line 111 (LAIR-LAIR-MSAH464Q-IL2 = 137 kDa)
    lkd_col <- fixed(log(14e-9))
    label("Equilibrium dissociation constant for collagen binding Kd,col (M)") # Momin2021.m line 111 (14e-9 M; Fig. 1e reports 13 nM, Fig. 2c scatter uses 13.8e-9 M)

    # Tumor vascular geometry and compartment volumes
    lr_capillary <- fixed(log(8e-6))
    label("Average tumor capillary radius Rcap (m)") # Supp Table 1 (8 um) & Inputs.m line 56 (8E-6 m)
    lr_krogh <- fixed(log(75e-6))
    label("Average Krogh cylinder radius surrounding tumor capillary RKrogh (m)") # Supp Table 1 (75 um) & Inputs.m line 57 (75E-6 m)
    lv_tumor <- fixed(log(100e-6))
    label("Tumor volume in blood-exchange mass balance Vtumor (L)") # Momin2021.m line 619 (100E-6 L = 100 mm^3; Supp Table 1 lists 50 mm^3, see vignette Errata)
    lv_blood <- fixed(log(2e-3))
    label("Mouse blood volume Vblood (L)") # Supp Table 1 (~2 mL) & Momin2021.m line 619 (2E-3 L)

    # Collagen binding, degradation, and optional collagen turnover
    lkon_col <- fixed(log(1e5))
    label("Association rate constant for fusion protein and collagen kon,col (1/(M*s))") # Supp Table 1 & Inputs.m line 40 (1E5 1/M/s)
    lkdeg <- fixed(log(0.01 / 3600))
    label("First-order proteolysis rate constant in tumor and blood kdeg (1/s)") # Supp Table 1 (0.01 hr^-1) & Inputs.m line 48 (0.01/(60*60) 1/s)
    lthalf_col <- fixed(log(30 * 86400))
    label("Intratumoral collagen turnover half-life Th_C (s)") # Supp Fig. 10 caption (30 days) & Momin2021.m line 20 (Th_C = 30 days)
    col_turn_on <- fixed(0)
    label("Switch for drug uptake via collagen turnover A (0 = off, 1 = on) (unitless)") # Momin2021.m line 61 & 111 (A = 0 in primary model; A = 1 in Supp Fig. 10)

    # IL-2 / IL-2R binding, internalization, and IL-2R+ cell proliferation
    lkon_il2r <- fixed(log(1.26e6))
    label("Association rate constant for IL-2 and IL-2R kon,IL2R (1/(M*s))") # Supp Table 1 & Momin2021.m line 42 (1.26E6 1/M/s; Charych 2017)
    lkoff_il2r <- fixed(log(0.301))
    label("Dissociation rate constant for IL-2 and IL-2R koff,IL2R (1/s)") # Supp Table 1 & Momin2021.m line 43 (0.301 1/s; Charych 2017)
    lkint_il2r <- fixed(log(0.04 / 60))
    label("Internalization rate constant of IL-2R-bound fusion protein kint,IL2R (1/s)") # Momin2021.m line 44 (4E-2/60 1/s = 2.4 h^-1; Supp Table 1 prints 0.4 h^-1, see vignette Errata)
    lkprolif_il2r <- fixed(log(1 / 86400))
    label("Logistic proliferation rate constant of IL-2R+ immune cells kprolif,IL2R (1/s)") # Supp Table 1 (1 day^-1) & Inputs.m line 47 (1/(24*60*60) 1/s; Kosmrlj 2010)

    # Initial concentrations and tumor IL-2R+ cell abundance (Supplementary Table 2)
    lconc_col0 <- fixed(log(2e-7))
    label("Initial intratumoral collagen binding-site concentration [C]0 (M)") # Supp Table 2 & Momin2021.m line 28 (2E-7 M)
    lconc_tumor0 <- fixed(log(1e-6))
    label("Initial intratumoral fusion protein concentration [L]0 (M)") # Supp Table 2 & Momin2021.m line 26 (1E-6 M)
    lconc_blood0 <- fixed(log(2.5e-8))
    label("Initial blood fusion protein concentration [Lblood]0 (M)") # Supp Table 2 & Inputs.m line 28 (2.5E-8 M)
    lcells_il2r <- fixed(log(150e3))
    label("Baseline intratumoral IL-2R+ T and NK cell density (cells/mL)") # Supp Table 2 (150 x 10^3 cells/g at 1 g/mL) & Momin2021.m line 35 (150E3)
    lrec_per_cell <- fixed(log(1000))
    label("Baseline IL-2 receptors per IL-2R+ immune cell NR (receptors/cell)") # Supp Table 2 & Momin2021.m line 37 (1000)
    il2r_on <- fixed(1)
    label("Switch for intratumoral IL-2R receptor sink (0 = absent, 1 = present) (unitless)") # Momin2021.m line 33 (receptor = 1)
  })

  model({
    # 1. Back-transform fixed parameters
    mw <- exp(lmw)
    kd_col <- exp(lkd_col)
    r_capillary <- exp(lr_capillary)
    rkrogh <- exp(lr_krogh)
    vtumor <- exp(lv_tumor)
    vblood <- exp(lv_blood)

    kon_col <- exp(lkon_col)
    koff_col <- kon_col * kd_col
    kdeg <- exp(lkdeg)
    kturn_col <- log(2) / exp(lthalf_col)

    kon_il2r <- exp(lkon_il2r)
    koff_il2r <- exp(lkoff_il2r)
    kint_il2r <- exp(lkint_il2r)
    kprolif_il2r <- exp(lkprolif_il2r)

    conc_col0 <- exp(lconc_col0)
    conc_tumor0 <- exp(lconc_tumor0)
    conc_blood0 <- exp(lconc_blood0)
    cells_il2r <- exp(lcells_il2r)
    rec_per_cell <- exp(lrec_per_cell)

    # Initial IL-2R concentration in M (Inputs.m line 32: cells/mL * 1000 mL/L * NR / NA)
    conc_il2r0 <- il2r_on * cells_il2r * rec_per_cell * 1000 / 6.022e23

    # 2. Molecular-size-dependent transport (Inputs.m lines 53-63;
    #    SchmidtPerm.m; SchmidtVoid.m; Schmidt & Wittrup 2009)
    # Globular protein molecular radius in nm (Smilgies & Folta-Stogniew 2015)
    mol_r <- 10^(-0.31 + 0.43 * log10(mw))

    # Free diffusivity in solution estimate [cm^2/s] (SchmidtPerm.m line 36)
    d_solution <- 3e-6 / mol_r

    # Two-pore capillary wall permeability: small pore (R = 4.5 nm, fA/dx = 17.6 cm^-1)
    l_ps <- mol_r / 4.5
    ps_val_s <- 1
    if (l_ps < 0.6) {
      dpdf_ps <- (1 - 2.105 * l_ps + 2.0865 * l_ps^3 - 1.7068 * l_ps^5 + 0.72603 * l_ps^6) /
        (1 - 0.75857 * l_ps^5)
      sig_ps <- (1 - l_ps)^2
    } else if (l_ps <= 0.9) {
      # Nearest-neighbor Paine & Scherr (1975) lookup table (SchmidtPerm.m lines 14-29, 45-48)
      if (l_ps < 0.61) {
        ps_val_s <- 11.14580
      } else if (l_ps < 0.63) {
        ps_val_s <- 12.87453
      } else if (l_ps < 0.65) {
        ps_val_s <- 14.98751
      } else if (l_ps < 0.67) {
        ps_val_s <- 17.59862
      } else if (l_ps < 0.69) {
        ps_val_s <- 20.86550
      } else if (l_ps < 0.71) {
        ps_val_s <- 25.01092
      } else if (l_ps < 0.73) {
        ps_val_s <- 30.35733
      } else if (l_ps < 0.75) {
        ps_val_s <- 37.38467
      } else if (l_ps < 0.77) {
        ps_val_s <- 46.83132
      } else if (l_ps < 0.79) {
        ps_val_s <- 59.87967
      } else if (l_ps < 0.81) {
        ps_val_s <- 78.51925
      } else if (l_ps < 0.83) {
        ps_val_s <- 106.31670
      } else if (l_ps < 0.85) {
        ps_val_s <- 150.22684
      } else if (l_ps < 0.87) {
        ps_val_s <- 225.51931
      } else if (l_ps < 0.89) {
        ps_val_s <- 372.41035
      } else {
        ps_val_s <- 737.25652
      }
      dpdf_ps <- (1 - l_ps)^2 / ps_val_s
      sig_ps <- (1 - l_ps)^2
    } else {
      dpdf_ps <- 0
      sig_ps <- 0
    }

    # Two-pore capillary wall permeability: large pore (R = 500 nm, fA/dx = 0.65 cm^-1)
    l_pl <- mol_r / 500
    ps_val_l <- 1
    if (l_pl < 0.6) {
      dpdf_pl <- (1 - 2.105 * l_pl + 2.0865 * l_pl^3 - 1.7068 * l_pl^5 + 0.72603 * l_pl^6) /
        (1 - 0.75857 * l_pl^5)
      sig_pl <- (1 - l_pl)^2
    } else if (l_pl <= 0.9) {
      if (l_pl < 0.61) {
        ps_val_l <- 11.14580
      } else if (l_pl < 0.63) {
        ps_val_l <- 12.87453
      } else if (l_pl < 0.65) {
        ps_val_l <- 14.98751
      } else if (l_pl < 0.67) {
        ps_val_l <- 17.59862
      } else if (l_pl < 0.69) {
        ps_val_l <- 20.86550
      } else if (l_pl < 0.71) {
        ps_val_l <- 25.01092
      } else if (l_pl < 0.73) {
        ps_val_l <- 30.35733
      } else if (l_pl < 0.75) {
        ps_val_l <- 37.38467
      } else if (l_pl < 0.77) {
        ps_val_l <- 46.83132
      } else if (l_pl < 0.79) {
        ps_val_l <- 59.87967
      } else if (l_pl < 0.81) {
        ps_val_l <- 78.51925
      } else if (l_pl < 0.83) {
        ps_val_l <- 106.31670
      } else if (l_pl < 0.85) {
        ps_val_l <- 150.22684
      } else if (l_pl < 0.87) {
        ps_val_l <- 225.51931
      } else if (l_pl < 0.89) {
        ps_val_l <- 372.41035
      } else {
        ps_val_l <- 737.25652
      }
      dpdf_pl <- (1 - l_pl)^2 / ps_val_l
      sig_pl <- (1 - l_pl)^2
    } else {
      dpdf_pl <- 0
      sig_pl <- 0
    }

    # Total tumor capillary permeability in m/s (Inputs.m line 54: cm/s * 1e-2)
    perm_cap <- d_solution * (dpdf_ps * sig_ps * 17.6 + dpdf_pl * sig_pl * 0.65) * 1e-2

    # Interstitial void fraction (SchmidtVoid.m: Vi = 0.5, Rsmall = 13.8 nm [0.9],
    # Rlarge = 1000 nm [0.1])
    l_vs <- mol_r / 13.8
    l_vl <- mol_r / 1000
    sig_vs <- ifelse(l_vs <= 0.9, (1 - l_vs)^2, 0)
    sig_vl <- ifelse(l_vl <= 0.9, (1 - l_vl)^2, 0)
    eps_void <- 0.5 * (0.9 * sig_vs + 0.1 * sig_vl)

    # Krogh-cylinder vascular exchange rate constant (Inputs.m line 58: k3 = 2*P*Rcap/(Rk^2)/e)
    kesc <- 2 * perm_cap * r_capillary / (rkrogh^2 * eps_void)

    # Empirical size-dependent blood clearance rate [1/s] (Inputs.m line 63; Schmidt 2009)
    kclear <- exp(-3.3 + 4.9 / (1 + exp((log(mol_r) - 1.4) / 0.25))) / 3600

    # 3. Initial conditions (Supplementary Table 2; Inputs.m lines 26-36, 69)
    tumor_unbound(0) <- conc_tumor0
    collagen(0) <- conc_col0
    complex_col(0) <- 0
    central(0) <- conc_blood0
    complex_il2r(0) <- 0
    complex_col_il2r(0) <- 0
    il2r_internalized(0) <- 0
    il2r(0) <- conc_il2r0

    # 4. Reaction and proliferation fluxes (Momin2021.m lines 615-627)
    # Note: Momin2021.m line 627 scales every tumor-state derivative by (1 / eps_void),
    # whereas the blood-state derivative `central` is unscaled (dLesc * k5 / k5 = dLesc).
    r_total <- il2r + complex_il2r + complex_col_il2r
    r_cap <- conc_il2r0 * 10000
    if (r_cap > 0) {
      prolif_il2r <- kprolif_il2r * r_total * (1 - r_total / r_cap)
    } else {
      prolif_il2r <- 0
    }

    bind_col_unbound <- kon_col * collagen * tumor_unbound / eps_void - koff_col * complex_col
    bind_col_lr <- kon_col * collagen * complex_il2r / eps_void - koff_col * complex_col_il2r
    bind_il2r_unbound <- kon_il2r * il2r * tumor_unbound / eps_void - koff_il2r * complex_il2r
    bind_il2r_lc <- kon_il2r * il2r * complex_col / eps_void - koff_il2r * complex_col_il2r
    intern_il2r <- kint_il2r * complex_il2r
    col_deg_lc <- kturn_col * col_turn_on * complex_col

    # 5. ODE system (Momin2021.m lines 615-627; Supplementary Table 3)
    d/dt(tumor_unbound) <- (
      -bind_col_unbound - bind_il2r_unbound +
        kesc * eps_void * (central - tumor_unbound) -
        kdeg * tumor_unbound
    ) / eps_void
    d/dt(collagen) <- (-bind_col_unbound - bind_col_lr + col_deg_lc) / eps_void
    d/dt(complex_col) <- (bind_col_unbound - bind_il2r_lc - col_deg_lc) / eps_void
    d/dt(central) <- kesc * eps_void * (tumor_unbound / eps_void - central) *
      (vtumor * eps_void / vblood) - (kclear + kdeg) * central
    d/dt(complex_il2r) <- (bind_il2r_unbound - bind_col_lr - intern_il2r) / eps_void
    d/dt(complex_col_il2r) <- (bind_il2r_lc + bind_col_lr) / eps_void
    d/dt(il2r_internalized) <- intern_il2r / eps_void
    d/dt(il2r) <- (intern_il2r + prolif_il2r - bind_il2r_unbound - bind_il2r_lc) / eps_void

    # 6. Observations and derived pharmacodynamic activity (Eq. 2; Momin2021.m lines 126, 574-599)
    Cc <- central
    Ctumor <- tumor_unbound + complex_col + complex_il2r + complex_col_il2r
    ec50_il2r <- koff_il2r / kon_il2r
    frac_activity <- 1 / (1 + ec50_il2r / Ctumor)
    frac_activity_blood <- 1 / (1 + ec50_il2r / central)
  })
}
