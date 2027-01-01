Kuznetsov_2024_ac225dotadaratumumab_hetero_mouse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Augmented mechanistic PK/PD model of targeted",
    "alpha radionuclide therapy with 225Ac-DOTA-daratumumab (anti-CD38) in a",
    "disseminated human MM.1S multiple myeloma NSG mouse xenograft model",
    "accounting for intrapopulation cancer cell heterogeneity (Kuznetsov 2024,",
    "Supplementary Section S.4, Eq. S.14, Table S.2). Extends the homogeneous",
    "model by adding dynamic depletion of population proliferation rate rho(t)",
    "under radiation damage and linearly coupled radiosensitivity alpha(t),",
    "simultaneously fitting all five experimental 225Ac-DOTA-daratumumab dose",
    "cohorts (25-600 nCi). Uses the authors' non-singular damaged-cell receptor",
    "formulation dF = fFD * D and dA = fAD * D from 04-Impure-drug-Hetero.nb.",
    "Deterministic model with no IIV or residual error; amounts in pmol,",
    "plasma concentrations in nmol/L, time in days, and cell counts in 10^7 cells.",
    sep = " "
  )
  reference <- paste(
    "Kuznetsov M, Adhikarla V, Caserta E, Wang X, Shively JE, Pichiorri F,",
    "Rockne RC. Mathematical Modeling Unveils Optimization Strategies for",
    "Targeted Radionuclide Therapy of Blood Cancers. Cancer Res Commun.",
    "2024;4(11):2955-2967. doi:10.1158/2767-9764.CRC-24-0306.",
    "PMID: 39466073; PMCID: PMC11562018.",
    "Heterogeneous cancer cell augmentation: Supplementary Section S.4,",
    "Eq. S.14, Table S.2, and notebook 04-Impure-drug-Hetero.nb.",
    "Experimental mouse xenograft data from Minnix M, et al. J Nucl Med.",
    "2021;62(6):795-801.",
    sep = " "
  )
  vignette <- "Kuznetsov_2024_ac225dotadaratumumab_mouse_qsp"
  dosing <- c("central", "inert_antibody")
  units <- list(time = "day", dosing = "pmol", concentration = "nmol/L")

  paper_specific_compartments <- c(
    "inert_antibody",
    "active_fragment",
    "viable_cells",
    "damaged_cells",
    "f_receptor_viable_unbound",
    "f_active_viable",
    "d_receptor_damaged_unbound",
    "d_active_damaged",
    "tumor_growth_rate",
    "cum_blood_decay"
  )

  paper_specific_parameters <- c(
    "receptor_per_tumor",
    "lesion_volume_per_tumor",
    "weight_unanchored",
    "k_heterogeneity",
    "eta_impurity"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "225Ac-DOTA-daratumumab (active radioconjugate)",
      units = "pmol",
      specimen = "plasma",
      verified = TRUE
    ),
    inert_antibody = list(
      analyte = "unlabeled and decayed daratumumab",
      units = "pmol",
      specimen = "plasma",
      verified = TRUE
    ),
    active_fragment = list(
      analyte = "225Ac-labeled daratumumab fragments",
      units = "pmol",
      specimen = "plasma",
      verified = TRUE
    ),
    viable_cells = list(
      analyte = "viable MM.1S multiple myeloma cells",
      units = "10^7 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells = list(
      analyte = "radiation-damaged MM.1S multiple myeloma cells",
      units = "10^7 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    f_receptor_viable_unbound = list(
      analyte = "fraction of free CD38 receptors on viable cancer cells",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    f_active_viable = list(
      analyte = "fraction of active 225Ac-bound CD38 receptors on viable cancer cells",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    d_receptor_damaged_unbound = list(
      analyte = "damaged-cell-weighted free CD38 receptors (fFD * D)",
      units = "10^7 cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    d_active_damaged = list(
      analyte = "damaged-cell-weighted active CD38 receptors (fAD * D)",
      units = "10^7 cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_growth_rate = list(
      analyte = "dynamic cancer cell population proliferation rate rho(t)",
      units = "1/day",
      specimen = "not applicable",
      verified = TRUE
    ),
    cum_blood_decay = list(
      analyte = "cumulative unanchored 225Ac decays in blood",
      units = "pmol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (NSG, NOD.Cg-PrkdcscidIl2rgtm1Wjl/SzJ, human MM.1S multiple myeloma xenograft)",
    n_subjects = 38L,
    n_studies = 1L,
    age_range = "6-10 weeks",
    disease_state = "disseminated GFP-luciferase-positive human MM.1S multiple myeloma xenograft (5e6 cells IV, randomized 9 days post-inoculation)",
    dose_range = "Single IV dose of saline (n=8), 22.2 kBq (600 nCi) 225Ac-DOTA-trastuzumab (n=4), or 0.925, 1.85, 3.7, 11.1, or 22.2 kBq (25, 50, 100, 300, or 600 nCi) 225Ac-DOTA-daratumumab (n=6, 6, 6, 4, 4), each made up to 30 ug total antibody (~202.7 pmol); simulation studies also evaluate pure radioconjugates (eta = 0) and 1.85 kBq/ug labeling ratio (eta = 1780)",
    regions = "USA (City of Hope, Duarte, CA)",
    notes = "Four heterogeneity parameters (kD, rhom, alpha0, alpham) were simultaneously fitted to bioluminescence imaging (BLI) time-courses of all five 225Ac-DOTA-daratumumab dose cohorts (25-600 nCi; Supplementary Fig. S.19, Table S.2), with rho0 = 0.34/day, omega = 0.05/day, kf = 0.05, and literature PK/receptor parameters carried from the homogeneous model (Table 1). Deterministic model; no IIV or residual-error variance was estimated."
  )

  ini({
    # Literature parameters (Table 1, 'Estimated from literature')
    kdecay_physical <- fixed(0.07); label("225Ac physical decay rate constant, lambda (1/day)") # Table 1: lambda = 0.07/day, half-life ~9.9 days (ref. 26)
    lkon <- fixed(log(11.15)); label("Daratumumab-CD38 irreversible association rate constant, kon (L/(nmol*day))") # Table 1: kon = 11.15 (1.3e5 M^-1 s^-1, ref. 32)
    lkel <- fixed(log(0.1)); label("Intact antibody plasma clearance rate constant, kappa_c (1/day)") # Table 1: kappa_c = 0.1/day (range 0.04-0.28, ref. 33)
    lkel_fragment <- fixed(log(1)); label("Antibody fragment plasma clearance rate constant, kappa_p (1/day)") # Table 1: kappa_p = 1/day (range 0.4-4)
    receptor_per_tumor <- fixed(2.1); label("Amount of CD38 receptors per 10^7 cancer cells, gamma (pmol)") # Table 1: gamma = 2.1 pmol per 10^7 cells (range 0.13-10, refs. 34-36)
    lvc <- fixed(log(1)); label("Plasma volume of drug distribution, V (mL)") # Table 1: V = 1 mL (range 0.75-1.5 mL)
    lesion_volume_per_tumor <- fixed(0.015); label("Lesion volume occupied by 10^7 cancer cells, nu (mL)") # Table 1: nu = 0.015 mL (ref. 37)
    frac_self_damage <- fixed(0.3); label("Relative significance of self-damage vs cross-fire irradiation, ks (fraction)") # Table 1: ks = 0.3 (range 0-1)

    # Parameters carried from homogeneous model fits (Table 1 & Table S.2)
    ltumor_exp_growth <- fixed(log(0.34)); label("Initial and maximum cancer cell proliferation rate constant, rho0, transferred from homogeneous fit (1/day)") # Table S.2: rho0 = 0.34/day (range 0.15-0.7)
    lkdeath <- fixed(log(0.05)); label("Damaged cancer cell death rate constant, omega, transferred from homogeneous fit (1/day)") # Table 1 & 04-Impure-drug-Hetero.nb: omega = 0.05/day
    weight_unanchored <- fixed(0.05); label("Relative significance of unanchored nuclide decays in blood, kf, transferred from homogeneous fit (unitless)") # Table 1 & 04-Impure-drug-Hetero.nb: kf = 0.05

    # Heterogeneity parameters estimated simultaneously across all five daratumumab cohorts (Table S.2, Supp S.4.1)
    k_heterogeneity <- 0.6; label("Sensitivity of population proliferation rate and radiosensitivity to radiation, kD (unitless)") # Table S.2: kD = 0.6 (range 0.1-1.5)
    ltumor_exp_growth_min <- log(0.2); label("Minimum cancer cell proliferation rate constant, rhom (1/day)") # Table S.2: rhom = 0.2/day (range 0.05-min(0.25, rho0))
    radiosensitivity_linear_init <- 2400; label("Initial and maximum cancer cell radiosensitivity, alpha0 (L/nmol)") # Table S.2: alpha0 = 2400 nM^-1 (range 500-4000)
    radiosensitivity_linear_min <- 90; label("Minimum cancer cell radiosensitivity, alpham (L/nmol)") # Table S.2: alpham = 90 nM^-1 (range 20-400)

    # Initial condition and drug-formulation parameters (Table 1)
    tumor0 <- fixed(3); label("Initial number of viable cancer cells at first injection, N0 (10^7 cells)") # Table 1: N0 = 3 x 10^7 cells (range 1-10)
    eta_impurity <- fixed(1780); label("Coefficient of drug impurity, ratio of inert to active antibodies, eta (unitless)") # Table 1 & Supp S.4.3: eta = 1780 at 1.85 kBq/ug (set to 0 for pure radioconjugate)
  })

  model({
    # 1. Structural parameters
    kon <- exp(lkon)
    kel <- exp(lkel)
    kel_fragment <- exp(lkel_fragment)
    vc <- exp(lvc)
    tumor_exp_growth_init <- exp(ltumor_exp_growth)
    tumor_exp_growth_min <- exp(ltumor_exp_growth_min)
    kdeath <- exp(lkdeath)

    # 2. Plasma concentrations (pmol / mL = nmol/L)
    Cc <- central / vc
    Cc_inert <- inert_antibody / vc
    Cc_fragment <- active_fragment / vc

    # 3. Dynamic radiosensitivity alpha(t) coupled to rho(t) (Eq. S.14)
    alpha_radiosens <- (tumor_growth_rate - tumor_exp_growth_min) /
      (tumor_exp_growth_init - tumor_exp_growth_min) *
      (radiosensitivity_linear_init - radiosensitivity_linear_min) + radiosensitivity_linear_min

    # 4. Total alive cancer cells (10^7 cells) and radiation damage rate (1/day)
    total_cells <- viable_cells + damaged_cells
    total_cells_safe <- max(total_cells, 1e-30)
    rd <- alpha_radiosens * (
      frac_self_damage * kdecay_physical * receptor_per_tumor * f_active_viable / lesion_volume_per_tumor +
        (1 - frac_self_damage) * kdecay_physical * receptor_per_tumor *
          (f_active_viable * viable_cells + d_active_damaged) /
          (lesion_volume_per_tumor * total_cells_safe) +
        weight_unanchored * kdecay_physical * (Cc + Cc_fragment)
    )

    # 5. ODE system (Eq. S.14 & 04-Impure-drug-Hetero.nb FullSystemSolutionHetMD)
    binding_sink <- kon * (receptor_per_tumor / vc) * (f_receptor_viable_unbound * viable_cells + d_receptor_damaged_unbound)

    d/dt(central) <- -kdecay_physical * central - binding_sink * central - kel * central
    d/dt(inert_antibody) <- kdecay_physical * central - binding_sink * inert_antibody - kel * inert_antibody
    d/dt(active_fragment) <- kdeath * receptor_per_tumor * d_active_damaged -
      kdecay_physical * active_fragment - kel_fragment * active_fragment

    d/dt(viable_cells) <- tumor_growth_rate * viable_cells - rd * viable_cells
    d/dt(damaged_cells) <- rd * viable_cells - kdeath * damaged_cells

    d/dt(f_receptor_viable_unbound) <- (1 - f_receptor_viable_unbound) * tumor_growth_rate - kon * (Cc + Cc_inert) * f_receptor_viable_unbound
    d/dt(f_active_viable) <- kon * Cc * f_receptor_viable_unbound - (kdecay_physical + tumor_growth_rate) * f_active_viable

    d/dt(d_receptor_damaged_unbound) <- rd * f_receptor_viable_unbound * viable_cells -
      kon * (Cc + Cc_inert) * d_receptor_damaged_unbound - kdeath * d_receptor_damaged_unbound
    d/dt(d_active_damaged) <- rd * f_active_viable * viable_cells +
      kon * Cc * d_receptor_damaged_unbound - (kdecay_physical + kdeath) * d_active_damaged

    # Dynamic population proliferation rate depletion under radiation damage (Eq. S.14)
    rho_ratio <- max(tumor_growth_rate / tumor_exp_growth_min, 1)
    d/dt(tumor_growth_rate) <- -k_heterogeneity * tumor_growth_rate * log(rho_ratio) * rd

    # Cumulative unanchored 225Ac decays in blood (pmol; lethal threshold Ablcr = 0.0175 pmol = 230 nCi*day)
    d/dt(cum_blood_decay) <- kdecay_physical * (central + active_fragment)

    # 6. Initial conditions and co-injected inert antibody scaling
    viable_cells(0) <- tumor0
    f_receptor_viable_unbound(0) <- 1
    tumor_growth_rate(0) <- tumor_exp_growth_init
    f(inert_antibody) <- eta_impurity

    # 7. Derived receptor fractions
    if (damaged_cells > 1e-15) {
      f_receptor_damaged_unbound <- d_receptor_damaged_unbound / damaged_cells
      f_active_damaged <- d_active_damaged / damaged_cells
    } else {
      f_receptor_damaged_unbound <- 1
      f_active_damaged <- 0
    }
    f_inert_viable <- 1 - f_receptor_viable_unbound - f_active_viable
    f_inert_damaged <- 1 - f_receptor_damaged_unbound - f_active_damaged

    # Deterministic QSP model: no IIV and no residual error model reported.
  })
}
