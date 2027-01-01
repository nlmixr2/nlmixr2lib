Kuznetsov_2024_ac225dotadaratumumab_mouse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Mechanistic PK/PD model of targeted alpha",
    "radionuclide therapy with 225Ac-DOTA-daratumumab (anti-CD38) in a",
    "disseminated human MM.1S multiple myeloma NSG mouse xenograft model",
    "(homogeneous cancer cell population; Kuznetsov 2024, Table 1).",
    "Tracks active and inert (unlabeled plus decayed) antibodies and active",
    "antibody fragments in plasma, irreversible binding to free CD38 receptors",
    "on viable and radiation-damaged cancer cells (using the authors'",
    "non-singular damaged-cell receptor formulation dF = fFD * D and",
    "dA = fAD * D from the published Mathematica code), three radiation",
    "damage mechanisms (self-damage, cross-fire, and unanchored blood decays),",
    "and cumulative toxic decays in blood. Deterministic model with no IIV or",
    "residual error; amounts in pmol, plasma concentrations in nmol/L, time",
    "in days, and cell counts in units of 10^7 cells.",
    sep = " "
  )
  reference <- paste(
    "Kuznetsov M, Adhikarla V, Caserta E, Wang X, Shively JE, Pichiorri F,",
    "Rockne RC. Mathematical Modeling Unveils Optimization Strategies for",
    "Targeted Radionuclide Therapy of Blood Cancers. Cancer Res Commun.",
    "2024;4(11):2955-2967. doi:10.1158/2767-9764.CRC-24-0306.",
    "PMID: 39466073; PMCID: PMC11562018.",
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
    "cum_blood_decay"
  )

  paper_specific_parameters <- c("receptor_per_tumor", "lesion_volume_per_tumor", "weight_unanchored", "eta_impurity")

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
    dose_range = "Single IV dose of saline (n=8), 22.2 kBq (600 nCi) 225Ac-DOTA-trastuzumab (n=4), or 0.925, 1.85, 3.7, 11.1, or 22.2 kBq (25, 50, 100, 300, or 600 nCi) 225Ac-DOTA-daratumumab (n=6, 6, 6, 4, 4), each made up to 30 ug total antibody (~202.7 pmol); simulation studies also evaluate pure radioconjugates (eta = 0) and 1.85 kBq/ug labeling ratio (eta = 1780) in single- and multi-dose schedules",
    regions = "USA (City of Hope, Duarte, CA)",
    notes = "Preclinical experimental dataset originally reported in Minnix et al. 2021 (ref. 10) and reproduced in Supplementary Fig. S.1 and notebook 01-Fitting-data.nb (38 mice across 7 arms). Eight parameters were obtained from literature and four (rho, omega, alpha, kf) were estimated from bioluminescence imaging (BLI) data via least-squares minimization on log10 radiance; no IIV or residual-error variance was estimated. Virtual population analyses sweep parameters across physiological ranges in Table 1."
  )

  ini({
    # Literature parameters (Table 1, 'Estimated from literature')
    kdecay_physical <- fixed(0.07); label("225Ac physical decay rate constant, lambda (1/day)") # Table 1: lambda = 0.07/day, half-life ~9.9 days (ref. 26)
    lkon <- fixed(log(11.15)); label("Daratumumab-CD38 irreversible association rate constant, kon (L/(nmol*day))") # Table 1: kon = 11.15 (1.3e5 M^-1 s^-1, ref. 32)
    lkel <- fixed(log(0.1)); label("Intact antibody plasma clearance rate constant, kappa_c (1/day)") # Table 1: kappa_c = 0.1/day (range 0.04-0.28, half-life ~6.9 days, ref. 33)
    lkel_fragment <- fixed(log(1)); label("Antibody fragment plasma clearance rate constant, kappa_p (1/day)") # Table 1: kappa_p = 1/day (range 0.4-4, half-life ~16.6 h)
    receptor_per_tumor <- fixed(2.1); label("Amount of CD38 receptors per 10^7 cancer cells, gamma (pmol)") # Table 1: gamma = 2.1 pmol per 10^7 cells (range 0.13-10, ~126,000/cell, refs. 34-36)
    lvc <- fixed(log(1)); label("Plasma volume of drug distribution, V (mL)") # Table 1: V = 1 mL (range 0.75-1.5 mL, Supplement Section S.1.2.1)
    lesion_volume_per_tumor <- fixed(0.015); label("Lesion volume occupied by 10^7 cancer cells, nu (mL)") # Table 1: nu = 0.015 mL (ref. 37, Supplement Section S.1.2.1)
    frac_self_damage <- fixed(0.3); label("Relative significance of self-damage vs cross-fire irradiation, ks (fraction)") # Table 1: ks = 0.3 (range 0-1)

    # Parameters estimated from experimental data (Table 1, 'Estimated from our experimental data (10)')
    ltumor_exp_growth <- log(0.34); label("Viable cancer cell proliferation rate constant, rho (1/day)") # Table 1 & Supp S.1.2.3 Fig. S.2: rho = 0.34/day (range 0.15-0.7, doubling time ~2 days)
    lkdeath <- log(0.05); label("Damaged cancer cell death rate constant, omega (1/day)") # Table 1 & Supp S.1.2.5 Fig. S.4: omega = 0.05/day (range 0.005-0.5)
    radiosensitivity_linear <- 500; label("Cancer cell radiosensitivity, alpha (L/nmol)") # Table 1 & Supp S.1.2.5 Fig. S.5: basic alpha = 500 nM^-1 (~0.2 Gy^-1, range 50-5000)
    weight_unanchored <- 0.05; label("Relative significance of unanchored nuclide decays in blood, kf (unitless)") # Table 1 & Supp S.1.2.4-S.1.2.5 Fig. S.3: kf = 150/3000 = 0.05 (range 0.01-0.25)

    # Initial condition and drug-formulation parameters (Table 1, 'Initial conditions and treatment')
    tumor0 <- fixed(3); label("Initial number of viable cancer cells at first injection, N0 (10^7 cells)") # Table 1 & Supp S.1.2.3: N0 = 3 x 10^7 cells (range 1-10)
    eta_impurity <- fixed(1780); label("Coefficient of drug impurity, ratio of inert to active antibodies, eta (unitless)") # Table 1 & Supp S.1.2.2: eta = 1780 at 1.85 kBq/ug labeling ratio (set to 0 for pure radioconjugate)
  })

  model({
    # 1. Structural parameters
    kon <- exp(lkon)
    kel <- exp(lkel)
    kel_fragment <- exp(lkel_fragment)
    vc <- exp(lvc)
    tumor_exp_growth <- exp(ltumor_exp_growth)
    kdeath <- exp(lkdeath)

    # 2. Plasma concentrations (pmol / mL = nmol/L)
    Cc <- central / vc
    Cc_inert <- inert_antibody / vc
    Cc_fragment <- active_fragment / vc

    # 3. Total alive cancer cells (10^7 cells) and radiation damage rate (1/day)
    # Main text Mathematical model; authors' code 02-Pure-drug.nb (dA = fAD * D)
    total_cells <- viable_cells + damaged_cells
    total_cells_safe <- max(total_cells, 1e-30)
    rd <- radiosensitivity_linear * (
      frac_self_damage * kdecay_physical * receptor_per_tumor * f_active_viable / lesion_volume_per_tumor +
        (1 - frac_self_damage) * kdecay_physical * receptor_per_tumor *
          (f_active_viable * viable_cells + d_active_damaged) /
          (lesion_volume_per_tumor * total_cells_safe) +
        weight_unanchored * kdecay_physical * (Cc + Cc_fragment)
    )

    # 4. ODE system (Main text equations multiplied by V for amount states;
    #    non-singular damaged-cell receptor equations dF = fFD * D, dA = fAD * D
    #    from Supplement Section S.1.1 p. 2 and 02-Pure-drug.nb)
    binding_sink <- kon * (receptor_per_tumor / vc) * (f_receptor_viable_unbound * viable_cells + d_receptor_damaged_unbound)

    d/dt(central) <- -kdecay_physical * central - binding_sink * central - kel * central
    d/dt(inert_antibody) <- kdecay_physical * central - binding_sink * inert_antibody - kel * inert_antibody
    d/dt(active_fragment) <- kdeath * receptor_per_tumor * d_active_damaged -
      kdecay_physical * active_fragment - kel_fragment * active_fragment

    d/dt(viable_cells) <- tumor_exp_growth * viable_cells - rd * viable_cells
    d/dt(damaged_cells) <- rd * viable_cells - kdeath * damaged_cells

    d/dt(f_receptor_viable_unbound) <- (1 - f_receptor_viable_unbound) * tumor_exp_growth - kon * (Cc + Cc_inert) * f_receptor_viable_unbound
    d/dt(f_active_viable) <- kon * Cc * f_receptor_viable_unbound - (kdecay_physical + tumor_exp_growth) * f_active_viable

    d/dt(d_receptor_damaged_unbound) <- rd * f_receptor_viable_unbound * viable_cells -
      kon * (Cc + Cc_inert) * d_receptor_damaged_unbound - kdeath * d_receptor_damaged_unbound
    d/dt(d_active_damaged) <- rd * f_active_viable * viable_cells +
      kon * Cc * d_receptor_damaged_unbound - (kdecay_physical + kdeath) * d_active_damaged

    # Cumulative unanchored 225Ac decays in blood (pmol; lethal threshold Ablcr = 0.0175 pmol = 230 nCi*day)
    d/dt(cum_blood_decay) <- kdecay_physical * (central + active_fragment)

    # 5. Initial conditions and co-injected inert antibody scaling
    viable_cells(0) <- tumor0
    f_receptor_viable_unbound(0) <- 1
    f(inert_antibody) <- eta_impurity

    # 6. Derived receptor fractions (for Figure 2D-E inspection)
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
