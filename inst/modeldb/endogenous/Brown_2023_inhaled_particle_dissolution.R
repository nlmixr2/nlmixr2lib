Brown_2023_inhaled_particle_dissolution <- function() {
  description <- paste(
    "Toxicokinetic (respiratory-tract biokinetics, deterministic).",
    "Human respiratory-tract clearance and dissolution of an inhaled",
    "particle-bound compound of interest (the worked examples are the metals",
    "manganese and lead). Four regional particle-burden states --",
    "extrathoracic (ET), tracheobronchial (TB), pulmonary/alveolar (PU) and a",
    "lumped interstitial+lymphatic pool (Int) -- are connected by first-order",
    "mucociliary / macrophage clearance and lose mass by first-order",
    "dissolution in each region. The paper's central contribution is a",
    "closed-form first-order dissolution rate constant derived from the",
    "size-evolving (shrinking-sphere) dissolution physics, optimised at 23% of",
    "initial particle mass remaining; it is a function of the material",
    "dissolution rate k (g/cm2/day), particle density and the deposited",
    "particle diameter, so a given compound dissolves faster as deposited",
    "particles get smaller. Dissolved material is taken as 100% available for",
    "absorption into blood; material cleared to the stomach is absorbed at a",
    "fixed gastrointestinal fraction. Regional particle deposition enters as",
    "the zero-order rates dep_et/dep_tb/dep_pu (ug/day), NOT as dose events;",
    "these come from a deposition model (the paper used MPPD v3.04) and the",
    "defaults reproduce the paper's normalised 1 ug/day alveolar-deposition",
    "scenario (Figs 4-7). The publication reports no between-subject",
    "variability and no residual error. States start at zero (an unexposed",
    "subject); integrate to steady state for chronic-exposure burdens.",
    sep = " "
  )
  reference <- paste(
    "Brown JS, Diamond GL. Derivation of first-order dissolution rates to",
    "estimate particle clearance and burden in the human respiratory tract.",
    "Part Fibre Toxicol. 2023 Apr 27;20(1):17. doi:10.1186/s12989-023-00523-z.",
    "PMID:37106371. PMCID:PMC10134572. Dissolution-rate derivation Eqs 1-8;",
    "compartmental clearance/dissolution model Fig 1 and Eqs 13-20; clearance",
    "rate constants in the Eq 13/17/18 text; dissolution-rate classes and the",
    "23%-mass-remaining optimum in Results and Table 2.",
    sep = " "
  )
  vignette <- "Brown_2023_inhaled_particle_dissolution"
  units <- list(
    time = "day",
    dosing = paste(
      "ug (regional particle deposition is NOT dosed as events; it enters as",
      "the zero-order rates dep_et/dep_tb/dep_pu in ug/day)"
    ),
    concentration = "ug (regional burdens are amounts; the model carries no volume)"
  )

  # Every d/dt() state, the matter it holds and the matrix it sits in.
  # The four regional states hold the mass of the compound of interest that
  # is still bound to undissolved particles physically retained in that
  # respiratory-tract region. The three cumulative states are bookkeeping
  # integrals used for the figures and the mass-balance check.
  compartmentData <- list(
    extrathoracic = list(
      analyte = "Compound of interest bound to undissolved particles in the extrathoracic (ET) region",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    tracheobronchial = list(
      analyte = "Compound of interest bound to undissolved particles in the tracheobronchial (TB) region",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    pulmonary = list(
      analyte = "Compound of interest bound to undissolved particles in the pulmonary/alveolar (PU) region",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    interstitial = list(
      analyte = "Compound of interest bound to undissolved particles in the lumped interstitial+lymphatic pool",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_gi_input = list(
      analyte = "Compound of interest, cumulative particle-bound mass cleared from ET to the stomach (gastrointestinal input)",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_dissolved = list(
      analyte = "Compound of interest, cumulative mass dissolved within the respiratory tract (available for absorption into blood)",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_deposited = list(
      analyte = "Compound of interest, cumulative deposited mass (sum of regional deposition; for the mass-balance check)",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # Respiratory-tract regions and bookkeeping integrals are paper-mechanistic
  # states, not canonical PK compartments; declare them so the convention
  # checker does not flag the names (see data-raw/registers/compartments/,
  # "Paper-specific compartments").
  paper_specific_compartments <- c(
    "extrathoracic",
    "tracheobronchial",
    "pulmonary",
    "interstitial",
    "a_gi_input",
    "a_dissolved",
    "a_deposited"
  )
  paper_specific_parameters <- c(
    "diameter_particle_extrathoracic",
    "diameter_particle_pulmonary",
    "diameter_particle_tracheobronchial",
    "dep_et",
    "dep_pu",
    "dep_tb",
    "f_absorbed_gut",
    "k_dissol",
    "k_extrathoracic_gi_input",
    "k_pulmonary_interstitial",
    "k_pulmonary_tracheobronchial",
    "k_tracheobronchial_extrathoracic",
    "mfrac_opt"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    age_range = "adult",
    sex_female_pct = NA_real_,
    disease_state = "healthy adult respiratory tract",
    notes = paste(
      "NOT a population fit -- a deterministic biokinetic model of the human",
      "respiratory tract. The clearance rate constants are reference",
      "physiological values (pulmonary macrophage clearance t1/2 350 days;",
      "pulmonary-to-interstitial transfer t1/2 700 days; tracheobronchial",
      "mucociliary clearance t1/2 6 h; extrathoracic mucociliary clearance",
      "t1/2 10 min), based on ICRP (Ref. 8) and NCRP (Ref. 9) human lung",
      "models. The dissolution rate constant is DERIVED from particle physics",
      "(material dissolution rate k, density, deposited diameter), not fitted.",
      "Regional deposition rates come from a separate deposition model (MPPD",
      "v3.04 in the paper; its Tables 3-5 tabulate deposited diameters and",
      "dose rates by sex and activity level). The compound of interest is",
      "generic; the paper works manganese (MnSO4, MnO2, Mn3O4) and lead",
      "(Pb3O4) examples. Male and female respiratory parameters differ only",
      "through the deposition inputs, which are user-supplied here."
    )
  )

  ini({
    # =====================================================================
    # First-order regional clearance rate constants (fixed physiology).
    # Values from the Eq. 13/17/18 text; each is stated with its half-time.
    # =====================================================================
    k_pulmonary_tracheobronchial <- fixed(0.002)
    label("Pulmonary macrophage clearance rate constant, PU to TB (1/day)")  # Eq. 13 text: 'first-order rate constant (0.002 d-1; t1/2, 350 days) for normal pulmonary (PU) clearance into the bronchioles'
    k_pulmonary_interstitial <- fixed(0.001)
    label("Pulmonary to interstitial/lymphatic transfer rate constant (1/day)")  # Eq. 13 text: 'first-order rate constant (0.001 d-1; t1/2, 700 days) for transfer from the PU region into the interstitial space and lymphatics'
    k_tracheobronchial_extrathoracic <- fixed(2.77)
    label("Tracheobronchial mucociliary clearance rate constant, TB to ET (1/day)")  # Eq. 17 text: 'first-order rate constant of 2.77 d-1 (half-time, 6 h) for normal mucociliary clearance from the tracheobronchial airways'
    k_extrathoracic_gi_input <- fixed(100)
    label("Extrathoracic mucociliary clearance rate constant, ET to stomach (1/day)")  # Eq. 18 text: 'first-order rate constant of 100 d-1 (half-time, 10 min) for normal mucociliary clearance from the extrathoracic region'

    # =====================================================================
    # Particle / material inputs that set the dissolution rate (Eqs 1-8).
    # The first-order dissolution rate constant is derived in model() from
    # these; defaults are a moderately soluble 1 um particle (Table 2 row
    # k = 1e-6, 1 um -> 0.0253 /day, t1/2 ~ 27 days).
    # =====================================================================
    k_dissol <- fixed(1e-6)
    label("Material dissolution rate k per unit particle surface area (g/cm^2/day)")  # Eq. 1 k; Results dissolution classes: 1e-3..1e-4 highly soluble (ICRP Type F), 1e-5..1e-6 moderately soluble (Type M), 1e-7..1e-8 poorly soluble (Type S). Default is moderately soluble, the paper's Fig 5/7 example.
    density_particle <- fixed(3)
    label("Particle density rho (g/cm^3)")  # Eq. 1 rho; the paper's worked examples (Table 2, Figs 3-9) use rho = 3 g/cm3
    mfrac_opt <- fixed(0.23)
    label("Fraction of initial particle mass remaining at which the first-order dissolution rate is optimised (unitless)")  # Results: 'goodness of fit was maximized by estimating the first-order dissolution rate at 23% of initial particle mass remaining ... invariant to particle size, density, and dissolution rate'
    diameter_particle_extrathoracic <- fixed(1)
    label("Median deposited particle diameter in the ET region (um)")  # deposited median diameter per region (Tables 3-4 tabulate these for polydisperse aerosols); default 1 um
    diameter_particle_tracheobronchial <- fixed(1)
    label("Median deposited particle diameter in the TB region (um)")  # deposited median diameter per region (Tables 3-4); default 1 um
    diameter_particle_pulmonary <- fixed(1)
    label("Median deposited particle diameter in the PU region (um)")  # deposited median diameter per region (Tables 3-4); default 1 um

    # =====================================================================
    # Gastrointestinal absorption of material swallowed after ET clearance.
    # =====================================================================
    f_absorbed_gut <- fixed(0.09)
    label("Gastrointestinal absorption fraction of swallowed material (unitless)")  # Particle dose rates text: 'For gastrointestinal tract absorption in adults, we assumed 9% absorption for metals mimicking calcium such as lead.' For Mn the paper uses 5% (Type F), 1% (Type M), 0.05% (Type S) (Ref. 17).

    # =====================================================================
    # Regional particle deposition rates (zero-order inputs, ug/day). From a
    # deposition model (Eq. 10/11; the paper used MPPD v3.04, Table 5).
    # Defaults reproduce the paper's normalised 1 ug/day alveolar-only
    # deposition scenario of Figs 4-7 ('1 ug deposition per day in the
    # alveolar region').
    # =====================================================================
    dep_et <- fixed(0)
    label("Extrathoracic (ET) particle deposition rate (ug/day)")  # Eq. 10/11 mass deposition rate for the ET region; 0 in the Figs 4-7 PU-normalised scenario
    dep_tb <- fixed(0)
    label("Tracheobronchial (TB) particle deposition rate (ug/day)")  # Eq. 10/11 mass deposition rate for the TB region; 0 in the Figs 4-7 PU-normalised scenario
    dep_pu <- fixed(1)
    label("Pulmonary/alveolar (PU) particle deposition rate (ug/day)")  # Figs 4-7: 'for 1 ug deposition per day in the alveolar region'
  })

  model({
    # =====================================================================
    # First-order dissolution rate constant (1/day), derived from Eqs 7-8.
    # Eq. 7: t_frac = (rho / 2k) * d_cm * (1 - mfrac^(1/3)), the time for a
    # shrinking-sphere particle of initial diameter d to reach a fraction
    # mfrac of its initial mass. Eq. 8: lambda = -ln(mfrac) / t_frac. The
    # paper evaluates both at mfrac = 0.23 (the size-/density-/rate-invariant
    # optimum). Diameter is converted from um to cm (factor 1e-4) as the
    # Methods require ('particle diameter must be converted from um to cm for
    # consistency with units of k and rho'). This reproduces Table 2 exactly,
    # e.g. k=1e-6, rho=3, d=1 um -> 0.0253 /day; d=0.5 um -> 0.051 /day. The
    # same material k applies in every region; only the deposited diameter
    # differs, so each region gets its own lambda.
    tfrac_et <- (density_particle / (2 * k_dissol)) * (diameter_particle_extrathoracic * 1e-4) * (1 - mfrac_opt^(1 / 3))
    tfrac_tb <- (density_particle / (2 * k_dissol)) * (diameter_particle_tracheobronchial * 1e-4) * (1 - mfrac_opt^(1 / 3))
    tfrac_pu <- (density_particle / (2 * k_dissol)) * (diameter_particle_pulmonary * 1e-4) * (1 - mfrac_opt^(1 / 3))
    lam_et <- -log(mfrac_opt) / tfrac_et
    lam_tb <- -log(mfrac_opt) / tfrac_tb
    lam_pu <- -log(mfrac_opt) / tfrac_pu

    # Total first-order loss from the PU region: macrophage clearance to TB,
    # transfer to interstitial/lymphatic, and dissolution.
    loss_pu <- k_pulmonary_tracheobronchial + k_pulmonary_interstitial + lam_pu

    # =====================================================================
    # Regional particle-burden ODEs. These are the continuous form of the
    # paper's discrete per-time-step burden equations (Eqs 13, 15, 17, 18):
    # each discrete update is the exact analytic solution of a linear
    # first-order compartment over the step, so the ODE below is the
    # underlying continuous model (and avoids the Euler deposition term the
    # spreadsheet implementation uses). See the vignette Errata.
    # =====================================================================
    # PU (alveolar): deposition in, lost to TB + interstitial + dissolution.
    d/dt(pulmonary) <- dep_pu - loss_pu * pulmonary
    # Interstitial+lymphatic: gains the lam_int share of PU, removed only by
    # dissolution at the pulmonary rate (Eq. 16 text: 'their only path for
    # removal is dissolution, which will be the same as from the pulmonary
    # region').
    d/dt(interstitial) <- k_pulmonary_interstitial * pulmonary - lam_pu * interstitial
    # TB: deposition in, mucociliary clearance to ET + dissolution out, and
    # gains the macrophage-cleared share from PU (Eq. 17).
    d/dt(tracheobronchial) <- dep_tb + k_pulmonary_tracheobronchial * pulmonary -
      (k_tracheobronchial_extrathoracic + lam_tb) * tracheobronchial
    # ET: deposition in, mucociliary clearance to stomach + dissolution out,
    # and gains the share cleared up from TB (Eq. 18).
    d/dt(extrathoracic) <- dep_et + k_tracheobronchial_extrathoracic * tracheobronchial -
      (k_extrathoracic_gi_input + lam_et) * extrathoracic

    # =====================================================================
    # Cumulative bookkeeping integrals.
    # =====================================================================
    # Particle-bound mass cleared from ET into the stomach (Eq. 20).
    d/dt(a_gi_input) <- k_extrathoracic_gi_input * extrathoracic
    # Mass dissolved within the respiratory tract (ET+TB+PU+interstitial);
    # 100% available for absorption into blood.
    d/dt(a_dissolved) <- lam_et * extrathoracic + lam_tb * tracheobronchial +
      lam_pu * pulmonary + lam_pu * interstitial
    # Total deposited, for the mass-balance check.
    d/dt(a_deposited) <- dep_et + dep_tb + dep_pu

    # =====================================================================
    # Outputs (paper-named; exempt from the Cc_<metab> rule).
    # =====================================================================
    # Regional burdens (Figs 4A-7A show the alveolar burden).
    burden_et <- extrathoracic
    burden_tb <- tracheobronchial
    burden_pu <- pulmonary
    burden_int <- interstitial
    # Alveolar + interstitial retention.
    burden_pu_total <- pulmonary + interstitial
    # Daily dissolution rate from the PU and interstitial/lymphatic pools
    # (Figs 4B-7B, ug/day).
    dissol_pu_int <- lam_pu * (pulmonary + interstitial)
    # Daily dissolution rate, all regions (ug/day).
    dissol_total <- lam_et * extrathoracic + lam_tb * tracheobronchial +
      lam_pu * pulmonary + lam_pu * interstitial
    # Cumulative absorption into blood: all dissolved material plus the GI
    # fraction of material swallowed after ET clearance.
    blood_absorbed <- a_dissolved + f_absorbed_gut * a_gi_input
    # Cumulative faecal excretion: the un-absorbed GI fraction.
    feces <- (1 - f_absorbed_gut) * a_gi_input
    # Mass balance: everything deposited is either still retained, dissolved,
    # or has been cleared to the stomach. Should hold at 1.
    mass_balance <- (pulmonary + interstitial + tracheobronchial +
      extrathoracic + a_dissolved + a_gi_input) / (a_deposited + 1e-30)
    # No residual-error or IIV model: Brown 2023 is a deterministic
    # biokinetic model and reports neither.
  })
}
