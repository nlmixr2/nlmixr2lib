Sinek_2009_cisplatin_qsp <- function() {
  description <- paste(
    "QSP (in vitro / cellular). Three-compartment cellular pharmacokinetic-",
    "pharmacodynamic model of cisplatin in a prototypical tumour cell",
    "(Sinek 2009, 'modified Eqs. (2)' monolayer form, extracellular drug held",
    "constant). States are intracellular drug amounts (fmole/cell): cytosolic",
    "(s2) and DNA-bound (s3), driven by a constant extracellular/medium",
    "concentration s1 (uM) during an exposure window followed by washout.",
    "Cisplatin enters slowly by (carrier-assisted) passive diffusion (k12),",
    "effluxes (k21) and binds DNA (k23); DNA adducts are removed by repair",
    "(k3). Binding is non-saturable (DNA capacity sm -> infinity) and there is",
    "no lysosomal sequestration or DNA-release off-rate. The DNA-bound",
    "drug-time product (AUC, fmole*min) drives a Hill-type cell inhibition E",
    "(fraction, 0-1); cisplatin has no nutrient effect (p = 0). Deterministic,",
    "no IIV or residual error. The spatial lesion/vasculature layer of the",
    "original paper (reaction-diffusion PDE) is not represented; this is the",
    "single-cell/monolayer kinetic core used to calibrate the parameters.",
    sep = " "
  )
  reference <- paste(
    "Sinek JP, Sanga S, Zheng X, Frieboes HB, Ferrari M, Cristini V.",
    "Predicting drug pharmacokinetics and effect in vascularized tumors using",
    "computer simulation. J Math Biol. 2009;58(4-5):485-510.",
    "doi:10.1007/s00285-008-0214-y.",
    sep = " "
  )
  vignette <- "Sinek_2009_tumor_cell_pkpd"
  paper_specific_parameters <- c(
    "k_repair_dna_bound",
    "conc_medium_exposure",
    "k_medium_cytosol",
    "k_cytosol_medium",
    "k_cytosol_dna_bound"
  )
  units <- list(time = "min", dosing = "uM", concentration = "uM")

  # Intracellular drug-amount states (fmole/cell) and the DNA-bound AUC
  # accumulator; the extracellular medium concentration s1 (uM) is an imposed
  # input (sv during the exposure window), not a state. These are genuinely
  # paper-mechanistic cellular pools, declared as paper-specific compartments.
  compartmentData <- list(
    cytosol = list(
      analyte = "cytosolic (free intracellular) cisplatin, s2",
      units = "fmole/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    dna_bound = list(
      analyte = "DNA-bound cisplatin (adducts), s3",
      units = "fmole/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    auc_dna_bound = list(
      analyte = "DNA-bound drug-time product (AUC of s3)",
      units = "fmole*min",
      specimen = "tumor",
      verified = TRUE
    )
  )
  paper_specific_compartments <- names(compartmentData)

  covariateData <- list()

  population <- list(
    species = paste(
      "in vitro (prototypical tumour cell; parameters calibrated from multiple",
      "published human cancer cell-line experiments)"
    ),
    disease_state = paste(
      "Prototypical solid-tumour cancer cell. Parameters are pooled from",
      "published in vitro data (Sadowitz 2002 peripheral-blood mononuclear",
      "cell adducts, Troger 1997 CAL-27 tongue-carcinoma intracellular Pt,",
      "A2780 ovarian survival), not a single clinical specimen."
    ),
    notes = paste(
      "Cell assumed spherical, 10 um diameter (Vc = 520 fL/cell); baseline",
      "tumour density 1.0e9 cells/mL giving interstitial fraction F = 0.48.",
      "The pharmacodynamic parameters A and m were fit to Levasseur (1998)",
      "A2780 ovarian-cancer monolayer survival data."
    )
  )

  ini({
    # All values are mechanistic constants calibrated from published in vitro
    # data (Sinek 2009 Table 1, cisplatin column); none was estimated from
    # individual subject data, so every parameter is fixed(). Rates are per
    # minute.
    k_medium_cytosol <- fixed(0.054) # Table 1 'Drug uptake' k12 Cis = 0.054 min^-1 (Troger 1997 CAL-27 uptake fit)
    label("Cell-membrane drug uptake rate k12 (1/min)")
    k_cytosol_medium <- fixed(1.56e-3) # Table 1 'Drug efflux' k21 Cis = 1.56e-3 min^-1 (asymmetry may reflect CTR1-mediated influx)
    label("Cell-membrane drug efflux rate k21 (1/min)")
    k_cytosol_dna_bound <- fixed(3.82e-4) # Table 1 'Drug-DNA binding' k23 Cis = 3.82e-4 min^-1 (bootstrap from Sadowitz 2002 adducts, refined on Troger data)
    label("Drug-DNA binding rate k23 (1/min)")
    k_repair_dna_bound <- fixed(0.015) # Table 1 'Drug-DNA repair' k3 Cis = 0.015 min^-1 (adduct repair, Sadowitz 2002 exponential decline)
    label("Drug-DNA repair rate k3 (1/min)")
    vcell <- fixed(520) # Table 1 'Cell volume' Vc = 520 fL/cell (sphere, 10 um diameter)
    label("Cell volume Vc (fL/cell)")
    hill_scale <- fixed(7.75) # Table 1 'Phenomenological PD parameter' A Cis = 7.75 (Eq. 4, fit to Levasseur 1998 A2780 data); units (fmole*min)^-m
    label("Hill PD scale parameter A (unitless)")
    hill <- fixed(1.58) # Table 1 'Phenomenological PD parameter' m Cis = 1.58 (Eq. 4 Hill exponent)
    label("Hill PD exponent m (unitless)")
    # Experimental inputs (imposed exposure conditions); override per simulation
    # via rxSolve(params=). Defaults reproduce the monolayer IC50 reference.
    conc_medium_exposure <- fixed(7.05) # extracellular/medium concentration during exposure (uM); default = reported IC50,mono (Table 2, Cis 7.05 uM)
    label("Extracellular (medium) drug concentration during exposure sv (uM)")
    t_exposure_end <- fixed(120) # exposure duration (min); 2 h bolus then washout (Section 3.2)
    label("Exposure duration texp (min)")
  })

  model({
    # Extracellular (medium) drug concentration s1 (uM), held constant at sv
    # during the exposure window and zero afterwards (monolayer / 'modified
    # Eqs. (2)' form, where the extracellular ODE is dropped and s1 is fixed).
    s1 <- conc_medium_exposure * (t < t_exposure_end)

    # Convert extracellular concentration (uM = umol/L) to an intracellular
    # amount rate (fmole/cell): multiply by the cell volume. Vc[fL] * 1e-6 =
    # 5.2e-4 fmole/cell per uM. Sinek 2009 Eq. (2) prints this bridging factor
    # as '10^6 * Vc', but dimensional reconciliation of uM to fmole/cell
    # requires 1e-6 * Vc (Vc in fL); the 1e-6*Vc form reproduces the paper's
    # reported monolayer reference (cisplatin IC50,mono = 7.05 uM) - see the
    # validation vignette.
    uptake <- k_medium_cytosol * (vcell * 1e-6) * s1

    # Cellular pharmacokinetics (Sinek 2009 Eq. 2, cisplatin: three
    # compartments; k32 = k24 = k42 = 0 and sm -> infinity, so DNA binding is
    # non-saturable and there is no release off-rate or lysosomal pool).
    # s2 = cytosolic, s3 = DNA-bound drug.
    d/dt(cytosol) <- uptake - k_cytosol_medium * cytosol - k_cytosol_dna_bound * cytosol
    d/dt(dna_bound) <- k_cytosol_dna_bound * cytosol - k_repair_dna_bound * dna_bound

    # DNA-bound drug-time product x (AUC of DNA-bound drug, fmole*min); drives
    # the pharmacodynamic effect.
    d/dt(auc_dna_bound) <- dna_bound

    # Pharmacodynamics (Sinek 2009 Eq. 4): cell inhibition E = 1 - surviving
    # fraction. Printed as E = N / (1 + A^-1 * x^-m); rewritten algebraically
    # as A * x^m / (1 + A * x^m) to avoid a negative power at x = 0 (there
    # E = 0). Cisplatin has no nutrient effect (p = 0, Table 1), so N = 1.
    E <- hill_scale * auc_dna_bound^hill / (1 + hill_scale * auc_dna_bound^hill)
  })
}
