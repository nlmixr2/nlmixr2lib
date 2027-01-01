Sinek_2009_doxorubicin_qsp <- function() {
  description <- paste(
    "QSP (in vitro / cellular). Four-compartment cellular pharmacokinetic-",
    "pharmacodynamic model of doxorubicin in a prototypical tumour cell",
    "(Sinek 2009, 'modified Eqs. (2)' monolayer form, extracellular drug held",
    "constant). States are intracellular drug amounts (fmole/cell): cytosolic",
    "(s2), DNA-bound (s3) and lysosomally sequestered (s4), driven by a",
    "constant extracellular/medium concentration s1 (uM) during an exposure",
    "window followed by washout. Doxorubicin enters by passive diffusion",
    "(k12), effluxes (k21), binds DNA saturably (k23, capacity sm) and comes",
    "off (k32), and is sequestered and released by lysosomes (k24, k42). The",
    "DNA-bound drug-time product (AUC, fmole*min) drives a Hill-type cell",
    "inhibition E (fraction, 0-1) with a nutrient-effect factor N = n^p that",
    "mimics reduced response under hypoxia/hypoglycaemia. Deterministic, no",
    "IIV or residual error. The spatial lesion/vasculature layer of the",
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
    "k_dna_bound_cytosol",
    "nutrient",
    "conc_medium_exposure",
    "k_medium_cytosol",
    "k_cytosol_medium",
    "k_cytosol_dna_bound",
    "k_cytosol_lysosome",
    "k_lysosome_cytosol",
    "pow_nutrient"
  )
  units <- list(time = "min", dosing = "uM", concentration = "uM")

  # Intracellular drug-amount states (fmole/cell) and the DNA-bound AUC
  # accumulator; the extracellular medium concentration s1 (uM) is an imposed
  # input (sv during the exposure window), not a state. These are genuinely
  # paper-mechanistic cellular pools, declared as paper-specific compartments.
  compartmentData <- list(
    cytosol = list(
      analyte = "cytosolic (free intracellular) doxorubicin, s2",
      units = "fmole/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    dna_bound = list(
      analyte = "DNA-bound doxorubicin, s3",
      units = "fmole/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    lysosome = list(
      analyte = "lysosomally sequestered doxorubicin, s4",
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
      "published in vitro data spanning many cell types (SU-4/SU-4R lymphoma,",
      "EHR2 Ehrlich ascites, MDA-468 breast, U-937 myeloid leukaemia,",
      "DeGregorio Ewing's sarcoma/rhabdomyosarcoma, A2780 ovarian), not a",
      "single clinical specimen."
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
    # data (Sinek 2009 Table 1, doxorubicin column); none was estimated from
    # individual subject data, so every parameter is fixed(). Rates are per
    # minute.
    k_medium_cytosol <- fixed(5.40) # Table 1 'Drug uptake' k12 Dox = 5.40 min^-1 (refined vs DeGregorio 1986 uptake profiles)
    label("Cell-membrane drug uptake rate k12 (1/min)")
    k_cytosol_medium <- fixed(5.40) # Table 1 'Drug efflux' k21 Dox = 5.40 min^-1 (passive diffusion, k21 = k12)
    label("Cell-membrane drug efflux rate k21 (1/min)")
    k_cytosol_dna_bound <- fixed(8.02e5) # Table 1 'Drug-DNA binding' k23 Dox = 8.02e5 min^-1 (lambda23 = kon*sm = 4.2e8 fL/min, /Vc)
    label("Drug-DNA binding rate k23 (1/min)")
    k_dna_bound_cytosol <- fixed(1.80e3) # Table 1 'Drug-DNA release' k32 Dox = 1.80e3 min^-1 (koff, Rizzo 1989)
    label("Drug-DNA release (off) rate k32 (1/min)")
    k_repair_dna_bound <- fixed(0.0) # Table 1 'Drug-DNA repair' k3 Dox = 0.0 (no permanent removal of DNA-bound doxorubicin)
    label("Drug-DNA permanent removal (repair) rate k3 (1/min)")
    k_cytosol_lysosome <- fixed(10.0) # Table 1 'Lysosomal sequestration' k24 Dox = 10.0 min^-1 (set with k42 for DNA:lyso ratio ~3, Hurwitz 1997)
    label("Lysosomal sequestration rate k24 (1/min)")
    k_lysosome_cytosol <- fixed(0.07) # Table 1 'Lysosomal release' k42 Dox = 0.07 min^-1 (k24/k42 = 142.9 gives DNA-bound:lysosomal ~3)
    label("Lysosomal release rate k42 (1/min)")
    bmax_dna <- fixed(1.00) # Table 1 'Drug-DNA capacity' sm Dox = 1.00 fmole/cell (Tarasiuk 1989 factor-corrected binding sites)
    label("DNA saturation capacity sm (fmol/cell)")
    vcell <- fixed(520) # Table 1 'Cell volume' Vc = 520 fL/cell (sphere, 10 um diameter)
    label("Cell volume Vc (fL/cell)")
    hill_scale <- fixed(0.188) # Table 1 'Phenomenological PD parameter' A Dox = 0.188 (Eq. 4, fit to Levasseur 1998 A2780 data); units (fmole*min)^-m
    label("Hill PD scale parameter A (unitless)")
    hill <- fixed(1.14) # Table 1 'Phenomenological PD parameter' m Dox = 1.14 (Eq. 4 Hill exponent)
    label("Hill PD exponent m (unitless)")
    pow_nutrient <- fixed(0.4) # Table 1 'Nutrient effect parameter' p Dox = 0.4 (N = n^p, derived from Durand 1990 data [19])
    label("Nutrient-effect exponent p (unitless)")
    # Experimental inputs (imposed exposure conditions); override per simulation
    # via rxSolve(params=). Defaults reproduce the monolayer IC50 reference.
    conc_medium_exposure <- fixed(0.175) # extracellular/medium concentration during exposure (uM); default = reported IC50,mono (Table 2, Dox 0.175 uM)
    label("Extracellular (medium) drug concentration during exposure sv (uM)")
    t_exposure_end <- fixed(120) # exposure duration (min); 2 h bolus then washout (Section 3.2)
    label("Exposure duration texp (min)")
    nutrient <- fixed(1.0) # local nutrient fraction n (0-1), normalized to intravascular level; 1 = plentiful (monolayer)
    label("Local nutrient fraction n (fraction)")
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
    # reported monolayer references (doxorubicin DNA-bound:lysosomal ratio ~3
    # and IC50,mono ~0.175 uM) - see the validation vignette.
    uptake <- k_medium_cytosol * (vcell * 1e-6) * s1

    # Cellular pharmacokinetics (Sinek 2009 Eq. 2, doxorubicin: all four
    # compartments). s2 = cytosolic, s3 = DNA-bound (saturable, capacity sm),
    # s4 = lysosomally sequestered drug.
    d/dt(cytosol) <- uptake - k_cytosol_medium * cytosol + k_dna_bound_cytosol * dna_bound -
      k_cytosol_dna_bound * cytosol * (1 - dna_bound / bmax_dna) + k_lysosome_cytosol * lysosome - k_cytosol_lysosome * cytosol
    d/dt(dna_bound) <- k_cytosol_dna_bound * cytosol * (1 - dna_bound / bmax_dna) - k_dna_bound_cytosol * dna_bound - k_repair_dna_bound * dna_bound
    d/dt(lysosome) <- k_cytosol_lysosome * cytosol - k_lysosome_cytosol * lysosome

    # DNA-bound drug-time product x (AUC of DNA-bound drug, fmole*min); drives
    # the pharmacodynamic effect.
    d/dt(auc_dna_bound) <- dna_bound

    # Pharmacodynamics (Sinek 2009 Eq. 4): cell inhibition E = 1 - surviving
    # fraction. Printed as E = N / (1 + A^-1 * x^-m); rewritten algebraically
    # as N * A * x^m / (1 + A * x^m) to avoid a negative power at x = 0 (there
    # E = 0). N = n^p is the nutrient-effect factor (1 at full nutrient).
    Nn <- nutrient^pow_nutrient
    E <- Nn * hill_scale * auc_dna_bound^hill / (1 + hill_scale * auc_dna_bound^hill)
  })
}
