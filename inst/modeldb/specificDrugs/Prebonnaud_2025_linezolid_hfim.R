Prebonnaud_2025_linezolid_hfim <- function() {
  description <- "In vitro (hollow-fiber infection model; Staphylococcus aureus ATCC 29213). Three-compartment catenary PK model of linezolid in a dynamic hollow-fiber infection model (central reservoir, dialysis cartridge intracapillary space, and extracapillary space), fitted simultaneously to central reservoir and extracapillary space concentrations across six dosing setups mimicking ICU plasma and cerebrospinal fluid profiles. Physical reservoir/cartridge volumes and pump flow rates are held at experimental values while the trans-membrane diffusion flow rate between intracapillary and extracapillary spaces is estimated."
  reference <- "Prebonnaud N, Chauzy A, Gregoire N, Dahyot-Fizelier C, Adier C, Marchand S, Aranzana-Climent V. A freely accessible, adaptable hollow-fiber setup to reproduce first-order absorption: illustration with linezolid cerebrospinal fluid pharmacokinetic data. Microbiol Spectr. 2025;13(6):e00051-25. doi:10.1128/spectrum.00051-25. PMID: 40372038. PMCID: PMC12131858. Model structure: Methods 'Modeling of observed concentrations in the HFIM' and Fig 3. Estimated Qdiffusion: Results 'Diffusion across hollow-fiber membrane shows an apparent lag time'. Experimental system parameters and cartridge fiber fraction: Supplemental Tables S1-S2 and Text S2."
  vignette <- "Prebonnaud_2025_linezolid_hfim"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "linezolid",
      units = "mg",
      specimen = "culture medium",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "linezolid",
      units = "mg",
      specimen = "culture medium",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "linezolid",
      units = "mg",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (hollow-fiber infection model; Staphylococcus aureus ATCC 29213)",
    n_subjects = 17L,
    n_studies = 1L,
    disease_state = "In vitro hollow-fiber infection model inoculated with Staphylococcus aureus ATCC 29213 in the cartridge extracapillary space to reproduce linezolid unbound plasma and CSF pharmacokinetics of ICU patients with external ventricular drainage.",
    model_system = "Dynamic hollow-fiber infection model built from a 0.300 L cation-adjusted Mueller-Hinton broth (CAMHB) central reservoir connected via a 60 mL/min (3.60 L/h) circulation loop to an FX paed helixone dialyzer cartridge (0.0600 L total volume, polysulfone fibers with 1.8-3.3 nm pores, fiber volume fraction FICS = 0.202) at 37 +/- 2 degrees C over 96 h. Drug-free CAMHB is pumped into the central reservoir with matched outflow to waste (CLelim) to mimic clearance; linezolid is delivered by a programmable ambulatory infusion pump (Mini Rythmic Perf+).",
    dose_range = "Six experimental HFIM setups reproducing clinical 30-min IV infusions of linezolid 600 mg q12h, 900 mg q12h, and 900 mg q8h in unbound plasma (5 mL over 0.5 h; 4.19, 6.10, and 6.15 mg/dose in HFIM) and in CSF (piecewise continuous infusions over 8 or 12 sub-intervals approximating first-order absorption; 3.56, 5.35, and 4.60 mg/dose in HFIM) over 96 h.",
    notes = paste(
      "n_subjects counts the 17 independent hollow-fiber replicates reported across Supplemental Tables S1 (plasma: 2, 6, and 2 replicates for 600 mg q12h, 900 mg q12h, and 900 mg q8h) and S2 (CSF: 2, 3, and 2 replicates).",
      "Target clinical plasma and CSF profiles were simulated from the upstream ICU population PK model of Dahyot-Fizelier et al. (2024, medRxiv doi:10.1101/2024.12.13.2431899042607965, ref 13); this model captures only the in vitro HFIM tri-compartmental PK system fitted in Monolix 2024R1.",
      "Compartments map the catenary HFIM schematic of Fig 3 onto canonical PK names: central = central reservoir (VCentral = 0.300 L), peripheral1 = cartridge intracapillary space ICS (VICS = 0.01212 L), peripheral2 = cartridge extracapillary space ECS (VECS = 0.04788 L).",
      "lcl defaults to the modal experimental pump elimination rate CLelim = 0.0828 L/h used in five of six setups (t1/2 = 3.01 h); for the CSF 900 mg q8h setup (t1/2 = 3.65 h), override lcl = log(0.0684).",
      "Qdiffusion (lq2 = log(0.387) L/h, 6.45 mL/min) is the sole estimated parameter in Monolix; no parameter uncertainty (RSE/CI), between-experiment variability (IIV), or residual-error model form/magnitude was reported, so the model is encoded as deterministic typical values."
    )
  )

  ini({
    lcl <- fixed(log(0.0828)); label("Pump elimination flow rate from central reservoir to waste, modal setup for t1/2 = 3.01 h (L/h)") # Tables S1 and S2, row 'CLelim (L/h)' = 0.0828 (five of six setups; 0.0684 for CSF 900 mg q8h)
    lvc <- fixed(log(0.300)); label("Volume of the HFIM central reservoir (L)") # Tables S1 and S2, row 'VCentral (L)' = 0.300
    lvp <- fixed(log(0.01212)); label("Volume of the dialysis cartridge intracapillary space (L)") # Methods Eq 9 (VICS = FICS * Vcartridge): FICS = 0.202 (Supp Text S2) * Vcartridge = 0.0600 L (Tables S1 and S2)
    lvp2 <- fixed(log(0.04788)); label("Volume of the dialysis cartridge extracapillary space (L)") # Methods Eq 10 (VECS = Vcartridge - VICS): 0.0600 - 0.01212 = 0.04788 L (Tables S1 and S2, Supp Text S2)
    lq <- fixed(log(3.60)); label("Circulation pump flow rate between central reservoir and cartridge ICS (L/h)") # Tables S1 and S2, row 'QCartridge (L/h)' = 3.60 (60 mL/min)
    lq2 <- log(0.387); label("Diffusion flow rate between cartridge ICS and ECS (L/h)") # Results, 'Diffusion across hollow-fiber membrane shows an apparent lag time': Qdiffusion = 6.45 mL/min (0.387 L/h)
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    vp2 <- exp(lvp2)
    q <- exp(lq)
    q2 <- exp(lq2)

    # Catenary micro-constants (Fig 3: Central <-> ICS <-> ECS)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k23 <- q2 / vp
    k32 <- q2 / vp2

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - (k21 + k23) * peripheral1 + k32 * peripheral2
    d/dt(peripheral2) <- k23 * peripheral1 - k32 * peripheral2

    Cc <- central / vc
    Cecs <- peripheral2 / vp2
  })
}
