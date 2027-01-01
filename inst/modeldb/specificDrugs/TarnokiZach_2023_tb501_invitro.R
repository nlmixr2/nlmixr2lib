TarnokiZach_2023_tb501_invitro <- function() {
  description <- paste(
    "In vitro (VERO E6 cell monolayer on a transwell insert). Mechanistic",
    "passive-diffusion barrier model for the antimycobacterial drug",
    "candidate TB501 (Tarnoki-Zach 2023). Drug placed in the well-mixed",
    "apical medium partitions instantaneously into the apical cell",
    "membrane (Langmuir equilibrium, partition coefficient Kcell), diffuses",
    "across a 10 um cell layer (Fick's second law, solved by the method of",
    "lines on the authors' 20-node grid) and crosses the porous insert",
    "membrane into the basolateral medium (permeability P0). Cellular",
    "metabolism is a zero-order loss from the apical medium. The basolateral",
    "medium is collected and replaced every 30 min; each collection is a",
    "replace-with-zero event on the basolateral state, and the amount just",
    "before it is the model-predicted transwell current J_i. Deterministic:",
    "no inter-replicate or residual variability."
  )
  reference <- paste(
    "Tarnoki-Zach J, Stepanyuk P, Pilisi Kiss B, Balogh D, Nagy R, Mehes E,",
    "Varga Z, Toth J, Szabo J, Czirok A. Quantitative Analysis of a Pilot",
    "Transwell Barrier Model with Automated Sampling and Mathematical",
    "Modeling. Pharmaceutics. 2023;15(11):2646. doi:10.3390/pharmaceutics15112646.",
    "Equations 18-28 and Table 3. Grid, device volumes and the metabolic-loss",
    "encoding from the authors' deposited code (Open Science Framework",
    "osf.io/sc3wq, notebook math/cell-sim-4.ipynb).",
    sep = " "
  )
  vignette <- "TarnokiZach_2023_tb501"
  dosing <- "apical"

  units <- list(
    time = "min",
    dosing = "nmol",
    concentration = "uM (nmol/mL)"
  )

  covariateData <- list()

  paper_specific_parameters <- c("ldmonolayer", "lmetflux", "perminsert", "thmonolayer")

  compartmentData <- c(
    list(
      apical = list(
        analyte = "TB501",
        units = "nmol",
        specimen = "culture medium",
        verified = TRUE
      ),
      basolateral = list(
        analyte = "TB501",
        units = "nmol",
        specimen = "culture medium",
        verified = TRUE
      )
    ),
    stats::setNames(
      lapply(2:19, function(i) {
        list(
          analyte = "TB501",
          units = "uM",
          specimen = "tissue",
          verified = TRUE
        )
      }),
      paste0("monolayer_slab", 2:19)
    )
  )

  population <- list(
    species = "in vitro (VERO E6 cell line, Chlorocebus sabaeus kidney epithelium)",
    n_subjects = 3L,
    n_studies = 1L,
    disease_state = "none (in vitro barrier culture)",
    dose_range = "5 nmol TB501 in 500 uL apical medium (10 uM)",
    notes = paste(
      "Three transwell cultures (0.6 cm^2 polycarbonate inserts, 0.4 um pores;",
      "75,000 cells seeded, grown 5-7 days to TEER >= 10 Ohm cm^2), sampled every",
      "30 min for 6 h with an automated millifluidic system (Sections 2.2,",
      "2.5 and 3.4). Table 3 parameters were fitted to the transwell currents",
      "deconvolved from the mean of the n = 3 sample sequences with the",
      "sub-compartment sampling model (Figure 4b, Figure 5h)."
    )
  )

  ini({
    # Barrier-layer parameters, Table 3 (fitted to the Figure 5h currents)
    lkp_monolayer <- log(250); label("Cell-membrane to apical-medium partition coefficient Kcell (unitless)") # Table 3 Kcell = 250
    ldmonolayer <- log(1.8); label("TB501 diffusivity within the cell layer (um^2/min)") # Table 3 D = 1.8 um^2/min (deposited fit 1.829)
    perminsert <- fixed(5.33); label("Diffusive permeability of the transwell insert membrane (mm/h)") # Table 3 P0 = 5.33 mm/h; held fixed in the fit (cell-sim-4 k3 = 5.33 mm^3/min over 60 mm^2)
    thmonolayer <- fixed(10); label("Cell-layer thickness H (um)") # Table 3 H = 10 um; fixed from histology (Section 3.5)
    lmetflux <- log(0.2442); label("Zero-order metabolic loss of TB501 per unit barrier area M (nmol/h/cm^2)") # as-run value: cell-sim-4 w = 4.884e-3 uM/min from the apical medium = 4.884e-3 * 0.5 mL * 60 / 0.6 cm^2; Table 3 prints M = 0.81 (see vignette)

    # Device constants (Sections 2.2 and 2.6.2; deposited code)
    sainsert <- fixed(0.6); label("Transwell insert membrane area A (cm^2)") # Section 2.2 and Section 3.3: A = 0.6 cm^2
    v_apical <- fixed(0.5); label("Apical medium volume Va (mL)") # Equation 17: Va = 500 uL; cell-sim-4 h_a = 500 / A
    v_basolateral <- fixed(1.7); label("Well-mixed basolateral medium volume Vb (mL)") # cell-sim-4 h_b = h_a * 1.7 / 0.5, i.e. Vb = 1.7 mL
  })

  model({
    kp_monolayer <- exp(lkp_monolayer)
    dmonolayer <- exp(ldmonolayer)
    metflux <- exp(lmetflux)

    # Method of lines on the deposited grid: 20 nodes spaced dx = H / 20.
    # Node 1 (apical membrane) and node 20 (basal membrane) are algebraic
    # boundary nodes; nodes 2-19 are ODE states (concentration, uM).
    dx <- thmonolayer / 20
    kdiff <- dmonolayer / dx^2
    # Inter-node diffusive conductance D * A / dx in mL/min
    # (um^2/min * cm^2 / um = 1e-4 cm^3/min)
    cond_diff <- dmonolayer * sainsert / dx * 1e-4
    # Insert-membrane conductance P0 * A in mL/min (mm/h -> cm/min)
    cond_insert <- perminsert / 10 / 60 * sainsert

    Capical <- apical / v_apical
    Cbasolateral <- basolateral / v_basolateral

    # Apical cell-membrane boundary: Langmuir equilibrium (Equation 19)
    c_slab1 <- kp_monolayer * Capical
    # Basal boundary: diffusive current into the basal membrane equals the
    # current across the insert membrane (Equation 21), solved for node 20
    c_slab20 <- (cond_diff * monolayer_slab19 + cond_insert * Cbasolateral) /
      (cond_insert / kp_monolayer + cond_diff)

    # Transwell current into the basolateral medium (nmol/min), Equation 21
    flux_basolateral <- cond_diff * (monolayer_slab19 - c_slab20)

    # Balance equations 22-23; metabolism removes TB501 from the apical medium
    d/dt(apical) <- -cond_diff * (c_slab1 - monolayer_slab2) - metflux * sainsert / 60
    d/dt(basolateral) <- flux_basolateral

    # Fick's second law (Equation 20) on the interior nodes
    d/dt(monolayer_slab2) <- kdiff * (c_slab1 - 2 * monolayer_slab2 + monolayer_slab3)
    d/dt(monolayer_slab3) <- kdiff * (monolayer_slab2 - 2 * monolayer_slab3 + monolayer_slab4)
    d/dt(monolayer_slab4) <- kdiff * (monolayer_slab3 - 2 * monolayer_slab4 + monolayer_slab5)
    d/dt(monolayer_slab5) <- kdiff * (monolayer_slab4 - 2 * monolayer_slab5 + monolayer_slab6)
    d/dt(monolayer_slab6) <- kdiff * (monolayer_slab5 - 2 * monolayer_slab6 + monolayer_slab7)
    d/dt(monolayer_slab7) <- kdiff * (monolayer_slab6 - 2 * monolayer_slab7 + monolayer_slab8)
    d/dt(monolayer_slab8) <- kdiff * (monolayer_slab7 - 2 * monolayer_slab8 + monolayer_slab9)
    d/dt(monolayer_slab9) <- kdiff * (monolayer_slab8 - 2 * monolayer_slab9 + monolayer_slab10)
    d/dt(monolayer_slab10) <- kdiff * (monolayer_slab9 - 2 * monolayer_slab10 + monolayer_slab11)
    d/dt(monolayer_slab11) <- kdiff * (monolayer_slab10 - 2 * monolayer_slab11 + monolayer_slab12)
    d/dt(monolayer_slab12) <- kdiff * (monolayer_slab11 - 2 * monolayer_slab12 + monolayer_slab13)
    d/dt(monolayer_slab13) <- kdiff * (monolayer_slab12 - 2 * monolayer_slab13 + monolayer_slab14)
    d/dt(monolayer_slab14) <- kdiff * (monolayer_slab13 - 2 * monolayer_slab14 + monolayer_slab15)
    d/dt(monolayer_slab15) <- kdiff * (monolayer_slab14 - 2 * monolayer_slab15 + monolayer_slab16)
    d/dt(monolayer_slab16) <- kdiff * (monolayer_slab15 - 2 * monolayer_slab16 + monolayer_slab17)
    d/dt(monolayer_slab17) <- kdiff * (monolayer_slab16 - 2 * monolayer_slab17 + monolayer_slab18)
    d/dt(monolayer_slab18) <- kdiff * (monolayer_slab17 - 2 * monolayer_slab18 + monolayer_slab19)
    d/dt(monolayer_slab19) <- kdiff * (monolayer_slab18 - 2 * monolayer_slab19 + c_slab20)

    # Amount of TB501 held in the cell layer (nmol), Equation 24 on the grid
    Nmonolayer <- (monolayer_slab2 + monolayer_slab3 + monolayer_slab4 + monolayer_slab5 +
      monolayer_slab6 + monolayer_slab7 + monolayer_slab8 + monolayer_slab9 +
      monolayer_slab10 + monolayer_slab11 + monolayer_slab12 + monolayer_slab13 +
      monolayer_slab14 + monolayer_slab15 + monolayer_slab16 + monolayer_slab17 +
      monolayer_slab18 + monolayer_slab19) * dx * 1e-4 * sainsert
  })
}
