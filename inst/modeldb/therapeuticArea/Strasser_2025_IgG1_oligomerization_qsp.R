Strasser_2025_IgG1_oligomerization_qsp <- function() {
  description <- paste(
    "QSP. In vitro (IgG1 on dinitrophenyl (DNP) supported lipid bilayers).",
    "Mechanistic kinetic model of antigen-dependent IgG1 oligomerization on",
    "an antigenic surface: the upper branch of the vertical pathway, in",
    "which a bivalently antigen-bound IgG nucleates a growing oligomer by",
    "recruiting further IgGs from solution through Fc-Fc interactions, each",
    "recruited IgG then engaging a surface epitope, up to a hexamer. 14",
    "states (12 oligomer species olig_m1 and olig1b-olig11b, the free IgG",
    "concentration in a depletable surface compartment igg_surf, and the",
    "free epitope surface density epi_free), solved deterministically. The",
    "E430G Fc point mutant and the 0.85% / 2.5% DNP surface densities are",
    "reproduced by the fixed multipliers nE430G and adens (both 1 in the",
    "reference 5% DNP wild-type condition). Fixed Fab-antigen and Fc-Fc",
    "rate constants were measured independently (grating-coupled",
    "interferometry and single-molecule force spectroscopy); the remaining",
    "rates were a global fit to high-speed atomic force microscopy oligomer",
    "distributions (Strasser 2025 Table 1). Surface densities in 1/um2,",
    "igg_surf in M, time in seconds; no between-sample variability and no",
    "residual error (simulation model). The staphylococcal protein A",
    "(SpA-BAA) competitive-inhibition extension and the downstream",
    "complement-lysis simulation are not packaged (see vignette). Sibling",
    "subclass fits: Strasser_2025_IgG3_oligomerization_qsp,",
    "Strasser_2025_IgG4_oligomerization_qsp.",
    sep = " "
  )
  reference <- paste(
    "Strasser J, Frischauf N, Schustereder L, Karner A, Bosgra S,",
    "Labrijn AF, Beurskens FJ, Preiner J (2025). A Kinetic Model of",
    "Antigen-Dependent IgG Oligomerization and Complement Binding.",
    "Small Sci 5:2500149. doi:10.1002/smsc.202500149.",
    "Rate equations: main-text Equation (5); epitope-screening weights:",
    "main-text Equation (6); geometric constants (d1, gamma, d2, Delta)",
    "and the surface-compartment factor alpha: main-text and Methods;",
    "parameter values: main-text Table 1 (IgG1), epitope surface densities:",
    "Methods (DNP-labeled liposomes). The model extends Strasser et al.",
    "ACS Nano 2020;14:2739 (doi:10.1021/acsnano.9b08347).",
    sep = " "
  )
  vignette <- "Strasser_2025_IgG_oligomerization"
  units <- list(
    time = "s",
    dosing = "M",
    concentration = "1/um^2"
  )

  # Every state is a paper-mechanistic surface species (oligomer density, the
  # depletable surface-compartment IgG concentration, or the free epitope
  # density); none has a canonical PK analogue. olig_m1 is the monovalently
  # antigen-bound monomer (y1); olig1b-olig11b are the bivalently nucleated
  # oligomer states y1b-y11b of Equation (5) (olig1b/olig2b = monomer/dimer
  # forming, ..., olig10b/olig11b = hexamer).
  paper_specific_compartments <- c(
    "igg_surf",
    "epi_unbound",
    "olig_m1",
    "olig1b",
    "olig2b",
    "olig3b",
    "olig4b",
    "olig5b",
    "olig6b",
    "olig7b",
    "olig8b",
    "olig9b",
    "olig10b",
    "olig11b"
  )
  paper_specific_parameters <- c(
    "adens",
    "cigg_bulk",
    "epi_density",
    "kon_fab_recruited",
    "kon_fab_oligomer_growth",
    "k_mass_transport",
    "k_monovalent_bivalent",
    "koff_fc",
    "ne430g"
  )

  compartmentData <- list(
    igg_surf = list(
      analyte = "free IgG1 concentration in the depletable surface compartment",
      units = "M",
      specimen = "not applicable",
      verified = TRUE
    ),
    epi_unbound = list(
      analyte = "free (available, unscreened) DNP epitope surface density",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig_m1 = list(
      analyte = "monovalently antigen-bound IgG1 monomer density (y1)",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig1b = list(
      analyte = "bivalently antigen-bound IgG1 monomer density (y1b)",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig2b = list(
      analyte = "IgG1 oligomer state y2b density",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig3b = list(
      analyte = "IgG1 oligomer state y3b density",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig4b = list(
      analyte = "IgG1 oligomer state y4b density",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig5b = list(
      analyte = "IgG1 oligomer state y5b density",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig6b = list(
      analyte = "IgG1 oligomer state y6b density (tetramer)",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig7b = list(
      analyte = "IgG1 oligomer state y7b density (tetramer)",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig8b = list(
      analyte = "IgG1 oligomer state y8b density (pentamer)",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig9b = list(
      analyte = "IgG1 oligomer state y9b density (pentamer)",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig10b = list(
      analyte = "IgG1 oligomer state y10b density (hexamer)",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    ),
    olig11b = list(
      analyte = "IgG1 oligomer state y11b density (hexamer)",
      units = "1/um2",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (IgG1-DNP on DNP-cap-DPPE supported lipid bilayers)",
    disease_state = "not applicable (biophysical model system)",
    dose_range = paste(
      "IgG1-DNP incubated at 6.6-33 nM on supported lipid bilayers of",
      "0.85%, 2.5% or 5% DNP-cap-DPPE; the reference condition is 33 nM on",
      "5% DNP. Oligomer distributions read by high-speed atomic force",
      "microscopy after 3 min incubation, washout, and time-averaging to",
      "60 min."
    ),
    notes = paste(
      "Global fit to 35 high-speed atomic force microscopy oligomer",
      "distributions of IgG1-DNP and IgG1-DNP-E430G across IgG",
      "concentration, DNP surface density, incubation time and SpA-BAA",
      "concentration (main-text Figure 4 and Supporting Figures S3-S5).",
      "The Fab-antigen (k1, k-1) and Fc-Fc (k-2, and the SpA-BAA rates)",
      "constants were measured independently and held fixed in the fit."
    )
  )

  ini({
    # All reference values are for IgG1 at 5% DNP, wild-type, from Table 1
    # (main text). Surface densities enter the rate laws in 1/um2, the
    # surface-compartment IgG concentration igg_surf in M, time in s.

    # ---- Independently measured, held fixed in the HS-AFM fit (Table 1) ----
    # k1 = 1.7 * kon,Fab (an IgG binds its epitope 1.7x faster than its Fab
    # fragment; Table 1 footnote a). kon,Fab at 5% DNP from GCI (Figure 3).
    kon_fab <- fixed(0.6e4); label("Fab-antigen association rate constant, 5% DNP (1/(M*s))") # Table 1, 'k1 1.7 = kon,Fab', 5% DNP column = 0.6e4
    koff_fab <- fixed(2.1e-1); label("Fab-antigen dissociation rate constant k-1 = koff,Fab, 5% DNP (1/s)") # Table 1, 'k-1 = koff,Fab', 5% DNP column = 2.1e-1
    koff_fc <- fixed(1.5); label("Fc-Fc dissociation rate constant k-2 = koff,Fc, IgG1 (1/s)") # Table 1, 'k-2 = koff,Fc' = 1.5 (average of IgG1, IgG1-Fc, IgG1-E430G; Figure 2)

    # ---- Globally fitted to the HS-AFM oligomer distributions (Table 1) ----
    k_monovalent_bivalent <- 3.2e-4; label("Monovalent-to-bivalent antigen-binding rate constant k1b (um^2/s)") # Table 1, 'k1b [x1e-4 s-1 um2]' = 3.2
    kon_fc <- 5.7e5; label("Fc-Fc association rate constant k2 = kon,Fc (1/(M*s))") # Table 1, 'k2 [x1e5 M-1 s-1]' = 5.7
    kon_fab_recruited <- 2.5e-4; label("Fc-recruited IgG epitope-binding rate constant k3 (um^2/s)") # Table 1, 'k3 [x1e-4 s-1 um2]' = 2.5
    kon_fab_oligomer_growth <- 6.5e-4; label("Oligomer-growth epitope-binding rate constant k4 (um^2/s)") # Table 1, 'k4 [x1e-4 s-1 um2]' = 6.5
    k_mass_transport <- 3.5e-1; label("Mass-transport rate constant bulk -> surface compartment kT (1/s)") # Table 1, 'kT [x1e-1 s-1]' = 3.5

    # ---- Alternate-condition multipliers (reference condition = 1) ----
    # adens scales k1b, k3, k4 for the 0.85% (2.0) and 2.5% (1.5) DNP
    # bilayers relative to 5%; nE430G scales k3, k4 for the E430G mutant
    # (1.9). Both 1 for 5% DNP wild-type.
    adens <- fixed(1); label("DNP-density prefactor on k1b/k3/k4, 1 at 5% DNP, 2.0 at 0.85% and 1.5 at 2.5% DNP (unitless)") # Table 1, 'alpha 0.85%' = 2.0, 'alpha 2.5%' = 1.5
    ne430g <- fixed(1); label("E430G multiplier on k3/k4, 1 wild-type and 1.9 for E430G (unitless)") # Table 1, 'alpha E430G/WT' = 1.9

    # ---- Experimental inputs (overridden per simulated condition) ----
    cigg_bulk <- fixed(33e-9); label("Bulk IgG1 concentration during incubation (M)") # Methods / Figure 4; reference 33 nM (upper end of 6.6-33 nM)
    epi_density <- fixed(8.1e4); label("Total DNP epitope surface density, 5% DNP (1/um^2)") # Methods: 5% DNP-cap-DPPE ~ 81e3 DNP/um2
  })

  model({
    # ---- Geometric and surface-compartment constants ----
    # Screening-patch diameters and overlap length (Equation 6 and main
    # text), converted from nm to um so areas come out in um2.
    d1 <- 8.8e-3 # monovalent IgG screening-patch diameter, 8.8 nm (main text, ref. 11)
    gamma <- 1.6 # bivalent-IgG patch enlargement factor (main text, ref. 11)
    d2 <- 23e-3 # hexamer screening-patch diameter, 23 nm (main text, ref. 2)
    delta <- 2.9e-3 # dimer-pentamer rim-overlap length, 2.9 nm (main text)
    # alpha = concentration change (M) in a 1 um-high surface compartment per
    # 1 IgG/um2 associated or dissociated = 1 / (6.022e8) M (main text).
    alpha <- 1 / 6.022e8

    # Effective rates after the DNP-density and E430G multipliers (main text:
    # the Fab-DNP-dependent rates k1b, k3, k4 scale with adens; k3, k4 also
    # scale with the E430G factor nE430G).
    kon_igg <- 1.7 * kon_fab
    k_monovalent_bivalent_effective <- adens * k_monovalent_bivalent
    kon_fab_recruited_effective <- adens * ne430g * kon_fab_recruited
    kon_fab_oligomer_growth_effective <- adens * ne430g * kon_fab_oligomer_growth

    # Epitope-screening weights (Equation 6): number of epitopes a given
    # oligomer removes from the free pool (bound plus geometrically screened),
    # = screening area (um2) * total epitope density (1/um^2), dimensionless.
    w1m <- (3.141592653589793 * d1^2 / 4) * epi_density # w_{1,m}, monovalent monomer (y1)
    w1 <- (gamma * 3.141592653589793 * d1^2 / 4) * epi_density # w_1, bivalent monomer/dimer region
    w2 <- ((2 / 6) * 3.141592653589793 * d2^2 / 4 + d2 * delta) * epi_density # w_2
    w3 <- ((3 / 6) * 3.141592653589793 * d2^2 / 4 + d2 * delta) * epi_density # w_3
    w4 <- ((4 / 6) * 3.141592653589793 * d2^2 / 4 + d2 * delta) * epi_density # w_4
    w5 <- ((5 / 6) * 3.141592653589793 * d2^2 / 4 + d2 * delta) * epi_density # w_5
    w6 <- (3.141592653589793 * d2^2 / 4) * epi_density # w_6, hexamer (y11b)

    # ---- Initial conditions ----
    # All oligomer states empty; the surface compartment fills from the bulk
    # through kT; every epitope initially free.
    epi_unbound(0) <- epi_density

    # ---- Rate equations (Equation 5) ----
    # Each flux is the net rate written in the paper's grouped form; the
    # per-state derivatives dyXX are reused in the free-epitope balance.
    dy1 <- kon_igg * igg_surf * epi_unbound - koff_fab * olig_m1 - (k_monovalent_bivalent_effective * olig_m1 * epi_unbound - 2 * koff_fab * olig1b)
    dy1b <- (k_monovalent_bivalent_effective * olig_m1 * epi_unbound - 2 * koff_fab * olig1b) - (4 * kon_fc * olig1b * igg_surf - koff_fc * olig2b)
    dy2b <- (4 * kon_fc * olig1b * igg_surf - koff_fc * olig2b) - (kon_fab_recruited_effective * olig2b * epi_unbound - koff_fab * olig3b)
    dy3b <- (kon_fab_recruited_effective * olig2b * epi_unbound - koff_fab * olig3b) - (2 * kon_fc * olig3b * igg_surf - koff_fc * olig4b)
    dy4b <- (2 * kon_fc * olig3b * igg_surf - koff_fc * olig4b) - (kon_fab_oligomer_growth_effective * olig4b * epi_unbound - koff_fab * olig5b)
    dy5b <- (kon_fab_oligomer_growth_effective * olig4b * epi_unbound - koff_fab * olig5b) - (2 * kon_fc * olig5b * igg_surf - koff_fc * olig6b)
    dy6b <- (2 * kon_fc * olig5b * igg_surf - koff_fc * olig6b) - (kon_fab_oligomer_growth_effective * olig6b * epi_unbound - koff_fab * olig7b)
    dy7b <- (kon_fab_oligomer_growth_effective * olig6b * epi_unbound - koff_fab * olig7b) - (2 * kon_fc * olig7b * igg_surf - koff_fc * olig8b)
    dy8b <- (2 * kon_fc * olig7b * igg_surf - koff_fc * olig8b) - (kon_fab_oligomer_growth_effective * olig8b * epi_unbound - koff_fab * olig9b)
    dy9b <- (kon_fab_oligomer_growth_effective * olig8b * epi_unbound - koff_fab * olig9b) - (2 * kon_fc * olig9b * igg_surf - koff_fc * olig10b)
    dy10b <- (2 * kon_fc * olig9b * igg_surf - koff_fc * olig10b) - (kon_fab_oligomer_growth_effective * olig10b * epi_unbound - koff_fab * olig11b)
    dy11b <- (kon_fab_oligomer_growth_effective * olig10b * epi_unbound - koff_fab * olig11b)

    # Surface-compartment IgG: mass transport from the bulk minus the IgG
    # consumed by the monovalent (k1) and the Fc-recruitment (k2) binding
    # steps, converted from a surface density rate to a concentration rate by
    # alpha.
    digg_surf <- k_mass_transport * (cigg_bulk - igg_surf) -
      alpha * (
        (kon_igg * igg_surf * epi_unbound - koff_fab * olig_m1) +
          (4 * kon_fc * olig1b * igg_surf - koff_fc * olig2b) +
          (2 * kon_fc * olig3b * igg_surf - koff_fc * olig4b) +
          (2 * kon_fc * olig5b * igg_surf - koff_fc * olig6b) +
          (2 * kon_fc * olig7b * igg_surf - koff_fc * olig8b) +
          (2 * kon_fc * olig9b * igg_surf - koff_fc * olig10b)
      )

    # Free epitopes: each oligomer-forming flux removes its screening weight
    # of epitopes (Equation 5, last line).
    depi <- -w1m * dy1 -
      w1 * (dy1b + dy2b) -
      w2 * (dy3b + dy4b) -
      w3 * (dy5b + dy6b) -
      w4 * (dy7b + dy8b) -
      w5 * (dy9b + dy10b) -
      w6 * dy11b

    d/dt(olig_m1) <- dy1
    d/dt(olig1b) <- dy1b
    d/dt(olig2b) <- dy2b
    d/dt(olig3b) <- dy3b
    d/dt(olig4b) <- dy4b
    d/dt(olig5b) <- dy5b
    d/dt(olig6b) <- dy6b
    d/dt(olig7b) <- dy7b
    d/dt(olig8b) <- dy8b
    d/dt(olig9b) <- dy9b
    d/dt(olig10b) <- dy10b
    d/dt(olig11b) <- dy11b
    d/dt(igg_surf) <- digg_surf
    d/dt(epi_unbound) <- depi

    # ---- Derived outputs ----
    # Total oligomer density, the C1-activating fraction (tetramers or
    # larger, i.e. oligomers of >= 4 IgG: states olig6b-olig11b), and the
    # total surface-bound IgG density (for the epitope / IgG mass balance).
    olig_total <- olig_m1 + olig1b + olig2b + olig3b + olig4b + olig5b +
      olig6b + olig7b + olig8b + olig9b + olig10b + olig11b
    olig_tetraplus <- olig6b + olig7b + olig8b + olig9b + olig10b + olig11b
    igg_bound <- olig_m1 + olig1b + 2 * olig2b + 2 * olig3b + 3 * olig4b +
      3 * olig5b + 4 * olig6b + 4 * olig7b + 5 * olig8b + 5 * olig9b +
      6 * olig10b + 6 * olig11b
  })
}
