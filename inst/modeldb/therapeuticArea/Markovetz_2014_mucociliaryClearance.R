Markovetz_2014_mucociliaryClearance <- function() {
  description <- "Mechanistic (human). Physiologically-motivated compartment model of mucociliary clearance (MCC) and liquid absorption of inhaled radiolabelled probes from the cystic-fibrosis airway (Markovetz 2014). An inhaled dose is deposited in a distal-lung compartment, a large-airway super-compartment split into a functional-MCC and a non-functional-MCC sub-compartment by the fraction FFCA, and the trachea. The functional large-airway sub-compartment clears to the trachea by MCC (klt) while all lung compartments absorb into the bloodstream (klb large airway, kdb distal lung). The particle probe (Tc-99m sulfur colloid, MCC only) is obtained by setting klb = kdb = 0; the small-molecule probe (In-111 DTPA) uses all rates. Default parameters are the non-CF (healthy) adult group; CF (isotonic saline), CF (hypertonic saline), and pediatric-CF parameter sets are given in the vignette."
  reference <- paste(
    "Markovetz MR, Corcoran TE, Locke LW, Myerburg MM, Pilewski JM, Parker RS.",
    "A physiologically-motivated compartment-based model of the effect of inhaled",
    "hypertonic saline on mucociliary clearance and liquid transport in cystic",
    "fibrosis. PLoS One 2014;9(11):e111972.",
    "doi:10.1371/journal.pone.0111972.",
    sep = " "
  )
  vignette <- "Markovetz_2014_mucociliaryClearance"
  paper_specific_parameters <- c(
    "dep_central",
    "dep_peripheral",
    "dep_trachea",
    "f_large_airway_functional",
    "k_largeFunc_trachea"
  )
  units <- list(time = "min", dosing = "normalised counts", concentration = "% of initial lung counts")

  # Genuinely paper-mechanistic lung-region compartments; declared so
  # checkModelConventions() does not flag them as non-canonical. D / LF / LN /
  # T / B in the source (Figure 2, Table 2).
  paper_specific_compartments <- c(
    "distal",
    "largeFunc",
    "largeNonfunc",
    "trachea",
    "blood"
  )

  compartmentData <- list(
    # amounts are normalised radioactivity counts (fraction of deposited dose);
    # lung regions hold probe in the airway surface / epithelial lining fluid,
    # blood holds systemically absorbed probe.
    distal = list(
      analyte = "inhaled radiolabelled probe (In-111 DTPA or Tc-99m sulfur colloid)",
      units = "normalised counts",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    largeFunc = list(
      analyte = "inhaled radiolabelled probe (In-111 DTPA or Tc-99m sulfur colloid)",
      units = "normalised counts",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    largeNonfunc = list(
      analyte = "inhaled radiolabelled probe (In-111 DTPA or Tc-99m sulfur colloid)",
      units = "normalised counts",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    trachea = list(
      analyte = "inhaled radiolabelled probe (In-111 DTPA or Tc-99m sulfur colloid)",
      units = "normalised counts",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    blood = list(
      analyte = "inhaled radiolabelled probe (In-111 DTPA or Tc-99m sulfur colloid)",
      units = "normalised counts",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 41,
    n_studies = 1,
    age_range = "adults and children with CF and non-CF controls",
    disease_state = "cystic fibrosis and non-CF controls",
    dose_range = "inhaled aerosol of In-111 DTPA and Tc-99m sulfur colloid; 7% hypertonic saline or isotonic saline treatment",
    regions = "United States",
    notes = paste(
      "Functional imaging cohort of ref [10] (Locke 2014): adult CF (n = 12),",
      "pediatric CF (n = 9), non-CF controls (n = 9), of whom 11 adult CF",
      "subjects performed both a 7% hypertonic-saline and an isotonic-saline",
      "testing day. Clearance of the two aerosolised probes was followed over",
      "80 minutes by dynamic planar scintigraphy. Parameters were fit by",
      "nonlinear least-squares (MATLAB lsqnonlin) separately per patient group;",
      "there is no between-subject random-effect structure."
    )
  )

  ini({
    # Structural rate constants and FFCA are the free parameters fit by
    # least-squares separately per group; default values are the non-CF (NCF)
    # group. klt and kdb are the exact point estimates from Table 3; klb and
    # ffca are reported only graphically (Figure 7D, 7B) and are digitised.
    # Rate constants are kept un-logged so klb and kdb can be set to 0 for the
    # particle probe (Tc-99m sulfur colloid), as the paper does.
    k_largeFunc_trachea <- 0.0450; label("MCC rate constant, functional large airway to trachea (1/min)") # Table 3, NCF (0.0450 +/- 0.0085)
    ka_large_airway <- 0.0024; label("Absorption rate constant, large airway (1/min)") # Figure 7D, NCF (digitised)
    ka_distal_lung <- 0.0071; label("Absorption rate constant, distal lung (1/min)") # Table 3, NCF (0.0071 +/- 0.0005)
    f_large_airway_functional <- 0.75; label("Fraction of large airway with functional MCC (fraction)") # Figure 7B, NCF (digitised)

    # Deposition inputs (fractions of the deposited dose). Per-subject data in
    # the final model (counts in the first scintigraphy frame); here set to
    # representative values and fixed because they are inputs, not estimates.
    # 10% of inhaled dose assumed to deposit in the trachea (Sakagami, ref [15]);
    # the central/peripheral split of the lung deposit is the mean first-frame
    # central-to-whole-lung count ratio (~0.48) from Table S1.
    dep_central <- fixed(0.48); label("Deposited fraction in the central (large airway) lung region (fraction)") # Table S1, first-frame central/whole ratio
    dep_peripheral <- fixed(0.52); label("Deposited fraction in the peripheral (distal) lung region (fraction)") # Table S1, 1 - central fraction
    dep_trachea <- fixed(0.11); label("Deposited fraction in the trachea, relative to lung deposit (fraction)") # 10% of inhaled dose, Sakagami ref [15]
  })

  model({
    # Initial deposition. The central (large airway) deposit splits into the
    # functional- and non-functional-MCC sub-compartments by FFCA (Figure 2).
    largeFunc(0) <- f_large_airway_functional * dep_central
    largeNonfunc(0) <- (1 - f_large_airway_functional) * dep_central
    distal(0) <- dep_peripheral
    trachea(0) <- dep_trachea
    blood(0) <- 0

    # ODE system (Equations 1-5). MCC from the distal lung (D -> L) is
    # neglected over the 80-min timescale; kLT acts only on the functional
    # large-airway sub-compartment.
    d/dt(distal) <- -ka_distal_lung * distal
    d/dt(largeNonfunc) <- -ka_large_airway * largeNonfunc
    d/dt(largeFunc) <- -ka_large_airway * largeFunc - k_largeFunc_trachea * largeFunc
    d/dt(trachea) <- k_largeFunc_trachea * largeFunc
    d/dt(blood) <- ka_distal_lung * distal + ka_large_airway * (largeNonfunc + largeFunc)

    # Observables, as percentages of the initial lung counts (Figures 3-6).
    # lungRetention is the total probe remaining in the lung (the Tc-SC
    # retention curve when klb = kdb = 0); absorption is the fraction that has
    # reached the bloodstream (the DTPA absorption curve).
    lungRetention <- 100 * (distal + largeNonfunc + largeFunc) / (dep_central + dep_peripheral)
    absorption <- 100 * blood / (dep_central + dep_peripheral)
  })
}
