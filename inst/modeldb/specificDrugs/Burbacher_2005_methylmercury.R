Burbacher_2005_methylmercury <- function() {
  description <- "Preclinical (infant cynomolgus monkey). One-compartment toxicokinetic model with first-order absorption for total blood mercury after four weekly oral (gavage) doses of methylmercury in infant macaques (Burbacher 2005); fit to mean blood total-Hg concentrations with parameters expressed per kg body weight"
  reference <- "Burbacher TM, Shen DD, Liberato N, Grant KS, Cernichiari E, Clarkson T. Comparison of blood and brain mercury levels in infant monkeys exposed to methylmercury or vaccines containing thimerosal. Environ Health Perspect. 2005;113(8):1015-1021. doi:10.1289/ehp.7712"
  vignette <- "Burbacher_2005_mercury"
  units <- list(time = "day", dosing = "ug", concentration = "ng/mL")

  # Issue #482: what each conceptual compartment holds. The model is solved
  # analytically through linCmt(), so there are no explicit d/dt() states;
  # these document the compartments linCmt() represents. The measured quantity
  # is total mercury in whole blood (Burbacher 2005, "Blood and brain Hg
  # measurements"); the dose is methylmercury hydroxide given by oral gavage.
  compartmentData <- list(
    depot = list(analyte = "methylmercury", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "mercury (total)", units = "ug", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis), infant",
    n_subjects = 17L,
    n_studies = 1L,
    age_range = "0-49 days (dosed at birth and at 7, 14, 21 days of age)",
    weight_range = "255-420 g at birth (study mean birth weight 341 g)",
    dose_range = "Methylmercury hydroxide 20 ug Hg/kg by oral gavage on days 0, 7, 14, 21",
    regions = "Washington National Primate Research Center, Infant Primate Research Laboratory, USA",
    notes = "Model fit to the group-MEAN total blood Hg concentration-time data (n = 17 infant macaques) using the compartmental module of SAAM II. No inter-individual variability was estimated. Parameters are apparent (V/F, Cl/F) and expressed per kg body weight. Birth weight mean 341 g; mean weight gain over the first 23 days 135 g (Burbacher 2005, Figure 1). Baseline design per Table 1; parameter estimates per Table 3."
  )

  ini({
    # Structural parameters from the one-compartment fit of the mean blood
    # total-Hg data (Burbacher 2005, Table 3). The paper reports the apparent
    # volume V/F, the absorption rate constant ka and the elimination rate
    # constant K as primary estimates; Cl/F is a derived quantity. linCmt()
    # here is parameterized by cl and vc, so the elimination rate it uses is
    # kel = cl/vc, which must reproduce the reported K. Apparent clearance
    # Cl/F = K * (V/F) = 0.0276 * 1.67 = 0.0461 L/day/kg (Table 3 reports
    # Cl/F = 46.1 mL/day/kg, confirming this product).
    lka <- log(2.07); label("Absorption rate constant (1/day)")                     # Burbacher 2005 Table 3 (ka = 2.07 /day)
    lcl <- log(1.67 * 0.0276); label("Apparent clearance Cl/F (L/day/kg)")          # Burbacher 2005 Table 3 (Cl/F = 46.1 mL/day/kg = K * V/F)
    lvc <- log(1.67); label("Apparent central volume V/F (L/kg)")                   # Burbacher 2005 Table 3 (V/F = 1.67 L/kg)

    # Residual error. Burbacher 2005 ('Data analysis') states that 'a
    # fractional SD of 0.1 was used as the weighting scheme' for the SAAM II
    # regression of the mean data; encoded as a fixed 10% proportional error.
    propSd <- fixed(0.1); label("Proportional residual error; SAAM II weighting fractional SD (fraction)")  # Burbacher 2005 'Data analysis'
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    # One-compartment, first-order oral absorption, first-order elimination.
    # linCmt() resolves the analytical solution from ka, cl and vc.
    Cc <- linCmt()

    # Concentration units: dose ug / volume L = ug/L = ng/mL, matching the
    # measured whole-blood total-Hg units.
    Cc ~ prop(propSd)
  })
}
