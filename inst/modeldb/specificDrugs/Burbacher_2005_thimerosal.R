Burbacher_2005_thimerosal <- function() {
  description <- "Preclinical (infant cynomolgus monkey). Two-compartment toxicokinetic model with first-order absorption for total blood mercury after four weekly intramuscular doses of thimerosal (ethylmercury) in vaccines in infant macaques (Burbacher 2005); fit to mean blood total-Hg concentrations with parameters expressed per kg body weight"
  reference <- "Burbacher TM, Shen DD, Liberato N, Grant KS, Cernichiari E, Clarkson T. Comparison of blood and brain mercury levels in infant monkeys exposed to methylmercury or vaccines containing thimerosal. Environ Health Perspect. 2005;113(8):1015-1021. doi:10.1289/ehp.7712"
  vignette <- "Burbacher_2005_mercury"
  units <- list(time = "day", dosing = "ug", concentration = "ng/mL")

  # Issue #482: what each conceptual compartment holds. The model is solved
  # analytically through linCmt(), so there are no explicit d/dt() states;
  # these document the compartments linCmt() represents. The measured quantity
  # is total mercury in whole blood (Burbacher 2005, "Blood and brain Hg
  # measurements"); the dose is thimerosal (ethylmercury) given intramuscularly
  # mixed into thimerosal-free vaccines. linCmt() does not expose the
  # peripheral compartment of the two-compartment solution as a named state, so
  # only depot and central appear here; the peripheral tissue distribution is
  # still present in the analytic biexponential solve.
  compartmentData <- list(
    depot = list(
      analyte = "thimerosal (ethylmercury)",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "mercury (total)", units = "ug", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis), infant",
    n_subjects = 17L,
    n_studies = 1L,
    age_range = "0-49 days (dosed at birth and at 7, 14, 21 days of age)",
    weight_range = "255-420 g at birth (study mean birth weight 341 g)",
    dose_range = "Thimerosal (ethylmercury) in vaccines, total 20 ug Hg/kg intramuscularly on days 0, 7, 14, 21",
    regions = "Washington National Primate Research Center, Infant Primate Research Laboratory, USA",
    notes = "Model fit to the group-MEAN total blood Hg concentration-time data (n = 17 infant macaques) using the compartmental module of SAAM II; a one-compartment model failed to fit, and a two-compartment model captured the observed biphasic washout. No inter-individual variability was estimated. Parameters are apparent (Vc/F, Cl/F) and expressed per kg body weight. Blood sampling began on day 2, so the predicted peak concentrations are extrapolations (Burbacher 2005). Baseline design per Table 1; parameter estimates per Table 4."
  )

  ini({
    # Structural parameters from the two-compartment fit of the mean blood
    # total-Hg data (Burbacher 2005, Table 4). The paper reports the micro
    # rate constants (ka, k12, k21, k10) and the apparent central volume Vc/F
    # as primary estimates; Vss/F, Vp and Cl/F are derived. linCmt() here is
    # parameterized by ka, cl, vc, q, vp, which reproduce the reported micro
    # constants exactly:
    #   cl = Vc/F * k10 = 1.68 * 0.148 = 0.2486 L/day/kg (Table 4: Cl/F = 248 mL/day/kg)
    #   q  = Vc/F * k12 = 1.68 * 0.081 = 0.1361 L/day/kg
    #   so k10 = cl/vc = 0.148, k12 = q/vc = 0.081, k21 = q/vp = 0.1361/0.77 = 0.177 /day
    #   vp = Vss/F - Vc/F = 2.45 - 1.68 = 0.77 L/kg (Table 4)
    lka <- log(3.24); label("Absorption rate constant (1/day)")                      # Burbacher 2005 Table 4 (ka = 3.24 /day)
    lcl <- log(1.68 * 0.148); label("Apparent clearance Cl/F (L/day/kg)")            # Burbacher 2005 Table 4 (Cl/F = 248 mL/day/kg = Vc/F * k10)
    lvc <- log(1.68); label("Apparent central volume Vc/F (L/kg)")                   # Burbacher 2005 Table 4 (Vc/F = 1.68 L/kg)
    lq <- log(1.68 * 0.081); label("Apparent inter-compartmental clearance Q/F (L/day/kg)")  # Burbacher 2005 Table 4 (Q = Vc/F * k12)
    lvp <- log(0.77); label("Apparent peripheral volume Vp/F (L/kg)")                # Burbacher 2005 Table 4 (Vp = Vss/F - Vc/F = 0.77 L/kg)

    # Residual error. Burbacher 2005 ('Data analysis') states that 'a
    # fractional SD of 0.1 was used as the weighting scheme' for the SAAM II
    # regression of the mean data; encoded as a fixed 10% proportional error.
    propSd <- fixed(0.1); label("Proportional residual error; SAAM II weighting fractional SD (fraction)")  # Burbacher 2005 'Data analysis'
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Two-compartment, first-order absorption, first-order elimination.
    # linCmt() resolves the analytical solution from ka, cl, vc, q and vp.
    Cc <- linCmt()

    # Concentration units: dose ug / volume L = ug/L = ng/mL, matching the
    # measured whole-blood total-Hg units.
    Cc ~ prop(propSd)
  })
}
