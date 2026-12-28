Belova_2017_gdnf_rat <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment pharmacokinetic model of recombinant",
    "human glial cell line-derived neurotrophic factor (GDNF) in the rat",
    "striatum after convection-enhanced delivery (CED), from Belova 2017.",
    "The authors re-fit the published rat striatal GDNF concentration-time",
    "data of Hadaczek 2010 (two CED doses, 15 and 3 ug, with striatal GDNF",
    "measured 3, 7, 14, 21 and 28 days post-infusion) with a two-compartment",
    "model in NONMEM v7.2, taking the brain extracellular space as the central",
    "compartment, to estimate the micro rate constants k10 (central",
    "elimination), k12 and k21. Because k12 << k10 the disposition is",
    "dominated by k10, giving a striatal GDNF elimination half-life of about",
    "19 h (log(2)/k10); the small, slowly-equilibrating peripheral compartment",
    "produces a long terminal tail that matters only at the later sampling",
    "times. The fit reported only rate constants (no clearance or volume), so",
    "the central distribution volume is not identifiable from the source and",
    "is fixed to 1 here as a normalisation; absolute concentrations are not",
    "reproducible but the biexponential shape and the ~19 h dominant",
    "half-life are. No between-subject variability or residual error was",
    "reported (a typical-value fit used to derive the elimination rate for a",
    "convection-diffusion-reaction delivery model; the spatial delivery model",
    "is documented in the vignette but is a partial differential equation and",
    "is not packaged here)."
  )
  reference <- paste(
    "Belova EL, Shaffer CL, Trapa PE. Insights from mathematical modeling for",
    "convection-enhanced intraputamenal delivery of GDNF.",
    "Med Biol Eng Comput. 2017;55(11):2069-2077.",
    "doi:10.1007/s11517-017-1650-x.",
    "Rate constants re-estimated from the rat striatal GDNF CED data of",
    "Hadaczek P, Johnston L, Forsayeth J, Bankiewicz KS. Pharmacokinetics and",
    "bioactivity of GDNF and neurturin infused into the rat brain.",
    "Neuropharmacology. 2010;58(7):1114-1121."
  )
  vignette <- "Belova_2017_gdnf"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "GDNF (recombinant human)",
      units = "ug",
      specimen = "brain ISF",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "GDNF (recombinant human)",
      units = "ug",
      specimen = "brain ISF",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (whole striatum, CED infusion)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    dose_range = "3 and 15 ug GDNF, single CED infusion into the striatum",
    disease_state = "healthy rat striatum (preclinical)",
    notes = paste(
      "Rate constants re-estimated in Belova 2017 from the rat striatal GDNF",
      "concentration-time data of Hamilton 2001 (two CED doses, striatal GDNF",
      "assayed on days 3, 7, 14, 21 and 28). The number of animals is not",
      "restated in Belova 2017."
    )
  )

  ini({
    # Micro rate constants of the two-compartment disposition model, estimated
    # in NONMEM v7.2 (Methods, 'Elimination rate'; also Table 2 for k = k10).
    # Reported as mean(SE); all three are estimated (not fixed).
    lkel <- log(3.72e-2)
    label("Central elimination rate constant k10 (1/h)") # Methods 'Elimination rate': k10 = 3.72(0.44)x10^-2 1/h; Table 2 k = 3.72x10^-2 1/h
    lk12 <- log(7.12e-4)
    label("Central-to-peripheral rate constant k12 (1/h)") # Methods 'Elimination rate': k12 = 7.12(1.20)x10^-4 1/h
    lk21 <- log(3.81e-3)
    label("Peripheral-to-central rate constant k21 (1/h)") # Methods 'Elimination rate': k21 = 3.81(0.76)x10^-3 1/h

    # Central distribution volume: not reported by the source (only rate
    # constants were estimated). Fixed to 1 as a normalisation so Cc has
    # concentration form; absolute concentration is not identifiable.
    lvc <- fixed(log(1))
    label("Central volume; not reported, value 1 as a normalisation (mL)") # not reported in source

    # Residual error: not reported (typical-value fit). Fixed to zero.
    propSd <- fixed(0)
    label("Proportional residual error; ZERO - not reported in source (fraction)") # not reported: typical-value fit
  })

  model({
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    vc <- exp(lvc)

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
