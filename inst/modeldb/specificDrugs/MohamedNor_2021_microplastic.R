MohamedNor_2021_microplastic <- function() {
  description <- paste(
    "Toxicokinetic (mechanistic lifetime mass-balance; original",
    "implementation in R/deSolve). Human lifetime accumulation of",
    "microplastic in a two-compartment GI-tract-and-tissue mass-balance",
    "model (Mohamed Nor et al. 2021, Environ Sci Technol). Constant daily",
    "microplastic intake from eight food types and from inhaled air enters",
    "the gut; a small intestinal-absorbed fraction (fabs) of the 1-10 um",
    "particles distributes to whole-body tissue, from which biliary",
    "excretion (ktis) returns particles to the gut, and egestion (kloss)",
    "clears the gut to stool. The 'Plastic Model' is run probabilistically",
    "by Monte Carlo over fitted intake distributions in the source; this",
    "file encodes the deterministic structural ODEs with adult",
    "median-scenario parameters (no random effects). The paper's coupled",
    "chemical-leaching submodel (biphasic sorption driven by a MERLIN-Expo",
    "whole-body PBPK) is a commercial-platform model whose ODEs are not",
    "written out, so it is not reproducible from on-disk sources and is not",
    "included; see the vignette Errata."
  )
  reference <- paste(
    "Mohamed Nor NH, Kooi M, Diepens NJ, Koelmans AA. Lifetime",
    "Accumulation of Microplastic in Children and Adults. Environ Sci",
    "Technol. 2021;55(8):5084-5096. doi:10.1021/acs.est.0c07384.",
    "Structural mass-balance equations (eqs 1-2) from the Methods;",
    "parameters from the Methods text and Supporting Information",
    "(Tables S1 and S6)."
  )
  vignette <- "MohamedNor_2021_microplastic"
  paper_specific_parameters <- c(
    "intakeFood",
    "intakeAir",
    "f_deposition_nasopharynx",
    "fanFood",
    "k_tissue_gut",
    "Mstool"
  )

  units <- list(time = "day", dosing = "particles", concentration = "particles/g")

  # Paper-mechanistic mass-balance states (whole GI tract and whole-body
  # tissue), not popPK canonicals.
  paper_specific_compartments <- c("gut", "tissue")

  compartmentData <- list(
    gut = list(
      analyte = "microplastic",
      units = "particles",
      specimen = "faeces",
      verified = TRUE
    ),
    tissue = list(
      analyte = "microplastic",
      units = "particles",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    age_range = "adult 19-70 years (child 1-18 years as an alternate scenario)",
    disease_state = "general population; global exposure assessment",
    dose_range = paste(
      "Chronic environmental intake. Median total microplastic number",
      "intake 883 particles/capita/day for adults and 553 for children",
      "(abstract); intake is a continuous zero-order input, not a dose",
      "event."
    ),
    regions = "global (WHO/FAO FOSCOLLAB consumption; worldwide literature survey)",
    notes = paste(
      "Probabilistic Monte Carlo exposure model (HEASI toolkit). This file",
      "holds the adult, median-biliary-excretion (ktis = 0.614/day)",
      "scenario. Intake values are products of the per-media median",
      "concentrations and ingestion rates from Table S6 (see the vignette",
      "Source trace for the eight food components); because the per-media",
      "inputs are right-skewed, the product-of-medians total used here",
      "(about 540 particles/capita/day, counting deposited air) is lower",
      "than the Monte Carlo population median of 883. Four biliary-excretion",
      "scenarios",
      "(ktis = 0, 0.067, 0.614, 8.30/day) and the child scenario are",
      "exercised in the vignette by overriding ini() values."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Deterministic structural toxicokinetic model. Every parameter is
    # FIXED; the source runs it by Monte Carlo over fitted input
    # distributions rather than estimating these from data. Values are the
    # adult, median-biliary-excretion scenario. All parameters are
    # paper-specific (environmental mass-balance), not popPK canonicals;
    # see the vignette Assumptions and deviations.
    # -------------------------------------------------------------------

    # Daily intake (particles/capita/day). Product of per-media median
    # concentrations x median ingestion rates (Table S6), summed; see the
    # vignette Source trace table for the eight food components.
    intakeFood <- fixed(92.8); label("Microplastic intake rate from the eight food media (particles/day)")  # Table S6, sum of median Ci * Iri over the 8 food media (adult)
    intakeAir <- fixed(537.4); label("Microplastic inhalation intake rate before deposition (particles/day)")  # Table S6, median Ca (10^1.56 /m3) * median InR (14.8 m3/day), adult

    f_deposition_nasopharynx <- fixed(0.83); label("Fraction of inhaled microplastic deposited in the nasopharynx and swallowed (fraction)")  # Methods text (ref 39)
    fa <- fixed(0.003); label("Intestinal absorbed fraction of 1-10 um microplastic (fraction)")  # Methods text: fabs = 0.3%
    fanFood <- fixed(0.753); label("Fraction of food microplastic in the absorbable 1-10 um range (fraction)")  # eq 4 with alpha_food = 1.60 -> 75.3% (Results text)

    # Biliary excretion rate constant, tissue back to gut. Kept on the
    # linear scale because the zero-excretion scenario (ktis = 0) is one of
    # the four the paper simulates. Default = median scenario.
    k_tissue_gut <- fixed(0.614); label("Biliary excretion rate constant, tissue to gut (1/day)")  # Table S1, median scenario (0, 0.067, 0.614, 8.30/day)

    # Egestion (faecal loss) rate constant from the gut. Triangular on
    # stool frequency; midpoint of the adult range used as the typical
    # value.
    kfeces <- fixed(1.7); label("Egestion loss rate constant from the gut (1/day)")  # Table S6, adult stool frequency triangular(0.4, 3), midpoint

    # Daily stool mass, used only to convert the gut egestion flux to a
    # stool concentration for validation. Midpoint of the adult range.
    Mstool <- fixed(423.5); label("Daily stool mass (g/day)")  # Table S6, adult stool mass triangular(51, 796), midpoint

    # No residual-error model is reported for this deterministic mechanistic
    # model. Stool concentration is the only endpoint the paper validates
    # against human data (Schwabl et al. 2019); the gut and tissue amounts
    # are latent (never measured in humans) and are returned as plain output
    # columns. FIXED placeholder residual; carries no information. See
    # Errata.
    propSd <- fixed(0.3); label("Proportional residual error placeholder, stool concentration (fraction)")  # not reported in Mohamed Nor 2021; placeholder only
  })

  model({
    # Intake partition into gut (unabsorbed) and tissue (absorbed) streams.
    # eq 1 (gut) and eq 2 (tissue) of Mohamed Nor et al. 2021. Air MP is
    # already in the 1-10 um range, so its size fraction (fa,n) is 1; only
    # the food stream carries fanFood.
    gutInFood <- (1 - fa * fanFood) * intakeFood
    gutInAir <- (1 - fa) * f_deposition_nasopharynx * intakeAir
    tisInFood <- fa * fanFood * intakeFood
    tisInAir <- fa * f_deposition_nasopharynx * intakeAir

    # Amounts in particles/capita. Gut and tissue start at 0 (birth); the
    # constant intake drives accumulation to steady state.
    d/dt(gut) <- gutInFood + gutInAir + k_tissue_gut * tissue - kfeces * gut
    d/dt(tissue) <- tisInFood + tisInAir - k_tissue_gut * tissue

    # Observables. gutMP / tissueMP are the accumulated amounts; stoolConc
    # is the egestion flux per stool mass (eq S2), the endpoint validated
    # against empirical stool data (Schwabl et al. 2019).
    gutMP <- gut
    tissueMP <- tissue
    stoolConc <- kfeces * gut / Mstool

    stoolConc ~ prop(propSd)
  })
}
