Amrite_2008_celecoxib_rat <- function() {
  description <- paste(
    "Preclinical (rat). Mechanistic ocular distribution model for retinal",
    "delivery of celecoxib from a periocular particulate formulation, used by",
    "Amrite et al. to simulate how nanoparticle size (clearance rate) and drug",
    "release rate shape retinal drug levels after posterior subconjunctival",
    "administration. A linear catenary chain carries released drug from a",
    "periocular formulation depot through the periocular site, the",
    "sclera-choroid-RPE, and into the retina, which also exchanges with a",
    "distribution compartment. The seven transfer/elimination rate constants are",
    "fixed from the authors' earlier celecoxib retinal PK model (reference 15,",
    "not on disk); the formulation release rate (krel) and the particle",
    "elimination rate (kelform) are the two scenario inputs the paper varies.",
    "Deterministic simulation model: no between-subject or residual variability.",
    "The retinal output is proportional to retinal celecoxib concentration;",
    "its absolute ng/mg calibration (dose amount and tissue volume) is not",
    "reported in this paper, so only the shape and the between-scenario",
    "comparison are reproducible. See the vignette Errata."
  )
  reference <- paste(
    "Amrite AC, Edelhauser HF, Kompella UB. (2008). Effect of circulation on the",
    "disposition and ocular tissue distribution of 20 nm nanoparticles after",
    "periocular administration. Mol Vis 14:150-160. PMID:18334929; PMCID:PMC2254958."
  )
  vignette <- "Amrite_2008_celecoxib_rat"
  units <- list(time = "min", dosing = "ng", concentration = "ng/mg")

  # Catenary ocular distribution chain (Figure 9 structural diagram, Table 1).
  # The states 1-4 are numbered as in the paper; `formulation` is the upstream
  # particulate depot that releases drug at rate krel and is itself cleared at
  # rate kelform (particle-size dependent).
  paper_specific_compartments <- c(
    "formulation",
    "periocular",
    "scrpe",
    "retina",
    "distribution"
  )
  paper_specific_parameters <- c(
    "k_dist_ret",
    "k_peri_elim",
    "k_peri_scrpe",
    "k_ret_dist",
    "k_ret_elim",
    "k_scrpe_elim",
    "k_scrpe_ret",
    "kelform"
  )

  # Celecoxib is loaded into the particulate formulation depot, which releases it
  # into the periocular site and is itself cleared with the particles.
  dosing <- "formulation"

  compartmentData <- list(
    formulation = list(
      analyte = "celecoxib in periocular particulate formulation",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    ),
    periocular = list(
      analyte = "released celecoxib (periocular site, compartment 1)",
      units = "ng/mg",
      specimen = "administration site",
      verified = TRUE
    ),
    scrpe = list(
      analyte = "celecoxib (sclera-choroid-RPE, compartment 2)",
      units = "ng/mg",
      specimen = "tissue",
      verified = TRUE
    ),
    retina = list(
      analyte = "celecoxib (compartment 3)",
      units = "ng/mg",
      specimen = "retina",
      verified = TRUE
    ),
    distribution = list(
      analyte = "celecoxib (retinal distribution compartment, compartment 4)",
      units = "ng/mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "healthy",
    dose_range = "400 ug periocular (posterior subconjunctival) dose of 20 nm particles in the disposition study; celecoxib simulations use a nominal formulation dose",
    notes = paste(
      "The structural model and the seven transfer/elimination rate constants",
      "(Table 1, K10/K12/K20/K23/K30/K34/K43) are inherited from the authors'",
      "earlier celecoxib retinal PK study (reference 15), which was fitted to",
      "celecoxib concentrations in Sprague-Dawley rat ocular tissues after",
      "periocular administration. Reference 15 is not on disk, so the absolute",
      "concentration calibration (periocular dose and retinal tissue volume) is",
      "not available; the model is linear, so the simulated retinal profile shape",
      "and the comparison between particle sizes and release rates reproduce the",
      "paper regardless of the absolute scale. The 20 nm particle elimination",
      "half-life (5.5 h) was estimated in this paper from the periocular",
      "disposition data; the 200 nm half-life (180 days) was assumed from the",
      "near-complete 2-month retention observed previously (reference 12)."
    )
  )

  ini({
    # Formulation release and particle (formulation) elimination -- the two
    # scenario inputs the paper varies (Figure 9; Discussion). Defaults here are
    # the Figure 9A, 20 nm case; override krel/kelform in simulation to reproduce
    # the other panels and particle sizes.
    krel <- fixed(0.016)
    label("Drug release rate constant from the formulation, Krel (1/min)") # Table 1 'Krel'; 0.016/min is the celecoxib pure-suspension in vivo release rate (Discussion, from reference 15)
    kelform <- fixed(0.0021004)
    label("Formulation (particle) elimination rate constant, Kefor (1/min)") # 20 nm particles: t1/2 = 5.5 h (Results; Figure 9 caption) -> ln(2)/(5.5*60 min) = 0.0021010/min. 200 nm: t1/2 = 180 d -> 2.674e-6/min

    # Fixed transfer/elimination micro-constants (Table 1, 1/min). All inherited
    # from reference 15 via Table 1 of this paper. Compartment numbering:
    # 1 = periocular site, 2 = sclera-choroid-RPE, 3 = retina, 4 = distribution.
    k_peri_elim <- fixed(0.123)
    label("Elimination rate constant from the periocular site, K10 (1/min)") # Table 1: K10 = 0.123
    k_peri_scrpe <- fixed(3.61e-04)
    label("Transfer rate constant periocular site to sclera-choroid-RPE, K12 (1/min)") # Table 1: K12 = 3.61E-04
    k_scrpe_elim <- fixed(0.035)
    label("Elimination rate constant from the sclera-choroid-RPE, K20 (1/min)") # Table 1: K20 = 0.035
    k_scrpe_ret <- fixed(0.061)
    label("Transfer rate constant sclera-choroid-RPE to retina, K23 (1/min)") # Table 1: K23 = 0.061
    k_ret_elim <- fixed(0.002)
    label("Elimination rate constant from the retina, K30 (1/min)") # Table 1: K30 = 0.002
    k_ret_dist <- fixed(0.045)
    label("Transfer rate constant retina to distribution compartment, K34 (1/min)") # Table 1: K34 = 0.045
    k_dist_ret <- fixed(0.001)
    label("Transfer rate constant distribution compartment to retina, K43 (1/min)") # Table 1: K43 = 0.001
  })
  model({
    # Linear catenary ocular distribution chain (Figure 9). Drug is released from
    # the particulate formulation into the periocular site at krel and the
    # formulation itself is cleared (with the particles) at kelform.
    d/dt(formulation) <- -(krel + kelform) * formulation
    d/dt(periocular) <- krel * formulation - (k_peri_elim + k_peri_scrpe) * periocular
    d/dt(scrpe) <- k_peri_scrpe * periocular - (k_scrpe_elim + k_scrpe_ret) * scrpe
    d/dt(retina) <- k_scrpe_ret * scrpe - (k_ret_elim + k_ret_dist) * retina +
      k_dist_ret * distribution
    d/dt(distribution) <- k_ret_dist * retina - k_dist_ret * distribution

    # Retinal celecoxib level (proportional to concentration; see Errata for the
    # absolute-scale caveat).
    Cretina <- retina
  })
}
