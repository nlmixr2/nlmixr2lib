Shinohara_2017_nickelOxide_rat <- function() {
  description <- paste(
    "Preclinical (rat, F344 male). Toxicokinetic pulmonary-clearance and",
    "lymphatic-translocation model for intratracheally administered nickel",
    "oxide (NiO) nanomaterials. A single lung-burden compartment is cleared",
    "by first-order kinetics (lumped macrophage-mediated mucociliary and",
    "lysosomal-dissolution routes); a parallel first-order flux translocates",
    "NiO from the lung to the thoracic lymph nodes. The intratracheal dose",
    "reaches the alveolar region with deposition fraction r. Default",
    "parameters are the NiO D (spherical) 5.0 mg/kg fit; all four particle",
    "types (A spherical, B wire, C irregular, D spherical) at three doses",
    "are reproduced in the vignette.",
    sep = " "
  )
  reference <- paste(
    "Shinohara N, Oshima Y, Kobayashi T, Imatanaka N, Nakai M, Ichinose T,",
    "Sasaki T, Zhang G, Fukui H, Gamo M. Kinetics and dissolution of",
    "intratracheally administered nickel oxide nanomaterials in rats.",
    "Part Fibre Toxicol. 2017;14(1):48. doi:10.1186/s12989-017-0229-x.",
    "PMCID: PMC5706298. Structural model: Figure 1 and Equations 2-3.",
    "Parameter estimates: Table 6.",
    sep = " "
  )
  vignette <- "Shinohara_2017_nickel_oxide_nanomaterials"
  paper_specific_parameters <- c("k_lung", "k_lung_lnode", "f_deposition_alveolar")

  units <- list(time = "day", dosing = "mg/kg", concentration = "mg/kg")
  # Intratracheal dose enters the lung-burden compartment
  dosing <- "lung"

  covariateData <- list()

  compartmentData <- list(
    lung = list(analyte = "nickel oxide", units = "mg/kg", specimen = "tissue", verified = TRUE),
    lnode = list(analyte = "nickel oxide", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat (F344/DuCrlCrlj, male)",
    n_subjects = 240L,
    n_studies = 1L,
    age_median = "12 weeks",
    weight_range = "256 +/- 11 g (mean +/- SD) at administration",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "0.67, 2.0, 6.0 mg/kg nominal single intratracheal administration",
      "(realised doses 0.45-5.8 mg/kg across particle types)",
      sep = " "
    ),
    regions = "Japan",
    notes = paste(
      "Five rats per particle/dose/time group, sacrificed on days 3, 28 and",
      "91. Total lung burden (lung after bronchoalveolar lavage plus BALF)",
      "is fitted by the clearance model; total thoracic lymph-node burden",
      "(right/left posterior mediastinal and parathymic nodes) gives the",
      "translocation data. Burdens normalised to body weight at",
      "administration (Table 4, Additional files 3-4).",
      sep = " "
    )
  )

  ini({
    k_lung <- fixed(0.0084)
    label("Pulmonary (lung) total first-order clearance rate constant (1/day)") # Table 6, NiO D 5.0 mg/kg: k_Lung = 0.0084
    f_deposition_alveolar <- fixed(0.88)
    label("Fraction of the administered dose reaching the alveolar region (fraction)") # Table 6, NiO D 5.0 mg/kg: r = 88%
    k_lung_lnode <- fixed(0.0014)
    label("Lung-to-thoracic-lymph-node translocation rate constant (1/day)") # Table 6, NiO D 5.0 mg/kg: k_Lung->Lym = 0.0014
  })

  model({
    # Figure 1 and Equations 2-3. The lung burden decays at the total
    # pulmonary clearance rate k_lung; a parallel first-order flux
    # k_lung_lnode feeds the thoracic lymph nodes. The balance of the lung
    # clearance (k_lung - k_lung_lnode) is mucociliary / dissolution loss and
    # is not tracked as a state. The intratracheal dose enters `lung` with
    # alveolar-deposition fraction r, giving the initial condition
    # B_Lung(0) = r * D (Equation 2).
    d/dt(lung) <- -k_lung * lung
    d/dt(lnode) <- k_lung_lnode * lung

    f(lung) <- f_deposition_alveolar
  })
}
