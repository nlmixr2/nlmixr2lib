Borkenstein_2026_triamcinolone <- function() {
  description <- paste(
    "Theoretical one-compartment intravitreal PK model of triamcinolone",
    "acetonide after an intravitreal bolus (4 mg/0.1 mL reference dose), with",
    "instantaneous mixing in the vitreous cavity and first-order elimination",
    "(assumed literature half-life 18 days). The distribution volume is the",
    "vitreous cavity volume computed from ocular axial length with the VIVEX",
    "formula, V = (pi/6) x AL^3 x [0.76 + 0.012 x (AL - 24)] mm^3. Deterministic",
    "(no IIV or residual error); not fitted to data. Solution-equivalent",
    "approximation of a crystalline suspension.",
    sep = " "
  )
  reference <- paste(
    "Borkenstein AF, Borkenstein EM, Lira RPC. Geometry-Based Intravitreal",
    "Pharmacokinetics: A Theoretical Pharmacokinetic Modeling Study Using",
    "Triamcinolone Acetonide and Vancomycin as Representative Intravitreal",
    "Agents. Clin Ophthalmol. 2026;20:584374. doi:10.2147/OPTH.S584374.",
    "PMID 41847525; PMCID PMC12991376.",
    sep = " "
  )
  vignette <- "Borkenstein_2026_intravitreal_geometry"
  units <- list(time = "day", dosing = "mg", concentration = "mg/mL")
  dosing <- "vitreous"

  covariateData <- list(
    AXIAL_LENGTH = list(
      description = "Ocular axial length of the injected eye",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets the vitreous cavity volume through the VIVEX formula (Methods,",
        "Anatomical Modeling). The paper models three archetype eyes, 20 mm",
        "(small hyperopic), 23.5 mm (emmetropic) and 30 mm (large myopic), and",
        "a Monte Carlo population with AL ~ Normal(23.5, 2.5) mm."
      ),
      source_name = "AL"
    )
  )

  compartmentData <- list(
    vitreous = list(analyte = "triamcinolone acetonide", units = "mg", specimen = "vitreous", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 0L,
    disease_state = paste(
      "Theoretical eyes receiving intravitreal triamcinolone acetonide for",
      "posterior-segment disease (macular edema, diabetic retinopathy,",
      "non-infectious posterior uveitis)."
    ),
    dose_range = "4 mg in 0.1 mL intravitreal bolus",
    notes = paste(
      "No subjects were studied: the model is a theoretical construction with",
      "an assumed literature half-life. Archetype eyes AL 20, 23.5 and 30 mm",
      "(VV 2.98, 5.12 and 11.76 mL; Table 1); Monte Carlo of 10,000 virtual",
      "eyes with AL ~ Normal(23.5 mm, 2.5 mm). Pharmacodynamic threshold",
      "0.1 mg/mL defines the effective duration t_eff = ln(C0/0.1)/k and the",
      "Vitreous Therapeutic Index TI = C0/0.1 (computed in the vignette)."
    )
  )

  ini({
    lkel <- fixed(log(log(2) / 18)); label("Intravitreal elimination rate constant k = ln(2)/t1/2 (1/day)") # Results, Size-Stratified Modeling for TA: 't1/2 of approximately 18 days'; k = 0.0385 1/day; Figure 1 legend 'half-life of 18 days'
  })

  model({
    kel <- exp(lkel)

    # VIVEX formula (Methods, Anatomical Modeling): vitreous volume in mm^3 from
    # axial length in mm, divided by 1000 to give mL. 0.76 and 0.012 are the
    # published VIVEX coefficients; 24 mm is the formula's centring length.
    v_vitreous <- (pi / 6) * AXIAL_LENGTH^3 * (0.76 + 0.012 * (AXIAL_LENGTH - 24)) / 1000

    # Methods, Pharmacokinetic Framework: C(t) = (D/V) exp(-k t), instantaneous
    # and homogeneous distribution of the bolus in the vitreous cavity.
    d/dt(vitreous) <- -kel * vitreous

    Cvitreous <- vitreous / v_vitreous
  })
}
