Ford_2020_retinol_bangladesh <- function() {
  description <- paste(
    "Whole-body retinol (vitamin A) kinetics in young Bangladeshi",
    "children (9-17 mo), the Bangladesh arm of the GloVitAS",
    "super-child compartmental analysis (Ford 2020). Deterministic",
    "WinSAAM model-based compartmental analysis of the geometric-mean",
    "fraction of an oral [13C10]retinyl acetate tracer dose appearing",
    "in plasma retinol over 28 d. Structure (paper Figure 1): an",
    "absorption delay (chylomicron digestion / processing until",
    "hepatocyte uptake), a hepatocyte pool, a plasma retinol-RBP pool",
    "(the sampling site), a larger exchangeable extravascular store",
    "(retinyl esters) and a smaller exchangeable store, with",
    "irreversible loss from the larger store and from plasma to",
    "non-recycling tissues. Group typical values only; the",
    "super-child design pools 1-2 samples per child into one",
    "composite curve, so there is no between-subject variability and",
    "no residual-error model. The three country arms (Bangladesh,",
    "the Philippines, Guatemala) were fit jointly with a",
    "partially-parallel model sharing most parameters; the",
    "Bangladesh arm has independent recycling and redistribution",
    "parameters. This file carries the Bangladesh column of Table 1.",
    "Sibling files: Ford_2020_retinol_guatemala,",
    "Ford_2020_retinol_philippines."
  )
  reference <- paste(
    "Ford JL, Green JB, Lietz G, Oxley A, Green MH.",
    "Use of Model-Based Compartmental Analysis and a Super-Child",
    "Design to Study Whole-Body Retinol Kinetics and Vitamin A Total",
    "Body Stores in Children from 3 Lower-Income Countries.",
    "J Nutr. 2020 Jan 1;150(1):186-197. doi:10.1093/jn/nxz225."
  )
  vignette <- "Ford_2020_retinol"

  # Whole-body vitamin-A tracer-kinetics states (fraction of the oral dose).
  # Not canonical PK compartments: the WinSAAM 6-component model numbers its
  # pools, and absorb1..absorb8 are the 8 sub-elements of the DN(3) = 8 WinSAAM
  # delay element that produces the DT(3) absorption lag.
  paper_specific_compartments <- c(
    "absorb1",
    "absorb2",
    "absorb3",
    "absorb4",
    "absorb5",
    "absorb6",
    "absorb7",
    "absorb8",
    "hepatocyte",
    "plasma",
    "store_large",
    "store_small"
  )

  # The oral tracer dose enters the first absorption-delay sub-element.
  dosing <- "absorb1"

  paper_specific_parameters <- c(
    "fabs",
    "lk_absorb",
    "lk_hepato_plasma",
    "lk_plasma_loss",
    "lk_plasma_store_large",
    "lk_plasma_store_small",
    "lk_store_large_loss",
    "lk_store_large_plasma",
    "lk_store_small_plasma"
  )
  units <- list(
    time = "day",
    dosing = "fraction of oral dose (the [13C10]retinyl acetate tracer dose is set to 1 so every state is a fraction of dose)",
    concentration = "fraction of oral dose in plasma retinol"
  )

  compartmentData <- list(
    absorb1 = list(analyte = "retinol", units = "fraction of dose", specimen = "administration site", verified = TRUE),
    absorb2 = list(analyte = "retinol", units = "fraction of dose", specimen = "administration site", verified = TRUE),
    absorb3 = list(analyte = "retinol", units = "fraction of dose", specimen = "administration site", verified = TRUE),
    absorb4 = list(analyte = "retinol", units = "fraction of dose", specimen = "administration site", verified = TRUE),
    absorb5 = list(analyte = "retinol", units = "fraction of dose", specimen = "administration site", verified = TRUE),
    absorb6 = list(analyte = "retinol", units = "fraction of dose", specimen = "administration site", verified = TRUE),
    absorb7 = list(analyte = "retinol", units = "fraction of dose", specimen = "administration site", verified = TRUE),
    absorb8 = list(analyte = "retinol", units = "fraction of dose", specimen = "administration site", verified = TRUE),
    hepatocyte = list(analyte = "retinol", units = "fraction of dose", specimen = "tissue", verified = TRUE),
    plasma = list(analyte = "retinol", units = "fraction of dose", specimen = "plasma", verified = TRUE),
    store_large = list(analyte = "retinol", units = "fraction of dose", specimen = "tissue", verified = TRUE),
    store_small = list(analyte = "retinol", units = "fraction of dose", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 87L,
    n_studies = 1L,
    age_range = "9-17 mo",
    age_median = "12 mo (group mean)",
    weight_median = "8.4 kg (group mean)",
    disease_state = "healthy young children; had recently received a high-dose vitamin A supplement in a national programme and were consuming primarily breast milk",
    dose_range = "single oral 400 ug (1.17 umol) [13C10]retinyl acetate tracer in 0.2 mL sunflower oil",
    regions = "urban slum areas of Dhaka, Bangladesh (GloVitAS)",
    notes = paste(
      "Group mean plasma retinol 0.785 umol/L; geometric-mean dietary",
      "vitamin A intake 352 ug RAE/d (weighted model input 1.24 umol",
      "RAE/d). Model-predicted total body vitamin A stores 198 umol",
      "(Table 2). Super-child composite: 1 blood sample per child; 40",
      "children sampled at 4 d and 5-6 at each of 10 other times",
      "(6 h-28 d). See the validation vignette for the steady-state",
      "masses used to derive the retinol-isotope-dilution coefficient",
      "FaS."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Fractional transfer coefficients L(I,J) from Ford 2020 Table 1
    # (partially-parallel model, Philippines column), each the fraction of
    # retinol in compartment J transferred to compartment I per day (1/d).
    # WinSAAM pool numbering: 3 = absorption delay, 4 = hepatocyte,
    # 5 = plasma, 6 = larger store, 7 = smaller store. The model is
    # deterministic (group typical values; no IIV, no residual error), so
    # every value is fixed().
    #
    # Absorption delay DT(3) = 0.206 d implemented as DN(3) = 8 WinSAAM
    # delay sub-elements, so the per-element rate constant is 8 / DT(3).
    # -------------------------------------------------------------------
    lk_absorb <- fixed(log(8 / 0.206)); label("Log per-element rate constant of the 8-element DT(3) absorption delay; 8/0.206 = 38.8 (1/day)") # Table 1: DT(3) = 0.206 d, deck DN(3) = 8
    fabs <- fixed(0.8); label("Fraction of delay-3 throughput absorbed to hepatocytes, L(4,3); the rest is L(0,3) = 0.2 unabsorbed loss (fraction)") # Table 1: L(4,3) = 0.8, L(0,3) = 0.2 (80% absorption efficiency)

    lk_hepato_plasma <- fixed(log(2.15)); label("Log hepatocyte-to-plasma secretion rate constant, L(5,4) (1/day)") # Table 1 Bangladesh: L(5,4) = 2.15 (independent for this group)
    lk_plasma_store_large <- fixed(log(12.3)); label("Log plasma-to-larger-store transfer rate constant, L(6,5) (1/day)") # Table 1 Bangladesh: L(6,5) = 12.3 (shared across groups)
    lk_store_large_plasma <- fixed(log(0.0217)); label("Log larger-store-to-plasma recycling rate constant, L(5,6) (1/day)") # Table 1 Bangladesh: L(5,6) = 0.0217 (independent for this group)
    lk_plasma_store_small <- fixed(log(13.9)); label("Log plasma-to-smaller-store transfer rate constant, L(7,5) (1/day)") # Table 1 Bangladesh: L(7,5) = 13.9 (independent for this group)
    lk_store_small_plasma <- fixed(log(1.59)); label("Log smaller-store-to-plasma recycling rate constant, L(5,7) (1/day)") # Table 1 Bangladesh: L(5,7) = 1.59 (independent for this group)
    lk_store_large_loss <- fixed(log(0.00246)); label("Log irreversible-loss rate constant from the larger store, L(10,6) (1/day)") # Table 1 Bangladesh: L(10,6) = 0.00246
    lk_plasma_loss <- fixed(log(1.30)); label("Log irreversible plasma-to-non-recycling-tissue loss rate constant, L(8,5) (1/day)") # Table 1 Bangladesh: L(8,5) = 1.30 (held fixed in the fit at [(intake*0.8)/2]/M(5))
  })

  model({
    # -------------------------------------------------------------------
    # Rate constants (1/day). All group typical values; see ini().
    # -------------------------------------------------------------------
    k_absorb <- exp(lk_absorb)
    k_hepato_plasma <- exp(lk_hepato_plasma)
    k_plasma_store_large <- exp(lk_plasma_store_large)
    k_store_large_plasma <- exp(lk_store_large_plasma)
    k_plasma_store_small <- exp(lk_plasma_store_small)
    k_store_small_plasma <- exp(lk_store_small_plasma)
    k_store_large_loss <- exp(lk_store_large_loss)
    k_plasma_loss <- exp(lk_plasma_loss)

    # -------------------------------------------------------------------
    # Absorption delay: the DN(3) = 8 WinSAAM delay sub-elements. The oral
    # tracer dose (set to 1) enters absorb1; material passes through the
    # 8 elements at rate k_absorb each, giving a mean delay DT(3) = 0.206 d.
    # The delay output (k_absorb * absorb8) is split L(4,3) = fabs to the
    # hepatocytes and L(0,3) = 1 - fabs to unabsorbed loss (not retained).
    # -------------------------------------------------------------------
    d/dt(absorb1) <- -k_absorb * absorb1
    d/dt(absorb2) <- k_absorb * absorb1 - k_absorb * absorb2
    d/dt(absorb3) <- k_absorb * absorb2 - k_absorb * absorb3
    d/dt(absorb4) <- k_absorb * absorb3 - k_absorb * absorb4
    d/dt(absorb5) <- k_absorb * absorb4 - k_absorb * absorb5
    d/dt(absorb6) <- k_absorb * absorb5 - k_absorb * absorb6
    d/dt(absorb7) <- k_absorb * absorb6 - k_absorb * absorb7
    d/dt(absorb8) <- k_absorb * absorb7 - k_absorb * absorb8

    # Hepatocytes (compartment 4): fed by the absorbed fraction of the
    # delay output, secreting retinol-RBP into plasma at L(5,4).
    d/dt(hepatocyte) <- fabs * k_absorb * absorb8 - k_hepato_plasma * hepatocyte

    # Plasma retinol-RBP (compartment 5, the sampling site): exchanges with
    # the two extravascular stores and loses retinol irreversibly to
    # non-recycling tissues (L(8,5)). The non-recycling tissue pool
    # (WinSAAM delay component 8) does not recycle to any observed state, so
    # it is represented here as the equivalent first-order plasma loss; the
    # paper notes DT(8) does not influence model results (see Errata).
    d/dt(plasma) <- k_hepato_plasma * hepatocyte +
      k_store_large_plasma * store_large +
      k_store_small_plasma * store_small -
      (k_plasma_store_large + k_plasma_store_small + k_plasma_loss) * plasma

    # Larger exchangeable store (compartment 6, retinyl esters): recycles to
    # plasma and is the main site of irreversible loss (L(10,6)).
    d/dt(store_large) <- k_plasma_store_large * plasma -
      (k_store_large_plasma + k_store_large_loss) * store_large

    # Smaller exchangeable store (compartment 7).
    d/dt(store_small) <- k_plasma_store_small * plasma -
      k_store_small_plasma * store_small

    # Observable: fraction of the oral tracer dose in plasma retinol.
    frac_dose_plasma <- plasma
  })
}
