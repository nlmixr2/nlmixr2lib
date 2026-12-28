Huang_2008_bchehsa_pig <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment population PK model for a recombinant",
    "human butyrylcholinesterase-human serum albumin fusion protein (BChE/hSA,",
    "~150 kDa, produced in vitro in BHK cells) following a single 10 mg/kg",
    "intravenous dose in juvenile pigs (Huang 2008). Disposition is",
    "parameterised directly in micro-rate constants as reported",
    "(K = elimination from the central compartment, K12 and K21 the",
    "intercompartmental constants, Vc the central volume); the fusion",
    "substantially prolongs the terminal half-life (~32 h) relative to",
    "tetramer-enriched recombinant BChE (~3 h; see Huang_2008_bche_pig). The",
    "observable is plasma BChE activity measured by the Ellman assay, to which",
    "a constant background (Vehicle) term is added. Parameters are the average",
    "post-hoc Bayesian estimates from a 2-subject cohort, so the reported",
    "between-subject CV% is empirical rather than an estimated variance and no",
    "residual-error model was reported."
  )
  reference <- paste(
    "Huang YJ, Lundy PM, Lazaris A, Huang Y, Baldassarre H, Wang B,",
    "Turcotte C, Cote M, Bellemare A, Bilodeau AS, Brouillard S, Touati M,",
    "Herskovits P, Begin I, Neveu N, Brochu E, Pierson J, Hockley DK,",
    "Cerasoli DM, Lenz DE, Wilgus H, Karatzas CN, Langermann S.",
    "Substantially improved pharmacokinetics of recombinant human",
    "butyrylcholinesterase by fusion to human serum albumin.",
    "BMC Biotechnol. 2008;8:50. doi:10.1186/1472-6750-8-50",
    sep = " "
  )
  vignette <- "Huang_2008_butyrylcholinesterase_pig"
  # The dose is quantified by BChE activity (720 units = 1 mg purified plasma
  # huBChE), so dose and the compartment states are in activity units and the
  # concentration is activity per mL. Vc is reported in L, so the observable
  # divides by 1000 to reach unit/mL.
  units <- list(time = "h", dosing = "units", concentration = "unit/mL")

  # Issue #482: what each ODE state holds. Both states carry BChE activity
  # (Ellman-assay units) of the fusion protein in plasma (Huang 2008 Table 1,
  # 2-compartment model).
  paper_specific_parameters <- c("bl_bche")

  compartmentData <- list(
    central = list(
      analyte = "butyrylcholinesterase-albumin fusion",
      units = "U",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "butyrylcholinesterase-albumin fusion",
      units = "U",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "pig (juvenile, ~20 kg)",
    n_subjects = 2,
    disease_state = "healthy",
    dose_range = "10 mg/kg single IV",
    notes = paste(
      "Two juvenile pigs of ~20 kg received 10 mg/kg i.v. of in-vitro-produced,",
      "partially purified BChE/hSA fusion protein; plasma BChE activity was",
      "sampled at 1, 2.5, 5, 15, 30 min, 1, 2, 4, 8 h then 24, 48, 72, 96 h",
      "and analysed with the Ellman assay. Parameters are average post-hoc",
      "Bayesian estimates (NONMEM v5, 2-compartment model; Huang 2008 Table 1,",
      "Methods 'Pharmacokinetic study of in vitro purified BChE/hSA')."
    )
  )

  ini({
    # Structural disposition - Huang 2008 Table 1, row 'BChE/hSA produced in
    # vitro' (average post-hoc Bayesian estimates, n = 2).
    lkel <- log(0.0579); label("Elimination rate constant from the central compartment (1/h)") # Table 1 K = 0.0579 /h (CV 0.0%)
    lk12 <- log(0.0993); label("Central to peripheral1 rate constant (1/h)") # Table 1 K12 = 0.0993 /h (CV 100%)
    lk21 <- log(0.103); label("Peripheral1 to central rate constant (1/h)") # Table 1 K21 = 0.103 /h (CV 99.9%)
    lvc <- log(0.581); label("Central volume of distribution (L)") # Table 1 Vc = 0.581 L (CV 0.0%)
    bl_bche <- 1.83; label("Background plasma BChE activity (U/mL)") # Table 1 Vehicle = 1.83 U/mL (CV 0.0%)

    # Between-subject variability - reported as the empirical CV% of the n = 2
    # post-hoc Bayesian estimates (Huang 2008 Table 1); encoded as log-normal
    # omega^2 = log(1 + CV^2). Only the intercompartmental constants had a
    # non-zero reported CV (both ~100%); K, Vc and Vehicle were reported with
    # CV 0.0% so carry no eta.
    etalk12 ~ 0.6931 # omega^2 = log(1 + 1.000^2); Table 1 K12 CV 100%
    etalk21 ~ 0.6922 # omega^2 = log(1 + 0.999^2); Table 1 K21 CV 99.9%

    # Residual error not reported by Huang 2008 (post-hoc Bayesian summary of an
    # external NONMEM analysis); held at zero. See vignette Errata.
    propSd <- fixed(0); label("Proportional residual error (fraction)")
  })

  model({
    # Individual disposition parameters (micro-constant parameterisation, as
    # the model was reported).
    kel <- exp(lkel)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    vc <- exp(lvc)

    # Two-compartment IV disposition.
    d / dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Measured plasma BChE activity: drug (units/L -> unit/mL) plus the
    # constant assay background (Vehicle).
    Cc <- central / vc / 1000 + bl_bche
    Cc ~ prop(propSd)
  })
}
