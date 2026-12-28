Koch_2021_levothyroxine <- function() {
  description <- paste(
    "One-compartment model of free thyroxine (FT4) in newborns and infants with congenital",
    "hypothyroidism treated with oral levothyroxine (Koch 2021). Oral LT4 is absorbed first-order",
    "(ka fixed) with fixed bioavailability into a T4 amount compartment that also receives a",
    "residual zero-order endogenous T4 production and is eliminated first-order (kel fixed); the",
    "compartment starts at the untreated equilibrium kendo/kel. FT4 is 0.03% of T4 divided by a",
    "volume that scales as a power of time-varying body weight, with IIV on the volume factor, the",
    "weight exponent and the endogenous production rate. Time in days.",
    sep = " "
  )
  reference <- paste(
    "Koch G, Steffens B, Leroux S, Gotta V, Schropp J, Gaechter P, Bachmann F, Welzel T, Janner M,",
    "L'Allemand D, Konrad D, Szinnai G, Pfister M.",
    "Modeling of levothyroxine in newborns and infants with congenital hypothyroidism: challenges",
    "and opportunities of a rare disease multi-center study.",
    "J Pharmacokinet Pharmacodyn. 2021;48(5):711-723. doi:10.1007/s10928-021-09765-w",
    sep = " "
  )
  vignette <- "Koch_2021_levothyroxine"
  units <- list(time = "day", dosing = "ug", concentration = "pmol/L")
  dosing <- "depot"

  # Koch 2021 Eqs. 4-6: A_B and A_C are T4 amounts in nmol. The mcg dose is
  # converted to nmol by the factor 1.29 inside the input function, so the
  # depot holds nmol once the dose has entered it.
  compartmentData <- list(
    depot = list(analyte = "levothyroxine", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "thyroxine (T4)", units = "nmol", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight, time-varying (current weight on each record)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Koch 2021 Eq. 7: V(W) = fV * (W(t)/W_Ref)^betaW with W(t) the current body weight, interpolated",
        "daily between the 474 recorded weights. W_Ref is described as 'the median of body weight of the",
        "underlying population' but no number is printed; the model uses 8.5 kg, back-solved by the",
        "maintainers from the cohort's baseline and last-follow-up FT4 medians (see the vignette).",
        "Cohort weight 3.3 kg (IQR 2.9-3.8) at treatment start and 11.3 kg (IQR 9.4-12.7) at the last",
        "follow-up (Koch 2021 Table 1)."
      ),
      source_name = "W"
    )
  )

  covariatesDataExcluded <- list(
    PNA = list(
      description = "Postnatal age at start of treatment",
      units = "months",
      type = "continuous",
      notes = "Tested (in days) on kendo with the power model; significant but driven by 4 patients with PNA > 50 days, so not retained (Koch 2021 Results)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Tested on all parameters with the Monolix categorical default; no effect (Koch 2021 Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 61L,
    n_studies = 1L,
    n_observations = 505L,
    age_range = "Postnatal age 3-231 days at start of treatment (median 7, IQR 6-9); follow-up to 98-769 days (median 602)",
    weight_range = "0.95-8.07 kg at start of treatment (median 3.3); 4.3-15 kg at last follow-up (median 11.3)",
    ga_range = "28.3-42.9 weeks (median 40.5, IQR 38.0-41.3; 13 missing)",
    sex_female_pct = 70,
    disease_state = paste(
      "Primary (thyroidal) congenital hypothyroidism detected by neonatal TSH screening; severity by",
      "first FT4: 18 severe (< 5 pmol/L), 17 moderate (5-10), 21 mild (>= 10), 5 without an initial FT4."
    ),
    dose_range = paste(
      "Oral levothyroxine once daily: 25 mcg/day (IQR 25-37.5, range 10-50; 8.8 mcg/kg/day) at start,",
      "50 mcg/day (IQR 37.5-50, range 15-75; 3.8 mcg/kg/day) at the last follow-up."
    ),
    regions = "Switzerland (University Children's Hospitals Basel and Zurich, University Hospital Bern, Children's Hospital Eastern Switzerland St. Gallen)",
    notes = paste(
      "Retrospective multi-center cohort, 01/1990 to 08/2018. FT4 measured with 34 different",
      "age- and assay-specific laboratory reference ranges was normalized to the Kapelari reference",
      "ranges with a time-dependent scale / location-scale formula (Koch 2021 Eq. 3, t_s = 150 days)",
      "before fitting; the model describes NORMALIZED FT4. Fit in Monolix 2020R1, -2LL 3268.",
      "A TSH feedback on kendo (time-varying TSH as 2- or 3-level categories or continuous functions)",
      "was tested and not retained."
    )
  )

  ini({
    lka <- fixed(log(20))
    label("Absorption rate constant of oral LT4 (1/day)") # Table 4, 'Absorption rate' ka = 20 1/day fix (FT4 peak at 2 h); no IIV
    lkel <- fixed(log(0.1))
    label("First-order T4 elimination rate constant (1/day)") # Table 4, 'Elimination rate' kel = 0.1 1/day fix (T4 half-life about 7 days); IIV dropped for shrinkage
    lvc <- log(4.96)
    label("Volume factor fV at the reference weight (L)") # Table 4, 'Multiplicative factor' fV = 4.96 l (RSE 3.7%)
    e_wt_vc <- 0.753
    label("Power exponent of body weight on the volume, betaW (unitless)") # Table 4, 'Power exponent' betaW = 0.753 (RSE 6.6%); estimated log-normal
    lksyn <- log(3.66)
    label("Residual endogenous zero-order T4 production rate kendo (nmol/day)") # Table 4, 'Endogenous production rate' kendo = 3.66 nmol/day (RSE 15.7%)
    lfdepot <- fixed(log(0.6))
    label("Oral bioavailability of LT4 (fraction)") # Results, 'We fixed the bioavailability to F = 0.6 in Eq. (4)'

    etalvc ~ 0.062001 # Table 4, omega_fV (SD) = 0.249 -> 0.249^2
    etae_wt_vc ~ 0.163216 # Table 4, omega_betaW (SD) = 0.404 -> 0.404^2
    etalksyn ~ 1.2544 # Table 4, omega_kendo (SD) = 1.12 -> 1.12^2

    propSd <- 0.228
    label("Proportional residual error on normalized FT4 (fraction)") # Table 4, 'Prop. residual error' = 0.228 (RSE 4.2%)
  })
  model({
    # Reference weight W_Ref of Eq. 7 ('the median of body weight of the
    # underlying population'); not printed in the paper. 8.5 kg is the
    # geometric mean of the two typical-value back-solves from the Table 3
    # normalized FT4 medians (baseline 10.3 kg, last follow-up 7.1 kg).
    wt_ref <- 8.5
    # Eq. 4: dose (mcg) -> nmol with the factor 1.29 (MW 776.9 g/mol).
    mcg_to_nmol <- 1.29

    ka <- exp(lka)
    kel <- exp(lkel)
    ksyn <- exp(lksyn + etalksyn)
    fdepot <- exp(lfdepot)
    # Eq. 7: V = fV * (W/W_Ref)^betaW; both fV and betaW are log-normal.
    wt_vc <- e_wt_vc * exp(etae_wt_vc)
    vc <- exp(lvc + etalvc) * (WT / wt_ref)^wt_vc

    # Eqs. 4-5, amounts in nmol; A_C(0) = kendo/kel (untreated equilibrium).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + ksyn - kel * central
    central(0) <- ksyn / kel
    f(depot) <- fdepot * mcg_to_nmol

    # Eq. 6: FT4 (pmol/L) = 0.3 * A_C / V; nmol -> pmol (x1000) times the
    # free fraction 0.03% (x0.0003).
    Cc <- 0.3 * central / vc
    Cc ~ prop(propSd)
  })
}
