Riley_2026_amantadine_horse <- function() {
  description <- paste(
    "Veterinary (Thoroughbred horse). Two-compartment population PK model for the",
    "NMDA-receptor antagonist amantadine in healthy adult Thoroughbred horses,",
    "fitted by nonlinear mixed-effects modelling (Phoenix NLME, FOCE with",
    "interaction) to plasma data from 8 horses given a single 5 mg/kg IV bolus and",
    "single oral doses of 3, 5 and 10 mg/kg amantadine hydrochloride in a",
    "randomized four-way crossover. Oral doses are absorbed first order (Ka) from a",
    "depot with a logit-normal bioavailability F; disposition is a central volume V",
    "with elimination clearance Cl and a peripheral volume V2 with distribution",
    "clearance Cl2. Volumes and clearances are reported per kilogram (L/kg,",
    "mL/min/kg) and scale linearly with WT (exponent 1 fixed); doses are in mg of",
    "amantadine hydrochloride as administered and concentrations in ng/mL.",
    "Exponential between-subject variability on V, V2, Cl, Cl2 and logit-scale",
    "variability on F (none on Ka); multiplicative (proportional) residual error.",
    "No covariates were tested (small sample)."
  )
  reference <- paste(
    "Riley HL, Mama KR, Jacobs ME, McKemie DS, Kass PH, Knych HK. (2026).",
    "Assessment of pharmacokinetic parameters, oral bioavailability, and",
    "physiological effects of amantadine in horses.",
    "BMC Veterinary Research 22:498.",
    "doi:10.1186/s12917-026-05672-9.",
    sep = " "
  )
  vignette <- "Riley_2026_amantadine_horse"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- c("depot", "central")

  # What each ODE state holds: Riley 2026 Methods 'Pharmacokinetic analysis'
  # and Results (2-compartment model; IV bolus into the jugular vein, oral
  # suspension into the oral cavity).
  compartmentData <- list(
    depot = list(analyte = "amantadine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "amantadine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amantadine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed adult-horse body weight. Riley 2026 Table 2 reports every volume and clearance",
        "per kilogram (L/kg, mL/min/kg) and all doses were given per kilogram, so WT enters as a",
        "linear multiplier (exponent 1) on vc, vp, cl and q. This per-kilogram normalization is the",
        "base model, not an estimated covariate effect: the Discussion states the small sample",
        "'precluded assessment of covariate effects'. Ka (1/h) and F are not weight-normalized.",
        "Study horses weighed 547.6 +/- 39.2 kg (mean +/- SD).",
        sep = " "
      ),
      source_name = "body weight (Riley 2026 Methods, Animals)"
    )
  )

  population <- list(
    species = "horse (Thoroughbred)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "3-6 years",
    weight_range = "547.6 +/- 39.2 kg (mean +/- SD)",
    sex_female_pct = 37.5,
    disease_state = "healthy, university-owned horses (normal physical examination, complete blood count and serum biochemistry)",
    dose_range = paste(
      "Single 5 mg/kg amantadine HCl IV bolus (compounded from pharmaceutical-grade powder, via a",
      "jugular catheter) and single oral doses of 3, 5 and 10 mg/kg amantadine HCl (tablets",
      "suspended in water, dosing syringe into the oral cavity), randomized balanced four-way",
      "crossover with a 2-week washout. Food withheld 10-12 h before and 2 h after dosing.",
      sep = " "
    ),
    sampling = paste(
      "Pre-dose and 5, 10, 15, 30, 45 min and 1, 2, 3, 4, 5, 6, 8, 12, 18, 24, 30, 36, 48, 72 and",
      "96 h after each dose. LC-MS/MS assay with a limit of quantitation of 0.1 ng/mL;",
      "concentrations below it were excluded from the model.",
      sep = " "
    ),
    regions = "USA (University of California, Davis)",
    notes = paste(
      "5 geldings and 3 mares. Observed transient ataxia/hypometria in 5/8 horses at 5-15 min after",
      "the IV dose, at plasma concentrations of about 2,000-4,700 ng/mL; no neurological signs after",
      "oral dosing. Step counts, heart rate and gastrointestinal borborygmi were analysed by",
      "repeated-measures ANOVA only (no exposure-response model).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Structural parameters -- Riley 2026 Table 2 ('Fitted Model Parameters')
    # =====================================================================
    # The CV(%) column next to each typical value in Table 2 is the
    # precision (RSE) of the estimate, not between-subject variability; BSV
    # is the separate 'Between subject variability' block. Clearances are
    # printed in mL/min/kg and converted here to L/h/kg (x 60 / 1000) so
    # that, with doses in mg and volumes in L, the time unit is hours.
    # Naming map: V -> vc, V2 -> vp, Cl -> cl, Cl2 -> q, Ka -> ka,
    # Fbio -> fdepot.
    lka <- log(3.16); label("First-order oral absorption rate constant Ka (1/h)")                       # Table 2: tvKa = 3.16 1/h (CV 20.3%)
    lvc <- log(3.19); label("Weight-normalized central volume of distribution V (L/kg)")                 # Table 2: tvV = 3.19 L/kg (CV 11.8%)
    lvp <- log(2.17); label("Weight-normalized peripheral volume of distribution V2 (L/kg)")             # Table 2: tvV2 = 2.17 L/kg (CV 10.7%)
    lcl <- log(22.4 * 60 / 1000); label("Weight-normalized elimination clearance Cl (L/h/kg)")           # Table 2: tvCl = 22.4 mL/min/kg (CV 7.92%) = 1.344 L/h/kg
    lq <- log(6.78 * 60 / 1000); label("Weight-normalized intercompartmental clearance Cl2 (L/h/kg)")     # Table 2: tvCl2 = 6.78 mL/min/kg (CV 18.4%) = 0.4068 L/h/kg
    # Methods: 'bioavailability ... was modeled using a logit-normal
    # distribution because it is constrained between 0 and 1', so F is held
    # on the logit scale and mapped back with expit() in model().
    logitfdepot <- qlogis(0.232); label("Logit of oral bioavailability F; F = 0.232 (unitless)")         # Table 2: tvFbio = 23.2% (CV 13.6%)

    # =====================================================================
    # Between-subject variability -- Riley 2026 Table 2, BSV block
    # =====================================================================
    # The first number of each BSV row is the omega^2 variance and the
    # second its %CV: 100 * sqrt(exp(omega^2) - 1) reproduces the printed
    # %CV to within rounding (V 31.2 vs 31.1, V2 19.9, Cl 20.7 vs 20.6,
    # Cl2 40.9 vs 40.8, Fbio 38.3 vs 38.5). Methods: 'a diagonal
    # variance-covariance matrix was used'. Table 2 lists no BSV for Ka,
    # so none is carried. F's variance is on the logit scale.
    etalvc ~ 0.093           # Table 2 BSV: V 0.093 (31.1 %CV)
    etalvp ~ 0.039           # Table 2 BSV: V2 0.039 (19.9 %CV)
    etalcl ~ 0.042           # Table 2 BSV: Cl 0.042 (20.6 %CV)
    etalq ~ 0.154            # Table 2 BSV: Cl2 0.154 (40.8 %CV)
    etalogitfdepot ~ 0.138   # Table 2 BSV: Fbio 0.138 (38.5 %CV), logit scale

    # =====================================================================
    # Residual error -- Riley 2026 Results and Table 2
    # =====================================================================
    # Results: 'a 2-compartment multiplicative error model ... gave the best
    # fit'. Phoenix's multiplicative model is C = f * (1 + eps) with
    # SD(eps) = stdev0, i.e. proportional error.
    propSd <- 0.40; label("Proportional residual error (fraction)")                                     # Table 2: stdev0 = 0.40 (CV 3.82%)
  })

  model({
    # Individual parameters. Volumes and clearances are per kilogram in
    # Table 2 and scale linearly with WT (exponent 1).
    ka <- exp(lka)
    vc <- exp(lvc + etalvc) * WT
    vp <- exp(lvp + etalvp) * WT
    cl <- exp(lcl + etalcl) * WT
    q <- exp(lq + etalq) * WT

    # Logit-normal oral bioavailability (Methods).
    fdepot <- expit(logitfdepot + etalogitfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Oral doses enter `depot`; the IV bolus is given into `central`.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # Dose in mg and volume in L give mg/L; x 1000 converts to ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
