# Preclinical (rat). Plasma and brain extracellular-fluid (ECF)
# population PK model for subcutaneous clozapine and its active
# metabolite norclozapine (N-desmethylclozapine) in male Wistar rats,
# with transit-compartment plasma-to-brain delays (Li 2014,
# J Transl Med 12:203; doi:10.1186/1479-5876-12-203).

Li_2014_clozapine_rat <- function() {
  description <- paste(
    "Preclinical (rat). Plasma and brain extracellular-fluid (ECF)",
    "population PK model for subcutaneous clozapine and its active",
    "metabolite norclozapine (N-desmethylclozapine) in male Wistar rats,",
    "measured by quantitative microdialysis in the medial prefrontal",
    "cortex after a single 10 mg/kg subcutaneous dose of clozapine (4",
    "rats) or norclozapine (5 rats) (Li 2014). Each species has a",
    "first-order absorption depot feeding a plasma (central) compartment",
    "with first-order elimination; the delayed appearance of drug in the",
    "brain ECF is captured with a transit-compartment chain from plasma",
    "to brain (two transit compartments for clozapine, one for",
    "norclozapine) and the return from brain to plasma is an apparent",
    "inter-compartmental clearance. Clozapine is converted to",
    "norclozapine in the plasma compartment through a separate apparent",
    "formation clearance (Clclo-met, about 10% of total clozapine",
    "clearance); norclozapine can also be dosed directly into its own",
    "depot. The brain apparent volumes of distribution of both species",
    "were fixed to previously published values. Between-animal",
    "variability was estimated on the clozapine inter-compartmental",
    "clearance, bioavailability and transit rate and on the norclozapine",
    "clearance, plasma volume and absorption rate; residual error is",
    "proportional and reported separately for each species in plasma and",
    "brain. The authors subsequently scaled this framework allometrically",
    "and coupled it with published human plasma PK to predict human brain",
    "ECF concentrations and receptor occupancy; that human translation",
    "depends on off-paper sources and is described in the vignette rather",
    "than packaged here.",
    sep = " "
  )
  reference <- paste(
    "Li CH, de Lange ECM, Wang C, et al. Prediction of brain clozapine",
    "and norclozapine concentrations in humans from a scaled",
    "pharmacokinetic model for rat brain and plasma pharmacokinetics.",
    "J Transl Med. 2014;12:203. doi:10.1186/1479-5876-12-203.",
    sep = " "
  )
  vignette <- "Li_2014_clozapine_rat"
  paper_specific_parameters <- c("lv_brain_ecf", "lv_brain_ecf_norcloz")
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")
  # Clearances are reported in L/min and rate constants in 1/min
  # (Table 1 and Figure 1), so time is minutes. Doses are 10 mg/kg
  # subcutaneous; for the mean body weights that is 3.5 mg clozapine
  # (0.35 kg) and 3.4 mg norclozapine (0.34 kg). Measured plasma and
  # brain concentrations are unbound (free) concentrations from
  # microdialysis; amount / apparent volume therefore yields an unbound
  # concentration in mg/L.

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    depot = list(analyte = "clozapine", units = "mg", specimen = "administration site", verified = FALSE),
    central = list(analyte = "clozapine", units = "mg", specimen = "plasma", verified = FALSE),
    transit1 = list(analyte = "clozapine", units = "mg", specimen = "not applicable", verified = FALSE),
    transit2 = list(analyte = "clozapine", units = "mg", specimen = "not applicable", verified = FALSE),
    ecf = list(analyte = "clozapine", units = "mg", specimen = "brain ISF", verified = FALSE),
    depot_norcloz = list(
      analyte = "norclozapine",
      units = "mg",
      specimen = "administration site",
      verified = FALSE
    ),
    central_norcloz = list(analyte = "norclozapine", units = "mg", specimen = "plasma", verified = FALSE),
    transit1_norcloz = list(
      analyte = "norclozapine",
      units = "mg",
      specimen = "not applicable",
      verified = FALSE
    ),
    ecf_norcloz = list(analyte = "norclozapine", units = "mg", specimen = "brain ISF", verified = FALSE)
  )

  # Both subcutaneous depots receive dose rows in user data; declaring them
  # keeps the metabolite depot (dosed only in the direct-norclozapine cohort)
  # from looking like an unreachable state and is read by the article-dose
  # scanner.
  dosing <- c("depot", "depot_norcloz")

  population <- list(
    species = "rat (Wistar, male)",
    n_subjects = 9L,
    n_studies = 1L,
    weight_range = "mean 0.35 kg (clozapine cohort, n = 4) and 0.34 kg (norclozapine cohort, n = 5)",
    sex_female_pct = 0,
    dose_range = paste(
      "Single 10 mg/kg subcutaneous dose of clozapine (4 rats) or of",
      "norclozapine (5 rats). Plasma sampled at 0, 15, 30, 60, 90, 120,",
      "240, 360, 480 min; brain ECF sampled by microdialysis at -30, 0,",
      "30, 60, ..., 480 min (18 points)."
    ),
    regions = "The Netherlands (Harlan, Zeist; BrainLink microdialysis probes)",
    notes = paste(
      "Four male Wistar rats received clozapine and five received",
      "norclozapine, each 10 mg/kg subcutaneously. Unbound clozapine and",
      "norclozapine were measured in plasma and in medial-prefrontal-cortex",
      "brain ECF by quantitative microdialysis with LC-MS/MS. Norclozapine",
      "concentrations in brain following clozapine dosing were not",
      "measurable, so the clozapine-to-brain norclozapine pathway is",
      "informed only by the direct-norclozapine cohort. Population PK fit in",
      "NONMEM 7.2 with FOCE-I (ADVAN13); parameter uncertainty from a",
      "1000-replicate non-parametric bootstrap (Table 1). The brain apparent",
      "volumes of distribution (Vclo-b, Vmet-b) were fixed to previously",
      "published values because estimating them gave very poor precision."
    )
  )

  ini({
    # ---- Clozapine structural typical values (Li 2014 Table 1) ----
    # All clearances are apparent (CL/F) and all volumes apparent (V/F);
    # Fclo is fixed to 1 so the apparent values equal the estimated ones.

    # Non-metabolic elimination clearance of clozapine. Total clozapine
    # clearance is lcl + lcl_form_norcloz; the Discussion confirms the
    # formation arm is 9.91% of total (0.055 / (0.5 + 0.055)).
    lcl <- log(0.5)
    label("Apparent non-metabolic elimination clearance of clozapine CLclo/F (L/min)") # Table 1: CLclo/F = 0.5 L/min (RSE 20.3%)

    # Apparent formation clearance of clozapine to norclozapine in the
    # clozapine plasma compartment (canonical lcl_form_<metab> family).
    lcl_form_norcloz <- log(0.055)
    label("Apparent clozapine-to-norclozapine formation clearance Clclo-met/F (L/min)") # Table 1: Clclo-met/F = 0.055 L/min (RSE 24.8%)

    lvc <- log(19.4)
    label("Apparent volume of distribution of clozapine in plasma Vclo-p/F (L)") # Table 1: Vclo-p/F = 19.4 L (RSE 40.3%)

    lka <- log(0.00801)
    label("First-order subcutaneous absorption rate constant of clozapine Kaclo (1/min)") # Table 1: Kaclo = 0.00801 1/min (RSE 14.7%)

    lq <- log(2.01)
    label("Apparent inter-compartmental (brain-to-plasma) clearance of clozapine Qclo/F (L/min)") # Table 1: Qclo/F = 2.01 L/min (RSE 40.8%)

    # Brain apparent volume of distribution, fixed to a previously
    # published value (Methods: estimating it gave very poor precision).
    lv_brain_ecf <- fixed(log(0.214))
    label("Apparent volume of distribution of clozapine in brain Vclo-b/F (L)") # Table 1: Vclo-b/F = 0.214 L FIXED

    lktr <- log(0.0125)
    label("Plasma-to-brain transit rate constant of clozapine Ktr1 (1/min)") # Table 1: Ktr1 = 0.0125 1/min (RSE 9.4%)

    # Bioavailability of clozapine, fixed to 1 (apparent-parameter anchor);
    # between-animal variability was estimated on it (ETA(2) in the control
    # stream, BAV Fclo in Table 1).
    lfdepot <- fixed(log(1))
    label("Bioavailability of clozapine Fclo; anchor, log(1) = 0 (fraction)") # Table 1: Fclo = 1 FIXED

    # ---- Norclozapine structural typical values (Li 2014 Table 1) ----
    lcl_norcloz <- log(0.419)
    label("Apparent elimination clearance of norclozapine CLmet/F (L/min)") # Table 1: CLmet/F = 0.419 L/min (RSE 18.8%)

    lvc_norcloz <- log(2.95)
    label("Apparent volume of distribution of norclozapine in plasma Vmet-p/F (L)") # Table 1: Vmet-p/F = 2.95 L (RSE 38.6%)

    lka_norcloz <- log(0.00277)
    label("First-order subcutaneous absorption rate constant of norclozapine Kamet (1/min)") # Table 1: Kamet = 0.00277 1/min (RSE 31%)

    lq_norcloz <- log(0.388)
    label("Apparent inter-compartmental (brain-to-plasma) clearance of norclozapine Qmet/F (L/min)") # Table 1: Qmet/F = 0.388 L/min (RSE 45%)

    lv_brain_ecf_norcloz <- fixed(log(0.25))
    label("Apparent volume of distribution of norclozapine in brain Vmet-b/F (L)") # Table 1: Vmet-b/F = 0.25 L FIXED

    lktr_norcloz <- log(0.00517)
    label("Plasma-to-brain transit rate constant of norclozapine Ktr2 (1/min)") # Table 1: Ktr2 = 0.00517 1/min (RSE 12.3%)

    lfdepot_norcloz <- fixed(log(1))
    label("Bioavailability of norclozapine Fmet; anchor, log(1) = 0 (fraction)") # Table 1: Fmet = 1 FIXED

    # ---- Between-animal variability (Li 2014 Table 1 "BAV" column) ----
    # Exponential model P_i = P_TV * exp(eta). The BAV column holds the
    # standard deviation of eta (omega), not the variance: the smallest
    # entry, Ktr1 = 0.05, is described in Results as "5% (Ktr1)", and for
    # an exponential model omega = 0.05 corresponds to CV ~ 5%, whereas a
    # variance of 0.05 would be CV ~ 23%. The ini() values below are
    # therefore omega^2 (SD squared), matching the NONMEM OMEGA scale.
    etalq ~ 0.193^2 # Table 1: BAV Qclo/F = 0.193 (RSE 33.6%)
    etalfdepot ~ 0.259^2 # Table 1: BAV Fclo = 0.259 (RSE 37.1%)
    etalktr ~ 0.05^2 # Table 1: BAV Ktr1 = 0.05 (RSE 48.9%)
    etalcl_norcloz ~ 0.111^2 # Table 1: BAV CLmet/F = 0.111 (RSE 74.8%)
    etalvc_norcloz ~ 0.168^2 # Table 1: BAV Vmet-p/F = 0.168 (RSE 51.1%)
    etalka_norcloz ~ 0.371^2 # Table 1: BAV Kamet = 0.371 (RSE 44.2%)

    # ---- Residual error (Li 2014 Table 1, proportional) ----
    # The combined additive+proportional model reduced to proportional
    # only; Results give these as percentages (10.9%, 3.7%, 7.6%, 1.4%),
    # i.e. proportional SDs on the fraction scale.
    propSd <- 0.109
    label("Proportional residual error, clozapine in plasma (fraction)") # Table 1: parent-plasma = 0.109
    propSd_Cecf <- 0.0367
    label("Proportional residual error, clozapine in brain ECF (fraction)") # Table 1: parent-brain = 0.0367
    propSd_norcloz <- 0.0762
    label("Proportional residual error, norclozapine in plasma (fraction)") # Table 1: metabolite-plasma = 0.0762
    propSd_Cecf_norcloz <- 0.014
    label("Proportional residual error, norclozapine in brain ECF (fraction)") # Table 1: metabolite-brain = 0.014
  })

  model({
    # Individual parameters (exponential IIV where estimated).
    cl <- exp(lcl)
    cl_form_norcloz <- exp(lcl_form_norcloz)
    vc <- exp(lvc)
    ka <- exp(lka)
    q <- exp(lq + etalq)
    v_brain_ecf <- exp(lv_brain_ecf)
    ktr <- exp(lktr + etalktr)
    fdepot <- exp(lfdepot + etalfdepot)

    cl_norcloz <- exp(lcl_norcloz + etalcl_norcloz)
    vc_norcloz <- exp(lvc_norcloz + etalvc_norcloz)
    ka_norcloz <- exp(lka_norcloz + etalka_norcloz)
    q_norcloz <- exp(lq_norcloz)
    v_brain_ecf_norcloz <- exp(lv_brain_ecf_norcloz)
    ktr_norcloz <- exp(lktr_norcloz)
    fdepot_norcloz <- exp(lfdepot_norcloz)

    # Disposition (amounts), transcribed from the NONMEM $DES control
    # stream in Additional file 1. Clozapine: absorption depot -> plasma
    # (central); plasma eliminates (cl), forms norclozapine (cl_form), and
    # feeds a two-compartment transit chain toward the brain ECF; brain
    # returns to plasma as an apparent inter-compartmental clearance. The
    # plasma gain uses q/vc while the brain loss uses q/vecf, exactly as
    # the as-run code does (the two differ because the clearance is
    # divided by the donor compartment's own volume on each side).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot -
      cl / vc * central -
      cl_form_norcloz / vc * central +
      q / vc * ecf -
      ktr * central
    d/dt(transit1) <- ktr * central - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(ecf) <- ktr * transit2 - q / v_brain_ecf * ecf

    # Norclozapine: formed from clozapine plasma (cl_form * Cc) and / or
    # dosed directly into its own depot; one transit compartment to the
    # brain ECF. Here brain loss and plasma gain both use q_norcloz /
    # vecf_norcloz, as in the as-run code.
    d/dt(depot_norcloz) <- -ka_norcloz * depot_norcloz
    d/dt(central_norcloz) <- cl_form_norcloz / vc * central +
      ka_norcloz * depot_norcloz -
      cl_norcloz / vc_norcloz * central_norcloz +
      q_norcloz / v_brain_ecf_norcloz * ecf_norcloz -
      ktr_norcloz * central_norcloz
    d/dt(transit1_norcloz) <- ktr_norcloz * central_norcloz -
      ktr_norcloz * transit1_norcloz
    d/dt(ecf_norcloz) <- ktr_norcloz * transit1_norcloz -
      q_norcloz / v_brain_ecf_norcloz * ecf_norcloz

    # Bioavailability (fixed to 1; carries between-animal variability for
    # clozapine).
    f(depot) <- fdepot
    f(depot_norcloz) <- fdepot_norcloz

    # Unbound concentrations (amount / apparent volume).
    Cc <- central / vc
    Cecf <- ecf / v_brain_ecf
    Cc_norcloz <- central_norcloz / vc_norcloz
    Cecf_norcloz <- ecf_norcloz / v_brain_ecf_norcloz

    Cc ~ prop(propSd)
    Cecf ~ prop(propSd_Cecf)
    Cc_norcloz ~ prop(propSd_norcloz)
    Cecf_norcloz ~ prop(propSd_Cecf_norcloz)
  })
}
