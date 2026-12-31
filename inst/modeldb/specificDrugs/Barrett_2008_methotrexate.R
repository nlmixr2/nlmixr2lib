Barrett_2008_methotrexate <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous high-dose",
    "methotrexate in patients aged 1 to 80 years with normal renal function",
    "or methotrexate-induced renal dysfunction (Barrett 2008; n = 240),",
    "used as the prior of a Bayesian-forecasting methotrexate dashboard.",
    "Linear elimination from the central compartment. Clearance is a",
    "two-class mixture (normal vs reduced clearance), selected per subject by",
    "the binary covariate MIX_FAST_ELIM, with a separate typical value and a",
    "separate exponential between-subject variability for each class.",
    "Exponential between-subject variability on V1, V2 and Q; additive",
    "residual error on log-transformed concentrations (lognormal) whose magnitude is not reported.",
    "No covariate effects are published.",
    sep = " "
  )
  reference <- paste(
    "Barrett JS, Mondick JT, Narayan M, Vijayakumar K, Vijayakumar S (2008).",
    "Integration of modeling and simulation into hospital-based decision",
    "support systems guiding pediatric pharmacotherapy.",
    "BMC Med Inform Decis Mak 8:6. doi:10.1186/1472-6947-8-6.",
    sep = " "
  )
  vignette <- "Barrett_2008_methotrexate"
  # Barrett 2008 Figure 3 plots concentrations from 1e-2 to 1e3 with an axis
  # labelled 'ng/mL'; that range only fits high-dose methotrexate in umol/L
  # (see the vignette Errata). CL and V are amount-unit agnostic, so doses in
  # umol give concentrations in umol/L, the unit of the dashboard (Figure 4)
  # and of the leucovorin-rescue nomograms.
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  compartmentData <- list(
    central = list(analyte = "methotrexate", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "methotrexate", units = "umol", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    MIX_FAST_ELIM = list(
      description = "Mixture-model clearance class: 1 = normal renal function (normal clearance), 0 = reduced clearance",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Latent class of the NONMEM clearance mixture. Barrett 2008 Methods:",
        "'clearance is approximated with a simple model defined by two",
        "different clearance distributions for the two populations' and",
        "'Clearance was implemented as a mixture model, where a patient is",
        "assigned to a population (normal or impaired clearance) based on the",
        "probability of that patient belonging to either population given",
        "their MTX plasma concentrations'. Table 2 gives CL_N (normal renal",
        "function) and CL_R (reduced renal function). MIX_FAST_ELIM = 1",
        "selects CL_N (8.13 L/h, BSV 41.2%); MIX_FAST_ELIM = 0 selects CL_R",
        "(2.59 L/h, BSV 82.0%). The population mixing probability is NOT",
        "reported anywhere in the paper, so the class must be supplied per",
        "subject (for example 1 for a patient with normal renal function and",
        "0 for a patient with methotrexate-induced renal dysfunction); no",
        "default population fraction is implied by this model."
      ),
      source_name = "mixture class (CL_N / CL_R)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 240L,
    n_observations = 2176L,
    age_range = "1 to 80 years",
    weight_range = "6.6 to 157 kg",
    sex_female_pct = 52,
    disease_state = paste(
      "Patients receiving high-dose intravenous methotrexate (paediatric",
      "oncology focus) with normal renal function or methotrexate-induced",
      "renal dysfunction; concentrations from standard clinical therapeutic",
      "drug monitoring."
    ),
    dose_range = "High-dose intravenous methotrexate; regimens and infusion durations not reported.",
    regions = "Not stated; authors at The Children's Hospital of Philadelphia, USA.",
    notes = paste(
      "Barrett 2008 Methods ('Methotrexate (MTX) Model'): 240 patients, 2176",
      "observations (1 to 56 per patient, mean 9), age 1 to 80 years, weight",
      "6.6 to 157 kg, approximately 48% male (52% female); NONMEM VI.",
      "Race, renal-function distribution, diagnosis mix and dosing protocols",
      "are not reported. The paper calls the model 'preliminary' (Figure 3",
      "caption) and its parameters 'priors' for Bayesian forecasting (Table 2)."
    )
  )

  ini({
    # Table 2 'Current population pharmacokinetic parameter priors used to
    # forecast methotrexate plasma concentrations in pediatric patients'
    # (Estimate column). The mixture estimates one clearance per class, so
    # each class takes a stratum suffix (mix1 = normal, mix2 = reduced).
    lcl_mix1 <- log(8.13); label("Clearance, normal-clearance class (L/h)")   # Table 2 'CL N' L/h 8.13
    lcl_mix2 <- log(2.59); label("Clearance, reduced-clearance class (L/h)")  # Table 2 'CL R' L/h 2.59
    lvc <- log(39.6); label("Central volume of distribution V1 (L)")          # Table 2 'V1' L 39.6
    lvp <- log(3.94); label("Peripheral volume of distribution V2 (L)")       # Table 2 'V2' L 3.94
    lq <- log(0.113); label("Inter-compartmental clearance Q (L/h)")          # Table 2 'Q' L/h 0.113

    # Between-subject variability. Methods: 'P_i = P_hat exp(eta_Pi)';
    # Table 2 'BSV' column in %, read as the log-normal CV and converted with
    # omega^2 = log(1 + CV^2). No covariances are reported (diagonal OMEGA).
    etalcl_mix1 ~ 0.156785 # Table 2 'CL N' BSV 41.2% -> log(1 + 0.412^2)
    etalcl_mix2 ~ 0.51426 # Table 2 'CL R' BSV 82.0% -> log(1 + 0.820^2)
    etalvc ~ 0.0431553 # Table 2 'V1' BSV 21.0% -> log(1 + 0.210^2)
    etalvp ~ 0.204227 # Table 2 'V2' BSV 47.6% -> log(1 + 0.476^2)
    etalq ~ 0.00569909 # Table 2 'Q' BSV 7.56% -> log(1 + 0.0756^2)

    # Residual error. Methods: 'ln(C_ij) = ln(C_hat_ij) + eps_ij', additive on
    # log-transformed concentrations. The magnitude of eps is not reported in
    # the paper, so the SD is fixed to 0 (typical/individual predictions only).
    expSd <- fixed(0); label("Residual SD on the log scale; not reported in the source (unitless)") # Methods: log-transformed additive error; SIGMA not reported
  })

  model({
    # Mixture-class selector (1 = normal clearance, 0 = reduced clearance).
    # Each class's clearance is built on its own line so both etas stay
    # mu-referenced; the selector then picks one.
    mixN <- MIX_FAST_ELIM
    mixR <- 1 - mixN
    clN <- exp(lcl_mix1 + etalcl_mix1)
    clR <- exp(lcl_mix2 + etalcl_mix2)
    cl <- mixN * clN + mixR * clR
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment disposition with first-order elimination; methotrexate
    # is infused intravenously into the central compartment.
    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma methotrexate concentration (umol/L; amounts umol, volumes L).
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
