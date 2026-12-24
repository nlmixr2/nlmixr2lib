Chakravarty_2023_propofol_nhpA <- function() {
  description <- paste(
    "Preclinical (rhesus macaque, animal NHP-A). Individual PK-PD model of",
    "intravenous propofol and a local-field-potential marker of",
    "unconsciousness (MOU, the baseline-normalised 20-30 Hz prefrontal LFP",
    "power) fitted by nonlinear least squares to one session of one animal",
    "(Chakravarty 2023). The propofol PK is a two-compartment mamillary",
    "model written in modal form: two first-order modes with eigenvalues",
    "lambda1 = -0.0425 1/min and lambda2 = -509.4326 1/min are both driven by",
    "the infusion rate, and their difference is the effect-site amount xe",
    "(mg). The MOU falls from its baseline beta0 through an inhibitory",
    "sigmoid Emax function of xe (betamax 5.2299, beta50 249.8976 mg, Hill",
    "1.7543). The model was used to design the animal-specific closed-loop",
    "anesthesia delivery controller. The companion fit for the second",
    "animal is modellib('Chakravarty_2023_propofol_nhpB').",
    sep = " "
  )
  reference <- paste(
    "Chakravarty S, Donoghue J, Waite AS, Mahnke M, Garwood IC, Gallo S,",
    "Miller EK, Brown EN. (2023). Closed-loop control of anesthetic state in",
    "nonhuman primates. PNAS Nexus 2(10):pgad293.",
    "doi:10.1093/pnasnexus/pgad293. PMCID: PMC10619513.",
    sep = " "
  )
  vignette <- "Chakravarty_2023_propofol"
  units <- list(time = "min", dosing = "mg", concentration = "unitless")
  # No drug concentration is modelled. units$concentration documents the
  # only output, the MOU, a ratio of 20-30 Hz LFP power in dB to its
  # pre-infusion median. The states hold propofol AMOUNTS (mg): xe(t) is the
  # effect-site amount. Time is minutes and the infusion rate mg/min:
  # Fig. 3C/D plot u(t) in mg/min against t in min and xe(t) in mg, and the
  # printed eigenvalues reproduce the Fig. 3C xe trace (80 mg at 60 min)
  # only on that time base.

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Not a model covariate. NHP-A weighed approximately 13 kg (Methods,",
        "Experimental subjects); body weight only converts the protocol",
        "infusion rates given in mg/kg/min (0.285 open-loop, 0.4 maximum)",
        "into the mg/min infusion rates the model takes as input."
      ),
      source_name = "weight"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "propofol",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE,
      notes = paste(
        "Fast input state of the two-state realisation of the paper's modal",
        "PK; not a plasma amount (the paper's PK model has no measured",
        "concentration)."
      )
    ),
    effect = list(
      analyte = "propofol",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Effect-site amount xe(t) of Eq. 2 / Eq. 6."
    )
  )

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = 1L,
    n_studies = 1L,
    age_range = "14 years",
    weight_range = "approximately 13 kg",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy adult male rhesus macaque with two chronically implanted",
      "8 x 8 Utah microelectrode arrays (supplemental eye field and",
      "ventrolateral prefrontal cortex), head-fixed and breathing room air",
      "spontaneously during propofol-induced unconsciousness."
    ),
    dose_range = paste(
      "Intravenous propofol infusion via an ear-vein catheter; fitting session",
      "infused approximately 3.5-3.8 mg/min with interruptions (Fig. 3D).",
      "Closed-loop sessions: 0.285 mg/kg/min (3.7 mg/min) open-loop for",
      "30 min, then controller-set rates bounded to 0-0.4 mg/kg/min",
      "(maximum 5.2 mg/min)."
    ),
    regions = "United States (Massachusetts Institute of Technology)",
    notes = paste(
      "One animal; parameters estimated from the chronologically last of",
      "10 system-identification sessions in NHP-A (Methods, Experimental",
      "sessions). Fitted to the cubic-smoothing-spline MOU over the period of",
      "unconsciousness (loss to recovery of consciousness) by alternating",
      "constrained nonlinear least squares in MATLAB fmincon (Eqs. 4-7). No",
      "between-animal variability is estimated: the companion animal NHP-B",
      "was fitted separately. Six closed-loop sessions were then run in this",
      "animal with the controller designed from these parameters."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # PK, Eq. 1 in modal form: dx/dt = A x + B u, A = diag(lambda1,
    # lambda2), B = [1, 1]^T, lambda2 < lambda1 < 0 (1/min). The fast
    # mode -lambda2 is the canonical distribution-phase hybrid rate
    # constant alpha and the slow mode -lambda1 the terminal-phase beta.
    # Values: Methods, 'PK-PD model and related parameter estimation',
    # last paragraph, second tuple '(5.2299, 249.8976, 1.7543, -0.0425,
    # -509.4326)'. The text assigns the tuples to 'Fig. 3A and B'; the
    # fits are Fig. 3C (NHP-B) and Fig. 3D (NHP-A), and only the first
    # tuple reproduces the Fig. 3C xe trace, so this second tuple is NHP-A.
    # -----------------------------------------------------------------
    lalpha <- log(509.4326)
    label("Fast PK eigenvalue magnitude, -lambda2 (1/min)") # Methods last paragraph of PK-PD estimation: lambda2-hat = -509.4326
    lbeta <- log(0.0425)
    label("Slow PK eigenvalue magnitude, -lambda1 (1/min)") # Methods last paragraph of PK-PD estimation: lambda1-hat = -0.0425

    # -----------------------------------------------------------------
    # PD, Eq. 3: y = beta0 - betamax * (xe/beta50)^betac /
    #                        (1 + (xe/beta50)^betac).
    # beta0 is not estimated: it is set to the maximum the smoothed MOU
    # reaches before its descent under a non-decreasing infusion (Methods)
    # and is not printed. It was digitised from the Fig. 3D fitted curve
    # (lower panel, red) as the median of y + betamax * f(xe) over
    # 6.9-23.5 min, where the infusion is a constant 3.55 mg/min read from
    # the Fig. 3D upper panel; the back-solved values span 1.283-1.293.
    # -----------------------------------------------------------------
    le0 <- fixed(log(1.29))
    label("Baseline MOU, beta0 (unitless)") # digitised by the maintainers from Fig. 3D (red curve, 6.9-23.5 min): 1.287
    lemax <- log(5.2299)
    label("Maximum MOU decrease, betamax (unitless)") # Methods last paragraph of PK-PD estimation: betamax-hat = 5.2299
    lec50 <- log(249.8976)
    label("Effect-site propofol amount at half-maximal MOU decrease, beta50 (mg)") # Methods last paragraph of PK-PD estimation: beta50-hat = 249.8976
    hill <- 1.7543
    label("Hill coefficient of the MOU sigmoid, betac (unitless)") # Methods last paragraph of PK-PD estimation: betac-hat = 1.7543

    # -----------------------------------------------------------------
    # Residual error: zero-mean Gaussian white noise of SD 0.02 added to
    # the PK-PD model output in the simulated experiments, 'empirically
    # determined from the residual error between observed MOU and the
    # estimated MOU using the best fitting PK-PD model' (Methods,
    # Controller design, last paragraph).
    # -----------------------------------------------------------------
    addSd <- 0.02
    label("Additive residual error on the MOU (unitless)") # Methods, Controller design: Gaussian white noise SD 0.02
  })

  model({
    alpha <- exp(lalpha)
    beta <- exp(lbeta)
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Eqs. 1, 2 and 6: xe(t) = integral of (exp(lambda1 s) - exp(lambda2 s))
    # u(t - s) ds. The modal states x1, x2 both receive the infusion; this
    # two-state chain gives the same xe from a single dosing compartment:
    # central has impulse response exp(-alpha t), and effect, fed at
    # (alpha - beta) * central and cleared at beta, has impulse response
    # exp(-beta t) - exp(-alpha t) = xe. Dose the propofol infusion into
    # central (mg, rate in mg/min).
    d/dt(central) <- -alpha * central
    d/dt(effect) <- (alpha - beta) * central - beta * effect

    # Eq. 3, sigmoidal MOU decrease with the effect-site amount (mg).
    xe <- effect
    mou <- e0 - emax * (xe / ec50)^hill / (1 + (xe / ec50)^hill)
    mou ~ add(addSd)
  })
}
