Lestner_2017_amphotericinB_liposomal_mouse <- function() {
  description <- paste(
    "QSP. Preclinical (mouse, CD-1). Murine pharmacokinetic-pharmacodynamic",
    "model of liposomal amphotericin B (AmBisome) for cryptococcal",
    "meningoencephalitis (Lestner 2017). A three-compartment disposition",
    "model (central plasma, a peripheral compartment, and a slowly",
    "equilibrating cerebrum compartment that behaves as a drug depot) is",
    "coupled to a capacity-limited (logistic) fungal-growth model in the",
    "cerebrum whose growth is suppressed by a sigmoidal (Hill) function of",
    "the cerebral drug amount. Fitted by nonparametric population modelling",
    "(Pmetrics). The long cerebral residence of amphotericin B produces a",
    "persistent, depot-like antifungal effect that outlasts detectable drug,",
    "so the single-dose and daily-dosing pharmacodynamics are nearly",
    "identical. The companion rabbit disposition model is",
    "modellib('Lestner_2017_amphotericinB_liposomal_rabbit')."
  )
  reference <- paste(
    "Lestner J, McEntee L, Johnson A, Livermore J, Whalley S, Schwartz J,",
    "Perfect JR, Harrison T, Hope W. Experimental Models of Short Courses of",
    "Liposomal Amphotericin B for Induction Therapy for Cryptococcal",
    "Meningitis. Antimicrob Agents Chemother. 2017;61(6):e00090-17.",
    "doi:10.1128/AAC.00090-17"
  )
  vignette <- "Lestner_2017_amphotericinB_liposomal"
  paper_specific_parameters <- c("lfungus0", "lkgmax")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Lestner 2017 Equations 1-4: X1, X2, X3 are amounts of amphotericin B (mg)
  # in the central (plasma), peripheral, and cerebrum compartments; N is the
  # fungal density in the cerebrum (CFU/g). `cerebrum` and `fungus` are
  # genuinely paper-mechanistic states with no canonical analogue in
  # data-raw/registers/compartments/: `cerebrum` holds a drug AMOUNT (not a
  # concentration, so it is not a `brain_<region>` state) and `fungus` holds an
  # organism density, not a drug.
  paper_specific_compartments <- c("cerebrum", "fungus")

  compartmentData <- list(
    central = list(
      analyte = "amphotericin B",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "amphotericin B",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    cerebrum = list(
      analyte = "amphotericin B",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    fungus = list(
      analyte = "Cryptococcus neoformans (var. grubii, H99)",
      units = "CFU/g",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # No subject-level covariates were modelled; the cohorts were groups of three
  # inbred mice and the population spread is carried by the nonparametric
  # distribution of the structural parameters (Table 1 SD column).
  covariateData <- list()

  population <- list(
    species = "mouse (CD-1)",
    n_subjects = paste(
      "Groups of three mice per time point in a destructive design;",
      "at least two experimental arms (n = 15 per arm) per experiment, each",
      "regimen in triplicate, plus separate PK groups of three mice sacrificed",
      "at 0.5, 1, 2, 6 and 24 h (Lestner 2017 Materials and methods, 'PK-PD",
      "studies')"
    ),
    n_studies = 1L,
    disease_state = paste(
      "Cryptococcal meningoencephalitis: CD-1 mice infected intravenously with",
      "3 x 10^8 CFU Cryptococcus neoformans var. grubii (H99) via the lateral",
      "tail vein; treatment commenced 24 h post-inoculation. Mice are",
      "inherently susceptible, so no immunosuppression was used."
    ),
    dose_range = paste(
      "Liposomal amphotericin B 0.5-20 mg/kg/day intravenously, and a single",
      "20 mg/kg intravenous dose; dose-finding over 0.5, 3, 10 and 20 mg/kg/day."
    ),
    regions = "United Kingdom (University of Liverpool)",
    notes = paste(
      "The murine PK and PD data were modelled jointly with Pmetrics",
      "(nonparametric adaptive grid). Drug concentrations and fungal burden",
      "were each weighted by the observed between-mouse variance. The limit of",
      "detection for quantitative culture was 1.2 log10 CFU/g and for the",
      "amphotericin B assay 0.05 mg/L (intra- and interday variation <7%). The",
      "terminal half-life in plasma and cerebrum was approximately 133 h."
    )
  )

  ini({
    # ================================================================
    # Structural parameters: Lestner 2017 Table 1. Pmetrics reports the
    # MEAN, MEDIAN and SD of each parameter's nonparametric marginal
    # distribution. The MEDIANS are used as the typical values here because
    # they reproduce the paper's central pharmacodynamic finding (Figure 2):
    # a single 20 mg/kg dose produces durable suppression of fungal burden
    # through 240 h, nearly identical to 20 mg/kg/day. The nonparametric
    # marginals are strongly skewed (e.g. Kbc mean 0.034 vs median 0.01), and
    # the mean column regrows to carrying capacity by 240 h, contradicting
    # Figure 2; the median column holds the burden suppressed, matching it.
    # The means are given in each comment for reference. (The companion rabbit
    # PK uses means, which the paper states best accounted for the rabbit data.)
    # ================================================================
    lcl <- log(0.00094)
    label("Clearance from the central compartment CLS (L/h)") # Table 1 'CLS (liters/h)' median = 0.00094 (mean 0.00082)
    lvc <- log(0.0027)
    label("Central (plasma) volume of distribution Vc (L)") # Table 1 'Vol (liters)' median = 0.0027 (mean 0.003)
    lk12 <- log(10.52)
    label("Central-to-peripheral rate constant Kcp (1/h)") # Table 1 'Kcp (h-1)' median = 10.52 (mean 11.99)
    lk21 <- log(23.33)
    label("Peripheral-to-central rate constant Kpc (1/h)") # Table 1 'Kpc (h-1)' median = 23.33 (mean 15.70)
    lk_central_cerebrum <- log(0.22)
    label("Central-to-cerebrum rate constant Kcb (1/h)") # Table 1 'Kcb (h-1)' median = 0.22 (mean 0.16)
    lk_cerebrum_central <- log(0.01)
    label("Cerebrum-to-central rate constant Kbc (1/h)") # Table 1 'Kbc (h-1)' median = 0.01 (mean 0.034)

    # Pharmacodynamics (fungal growth in the cerebrum), Lestner 2017 Table 1
    # and Equation 4.
    lkgmax <- log(0.084)
    label("Maximum fungal growth rate Kg max (1/h)") # Table 1 'Kg max (log10 CFU/g/h)' median = 0.084 (mean 0.096)
    hill <- 7.72
    label("Hill slope for suppression of fungal growth Hg (unitless)") # Table 1 'Hg' median = 7.72 (mean 7.96)
    lic50_growth <- log(0.056)
    label("Cerebral amphotericin B at half-maximal growth suppression C50g (mg/L)") # Table 1 'C50 g (mg/liter)' median = 0.056 (mean 0.088)
    lpopmax <- log(57435030)
    label("Maximum (carrying-capacity) fungal density Popmax (CFU/g)") # Table 1 'Popmax (CFU/g)' median = 57,435,030 (mean 23,785,100)
    lv_brain <- log(0.94)
    label("Scaling volume Vm in the growth-suppression term (L)") # Table 1 'Vm (liters)' median = 0.94 (mean 0.72)
    lfungus0 <- log(207)
    label("Initial fungal density at inoculation (CFU/g)") # Table 1 'Initial condition (CFU/g)' median = 207 (mean 186)

    # ================================================================
    # Inter-individual variability. Pmetrics estimates a discrete,
    # non-Gaussian joint distribution and Table 1 reports only its marginal
    # mean and SD, so each marginal is approximated by a log-normal with the
    # same coefficient of variation, omega^2 = log(1 + (SD / mean)^2), with
    # the reported mean carried as the log-normal median. No correlations are
    # published. (Hg is carried on the natural scale, hill * exp(etahill).)
    # ================================================================
    etalcl ~ 0.0470607 # Table 1 SD 0.00018 on mean 0.00082 -> log(1 + (0.00018/0.00082)^2)
    etalvc ~ 0.337266 # Table 1 SD 0.0019 on mean 0.003 -> log(1 + (0.0019/0.003)^2)
    etalk12 ~ 0.523118 # Table 1 SD 9.94 on mean 11.99 -> log(1 + (9.94/11.99)^2)
    etalk21 ~ 0.42407 # Table 1 SD 11.41 on mean 15.70 -> log(1 + (11.41/15.70)^2)
    etalk_central_cerebrum ~ 0.00657987 # Table 1 SD 0.013 on mean 0.16 -> log(1 + (0.013/0.16)^2)
    etalk_cerebrum_central ~ 0.810546 # Table 1 SD 0.038 on mean 0.034 -> log(1 + (0.038/0.034)^2)
    etalkgmax ~ 0.111688 # Table 1 SD 0.033 on mean 0.096 -> log(1 + (0.033/0.096)^2)
    etahill ~ 0.449908 # Table 1 SD 6.00 on mean 7.96 -> log(1 + (6.00/7.96)^2)
    etalic50_growth ~ 0.829129 # Table 1 SD 0.100 on mean 0.088 -> log(1 + (0.100/0.088)^2)
    etalpopmax ~ 0.000109595 # Table 1 SD 249,007 on mean 23,785,100 -> log(1 + (249007/23785100)^2)
    etalfungus0 ~ 0.417912 # Table 1 SD 133.97 on mean 186 -> log(1 + (133.97/186)^2)

    # Residual error on the plasma concentration: Pmetrics weighted every
    # observation by its measured variance; the amphotericin B assay had an
    # intra- and interday variation <7% (Lestner 2017 Materials and methods,
    # 'Measurement of amphotericin B concentrations'), used here as the
    # proportional residual SD. No separate fungal-burden residual is reported.
    propSd <- fixed(0.07)
    label("Proportional residual SD for plasma amphotericin B; from the assay imprecision (fraction)") # assay CV <7%
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k_central_cerebrum <- exp(lk_central_cerebrum + etalk_central_cerebrum)
    k_cerebrum_central <- exp(lk_cerebrum_central + etalk_cerebrum_central)
    kgmax <- exp(lkgmax + etalkgmax)
    hilli <- hill * exp(etahill)
    ic50_growth <- exp(lic50_growth + etalic50_growth)
    popmax <- exp(lpopmax + etalpopmax)
    v_brain <- exp(lv_brain)
    fungus0 <- exp(lfungus0 + etalfungus0)

    kel <- cl / vc

    # Lestner 2017 Equations 1-3. The intravenous injection R1 is applied on
    # the dosing rows (bolus into central).
    d/dt(central) <-
      -(kel + k12 + k_central_cerebrum) * central + k21 * peripheral1 + k_cerebrum_central * cerebrum
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(cerebrum) <- k_central_cerebrum * central - k_cerebrum_central * cerebrum

    # Lestner 2017 Equation 4: capacity-limited fungal growth suppressed by a
    # Hill function of the cerebral drug amount. The suppression term is
    # written exactly as published: cerebrum^Hg / Vm over cerebrum^Hg / Vm +
    # C50g^Hg (the Hill exponent applies to the cerebral amount, which is then
    # divided by the scaling volume Vm).
    d/dt(fungus) <-
      kgmax *
      (1 - (cerebrum^hilli / v_brain) / (cerebrum^hilli / v_brain + ic50_growth^hilli)) *
      (1 - fungus / popmax) * fungus

    fungus(0) <- fungus0

    Cc <- central / vc
    # Fungal burden is reported and plotted on a log10 scale (Figures 1, 2).
    log10_fungus <- log10(fungus)

    Cc ~ prop(propSd)
  })
}
