Nixon_2018_flubendazole_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Four-compartment oral population PK model (gut depot,",
    "central plasma, unmeasured peripheral compartment, and cerebrum/brain",
    "compartment) linked to a capacity-limited logistic fungal-growth PD model",
    "for flubendazole solid drug nanodispersion against Cryptococcus neoformans",
    "meningoencephalitis in male CD1 mice (Nixon 2018). Non-parametric (Pmetrics",
    "NPAG) fit; typical values are the Table 2 medians, which reproduce the",
    "published Figure 4 brain fungal-burden trajectories and 1:4.44",
    "serum:cerebrum AUC ratio. No covariates.",
    sep = " "
  )
  reference <- paste(
    "Nixon GL, McEntee L, Johnson A, Farrington N, Whalley S, Livermore J,",
    "Natal C, Washbourn G, Bibby J, Berry N, Lestner J, Truong M, Owen A,",
    "Lalloo D, Charles I, Hope W. Repurposing and reformulation of the",
    "antiparasitic agent flubendazole for treatment of cryptococcal",
    "meningoencephalitis, a neglected fungal disease. Antimicrob Agents",
    "Chemother. 2018;62(4):e01909-17. doi:10.1128/AAC.01909-17.",
    sep = " "
  )
  vignette <- "Nixon_2018_flubendazole_mouse"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Nixon 2018 Materials and Methods, 'Mathematical modeling': B(1) (mg) is the
  # oral bolus input into the gut X(1); X(2), X(3), and X(4) are the masses
  # (mg) of flubendazole in the central (plasma), peripheral (unmeasured), and
  # cerebrum (brain) compartments, respectively; X(5) is the cryptococcal
  # density in brain tissue (CFU/g) enumerated by plating brain homogenates.
  compartmentData <- list(
    depot = list(analyte = "flubendazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "flubendazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "flubendazole", units = "mg", specimen = "plasma", verified = TRUE),
    brain = list(analyte = "flubendazole", units = "mg", specimen = "tissue", verified = TRUE),
    cfu = list(analyte = "Cryptococcus neoformans", units = "CFU/g", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD1, male)",
    n_subjects = NA_integer_,
    n_studies = 5L,
    weight_range = "20-30 g",
    sex_female_pct = 0,
    disease_state = paste(
      "Cryptococcal meningoencephalitis induced by inoculation of 3 x 10^8 CFU",
      "of Cryptococcus neoformans var. grubii H99 (ATCC 208821) in 0.25 mL.",
      "Modal flubendazole MIC against 50 C. neoformans isolates was 0.125 mg/L",
      "(EUCAST; range 0.03-0.25 mg/L) and 0.06 mg/L (CLSI; range 0.03-0.125 mg/L).",
      sep = " "
    ),
    dose_range = paste(
      "Oral flubendazole amorphous solid drug nanodispersion (Janssen batch",
      "BREC-1113-070; 0.6 mg/mL active flubendazole in 0.5% methylcellulose)",
      "at 2, 4, 6, 8, and 12 mg/kg q24h (plus 6 mg/kg q12h in one fractionation",
      "experiment), initiated 24 h postinoculation. Upper dose limited by the",
      "20 mL/kg oral volume ceiling in mice.",
      sep = " "
    ),
    regions = "United Kingdom (University of Liverpool)",
    notes = paste(
      "PK was determined across 2 independent serial-sacrifice experiments",
      "(groups of n = 3 mice sacrificed at 0.5, 1, 2, 8, and 24 h after the",
      "first dose across 2-12 mg/kg; 5 doses x 5 time points x 3 mice = 75 mice",
      "in Fig. 3A-B). PD was determined across 3 independent dose-finding",
      "experiments (n = 3 mice sacrificed at 2, 24, 48, 96, 144, and 168 h",
      "postinoculation) plus a 4th fractionation experiment (12 mg/kg q24h vs",
      "6 mg/kg q12h); an exact pooled mouse headcount is not stated in the",
      "article. Flubendazole in plasma and brain was measured by LC-MS/MS",
      "(range 0.0005-8.0 mg/L, LLOQ 0.0005 mg/L, overall CV 12.7%, intra- and",
      "interday variation < 12%). Model fitted with Pmetrics. The paper also",
      "describes a parallel rabbit PK-PD study (n = 15 rabbits total across two",
      "experiments at 0, 6, and 22.5 mg/kg/day) with no quantifiable CNS drug",
      "and no demonstrable antifungal activity, but publishes no rabbit model",
      "parameter estimates.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters: Nixon 2018 Table 2, 'Median' column. Pmetrics
    # NPAG summarizes each parameter's nonparametric marginal distribution by
    # Mean, Median, and SD. The MEDIANS are used here as the typical values
    # because (1) exp(ltheta) is the median of the log-normal random-effect
    # distribution, (2) the median vector reproduces all four panels of
    # Figure 4 (Controls, 4, 8, and 12 mg/kg/day) to within ~0.05 log10 CFU/g
    # (for a 25 g mouse), and (3) the median vector gives a 24-168 h
    # cerebrum:serum AUC ratio of 4.43, matching the published 1:4.44 ratio
    # (whereas the Table 2 means overshoot Fig. 4 by 0.4-0.9 log10 CFU/g and
    # yield a 1:9.6 AUC ratio). Table 2 means and SDs are recorded in every
    # comment and compared in the vignette.
    lka <- log(14.895)
    label("First-order gut-to-central absorption rate constant Ka (1/h)") # Nixon 2018 Table 2, 'Ka (h-1)': median 14.895 (mean 11.312, SD 6.594)
    lcl <- log(0.026)
    label("Apparent central clearance SCL/F (L/h)") # Nixon 2018 Table 2, 'SCL/F (liters/h)': median 0.026 (mean 0.039, SD 0.031)
    lvc <- log(0.069)
    label("Apparent central volume of distribution Vc/F (L)") # Nixon 2018 Table 2, 'Vc/F (liters)': median 0.069 (mean 0.051, SD 0.033)
    lk12 <- log(15.404)
    label("Central-to-peripheral first-order rate constant Kcp (1/h)") # Nixon 2018 Table 2, 'Kcp (h-1)': median 15.404 (mean 15.741, SD 6.806)
    lk21 <- log(16.915)
    label("Peripheral-to-central first-order rate constant Kpc (1/h)") # Nixon 2018 Table 2, 'Kpc (h-1)': median 16.915 (mean 16.997, SD 5.962)
    lk_central_brain <- log(0.594)
    label("Central-to-brain first-order rate constant Kcb (1/h)") # Nixon 2018 Table 2, 'Kcb (h-1)': median 0.594 (mean 3.446, SD 4.709)
    lk_brain_central <- log(0.056)
    label("Brain-to-central first-order rate constant Kbc (1/h)") # Nixon 2018 Table 2, 'Kbc (h-1)': median 0.056 (mean 0.056, SD 0.030)
    lv_brain <- log(0.146)
    label("Apparent brain volume of distribution Vb/F (L)") # Nixon 2018 Table 2, 'Vb/F (liters)': median 0.146 (mean 0.277, SD 0.335)

    # Structural PD parameters: Nixon 2018 Table 2, 'Median' column.
    lkgrow <- log(0.098)
    label("Maximal cryptococcal first-order growth rate constant Kgmax (1/h)") # Nixon 2018 Table 2, 'Kgmax': median 0.098 (mean 0.107, SD 0.025); Table 2 prints 'log10 CFU/g/h' but Eq. 5 uses Kgmax as a natural-log first-order rate (1/h), see vignette
    lhill <- log(5.096)
    label("Hill slope function for growth suppression Hg (unitless)") # Nixon 2018 Table 2, 'Hg': median 5.096 (mean 10.338, SD 9.782)
    lec50 <- log(1.681)
    label("Brain flubendazole concentration giving half-maximal growth suppression C50g (mg/L)") # Nixon 2018 Table 2, 'C50g': median 1.681 (mean 2.036, SD 1.517); Table 2 misprints '(liters/h)', Methods states 'C50g (mg/liter)'
    lbmax <- log(427055621.187)
    label("Maximum theoretical fungal density in cerebrum POPMAX (CFU/g)") # Nixon 2018 Table 2, 'POPMAX (CFU/g)': median 427,055,621.187 (mean 982,934,669.178, SD 2,281,967,059.602)
    lrbase <- log(116.462)
    label("Initial cryptococcal density in cerebrum immediately postinoculation IC (CFU/g)") # Nixon 2018 Table 2, 'IC (CFU/g)': median 116.462 (mean 102.255, SD 60.966)

    # Inter-individual variability. Pmetrics NPAG estimates a discrete joint
    # support-point distribution and Table 2 publishes only each marginal's
    # Mean, Median, and SD (no covariances). Following the sibling Hope-lab
    # Pmetrics extractions (Le_2019_amphotericinB_deoxycholate,
    # Stott_2018_fluconazole, Stott_2022_amphotericinB_liposomal), each
    # marginal is approximated by an independent log-normal matching the
    # marginal CV = SD / Mean: omega^2 = log(1 + (SD / Mean)^2).
    etalka ~ 0.292518 # Table 2, 'Ka' SD 6.594 / mean 11.312 -> CV 0.58292 -> log(1 + CV^2)
    etalcl ~ 0.489697 # Table 2, 'SCL/F' SD 0.031 / mean 0.039 -> CV 0.79487 -> log(1 + CV^2)
    etalvc ~ 0.349730 # Table 2, 'Vc/F' SD 0.033 / mean 0.051 -> CV 0.64706 -> log(1 + CV^2)
    etalk12 ~ 0.171385 # Table 2, 'Kcp' SD 6.806 / mean 15.741 -> CV 0.43237 -> log(1 + CV^2)
    etalk21 ~ 0.116038 # Table 2, 'Kpc' SD 5.962 / mean 16.997 -> CV 0.35077 -> log(1 + CV^2)
    etalk_central_brain ~ 1.053390 # Table 2, 'Kcb' SD 4.709 / mean 3.446 -> CV 1.36651 -> log(1 + CV^2)
    etalk_brain_central ~ 0.252306 # Table 2, 'Kbc' SD 0.030 / mean 0.056 -> CV 0.53571 -> log(1 + CV^2)
    etalv_brain ~ 0.901224 # Table 2, 'Vb/F' SD 0.335 / mean 0.277 -> CV 1.20939 -> log(1 + CV^2)
    etalkgrow ~ 0.053152 # Table 2, 'Kgmax' SD 0.025 / mean 0.107 -> CV 0.23364 -> log(1 + CV^2)
    etalhill ~ 0.639392 # Table 2, 'Hg' SD 9.782 / mean 10.338 -> CV 0.94622 -> log(1 + CV^2)
    etalec50 ~ 0.441576 # Table 2, 'C50g' SD 1.517 / mean 2.036 -> CV 0.74509 -> log(1 + CV^2)
    etalbmax ~ 1.854697 # Table 2, 'POPMAX' SD 2281967059.602 / mean 982934669.178 -> CV 2.32159 -> log(1 + CV^2)
    etalrbase ~ 0.304150 # Table 2, 'IC' SD 60.966 / mean 102.255 -> CV 0.59622 -> log(1 + CV^2)

    # Residual error. Nixon 2018 does not publish the Pmetrics assay-error
    # polynomial coefficients or additive/multiplicative process-noise terms
    # (lambda/gamma) for plasma, brain, or fungal burden. Following
    # Le_2019_amphotericinB_deoxycholate and Stott_2022_amphotericinB_liposomal,
    # plasma and brain proportional residual SDs are set to the published
    # LC-MS/MS overall assay CV (12.7%), while the unpublished fungal-burden
    # residual error terms are held at zero.
    propSd <- fixed(0.127)
    label("Proportional residual SD for plasma flubendazole, taken from LC-MS/MS assay CV (fraction)") # Nixon 2018 Materials and Methods, 'Measurement of flubendazole concentrations using LC-MS/MS': 'the coefficient of variation (CV) was 12.7% over the concentration range of 0.0005 to 8 mg/liter'
    propSd_Cbrain <- fixed(0.127)
    label("Proportional residual SD for brain flubendazole, taken from LC-MS/MS assay CV (fraction)") # Nixon 2018 Materials and Methods: same LC-MS/MS assay CV (12.7%) across matrices
    addSd_cfu <- fixed(0)
    label("Additive residual SD for brain fungal density; not published (CFU/g)") # Nixon 2018 Materials and Methods: PD residual error not reported
    propSd_cfu <- fixed(0)
    label("Proportional residual SD for brain fungal density; not published (fraction)") # Nixon 2018 Materials and Methods: PD residual error not reported
  })

  model({
    # Individual PK parameters (no covariates)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k_central_brain <- exp(lk_central_brain + etalk_central_brain)
    k_brain_central <- exp(lk_brain_central + etalk_brain_central)
    v_brain <- exp(lv_brain + etalv_brain)
    kel <- cl / vc

    # Individual PD parameters (no covariates)
    kgrow <- exp(lkgrow + etalkgrow)
    hill <- exp(lhill + etalhill)
    ec50 <- exp(lec50 + etalec50)
    bmax <- exp(lbmax + etalbmax)
    rbase <- exp(lrbase + etalrbase)

    # PK ODE system: Nixon 2018 Equations 1-4.
    # Eq. 4 prints Kcp*X(2) - Kpc*X(4), a copy-paste typesetting slip from
    # Eq. 3; Eq. 2 explicitly contains -Kcb*X(2) + Kbc*X(4) and Table 2
    # estimates Kcb and Kbc, so the mass-balanced central <-> brain fluxes use
    # k_central_brain and k_brain_central.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12 + k_central_brain) * central +
      k21 * peripheral1 + k_brain_central * brain
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(brain) <- k_central_brain * central - k_brain_central * brain

    # Plasma and brain concentrations (mg/L; numerically equal to ug/g at 1 g/mL brain density)
    Cc <- central / vc
    Cbrain <- brain / v_brain

    # PD ODE: Nixon 2018 Equation 5.
    # Eq. 5 prints X(4)/V, meaning cerebrum concentration X(4)/Vb (Methods:
    # 'The antifungal activity in the cerebrum is primarily related to
    # concentrations in the cerebrum'; Table 2 estimates Vb/F).
    # Clamp Cbrain at 0 and evaluate the Hill function via expit() so extreme
    # individual Hill draws never overflow to Inf/Inf = NaN.
    cbrain_pos <- max(Cbrain, 0)
    if (cbrain_pos > 0) {
      inhib <- expit(hill * log(cbrain_pos / ec50))
    } else {
      inhib <- 0
    }
    d/dt(cfu) <- kgrow * (1 - inhib) * (1 - cfu / bmax) * cfu
    cfu(0) <- rbase

    Cc ~ prop(propSd)
    Cbrain ~ prop(propSd_Cbrain)
    cfu ~ add(addSd_cfu) + prop(propSd_cfu)
  })
}
