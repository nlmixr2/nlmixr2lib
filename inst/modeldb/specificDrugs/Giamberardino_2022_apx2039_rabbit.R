Giamberardino_2022_apx2039_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Linked population pharmacokinetic-pharmacodynamic",
    "model of oral APX2039 against Cryptococcus neoformans H99 in an",
    "immunosuppressed New Zealand White rabbit model of cryptococcal meningitis",
    "(Giamberardino 2022). A linear two-compartment oral-gavage PK model with",
    "first-order absorption (depot, central, peripheral1; apparent oral",
    "clearance and volume) drives a single CSF fungal-burden state (cfu) with",
    "logistic capacity-limited growth inhibited by a sigmoidal function of",
    "plasma APX2039 concentration and first-order sigmoidal drug-induced",
    "killing. Fitted jointly to plasma APX2039 concentrations and serial CSF",
    "quantitative fungal counts by nonparametric population modeling (Pmetrics).",
    sep = " "
  )
  reference <- paste(
    "Giamberardino CD, Schell WA, Tenor JL, Toffaletti DL, Palmucci JR,",
    "Marius C, Boua J-VK, Soltow Q, Mansbach R, Moseley MA, Thompson JW,",
    "Dubois LG, Hope W, Perfect JR, Shaw KJ.",
    "Efficacy of APX2039 in a Rabbit Model of Cryptococcal Meningitis.",
    "mBio. 2022;13(6):e02347-22. doi:10.1128/mbio.02347-22.",
    "Typical values: Table 5 'Mean' column (medians recorded in each comment);",
    "structural ODEs: Materials and Methods, 'Data analysis' (Eqs 1-4).",
    sep = " "
  )
  vignette <- "Giamberardino_2022_apx2039_rabbit"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Giamberardino 2022 Materials and Methods, 'Data analysis' (Eqs 1-4):
  # X(1) is APX2039 mass in the gut (mg), X(2) in central/plasma (mg), X(3)
  # in the peripheral compartment (mg), and X(4) is C. neoformans H99 fungal
  # density in CSF (CFU/mL). Plasma concentrations are X(2)/V (mg/L = ug/mL);
  # Table 5 gives IC and Popmax in CFU/mL.
  compartmentData <- list(
    depot = list(
      analyte = "APX2039",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "APX2039",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "APX2039",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    cfu = list(
      analyte = "Cryptococcus neoformans H99",
      units = "CFU/mL",
      specimen = "CSF",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rabbit (New Zealand White, male)",
    n_subjects = 23L,
    n_studies = 1L,
    weight_range = "2.3-3.1 kg",
    sex_female_pct = 0,
    disease_state = paste(
      "Experimental cryptococcal meningitis in male New Zealand White rabbits",
      "immunosuppressed with daily hydrocortisone acetate (5 mg/kg IM,",
      "starting 1 day before infection) and inoculated directly into the",
      "cisterna magna with 0.3 mL of ~3.3e6 cells/mL (~1.0e6 to 1.4e6 CFU)",
      "Cryptococcus neoformans H99."
    ),
    dose_range = paste(
      "Oral gavage APX2039 at 25 mg/kg QD (n = 5), 50 mg/kg QD (n = 5),",
      "75 mg/kg QD (n = 5), or 50 mg/kg BID (n = 8), reconstituted at",
      "12.5 mg/mL in 10% DMA / 20% PG / 40% PEG 400 (pH 2-3), initiated on",
      "day 2 post-infection and continued through day 14."
    ),
    regions = "United States (Duke University Medical Center, Durham, NC)",
    notes = paste(
      "Pooled from three independent rabbit experiments. Twenty-three",
      "APX2039-treated rabbits contributed serial plasma PK sampling on day 8",
      "post-infection (after 6 days of dosing; 0, 0.5, 1, 2, 4, 6, 8, and 12 h",
      "post-dose via ear-artery catheter, Figure 5) and serial CSF cisternal",
      "taps on days 2, 7, 10, and 14 post-infection for quantitative fungal",
      "cultures (Figure 2; untreated/vehicle control arm had n = 9 at day 2,",
      "n = 11 at day 7, n = 9 at day 10, n = 5 at day 14). APX2039 MIC against",
      "C. neoformans H99 was 0.008 ug/mL (mg/L). Fitted jointly in Pmetrics",
      "with nonparametric population estimation; observed-vs-predicted r^2",
      "after the Bayesian step was 0.94 (plasma) and 0.85 (CSF fungal",
      "density, printed as '0.85%' in the text). Table 5 reports marginal",
      "means, medians, and SDs; means are carried as typical values following",
      "sibling Pmetrics models from the same group (Hope_2019_fluconazole,",
      "Kovanda_2019_isavuconazole_rabbit, Le_2019_amphotericinB_deoxycholate)."
    )
  )

  ini({
    # --- Pharmacokinetics: Giamberardino 2022 Table 5. Apparent oral-gavage
    # parameters (bioavailability is not separately identifiable from oral-only
    # data and is folded into SCL and V). Table 5 MEANS are carried as typical
    # values; medians are recorded in each comment.
    lka <- log(14.452)
    label("First-order absorption rate constant from gut to plasma Ka (1/h)") # Table 5, 'Ka (h-1)' mean = 14.452 (median 13.778, SD 12.135)
    lcl <- log(5.869)
    label("Apparent plasma clearance of APX2039 SCL (L/h)") # Table 5, 'SCL (L/h)' mean = 5.869 (median 4.644, SD 4.654)
    lvc <- log(15.002)
    label("Apparent volume of the central compartment V (L)") # Table 5, 'V (L)' mean = 15.002 (median 13.204, SD 10.766)
    lk12 <- log(7.432)
    label("Central-to-peripheral first-order rate constant Kcp (1/h)") # Table 5, 'Kcp (h-1)' mean = 7.432 (median 7.434, SD 5.713)
    lk21 <- log(14.103)
    label("Peripheral-to-central first-order rate constant Kpc (1/h)") # Table 5, 'Kpc (h-1)' mean = 14.103 (median 11.101, SD 9.573)

    # --- Pharmacodynamics: Giamberardino 2022 Table 5. Kgmax and Kkmax are
    # printed with unit 'Log10 CFU/mL/h' in Table 5, but enter Eq 4 directly
    # as natural-scale first-order rate constants (1/h) multiplying X(4) in
    # CFU/mL (same reporting convention as Hope_2019_fluconazole and
    # Le_2019_amphotericinB_deoxycholate). Hill exponents Hg and Hk are kept
    # on their natural scale (Pmetrics estimates them untransformed).
    lkgrow <- log(0.114)
    label("Maximum rate of fungal growth in CSF Kgmax (1/h)") # Table 5, 'Kgmax (Log10 CFU/mL/h)' mean = 0.114 (median 0.095, SD 0.086); enters Eq 4 as 1/h multiplying CFU/mL
    hill_growth <- 9.218
    label("Hill slope factor for APX2039 inhibition of fungal growth Hg (unitless)") # Table 5, 'Hg' mean = 9.218 (median 7.271, SD 7.635); natural scale in Pmetrics
    lic50 <- log(5.841)
    label("Plasma APX2039 concentration for half-maximal growth inhibition C50g (mg/L)") # Table 5, 'C50g (mg/L)' mean = 5.841 (median 5.748, SD 3.387)
    lpopmax <- log(255386.168)
    label("Maximum achievable fungal density in CSF Popmax (CFU/mL)") # Table 5, 'Popmax (CFU/mL)' mean = 255386.168 (median 202038.155, SD 315859.857)
    lkkill <- log(0.321)
    label("Maximum rate of APX2039-induced fungal killing in CSF Kkmax (1/h)") # Table 5, 'Kkmax (Log10 CFU/mL/h)' mean = 0.321 (median 0.235, SD 0.244); enters Eq 4 as 1/h multiplying CFU/mL
    hill_kill <- 16.733
    label("Hill slope factor for APX2039-induced fungal killing Hk (unitless)") # Table 5, 'Hk' mean = 16.733 (median 16.081, SD 11.843); natural scale in Pmetrics
    lec50 <- log(4.638)
    label("Plasma APX2039 concentration for half-maximal fungal killing C50k (mg/L)") # Table 5, 'C50k (mg/L)' mean = 4.638 (median 3.150, SD 3.745)
    lrbase <- log(540.496)
    label("Initial fungal density in CSF immediately after inoculation IC (CFU/mL)") # Table 5, 'IC (CFU/mL)' mean = 540.496 (median 510.244, SD 329.735)

    # --- Inter-individual variability. Pmetrics estimates a discrete
    # nonparametric joint distribution over support points and Table 5 reports
    # only each marginal's mean, median, and SD (no covariances). Each marginal
    # is approximated by an independent log-normal matching CV = SD / mean,
    # omega^2 = log(1 + (SD / mean)^2), carrying the mean as the typical value
    # (same approximation as Hope_2019_fluconazole and
    # Kovanda_2019_isavuconazole_rabbit).
    etalka ~ 0.533598 # Table 5, 'Ka': log(1 + (12.135/14.452)^2)
    etalcl ~ 0.487854 # Table 5, 'SCL': log(1 + (4.654/5.869)^2)
    etalvc ~ 0.415418 # Table 5, 'V': log(1 + (10.766/15.002)^2)
    etalk12 ~ 0.464303 # Table 5, 'Kcp': log(1 + (5.713/7.432)^2)
    etalk21 ~ 0.378956 # Table 5, 'Kpc': log(1 + (9.573/14.103)^2)
    etalkgrow ~ 0.450501 # Table 5, 'Kgmax': log(1 + (0.086/0.114)^2)
    etahill_growth ~ 0.522378 # Table 5, 'Hg': log(1 + (7.635/9.218)^2)
    etalic50 ~ 0.289864 # Table 5, 'C50g': log(1 + (3.387/5.841)^2)
    etalpopmax ~ 0.928084 # Table 5, 'Popmax': log(1 + (315859.857/255386.168)^2)
    etalkkill ~ 0.456025 # Table 5, 'Kkmax': log(1 + (0.244/0.321)^2)
    etahill_kill ~ 0.406084 # Table 5, 'Hk': log(1 + (11.843/16.733)^2)
    etalec50 ~ 0.501982 # Table 5, 'C50k': log(1 + (3.745/4.638)^2)
    etalrbase ~ 0.316396 # Table 5, 'IC': log(1 + (329.735/540.496)^2)

    # --- Residual error. Giamberardino 2022 does not publish the Pmetrics
    # assay-error polynomial (C0-C3) or gamma/lambda scale factor for plasma
    # APX2039 or CSF fungal counts (Materials and Methods gives only LC-MS/MS
    # calibration acceptance criteria: 15% bias, 20% at LLOQ). Both residual
    # SDs are held at zero rather than invented.
    propSd <- fixed(0)
    label("Proportional residual SD for plasma APX2039; not published (fraction)") # Materials and Methods: Pmetrics error polynomial not reported
    addSd_log10_cfu <- fixed(0)
    label("Additive residual SD for CSF fungal density; not published (log10 CFU/mL)") # Materials and Methods: Pmetrics error polynomial not reported
  })

  model({
    # 1. Individual PK parameters (Eqs 1-3)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel <- cl / vc

    # 2. Individual PD parameters (Eq 4)
    kgrow <- exp(lkgrow + etalkgrow)
    hg <- hill_growth * exp(etahill_growth)
    ic50 <- exp(lic50 + etalic50)
    popmax <- exp(lpopmax + etalpopmax)
    kkill <- exp(lkkill + etalkkill)
    hk <- hill_kill * exp(etahill_kill)
    ec50 <- exp(lec50 + etalec50)
    rbase <- exp(lrbase + etalrbase)

    # 3. Two-compartment oral PK (Giamberardino 2022 Eqs 1-3)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (k12 + kel) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Output 1: plasma APX2039 concentration (mg/L = ug/mL)
    Cc <- central / vc

    # 4. CSF fungal burden dynamics (Giamberardino 2022 Eq 4).
    # Algebraic identity for C > 0:
    #   1 - C^H / (C50^H + C^H) = expit(-H * log(C / C50))
    #   C^H / (C50^H + C^H)     = expit( H * log(C / C50))
    # Using rxode2's overflow-safe expit() prevents floating-point Inf/Inf NaN
    # when random draws of Hg (mean 9.218) or Hk (mean 16.733) are large, while
    # remaining algebraically identical to Eq 4.
    cc_pos <- max(Cc, 0)
    growth_frac <- ifelse(cc_pos > 0, expit(-hg * log(cc_pos / ic50)), 1)
    kill_frac <- ifelse(cc_pos > 0, expit(hk * log(cc_pos / ec50)), 0)

    d/dt(cfu) <- kgrow * growth_frac * (1 - cfu / popmax) * cfu -
      kkill * kill_frac * cfu
    cfu(0) <- rbase

    # Output 2: log10 CSF fungal density (log10 CFU/mL), floored so log10
    # remains finite once fungal burden approaches sterilization.
    log10_cfu <- log10(max(cfu, 1e-10))

    Cc ~ prop(propSd)
    log10_cfu ~ add(addSd_log10_cfu)
  })
}
