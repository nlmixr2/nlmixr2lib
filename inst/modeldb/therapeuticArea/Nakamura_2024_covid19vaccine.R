Nakamura_2024_covid19vaccine <- function() {
  description <- "QSP. Semi-mechanistic single-ODE model of the anti-spike IgG(S) antibody titre elicited by a two-dose primary series of a COVID-19 mRNA vaccine (BNT162b2 in 99.9% of the cohort) in Japanese adults. Each dose of mRNA decays first order with a fixed 1-day half-life; after a dose-specific delay it induces antibody-secreting cells through a Hill function of the total mRNA amount, with a maximal de novo production rate that steps up after the second dose (H1 = fdegree * H2, delay2 = fdelay * delay1). Antibody-secreting cells and antibody are lumped under a quasi-steady-state assumption into one antibody state that decays at rate mu. Population estimates are the Monolix (SAEM) fit to 12 densely sampled health care workers; interindividual variances and the residual error were not reported and are fixed at zero."
  reference <- paste(
    "Nakamura N, Kobashi Y, Kim KS, Park H, Tani Y, Shimazu Y, et al.,",
    "Iwami S, Tsubokura M. (2024).",
    "Modeling and predicting individual variation in COVID-19",
    "vaccine-elicited antibody response in the general population.",
    "PLOS Digital Health 3(5):e0000497.",
    "doi:10.1371/journal.pdig.0000497.",
    sep = " "
  )
  vignette <- "Nakamura_2024_covid19vaccine"
  paper_specific_compartments <- c("mrna1", "mrna2", "antibody")
  paper_specific_parameters <- c(
    "lfkin1",
    "lftlag2"
  )

  units <- list(
    time = "day",
    dosing = "ug",
    concentration = "AU/mL (IgG(S) anti-spike antibody titre)"
  )
  dosing <- c("mrna1", "mrna2")

  compartmentData <- list(
    mrna1 = list(
      analyte = "vaccine mRNA from the first dose",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    mrna2 = list(
      analyte = "vaccine mRNA from the second dose",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    antibody = list(
      analyte = "anti-SARS-CoV-2 spike IgG (IgG(S))",
      units = "AU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "adult health care workers (calibration set; ages not reported); cohort 2,407 adults <40 to >=65 years",
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "SARS-CoV-2-naive adults receiving a two-dose primary COVID-19 mRNA vaccination series",
    dose_range = "Two intramuscular doses of BNT162b2 (Pfizer-BioNTech; 2271 of 2274 with a recorded product) or mRNA-1273 (Moderna; 3), median interval 21 days (excluded if > 40 days). The model fixes the mRNA dose at D1 = D2 = 100 ug/0.5 mL for both products.",
    regions = "Japan (Soma City, Minami Soma City and Hirata village, Fukushima prefecture)",
    notes = paste(
      "Population parameters come from a Monolix 2019R2 SAEM fit to 12 health care workers",
      "sampled about 25 times each over 40 days after the first dose (S1 Table).",
      "For the Fukushima vaccination cohort (2,407 participants with 2-3 IgG(S) samples",
      "between about 4 and 9 months after the second dose; Table 1 demographics: 41.4% male,",
      "BMI 23.6 [SD 4.0] kg/m2) all parameters except the Hill coefficient and H2 were fixed",
      "at the population values and those two were fitted per participant by nonlinear least squares."
    )
  )

  ini({
    lkdeg <- log(0.875222); label("Decay rate mu of the lumped antibody-secreting-cell / antibody compartment (1/day)") # S1 Table, population row, column 'mu'
    lkin <- log(5786.453); label("Maximal de novo antibody production after the second dose, H = H2; arbitrary assay units, AU/mL per day (unitless)") # S1 Table, population row, column 'H2'
    lfkin1 <- log(1097.69 / 5786.453); label("Ratio H1/H2 of first- to second-dose maximal production, fdegree (fraction)") # S1 Table population row: H1 = 1097.69 / H2 = 5786.453 (Methods: H1 = fdegree * H)
    ltlag <- log(13.01); label("Delay eta1 from the first dose to induction of antibody-secreting cells (day)") # S1 Table, population row, column 'eta1'
    lftlag2 <- log(4.11 / 13.01); label("Ratio eta2/eta1 of second- to first-dose induction delay, fdelay (fraction)") # S1 Table population row: eta2 = 4.11 / eta1 = 13.01 (Methods: eta2 = fdelay * eta)
    hill <- 0.0423437; label("Hill coefficient m of antibody-secreting-cell induction by mRNA (unitless)") # S1 Table, population row, column 'm'
    lec50 <- log(28100); label("mRNA amount K giving half-maximal induction (ug)") # S1 Table, population row, column 'K' (ug/0.5 mL)
    thalf_mrna <- fixed(1); label("Half-life of vaccine mRNA, log(2)/d (day)") # Methods 'Quantifying vaccine-elicited time-course antibody dynamics': assumed 1 day [ref 64]

    # IIV: Methods state that eta, H, fdelay, fdegree and m varied across
    # individuals (theta_k = theta * exp(pi_k)), but the variances Omega were
    # not reported; encoded as fixed(0).
    etaltlag ~ fixed(0)
    etalkin ~ fixed(0)
    etalftlag2 ~ fixed(0)
    etalfkin1 ~ fixed(0)
    etahill ~ fixed(0)

    # Residual error: not reported.
    propSd <- fixed(0); label("Proportional residual error; not reported in the source (fraction)") # not reported
  })

  model({
    kdeg <- exp(lkdeg)
    h2 <- exp(lkin + etalkin)
    h1 <- exp(lfkin1 + etalfkin1) * h2
    tlag1 <- exp(ltlag + etaltlag)
    tlag2 <- exp(lftlag2 + etalftlag2) * tlag1
    hill_i <- hill * exp(etahill)
    ec50 <- exp(lec50)
    kdeg_mrna <- log(2) / thalf_mrna

    # Vaccine mRNA per dose (Eqs 1 and 4). Dose 1 goes to mrna1, dose 2 to
    # mrna2. A dose contributes to the induction only from tau_i + eta_i
    # (Eq 7), so it is lagged by eta_i and arrives already decayed by
    # exp(-d * eta_i); after the lag each state holds D_i * exp(-d * (t - tau_i)).
    d/dt(mrna1) <- -kdeg_mrna * mrna1
    d/dt(mrna2) <- -kdeg_mrna * mrna2
    alag(mrna1) <- tlag1
    alag(mrna2) <- tlag2
    f(mrna1) <- exp(-kdeg_mrna * tlag1)
    f(mrna2) <- exp(-kdeg_mrna * tlag2)

    # The Hill term M^m with m ~ 0.04 is sensitive to mRNA amounts far below
    # any ODE tolerance (M ~ 1e-100 ug a year after a dose), so the total
    # mRNA amount enters on the log scale from its closed form. tad() counts
    # from the lagged arrival, i.e. tad = t - tau_i - eta_i, and is NA before
    # the dose has arrived.
    tad1 <- tad(mrna1)
    tad2 <- tad(mrna2)
    lmrna1 <- log(podo(mrna1)) - kdeg_mrna * (tad1 + tlag1)
    lmrna2 <- log(podo(mrna2)) - kdeg_mrna * (tad2 + tlag2)
    hcur <- 0
    lmrna <- 0
    if (!is.na(tad1)) {
      hcur <- h1
      lmrna <- lmrna1
    }
    if (!is.na(tad2)) {
      hcur <- h2
      lmax <- max(lmrna1, lmrna2)
      lmrna <- lmax + log(exp(lmrna1 - lmax) + exp(lmrna2 - lmax))
    }
    induction <- 0
    if (hcur > 0) {
      induction <- hcur / (1 + exp(hill_i * (log(ec50) - lmrna)))
    }

    # Eq 7: quasi-steady-state antibody titre A(t) (A(0) = 0, naive)
    d/dt(antibody) <- induction - kdeg * antibody

    antibody ~ prop(propSd)
  })
}
