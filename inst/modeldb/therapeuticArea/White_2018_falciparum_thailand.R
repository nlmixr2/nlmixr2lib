White_2018_falciparum_thailand <- function() {
  description <- paste(
    "Within-host infection model (no drug). Plasmodium falciparum",
    "single-genotype blood-stage infection dynamics in residents aged 1 to 82",
    "years of Kanchanaburi and Ratchaburi, western Thailand (White 2018).",
    "Infections of the",
    "genotype are acquired at the genotype-specific force of infection while",
    "the host is free of that genotype and clear after a blood-stage duration",
    "with mean dBS; the host state is the probability of being parasite-free",
    "or blood-stage infected with the genotype, using the exponential",
    "approximation r = 1/dBS of the authors' compartmental model (Additional",
    "file 2, Fig. S2.4 without the liver stage). The fitted offset-Weibull",
    "distribution of the duration of a single blood-stage infection (Eq. 6) is",
    "given as a separate survivor output in time since acquisition. The",
    "default force of infection is that of the most common msp2 genotype",
    "(Pf.B335.11); the other 13 genotypes are simulated by overriding lfoi.",
    "In this low-transmission setting the genotype-specific forces of",
    "infection were not fitted but computed by the authors as infections per",
    "person-year at risk. The cohort was observational; the default initial",
    "state is parasite-free.",
    sep = " "
  )
  reference <- paste(
    "White MT, Karl S, Koepfli C, Longley RJ, Hofmann NE, Wampfler R,",
    "Felger I, Smith T, Nguitragool W, Sattabongkot J, Robinson L, Ghani A,",
    "Mueller I. (2018). Plasmodium vivax and Plasmodium falciparum infection",
    "dynamics: re-infections, recrudescences and relapses. Malar J 17:170.",
    "doi:10.1186/s12936-018-2318-1.",
    sep = " "
  )
  vignette <- "White_2018_malaria_infection_dynamics"

  # The host infection states have no canonical compartment analogue.
  paper_specific_compartments <- c("parasite_free", "blood_stage")
  paper_specific_parameters <- c(
    "ldur_bs",
    "lshape_bs",
    "dur_bs_min",
    "logitp_detect",
    "lforce_of_infection"
  )

  units <- list(
    time = "day",
    dosing = "not applicable (no drug; infection arrives at the force of infection)",
    concentration = "probability (fraction of hosts in each infection state); rates per day"
  )

  covariateData <- list()

  compartmentData <- list(
    parasite_free = list(
      analyte = "Probability of no blood-stage infection with the genotype (S)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    blood_stage = list(
      analyte = "Probability of blood-stage infection with the genotype (I)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 999L,
    n_studies = 1L,
    age_range = "1-82 years (mean 23 years)",
    sex_female_pct = 53.8,
    disease_state = "Observational cohort in an area of moderate P. vivax and low P. falciparum transmission (2.4% of participants ever P. falciparum qPCR-positive); no treatment at enrolment. RDT-positive febrile cases were treated by local clinics (artemisinin-based combination therapy for P. falciparum).",
    dose_range = "Not applicable (natural exposure; genotype-specific forces of infection 0.0018 to 0.0181 per year for the 14 most common P. falciparum msp2 genotypes, Additional file 4 Table S4.3)",
    regions = "Kanchanaburi and Ratchaburi provinces, western Thailand, 2013-2014",
    notes = "Main-text Table 1. Monthly active sampling for 12 months (14 active visits) plus passive detection; mean follow-up 369 days. Samples genotyped at msp2 (14 most common alleles, 88% of P. falciparum clones). Data augmentation was applied only to participants positive for a given genotype. Bayesian data-augmentation fit (Metropolis-Hastings, 20 million iterations) of the acquisition and clearance times of every infection; parameters are posterior medians."
  )

  ini({
    # ---- Blood-stage infection (Table 2 / Additional file 4 Table S4.3, P. falciparum Thailand) ----
    ldur_bs <- log(135); label("Mean duration of a blood-stage infection detectable by genotyping, dBS (day)") # Table 2 row 'Blood-stage duration (days)', P. falciparum Thailand: 135 (94, 191)
    lshape_bs <- log(1.15); label("Weibull shape parameter of the blood-stage duration, kappa (unitless)") # Table 2 row 'Shape parameter', P. falciparum Thailand: 1.15 (0.79, 1.78); Table S4.3 prints the same median with CrI (0.83, 1.99)
    dur_bs_min <- fixed(5); label("Minimum duration of a blood-stage infection, dBS,min (day)") # Additional file 2 Table S2.1: 'fixed (5 days)'
    logitp_detect <- logit(0.67); label("Logit of the genotype detectability q, the probability of detecting a present genotype in a sample (unitless)") # Table 2 row 'Pf detectability', P. falciparum Thailand: 67% (61%, 73%)

    # ---- Genotype-specific force of infection (Additional file 4 Table S4.3) ----
    lforce_of_infection <- log(0.0181 / 365); label("Force of infection of the genotype, lambda (1/day)") # Table S4.3 row 'Pf.B335.11 / Pv.G262.71', P. falciparum: 0.0181 per year (infections per person-year at risk, not fitted; footnote); /365 to per day
  })
  model({
    dur_bs <- exp(ldur_bs)
    shape_bs <- exp(lshape_bs)
    p_detect <- expit(logitp_detect)
    force_of_infection <- exp(lforce_of_infection)
    # Additional file 2: 'dBS = 1/r' when blood-stage durations are exponential
    krec <- 1 / dur_bs

    # ---- Infection and clearance of one genotype (Fig. S2.4 without the liver stage) ----
    parasite_free(0) <- 1
    d/dt(parasite_free) <- -force_of_infection * parasite_free + krec * blood_stage
    d/dt(blood_stage) <- force_of_infection * parasite_free - krec * blood_stage

    # ---- Outputs ----
    # Probability of blood-stage infection with the genotype, and of detecting it in a sample
    prob_bs_infected <- blood_stage
    prob_detected <- p_detect * prob_bs_infected

    # ---- Duration of a single blood-stage infection (Additional file 2, Eq. 6) ----
    # Offset Weibull with mean dur_bs: scale = (dBS - dBS,min) / Gamma(1 + 1/kappa).
    # surv_bs is the probability that one infection acquired at time 0 is still
    # present at time t (t read as time since acquisition for this output only).
    scale_bs <- (dur_bs - dur_bs_min) / gamma(1 + 1 / shape_bs)
    tsa <- t - dur_bs_min
    if (tsa < 0) {
      tsa <- 0
    }
    surv_bs <- exp(-(tsa / scale_bs)^shape_bs)
  })
}
