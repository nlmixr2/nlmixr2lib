White_2018_vivax_thailand <- function() {
  description <- paste(
    "Within-host infection model (no drug). Plasmodium vivax single-genotype",
    "blood-stage and liver-stage (hypnozoite) infection dynamics in residents",
    "aged 1 to 82 years of Kanchanaburi and Ratchaburi, western Thailand",
    "(White 2018). The host",
    "state is one of four exclusive probabilities (parasite-free, blood-stage",
    "only, hypnozoites only, blood-stage plus hypnozoites) evolving under the",
    "authors' Ross-Macdonald relapse model (Additional file 2, Eq. 20):",
    "infection by the genotype-specific force of infection, relapse at",
    "frequency f while hypnozoites are present, hypnozoite clearance at rate",
    "gammaL and blood-stage clearance at rate r = 1/dBS (the exponential",
    "approximation the authors use for their equilibrium and relapse-fraction",
    "results). The fitted offset-Weibull distribution of the duration of a",
    "single blood-stage infection (Eq. 6) is given as a separate survivor",
    "output in time since acquisition. The default force of infection is that",
    "of the most common msp1F3 genotype (Pv.G262.71); the other 13 genotypes are",
    "simulated by overriding lfoi. The cohort was observational (no treatment",
    "at enrolment), so the authors start each participant at the equilibrium",
    "of Eq. 20 (Eq. 21); the default initial state here is parasite-free and",
    "hypnozoite-free, and the equilibrium start is set through the initial",
    "conditions.",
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

  # The four host infection states have no canonical compartment analogue.
  paper_specific_compartments <- c(
    "parasite_free",
    "blood_stage",
    "hypnozoite_carrier",
    "blood_stage_hypnozoite"
  )
  paper_specific_parameters <- c(
    "ldur_bs",
    "lshape_bs",
    "dur_bs_min",
    "logitp_detect",
    "lforce_of_infection",
    "lfrelapse",
    "lkhyp_clear"
  )

  units <- list(
    time = "day",
    dosing = "not applicable (no drug; infection arrives at the force of infection)",
    concentration = "probability (fraction of hosts in each infection state); rates per day"
  )

  covariateData <- list()

  compartmentData <- list(
    parasite_free = list(
      analyte = "Probability of no blood-stage and no liver-stage infection with the genotype (S0)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    blood_stage = list(
      analyte = "Probability of blood-stage infection with the genotype and no hypnozoites (I0)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    hypnozoite_carrier = list(
      analyte = "Probability of liver-stage hypnozoites of the genotype without blood-stage infection (SL)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    blood_stage_hypnozoite = list(
      analyte = "Probability of blood-stage infection and liver-stage hypnozoites of the genotype (IL)",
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
    disease_state = "Observational cohort in an area of moderate P. vivax and low P. falciparum transmission; no treatment at enrolment. RDT-positive febrile cases were treated by local clinics (chloroquine plus primaquine for P. vivax, artemisinin-based combination therapy for P. falciparum).",
    dose_range = "Not applicable (natural exposure; genotype-specific forces of infection 0.0027 to 0.0139 per year for the 14 most common P. vivax msp1F3 genotypes, Additional file 4 Table S4.3)",
    regions = "Kanchanaburi and Ratchaburi provinces, western Thailand, 2013-2014",
    notes = "Main-text Table 1. Monthly active sampling for 12 months (14 active visits) plus passive detection; mean follow-up 369 days. Samples genotyped at msp1F3 (14 most common alleles, 76% of P. vivax clones). Bayesian data-augmentation fit (Metropolis-Hastings, 20 million iterations) of the acquisition and clearance times of every infection; parameters are posterior medians. The authors' simulation study found the P. vivax blood-stage duration and time to relapse not reliably identifiable (lower bounds)."
  )

  ini({
    # ---- Blood-stage infection (Table 2 / Additional file 4 Table S4.3, P. vivax Thailand) ----
    ldur_bs <- log(29); label("Mean duration of a blood-stage infection detectable by genotyping, dBS (day)") # Table 2 row 'Blood-stage duration (days)', P. vivax Thailand: 29 (27, 32)
    lshape_bs <- log(0.40); label("Weibull shape parameter of the blood-stage duration, kappa (unitless)") # Table 2 row 'Shape parameter', P. vivax Thailand: 0.40 (0.38, 0.42)
    dur_bs_min <- fixed(5); label("Minimum duration of a blood-stage infection, dBS,min (day)") # Additional file 2 Table S2.1: 'fixed (5 days)'
    logitp_detect <- logit(0.38); label("Logit of the genotype detectability q, the probability of detecting a present genotype in a sample (unitless)") # Table 2 row 'Pv detectability', P. vivax Thailand: 38% (35%, 41%)

    # ---- Genotype-specific force of infection (Additional file 4 Table S4.3) ----
    lforce_of_infection <- log(0.0139 / 365); label("Force of infection of the genotype, lambda (1/day)") # Table S4.3 row 'Pf.B335.11 / Pv.G262.71', P. vivax: 0.0139 (0.0017, 0.0614) per year; /365 to per day

    # ---- Relapses (Table 2) ----
    lfrelapse <- log(1 / 55); label("Relapse frequency f while hypnozoites are present (1/day)") # Table 2 row 'Time to relapse (days)' 1/f, P. vivax Thailand: 55 (40, 80)
    lkhyp_clear <- log(1 / 226); label("Rate of clearance of liver-stage infection, gammaL (1/day)") # Table 2 row 'Liver-stage duration (days)' 1/gammaL, P. vivax Thailand: 226 (181, 278)
  })
  model({
    dur_bs <- exp(ldur_bs)
    shape_bs <- exp(lshape_bs)
    p_detect <- expit(logitp_detect)
    force_of_infection <- exp(lforce_of_infection)
    frelapse <- exp(lfrelapse)
    khyp_clear <- exp(lkhyp_clear)
    # Additional file 2: 'dBS = 1/r' when blood-stage durations are exponential
    krec <- 1 / dur_bs

    # ---- Ross-Macdonald relapse model (Additional file 2, Eq. 20) ----
    parasite_free(0) <- 1
    d/dt(parasite_free) <- -force_of_infection * parasite_free + krec * blood_stage + khyp_clear * hypnozoite_carrier
    d/dt(blood_stage) <- -force_of_infection * blood_stage - krec * blood_stage + khyp_clear * blood_stage_hypnozoite
    d/dt(hypnozoite_carrier) <- -force_of_infection * hypnozoite_carrier + krec * blood_stage_hypnozoite - frelapse * hypnozoite_carrier - khyp_clear * hypnozoite_carrier
    d/dt(blood_stage_hypnozoite) <- force_of_infection * (parasite_free + blood_stage + hypnozoite_carrier) - krec * blood_stage_hypnozoite + frelapse * hypnozoite_carrier - khyp_clear * blood_stage_hypnozoite

    # ---- Outputs ----
    # Probability of blood-stage infection with the genotype, and of detecting it in a sample
    prob_bs_infected <- blood_stage + blood_stage_hypnozoite
    prob_detected <- p_detect * prob_bs_infected
    # Probability of carrying hypnozoites of the genotype
    prob_hypnozoite <- hypnozoite_carrier + blood_stage_hypnozoite
    # Proportion of total new infections due to relapse (Additional file 2, Eq. 30)
    frac_relapse <- frelapse * prob_hypnozoite / (force_of_infection + frelapse * prob_hypnozoite)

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
