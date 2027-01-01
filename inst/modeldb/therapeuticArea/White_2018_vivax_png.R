White_2018_vivax_png <- function() {
  description <- paste(
    "Within-host infection model (no drug). Plasmodium vivax single-genotype",
    "blood-stage and liver-stage (hypnozoite) infection dynamics in children",
    "aged 5 to 10 years in Maprik, Papua New Guinea (White 2018). The host",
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
    "of the most common msp1F3 genotype (M262.9); the other 13 genotypes are",
    "simulated by overriding lfoi. Time zero is the end of the post-treatment",
    "prophylactic period; the default initial state is parasite-free and",
    "hypnozoite-free (the primaquine arm).",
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
    n_subjects = 504L,
    n_studies = 1L,
    age_range = "5-10 years at enrolment (mean 7.5, range 4.8-10.4 years)",
    sex_female_pct = 50.8,
    disease_state = "Children in an area hyperendemic for P. falciparum and P. vivax. After G6PD screening, children were randomised to 20 days of directly observed chloroquine (days 1-3) plus artemether-lumefantrine (days 11-13) with either primaquine 0.5 mg/kg (days 1-20, n = 247) or placebo (n = 257). Clinical episodes during follow-up were treated with artemether-lumefantrine (no hypnozoite clearance).",
    dose_range = "Not applicable (natural exposure; genotype-specific forces of infection 0.011 to 1.820 per year for the 14 most common P. vivax msp1F3 genotypes, Additional file 4 Table S4.1)",
    regions = "Maprik District, East Sepik Province, Papua New Guinea, 2009-2010",
    notes = "Main-text Table 1. Active PCR follow-up every 2 weeks for 12 weeks, then every 4 weeks to week 32, plus passive detection; mean follow-up 224 days. Samples genotyped at msp1F3 (14 most common alleles, 86% of P. vivax clones). Bayesian data-augmentation fit (Metropolis-Hastings, 20 million iterations) of the acquisition and clearance times of every infection; parameters are posterior medians. The authors' simulation study found the P. vivax blood-stage duration and time to relapse not reliably identifiable (lower bounds)."
  )

  ini({
    # ---- Blood-stage infection (Table 2 / Additional file 4 Table S4.1, P. vivax PNG) ----
    ldur_bs <- log(24); label("Mean duration of a blood-stage infection detectable by genotyping, dBS (day)") # Table 2 row 'Blood-stage duration (days)', P. vivax PNG: 24 (21, 28)
    lshape_bs <- log(0.54); label("Weibull shape parameter of the blood-stage duration, kappa (unitless)") # Table 2 row 'Shape parameter', P. vivax PNG: 0.54 (0.49, 0.62)
    dur_bs_min <- fixed(5); label("Minimum duration of a blood-stage infection, dBS,min (day)") # Additional file 2 Table S2.1: 'fixed (5 days)'
    logitp_detect <- logit(0.44); label("Logit of the genotype detectability q, the probability of detecting a present genotype in a sample (unitless)") # Table 2 row 'Pv detectability', P. vivax PNG: 44% (40%, 49%)

    # ---- Genotype-specific force of infection (Additional file 4 Table S4.1) ----
    lforce_of_infection <- log(1.820 / 365); label("Force of infection of the genotype, lambda (1/day)") # Table S4.1 row 'F359.1 / M262.9', P. vivax: 1.820 (1.368, 2.457) per year; /365 to per day

    # ---- Relapses (Table 2) ----
    lfrelapse <- log(1 / 41); label("Relapse frequency f while hypnozoites are present (1/day)") # Table 2 row 'Time to relapse (days)' 1/f, P. vivax PNG: 41 (35, 49)
    lkhyp_clear <- log(1 / 383); label("Rate of clearance of liver-stage infection, gammaL (1/day)") # Table 2 row 'Liver-stage duration (days)' 1/gammaL, P. vivax PNG: 383 (313, 467)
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
