Phan_2024_bamlanivimab_innate_qsp <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Two-strain SARS-CoV-2 target-cell-limited",
    "model with an eclipse phase, an interferon-induced antiviral (refractory)",
    "cell state and emerging adaptive immunity, driven by a single 700 mg intravenous infusion of",
    "the anti-spike monoclonal antibody bamlanivimab (BAM). This is the 'innate",
    "immune response model' of Phan et al. (2024), fitted in Monolix to the anterior",
    "nasal viral load and BAM-sensitive viral fraction of 7 ACTIV-2/A5401",
    "participants with treatment-emergent resistance and transient viral rebound.",
    "BAM-sensitive (V1) and BAM-resistant (V2) virus infect target cells; BAM binds",
    "V1 reversibly to form neutralized immune complexes that are cleared at 3 times",
    "the free-virus clearance rate; resistant progeny arise from V1 replication at",
    "mutation rate mu. Target cells enter the refractory state at rate",
    "phi * (I1 + I2) and return to susceptibility at rate rho. Infected-cell loss rises from delta to 10*delta after t*",
    "(adaptive immunity). BAM serum concentration follows Eq. 4: a 1-h linear",
    "infusion to Amax followed by mono-exponential decay at rate alpha; it is",
    "dosed into 'central' as the peak serum concentration Amax (ug/mL) with",
    "rate = -2 (no volume is modelled). Time zero is infection; symptom onset is",
    "fixed at day 5. Population fixed effects are Supplement Table C; the paper",
    "reports neither the between-subject variances nor the residual error, which",
    "are carried as fixed(0). The logistic-proliferation sibling is",
    "Phan_2024_bamlanivimab_proliferation_qsp."
  )
  reference <- paste(
    "Phan T, Zitzmann C, Chew KW, Smith DM, Daar ES, Wohl DA, Eron JJ,",
    "Currier JS, Hughes MD, Choudhary MC, Deo R, Li JZ, Ribeiro RM, Ke R,",
    "Perelson AS. Modeling the emergence of viral resistance for SARS-CoV-2",
    "during treatment with an anti-spike monoclonal antibody.",
    "PLoS Pathog. 2024;20(4):e1011680. doi:10.1371/journal.ppat.1011680"
  )
  vignette <- "Phan_2024_bamlanivimab_resistance"

  # Bamlanivimab is dosed into `central` as a concentration (Amax, ug/mL).
  dosing <- "central"

  # Strain-resolved viral life-cycle states (sensitive = BAM-sensitive V1
  # lineage, resistant = BAM-resistant V2 lineage). `target` and `complex` are
  # canonical; the eclipse / infected / virus pools split by strain and the
  # interferon-induced refractory cells have no canonical analogue.
  paper_specific_compartments <- c(
    "refractory",
    "eclipse_sensitive",
    "eclipse_resistant",
    "infected_sensitive",
    "infected_resistant",
    "virus_sensitive",
    "virus_resistant"
  )
  paper_specific_parameters <- c(
    "dur_bam",
    "ratio_kel_complex_virus",
    "lkadapt_immune",
    "lt_adapt",
    "lk_target_refractory",
    "lk_refractory_target",
    "logitratio_kinfect_resistant_sensitive",
    "ratio_kdeath_infected_max"
  )

  units <- list(
    time = "day",
    dosing = "ug/mL (bamlanivimab peak serum concentration Amax, infused over 1 h; no volume is modelled)",
    concentration = "ug/mL for bamlanivimab (Cc); RNA copies/mL for virus and immune complexes (observed as log10 copies/mL); cells for target, eclipse and infected cells"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "bamlanivimab",
      units = "ug/mL",
      specimen = "serum",
      verified = TRUE
    ),
    target = list(
      analyte = "uninfected ACE-2-expressing upper-respiratory-tract epithelial target cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    refractory = list(
      analyte = "interferon-induced antiviral-state (refractory) epithelial cells (R)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    eclipse_sensitive = list(
      analyte = "eclipse-phase cells infected by BAM-sensitive virus (E1)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    eclipse_resistant = list(
      analyte = "eclipse-phase cells infected by BAM-resistant virus (E2)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected_sensitive = list(
      analyte = "productively infected cells, BAM-sensitive lineage (I1)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected_resistant = list(
      analyte = "productively infected cells, BAM-resistant lineage (I2)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus_sensitive = list(
      analyte = "free BAM-sensitive SARS-CoV-2 RNA (V1)",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_resistant = list(
      analyte = "free BAM-resistant SARS-CoV-2 RNA (V2)",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    complex = list(
      analyte = "BAM-neutralized sensitive-virus immune complexes (C1), still detected as viral RNA",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 7L,
    n_studies = 1L,
    age_range = "Not reported for the 7 modelled participants.",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Non-hospitalized adults with symptomatic mild-to-moderate COVID-19",
      "treated with bamlanivimab who developed treatment-emergent BAM",
      "resistance (E484K in 5 of 7) with transient viral rebound",
      "(participants B2-2 to B2-8)."
    ),
    dose_range = "Single 700 mg intravenous bamlanivimab infusion (assumed 1 h).",
    regions = "United States (ACTIV-2/A5401 phase 2 trial).",
    notes = paste(
      "Daily self-collected anterior nasal swabs from infusion to day 14 and",
      "at days 21 and 28: viral load (LOQ 2, LOD 1.4 log10 RNA copies/mL)",
      "and resistant-mutant frequency. BAM infusion a median 4.5 days after",
      "symptom onset. Individual BAM Amax and decay rate alpha from Supplement",
      "Table A. Fitted in Monolix 2021 (both total viral load V1 + V2 + C1",
      "and the sensitive fraction V1 / (V1 + V2)); the modelled subset is 7 of",
      "the 8 rebound participants of the 700 mg arm (B2-10 had too few data)."
    )
  )

  ini({
    lkinfect <- log(10^-8.48)
    label("Infection rate constant of BAM-sensitive virus beta1 (mL/(copies*day))") # Supplement Table C: beta = 10^-8.48 (innate immune response model)
    logitratio_kinfect_resistant_sensitive <- log(0.98 / 0.02)
    label("Logit of resistant-to-sensitive infection-rate ratio beta2/beta1 (unitless)") # Not in Supplement Table C; median of Table 2 per-participant beta2/beta1 (0.98, 0.98, 0.99, 0.99, 0.99, 0.86, 0.98) = 0.98
    lkdeath_infected <- log(2.38)
    label("Baseline infected-cell death rate delta (1/day)") # Supplement Table C: delta = 2.38 (innate immune response model)
    ratio_kdeath_infected_max <- fixed(10)
    label("Maximal-to-baseline infected-cell death-rate ratio deltaM/delta (unitless)") # Methods Eq. 3: 'For simplicity, we set deltaM = 10 delta'
    lktr_eclipse <- fixed(log(4))
    label("Eclipse-to-productive infection transition rate k (1/day)") # Methods 'Population fitting' and Supplement Table C: k = 4 per day, fixed
    lprod_virus <- log(1102.28)
    label("Virus production and sampling rate per productively infected cell pi (copies/mL/day)") # Supplement Table C: pi = 1102.28 (innate immune response model)
    lkel_virus <- fixed(log(10))
    label("Free-virus clearance rate c (1/day)") # Methods 'Population fitting' and Supplement Table C: c = 10 per day, fixed
    lk_target_refractory <- log(7.9e-7)
    label("Conversion rate of target to refractory cells per infected cell phi (1/(cells*day))") # Supplement Table C: phi = 7.9 x 10^-7 (Results text quotes 8.1 x 10^-7)
    lk_refractory_target <- log(5.30e-2)
    label("Reversion rate of refractory to target cells rho (1/day)") # Supplement Table C: rho = 5.30 x 10^-2; Results text: rho = 0.053 /day
    ltarget0 <- fixed(log(8e7))
    label("Initial target cells T(0) (cells)") # Methods 'Population fitting': T(0) = 8 x 10^7 cells
    lrbase_eclipse_sensitive <- fixed(log(1))
    label("Initial BAM-sensitive eclipse cells E1(0) (cells)") # Methods 'Population fitting': E1(0) = 1 cell
    lrbase_eclipse_resistant <- log(2.12e-7)
    label("Initial BAM-resistant eclipse cells E2(0) (cells)") # Back-solved so that E2 first reaches 1 cell at t** = 2.33 days (Supplement Table C, mean of the 7 participants); see vignette
    lkadapt_immune <- log(0.24)
    label("Emergence rate of the adaptive immune response sigma (1/day)") # Supplement Table C: sigma = 0.24 (innate immune response model)
    lt_adapt <- log(18.18)
    label("Time after infection at which adaptive immunity begins t* (day)") # Supplement Table C: t* = 18.18 (innate immune response model)
    f_mutation <- fixed(1e-6)
    label("Mutation rate mu: fraction of BAM-sensitive progeny that is BAM-resistant (unitless)") # Methods 'Population fitting': mu fixed to 10^-6; Supplement Table C
    lkon <- fixed(log(5.5e5))
    label("BAM-spike association rate constant kon (1/(M*s))") # Methods 'Population fitting' and Supplement Table C: kon = 5.5 x 10^5 1/(M*s), fixed
    lkoff <- fixed(log(2.5e-5))
    label("BAM-spike dissociation rate constant koff (1/s)") # Methods 'Population fitting' and Supplement Table C: koff = 2.5 x 10^-5 1/s, fixed
    ratio_kel_complex_virus <- fixed(3)
    label("Immune-complex clearance rate as a multiple of c, gamma1/c (unitless)") # Methods 'Population fitting' and Supplement Section D / Table C: gamma = 3c
    lkel <- fixed(log(0.0394))
    label("Bamlanivimab serum decay rate alpha (1/day)") # Supplement Section G: alpha = 0.0394 per day (FDA value used where individual BAM levels were unavailable); per-participant values in Supplement Table A
    dur_bam <- fixed(1 / 24)
    label("Bamlanivimab infusion duration Delta T (day)") # Methods Eq. 4 text and Supplement Table C: assumed 1 hour = 1/24 day

    # Methods 'Population fitting': Monolix estimated the mean and variance of
    # every fitted parameter; the variances are not reported, so the IIV is
    # held at zero.
    etalkinfect ~ fixed(0)
    etalogitratio_kinfect_resistant_sensitive ~ fixed(0)
    etalkdeath_infected ~ fixed(0)
    etalprod_virus ~ fixed(0)
    etalk_target_refractory ~ fixed(0)
    etalk_refractory_target ~ fixed(0)
    etalrbase_eclipse_resistant ~ fixed(0)
    etalkadapt_immune ~ fixed(0)
    etalt_adapt ~ fixed(0)

    # The residual-error models of the Monolix fit are not reported.
    addSd <- fixed(0)
    label("Additive residual SD on log10 total viral load; not reported (log10 copies/mL)")
    addSd_f_virus_sensitive <- fixed(0)
    label("Additive residual SD on the BAM-sensitive viral fraction; not reported (fraction)")
  })

  model({
    beta1 <- exp(lkinfect + etalkinfect)
    beta2 <- beta1 * expit(logitratio_kinfect_resistant_sensitive + etalogitratio_kinfect_resistant_sensitive)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    delta_max <- ratio_kdeath_infected_max * kdeath_infected
    ktr_eclipse <- exp(lktr_eclipse)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    kel_virus <- exp(lkel_virus)
    k_target_refractory <- exp(lk_target_refractory + etalk_target_refractory)
    k_refractory_target <- exp(lk_refractory_target + etalk_refractory_target)
    T0 <- exp(ltarget0)
    E10 <- exp(lrbase_eclipse_sensitive)
    E20 <- exp(lrbase_eclipse_resistant + etalrbase_eclipse_resistant)
    kadapt_immune <- exp(lkadapt_immune + etalkadapt_immune)
    t_adapt <- exp(lt_adapt + etalt_adapt)
    kel <- exp(lkel)

    # Methods 'Population fitting': kon is converted from 1/(M*s) to
    # mL/(ug*day) with the BAM molecular weight of 1.46 x 10^5 Da
    # (1 ug/mL = 6.85 x 10^-9 M) and 86400 s/day; koff from 1/s to 1/day.
    kon <- exp(lkon) * 6.85e-9 * 86400
    koff <- exp(lkoff) * 86400
    kel_complex <- ratio_kel_complex_virus * kel_virus

    # Eq. 3: adaptive immunity raises the infected-cell loss rate from delta
    # towards deltaM from t* onwards.
    delta_t <- kdeath_infected
    if (t >= t_adapt) {
      delta_t <- delta_max - (delta_max - kdeath_infected) * exp(-kadapt_immune * (t - t_adapt))
    }

    # Eq. 4: linear rise to Amax over the infusion with no elimination, then
    # mono-exponential decay at alpha from the end of the infusion.
    dur(central) <- dur_bam
    kel_on <- 1
    if (tad(central) < dur_bam) {
      kel_on <- 0
    }
    d/dt(central) <- -kel * kel_on * central
    Cc <- central

    # Eq. 7: interferon (proportional to I1 + I2) moves target cells into
    # the refractory state, from which they revert at rate rho.
    to_refractory <- k_target_refractory * (infected_sensitive + infected_resistant) * target
    d/dt(target) <- -beta1 * virus_sensitive * target -
      beta2 * virus_resistant * target - to_refractory + k_refractory_target * refractory
    d/dt(refractory) <- to_refractory - k_refractory_target * refractory
    # Eq. 2
    d/dt(eclipse_sensitive) <- beta1 * virus_sensitive * target - ktr_eclipse * eclipse_sensitive
    d/dt(eclipse_resistant) <- beta2 * virus_resistant * target - ktr_eclipse * eclipse_resistant
    d/dt(infected_sensitive) <- ktr_eclipse * eclipse_sensitive - delta_t * infected_sensitive
    d/dt(infected_resistant) <- ktr_eclipse * eclipse_resistant - delta_t * infected_resistant
    # Eq. 5, with kon,2 negligible so the resistant complex C2 is not tracked.
    d/dt(virus_sensitive) <- prod_virus * (1 - f_mutation) * infected_sensitive -
      kon * virus_sensitive * central + koff * complex - kel_virus * virus_sensitive
    d/dt(complex) <- kon * virus_sensitive * central - koff * complex -
      kel_complex * complex
    d/dt(virus_resistant) <- prod_virus * infected_resistant +
      f_mutation * prod_virus * infected_sensitive - kel_virus * virus_resistant

    target(0) <- T0
    eclipse_sensitive(0) <- E10
    eclipse_resistant(0) <- E20

    # Methods 'Population fitting': the total viral load V1 + V2 + C1 and the
    # BAM-sensitive fraction V1 / (V1 + V2) are fitted.
    virus_unbound <- virus_sensitive + virus_resistant
    f_virus_sensitive <- 0
    if (virus_unbound > 0) {
      f_virus_sensitive <- virus_sensitive / virus_unbound
    }
    log10_viral_load <- log10(virus_unbound + complex)
    log10_viral_load ~ add(addSd)
    f_virus_sensitive ~ add(addSd_f_virus_sensitive)
  })
}
