Phan_2025_nirmatrelvir_qsp <- function() {
  description <- paste(
    "QSP (within-host SARS-CoV-2 viral dynamics with a nirmatrelvir PK-PD",
    "sub-model). Target-cell-limited model with an eclipse phase, an innate",
    "interferon-driven refractory (antiviral) cell state and an adaptive",
    "immune response, fitted by Phan et al. (2025) with Monolix to nasal viral",
    "loads of 51 nirmatrelvir-ritonavir (N-R) treated outpatients (20",
    "rebounders, 31 non-rebounders) from the POSITIVES cohort, all vaccinated",
    "and infected with Omicron subvariants. Five viral-dynamics ODE states:",
    "uninfected target cells 'target' (T) are infected by free virus at rate",
    "beta and enter the eclipse phase 'eclipse' (E), convert at rate k to",
    "productively infected cells 'infected' (I) that die at a time-dependent",
    "rate delta(t) and produce virus 'virus' (V, copies/mL) at adjusted rate",
    "p; interferon (assumed proportional to I) drives target cells into a",
    "refractory state 'refractory' (R) at rate phi, and refractory cells",
    "return to susceptible at rate rho*Krho/(I+Krho). The adaptive response",
    "raises the infected-cell death rate from delta0 to deltam = 10*delta0",
    "with onset time t* and expansion rate sigma (Pawelek form). Two further",
    "ODE states ('depot','central') carry the nirmatrelvir concentration C",
    "(nM) from twice-daily oral dosing (ka, ke tuned to tmax and a 6 h",
    "half-life); the dose amount is the fixed absorbed-concentration scale",
    "Chat = 6.25e3 nM. The Emax drug effect eff = emax*C/(C+EC50) blocks viral",
    "production: dV = (1-eff)*p*I - c*V. Time is days since infection. The",
    "final model carried no covariates. Structural ODEs, fixed constants and",
    "the population and between-subject estimates are taken from the authors'",
    "published MATLAB code (GitHub tinphan-LANL), which outranks the printed",
    "text; the Monolix residual-error estimate (supplementary Table S1) is not",
    "in any on-disk source and is carried as fixed(0)."
  )
  reference <- paste(
    "Phan T, Ribeiro RM, Edelstein GE, Boucau J, Uddin R, Marino C, Liew MY,",
    "Barry M, Choudhary MC, Tien D, Su K, Reynolds Z, Li Y, Sagar S, Vyas TD,",
    "Kawano Y, Sparks JA, Hammond SP, Wallace Z, Vyas JM, Li JZ, Siedner MJ,",
    "Barczak AK, Lemieux JE, Perelson AS.",
    "Modeling suggests SARS-CoV-2 rebound after nirmatrelvir-ritonavir",
    "treatment is driven by target cell preservation coupled with incomplete",
    "viral clearance.",
    "J Virol. 2025;99(3):e01623-24. doi:10.1128/jvi.01623-24"
  )
  vignette <- "Phan_2025_nirmatrelvir_qsp"

  paper_specific_compartments <- c("refractory", "eclipse")
  paper_specific_parameters <- c(
    "sf_kdeath_infected_max",
    "eclipse_cells_0",
    "nlbeta",
    "nlphi",
    "k_refractory_target_pop",
    "k_immune_on",
    "t_adaptive_immunity"
  )

  units <- list(
    time = "day",
    dosing = paste(
      "nirmatrelvir-ritonavir 300/100 mg orally twice daily; entered as the",
      "fixed absorbed-concentration scale Chat = 6.25e3 nM per dose into",
      "'depot' (F*D/Vd), a 5-day (10-dose) course by default"
    ),
    concentration = paste(
      "nM for nirmatrelvir (central); copies/mL for virus (observed as log10",
      "copies/mL); cells for target, refractory, eclipse and infected states"
    )
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "nirmatrelvir (oral absorption depot)",
      units = "nM (absorbed-concentration scale)",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(
      analyte = "nirmatrelvir plasma concentration",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    target = list(
      analyte = "uninfected upper-respiratory-tract epithelial target cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    refractory = list(
      analyte = "target cells in an interferon-induced antiviral (refractory) state",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (infected, not yet virus-producing) epithelial cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected epithelial cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "SARS-CoV-2 viral RNA (free virus) in the upper respiratory tract",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 51L,
    n_studies = 1L,
    age_range = "Adult outpatients (POSITIVES cohort); detailed demographics in Edelstein et al.",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Mild-to-moderate COVID-19 (Omicron subvariants) in vaccinated-and-",
      "boosted outpatients treated with a 5-day course of nirmatrelvir-",
      "ritonavir; 20 experienced virologic rebound, 31 did not."
    ),
    dose_range = "Nirmatrelvir 300 mg + ritonavir 100 mg twice daily for 5 days.",
    regions = "United States (POSITIVES / Post-vaccination Viral Characteristics Study).",
    notes = paste(
      "Anterior nasal swabs self-collected ~3x/week for 2 weeks then weekly.",
      "Viral load reported relative to the first positive test, then shifted to",
      "days post-infection by fitting; symptom onset to infection time estimated",
      "at a typical 2.06 days (between-subject SD 0.39 on the log scale, not a",
      "model ODE parameter). Fitted with Monolix 2023R1 (left-censoring below",
      "the assay limit of detection). No covariate was retained in the final",
      "model; a rebounder covariate on delta0 was screened but not kept",
      "(BICc difference < 4)."
    )
  )

  ini({
    # Population estimates and between-subject SDs are the Pop_est / SD_RE
    # vectors in the authors' in-silico code (Generate_profile_from_data.m):
    # [beta p rho phi delta0 t* TT Krho]. The fit transforms are stated in
    # Materials and Methods 'Data fitting' and reproduced in that code.
    nlbeta <- 8.06
    label("Negative log10 infection-rate constant -log10(beta), logit-normal on [7.5, 9] (unitless)") # Pop_est(1) = 8.06; beta = 10^-nlbeta
    lprod_virus <- 2.65
    label("log10 viral production rate per infected cell log10(p), log-normal (unitless)") # Pop_est(2) = 2.65; p = 10^lp copies/cell/day
    k_refractory_target_pop <- 0.17
    label("Maximum return rate of refractory cells to susceptible rho, logit-normal on [0, 1] (1/day)") # Pop_est(3) = 0.17
    nlphi <- 6.49
    label("Negative log10 rate of entry into refractory state -log10(phi), logit-normal on [5, 12] (unitless)") # Pop_est(4) = 6.49; phi = 10^-nlphi
    kdeath_infected_base <- 1.85
    label("Baseline infected-cell death rate delta0, log-normal (1/day)") # Pop_est(5) = 1.85
    t_adaptive_immunity <- 13.1
    label("Onset time of the adaptive immune response t*, logit-normal on [7, 28] (day)") # Pop_est(6) = 13.1 days post infection
    lic50_infected_refractory_reversion <- 0.67
    label("log10 half-saturation infected-cell density for refractory return log10(Krho), log-normal (unitless)") # Pop_est(8) = 0.67; Krho = 10^lKrho

    ktr_eclipse <- fixed(4)
    label("Eclipse-to-productive transition rate k (1/day)") # model(): k = 4
    kel_virus <- fixed(10)
    label("Free-virus clearance rate c (1/day)") # model(): c = 10
    k_immune_on <- fixed(0.5)
    label("Expansion rate of the adaptive immune response sigma (1/day)") # Methods: sigma fixed at 0.5/day
    sf_kdeath_infected_max <- fixed(10)
    label("Fold increase of infected-cell death at full adaptive response deltam/delta0 (unitless)") # model(): delta_max = 10*delta0
    hill <- fixed(1)
    label("Hill coefficient of the refractory-return saturation n (unitless)") # model(): n = 1
    lka <- fixed(log(17.53))
    label("Nirmatrelvir first-order absorption rate ka (1/day)") # mAb() PK: ka = 17.53 (from tmax and ke)
    lkel <- fixed(log(2.77))
    label("Nirmatrelvir first-order elimination rate ke (1/day)") # mAb() PK: ke = 2.77 (6.05 h half-life)
    emax <- fixed(1)
    label("Maximum nirmatrelvir effectiveness emax (unitless)") # model(): eps = 1
    ec50 <- fixed(62)
    label("Nirmatrelvir concentration for half-maximal effect EC50 (nM)") # Methods and model(): EC50 = 62 nM (FDA EUA in-vitro value)
    target0 <- fixed(8e7)
    label("Target cells at infection T(0) (cells)") # Methods: T0 = 8 x 10^7 cells
    eclipse_cells_0 <- fixed(1)
    label("Eclipse-phase cells at infection E(0) (cells)") # Methods: E0 = 1 cell

    # Between-subject variances = SD_RE^2 (SD_RE is the reported random-effect
    # SD; see Errata on the code applying it as SD_RE^2 in simulation).
    etanlbeta ~ 0.2704 # SD_RE(1) = 0.52; 0.52^2
    etalprod_virus ~ 0.001225 # SD_RE(2) = 0.035; 0.035^2
    etak_refractory_target ~ 0.9801 # SD_RE(3) = 0.99; 0.99^2
    etanlphi ~ 0.005929 # SD_RE(4) = 0.077; 0.077^2
    etakdeath_infected_base ~ 0.0784 # SD_RE(5) = 0.28; 0.28^2
    etat_adaptive_immunity ~ 0.3721 # SD_RE(6) = 0.61; 0.61^2
    etalic50_infected_refractory_reversion ~ 0.9025 # SD_RE(8) = 0.95; 0.95^2

    # Monolix residual error on the log viral load (supplementary Table S1) is
    # not in any on-disk source, so it is held at zero.
    addSd <- fixed(0)
    label("Additive residual SD on log10 viral load; not reported (log10 copies/mL)")
  })

  model({
    # beta: -log10(beta) is logit-normal on [7.5, 9] (Methods 'Data fitting').
    # Bounded inverse logit: lo + (hi - lo) * expit(logit(theta) + eta).
    nlbeta_lo <- 7.5
    nlbeta_hi <- 9
    nlbeta_i <- nlbeta_lo + (nlbeta_hi - nlbeta_lo) *
      expit(log((nlbeta - nlbeta_lo) / (nlbeta_hi - nlbeta)) + etanlbeta)
    beta <- 10^(-nlbeta_i)

    # p: log10(p) carries multiplicative log-normal IIV (authors' code).
    prod_virus <- 10^(lprod_virus * exp(etalprod_virus))

    # rho: logit-normal on [0, 1].
    rho <- expit(log(k_refractory_target_pop / (1 - k_refractory_target_pop)) + etak_refractory_target)

    # phi: -log10(phi) is logit-normal on [5, 12].
    nlphi_lo <- 5
    nlphi_hi <- 12
    nlphi_i <- nlphi_lo + (nlphi_hi - nlphi_lo) *
      expit(log((nlphi - nlphi_lo) / (nlphi_hi - nlphi)) + etanlphi)
    phi <- 10^(-nlphi_i)

    # delta0: log-normal.
    delta0i <- kdeath_infected_base * exp(etakdeath_infected_base)
    deltam <- sf_kdeath_infected_max * delta0i

    # t*: logit-normal on [7, 28].
    tstar_lo <- 7
    tstar_hi <- 28
    tstari <- tstar_lo + (tstar_hi - tstar_lo) *
      expit(log((t_adaptive_immunity - tstar_lo) / (tstar_hi - t_adaptive_immunity)) + etat_adaptive_immunity)

    # Krho: log10(Krho) carries multiplicative log-normal IIV.
    Krho <- 10^(lic50_infected_refractory_reversion * exp(etalic50_infected_refractory_reversion))

    ka <- exp(lka)
    kel <- exp(lkel)

    # Adaptive immune response: infected-cell death rises from delta0 to deltam
    # with onset t* and rate sigma (Eq. for delta(t); Pawelek form).
    if (t < tstari) {
      delta <- delta0i
    } else {
      delta <- deltam - (deltam - delta0i) * exp(-k_immune_on * (t - tstari))
    }

    # Nirmatrelvir Emax effect on viral production. central is the drug
    # concentration C (nM) from the depot-central oral PK; eff = 0 before dosing
    # and after the drug washes out.
    eff <- emax * central / (central + ec50)

    # Interferon-driven return of refractory cells to susceptible,
    # rho*(1 - I^n/(I^n + Krho^n)) = rho*Krho^n/(I^n + Krho^n) (model()).
    rhoI <- rho * (1 - infected^hill / (infected^hill + Krho^hill))

    # Nirmatrelvir PK (oral, superposition of twice-daily doses of Chat).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Viral dynamics (Materials and Methods ODEs; authors' model()).
    d/dt(target) <- -beta * target * virus - phi * infected * target + rhoI * refractory
    d/dt(refractory) <- phi * infected * target - rhoI * refractory
    d/dt(eclipse) <- beta * target * virus - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - delta * infected
    d/dt(virus) <- (1 - eff) * prod_virus * infected - kel_virus * virus

    target(0) <- target0
    refractory(0) <- 0
    eclipse(0) <- eclipse_cells_0
    infected(0) <- 0
    virus(0) <- 0

    # virus is a copies/mL concentration (>= 0); the stiff decay can carry the
    # numerical solution a hair below zero, so floor well below any assay LoD
    # before taking the log so the observable is always defined.
    log10_viral_load <- log10(max(virus, 1e-10))
    log10_viral_load ~ add(addSd)
  })
}
