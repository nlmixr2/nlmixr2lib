Reeves_2017_hiv_reservoir_qsp <- function() {
  description <- paste(
    "QSP (HIV-1 latent reservoir depletion on suppressive antiretroviral",
    "therapy). Decoupled heterogeneous-reservoir Reeves 2017 model (Eq. 5-6):",
    "on fully suppressive ART the latent pool is decoupled from ongoing",
    "infection and each CD4+ T-cell memory subset decays exponentially. Three",
    "latent subsets are tracked - central memory 'latent_cm', effector memory",
    "'latent_em' and naive-plus-stem-cell-like memory 'latent_n' - each with",
    "its own proliferation rate (alpha_cm/em/n) and a death rate",
    "back-calculated from the shared measured net clearance rate theta_l",
    "(delta_i = alpha_i - xi - theta_l), so that without therapy every subset",
    "decays at theta_l (a 44-month reservoir half-life). Anti-proliferative",
    "therapy reduces proliferation (alpha_i -> alpha_i / eps_ap) and",
    "latency-reversal therapy increases activation (xi -> xi * eps_lra); the",
    "'compound interest' result is that a small sustained reduction in",
    "proliferation depletes the reservoir far faster than a one-time size",
    "reduction. Anti-proliferative potency may wane over time (Fig. 5) at rate",
    "phi_wane. Defaults (eps_ap = eps_lra = 1, phi_wane = 0) give untreated",
    "natural reservoir decay. Literature-parameterised simulation model: no",
    "IIV, no residual error.",
    sep = " "
  )
  reference <- paste(
    "Reeves DB, Duke ER, Hughes SM, Prlic M, Hladik F, Schiffer JT.",
    "Anti-proliferative therapy for HIV cure: a compound interest approach.",
    "Sci Rep. 2017;7(1):4011. doi:10.1038/s41598-017-04160-3.",
    "PMCID PMC5479830. Decoupled single-pool model Eq. (2)-(4) and",
    "subset-resolved model Eq. (5)-(6) (Methods 'The compound interest",
    "formula' and 'Composition of the latent reservoir'); subset",
    "proliferation rates, net clearance rate and initial composition from",
    "Table 1 and Supplementary Table S5; waning-potency form from Methods",
    "(Fig. 5).",
    sep = " "
  )
  vignette <- "Reeves_2017_hiv_cure"

  # Latent cell counts are total numbers of cells (the reservoir is reported
  # as a size, e.g. 10^6 cells, with cure thresholds of 20,000 and 200 cells);
  # time is days. No drug PK is modelled.
  units <- list(
    time = "day",
    dosing = "no dosing (latent-reservoir decay model; therapy enters as potency factors, no drug PK)",
    concentration = "cells (total latent cell count)"
  )

  paper_specific_compartments <- c("latent_cm", "latent_em", "latent_n")

  paper_specific_parameters <- c("k_latent_infected", "fold_antiproliferative", "fold_latency_reversal")

  covariateData <- list()

  compartmentData <- list(
    latent_cm = list(
      analyte = "latently HIV-1 infected central-memory CD4+ T cells (Tcm)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    latent_em = list(
      analyte = "latently HIV-1 infected effector-memory CD4+ T cells (Tem)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    latent_n = list(
      analyte = "latently HIV-1 infected naive plus stem-cell-like memory CD4+ T cells (Tn + Tscm)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0,
    n_studies = 0,
    disease_state = "Simulated HIV-1 infection suppressed on antiretroviral therapy (latent reservoir only)",
    notes = paste(
      "Not fitted to patient data. Subset proliferation rates (Tcm 0.015/day,",
      "Tem 0.047/day, Tn 0.002/day) are Macallan deuterated-glucose in vivo",
      "turnover estimates; net clearance theta_l = -5.2e-4/day (44-month",
      "half-life) is the Siliciano quantitative-viral-outgrowth estimate;",
      "activation xi = 5.7e-5/day is from Hill/Luo. Initial composition",
      "(60% Tcm, 40% Tem, 2% Tn+Tscm of a 10^6-cell reservoir) is the",
      "representative set in Supplementary Table S5; stem-cell-like memory",
      "cells are grouped with naive cells (same slow turnover). The",
      "anti-proliferative potency eps_ap, latency-reversal potency eps_lra and",
      "waning rate phi_wane are the user-set intervention levers."
    )
  )

  ini({
    # ---- Subset proliferation rates (Table 1; Supplementary 2.1) -----------
    kgrow_latent_central_memory <- fixed(0.015); label("Central-memory (Tcm) proliferation rate alpha_cm (1/day)") # Table 1, alpha_cm = 0.015
    kgrow_latent_effector_memory <- fixed(0.047); label("Effector-memory (Tem) proliferation rate alpha_em (1/day)") # Table 1, alpha_em = 0.047
    kgrow_latent_naive <- fixed(0.002); label("Naive/stem-cell-like (Tn + Tscm) proliferation rate alpha_n (1/day)") # Table 1, alpha_n = 0.002

    # ---- Shared activation and net clearance (Table 1) ---------------------
    k_latent_infected <- fixed(5.7e-5); label("Latent-to-active activation rate xi (1/day)") # Table 1, xi = 5.7e-5
    kgrow_net_latent <- fixed(-5.2e-4); label("Net latent clearance rate theta_L on ART (1/day)") # Table 1, theta_L = -5.2e-4 (44-month half-life)

    # ---- Intervention levers (defaults = no therapy) -----------------------
    fold_antiproliferative <- fixed(1); label("Anti-proliferative potency; fold decrease in proliferation, 1 = no therapy (unitless)") # Fig. 2/3 legend, eps_AP
    fold_latency_reversal <- fixed(1); label("Latency-reversal potency; fold increase in activation, 1 = no therapy (unitless)") # Fig. 2 legend, eps_LRA
    # Waning rate of the anti-proliferative effect (Fig. 5). The paper gives it
    # as 0-20% per month; converted to a per-day exponential rate (5%/month =
    # -log(0.95)/30.44 ~ 0.001685/day). 0 = no waning (sustained potency).
    kdecay_antiproliferative <- fixed(0); label("Waning rate of anti-proliferative potency phi (1/day)") # Methods (Fig. 5), phi in 0-20%/month

    # ---- Initial reservoir size and composition (Supplementary Table S5) ---
    rbase_latent <- fixed(1e6); label("Initial total latent reservoir size L0 (cells)") # Table S5, L0 = 10^6
    frac_cm <- fixed(0.6); label("Initial fraction of reservoir that is Tcm (fraction)") # Table S5, Lcm(0) = 0.6 L0
    frac_em <- fixed(0.4); label("Initial fraction of reservoir that is Tem (fraction)") # Table S5, Lem(0) = 0.4 L0
    frac_n <- fixed(0.02); label("Initial fraction of reservoir that is Tn + Tscm (fraction)") # Table S5, Ln(0) = 0.02 L0
  })

  model({
    # Death rates back-calculated from the measured net clearance (Table 1
    # footnote: delta_i = alpha_i - xi - theta_L), so each untreated subset
    # decays at exactly theta_L.
    kdeath_latent_central_memory <- kgrow_latent_central_memory - k_latent_infected - kgrow_net_latent
    delta_em <- kgrow_latent_effector_memory - k_latent_infected - kgrow_net_latent
    delta_n <- kgrow_latent_naive - k_latent_infected - kgrow_net_latent

    # Waning anti-proliferative potency (Methods, Fig. 5). The treated
    # proliferation rate is alpha_i divided by a potency factor that starts at
    # eps_ap and returns to 1 as the drug effect wanes:
    #   pot(t) = 1 + (eps_ap - 1) * exp(-phi_wane * t),  alpha_eff = alpha / pot
    # At phi_wane = 0 this is the constant eps_ap-fold reduction alpha_i/eps_ap.
    # (The paper's printed inline equation shows this factor as multiplicative;
    # the described behaviour - an initial eps_ap-fold DECREASE waning back to
    # the natural rate - requires the reciprocal form used here; see Errata.)
    pot <- 1 + (fold_antiproliferative - 1) * exp(-kdecay_antiproliferative * t)
    kgrow_latent_central_memory_eff <- kgrow_latent_central_memory / pot
    alpha_em_eff <- kgrow_latent_effector_memory / pot
    alpha_n_eff <- kgrow_latent_naive / pot
    k_latent_infected_eff <- k_latent_infected * fold_latency_reversal

    latent_cm(0) <- frac_cm * rbase_latent
    latent_em(0) <- frac_em * rbase_latent
    latent_n(0) <- frac_n * rbase_latent

    # Equation (5): each subset decays (or grows) at its net rate theta_i
    d/dt(latent_cm) <- (kgrow_latent_central_memory_eff - kdeath_latent_central_memory - k_latent_infected_eff) * latent_cm
    d/dt(latent_em) <- (alpha_em_eff - delta_em - k_latent_infected_eff) * latent_em
    d/dt(latent_n) <- (alpha_n_eff - delta_n - k_latent_infected_eff) * latent_n

    # Observations: total reservoir (Eq. 6), its log10, and fold reduction
    latent_total <- latent_cm + latent_em + latent_n
    log10_latent <- log10(latent_total)
    fold_reduction <- rbase_latent / latent_total
  })
}
