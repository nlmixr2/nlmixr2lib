Cheng_2017_influenza_pneumococcus_coinfection_qsp <- function() {
  description <- paste(
    "QSP (within-host, mouse). Mathematical within-host coinfection dynamic",
    "model of influenza A virus (IAV) and Streptococcus pneumoniae (SP)",
    "(Cheng 2017), adopting the Smith et al coinfection kinetics. Five",
    "mechanistic states on a day time scale: uninfected respiratory",
    "epithelial target cells (target), unproductive eclipse-phase infected",
    "cells (eclipse), virus-producing infected cells (infected), free",
    "influenza virus titer (virus, TCID50/mL) and S. pneumoniae bacterial",
    "load (bacteria, CFU/mL). Influenza follows a target-cell-limited model",
    "(beta_inf infectivity, ktr_eclipse eclipse transition, delta_inf",
    "infected-cell death, p_virus production, c_virus clearance). Four",
    "coinfection couplings link the two pathogens: bacteria raise the",
    "epithelial carrying capacity (psi_cap), suppress macrophage",
    "phagocytosis as virus rises (phi_phago, half-saturation kbv),",
    "synergistically promote virion release (a_release, nonlinearity",
    "z_release), and raise infected-cell death (mu_death). Phagocytic",
    "clearance saturates per macrophage (gamma_ma, steady-state macrophages",
    "ma_ss, maximum bacteria per macrophage n_phago). Influenza is seeded as",
    "an initial virus titer (v0) at day 0; pneumococcus is introduced as a",
    "dose into the bacteria compartment at the chosen coinfection day. All",
    "parameters are fixed physiological / kinetic constants from Smith et al",
    "(Table 2); the model is deterministic with no IIV or residual error.",
    "The downstream human-equivalent-dose extrapolation, dose-response",
    "linear fits and Bayesian exceedance-risk layer of the paper are a",
    "non-ODE statistical post-processing step and are not encoded here (see",
    "the validation article).",
    sep = " "
  )
  reference <- paste(
    "Cheng YH, You SH, Lin YJ, Chen SC, Chen WY, Chou WC, Hsieh NH, Liao CM",
    "(2017). Mathematical modeling of postcoinfection with influenza A virus",
    "and Streptococcus pneumoniae, with implications for pneumonia and",
    "COPD-risk assessment.",
    "Int J Chron Obstruct Pulmon Dis 12:1973-1988. doi:10.2147/COPD.S138295.",
    "PMID: 28740377. PMCID: PMC5505164.",
    "Governing equations in Table 1; parameter values in Table 2",
    "(values derived from Smith et al, Ref 15).",
    sep = " "
  )
  vignette <- "Cheng_2017_influenza_pneumococcus_coinfection_qsp"

  paper_specific_compartments <- c(
    "target",
    "eclipse",
    "infected",
    "virus",
    "bacteria"
  )

  paper_specific_parameters <- c(
    "p_virus",
    "c_virus",
    "r_bact",
    "macrophage_steady_state",
    "n_phago",
    "a_release",
    "z_release"
  )

  dosing <- c("bacteria")

  units <- list(
    time = "day",
    dosing = "CFU/mL (S. pneumoniae inoculum dosed into the bacteria compartment)",
    concentration = "TCID50/mL (influenza virus titer; bacterial load is CFU/mL)"
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected respiratory epithelial target cells (T)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "unproductive eclipse-phase IAV-infected epithelial cells (I)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "virus-producing IAV-infected epithelial cells (J)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free influenza A virus titer (V)",
      units = "TCID50/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bacteria = list(
      analyte = "Streptococcus pneumoniae bacterial load (B)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Within-host coinfection with influenza A virus followed by secondary",
      "Streptococcus pneumoniae in mice (C57BL/6 and BALB/c), with",
      "implications extrapolated to human influenza-associated pneumonia and",
      "COPD exacerbation risk. No subject-level data were fitted directly:",
      "parameters are physiological / kinetic constants adopted from Smith et",
      "al (Table 2).",
      sep = " "
    ),
    dose_range = paste(
      "Influenza inoculated at day 0 (initial titer 0.35-2.96 TCID50/mL,",
      "central 1, Figure 2 used 2). S. pneumoniae introduced at 1-14 days",
      "post-IAV infection (scenarios at days 1, 7 and 9) at 10^2 to 10^5",
      "CFU/mL (Figure 2 used 10^2).",
      sep = " "
    ),
    notes = paste(
      "Mouse coinfection kinetic parameters adopted from Smith et al (Ref 15);",
      "initial virus titer range from Chen et al (Ref 41); phagocytosis and",
      "release parameters with 95% CIs estimated from Smith et al and Shrestha",
      "et al (Ref 17). Simulated dynamics reproduce Figure 2: first viral peak",
      "near day 3 (~6.7 log TCID50/mL), second viral peak near day 8",
      "(~6.2 log) and bacterial load reaching ~8.4 log CFU/mL after day 7",
      "coinfection, with reported MAPE 31.64% (virus) and 14.19% (bacteria).",
      sep = " "
    )
  )

  ini({
    # All values are fixed physiological / kinetic constants from Cheng 2017
    # Table 2 (derived from Smith et al, Ref 15, unless otherwise noted); the
    # model is deterministic with no IIV or residual error.

    # --- Influenza A virus (target-cell-limited core) ----------------------
    kinfect <- fixed(2.8e-6)
    label("Virus infectivity (1/((TCID50/mL)*day))") # Table 2: beta = 2.8e-6
    ktr_eclipse <- fixed(4)
    label("Transition rate of eclipse-phase infected cells (1/day)") # Table 2: k = 4
    kdeath_infected <- fixed(0.89)
    label("Infected cell-death rate (1/day)") # Table 2: delta = 0.89
    p_virus <- fixed(25.1)
    label("Virus-production rate (1/((TCID50/mL)*day))") # Table 2: p = 25.1
    c_virus <- fixed(28.4)
    label("Virus-clearance rate (1/day)") # Table 2: c = 28.4

    # --- Streptococcus pneumoniae ------------------------------------------
    r_bact <- fixed(27)
    label("Bacteria-growth rate (1/day)") # Table 2: r = 27
    popmax_bacteria <- fixed(2.3e8)
    label("Bacterial carrying capacity (CFU/mL)") # Table 2: K_B = 2.3e8
    macrophage_steady_state <- fixed(1e6)
    label("Steady-state alveolar macrophages (cells)") # Table 2: M_A* = 1e6
    kkill_macrophage <- fixed(1.35e-4)
    label("Phagocytosis rate (1/(cell*day))") # Table 2: gamma_MA = 1.35e-4
    n_phago <- fixed(5)
    label("Maximum bacteria phagocytosed per macrophage (CFU/mL/cell)") # Table 2: n = 5

    # --- Coinfection couplings ---------------------------------------------
    slope_popmax_virus <- fixed(1.2e-8)
    label("Bacteria-driven increase in carrying capacity (1/(TCID50/mL))") # Table 2: psi = 1.2e-8
    imax_phagocytosis_virus <- fixed(0.87)
    label("Virus-driven decrease in phagocytosis rate (fraction)") # Table 2: phi = 0.87 (95% CI 0.86-0.91)
    ic50_phagocytosis_virus <- fixed(1.8e3)
    label("Half-saturation constant for phagocytosis suppression (TCID50/mL)") # Table 2: K_BV = 1.8e3 (95% CI 5.7e2-9.4e3)
    kkill_infected_by_bacteria <- fixed(5.2e-10)
    label("Bacteria-driven toxic death of infected cells (1/(CFU/mL))") # Table 2: mu = 5.2e-10 (95% CI 0-0.43)
    a_release <- fixed(1.2e-3)
    label("Bacteria-driven increase in virion production/release ((CFU/mL)^-0.5)") # Table 2: a = 1.2e-3 (CFU/mL)^-z with z = 0.5 (95% CI 1.4e-4-4.3e-1)
    z_release <- fixed(0.5)
    label("Nonlinearity of virion production/release (unitless)") # Table 2: z = 0.5 (95% CI 0.14-0.61)

    # --- Initial conditions seeded as parameters ---------------------------
    virus0 <- fixed(1)
    label("Initial influenza virus titer (TCID50/mL)") # Table 2: V(0) = 1 (range 0.35-2.96; Figure 2 used 2)
    target0 <- fixed(1e7)
    label("Initial uninfected epithelial target cells (cells)") # Table 2: T(0) = 1e7
  })

  model({
    # Guard the fractional power against transient negative overshoot of the
    # bacterial state (0^z = 0 before coinfection; the release factor is 1 then).
    bac_pos <- ifelse(bacteria > 0, bacteria, 0)

    # Saturating phagocytosis-decreasing function (Table 1, Eq. T9):
    # F = n^2 * M_A / (B^2 + n^2 * M_A), with M_A = M_A* (ma_ss).
    phago_fn <- n_phago^2 * macrophage_steady_state / (bacteria^2 + n_phago^2 * macrophage_steady_state)

    # Influenza A virus postcoinfection dynamics (Table 1, Eqs. T1, T5-T7).
    # Standalone "1" terms in the printed equations reduce the couplings to
    # the precoinfection model (Eqs. T1-T4) when bacteria = 0.
    d/dt(target) <- -kinfect * target * virus
    d/dt(eclipse) <- kinfect * target * virus - ktr_eclipse * eclipse - kkill_infected_by_bacteria * eclipse * bacteria
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected - kkill_infected_by_bacteria * infected * bacteria
    d/dt(virus) <- p_virus * infected * (1 + a_release * bac_pos^z_release) - c_virus * virus

    # S. pneumoniae postcoinfection dynamics (Table 1, Eq. T8): logistic
    # growth with a virus-raised carrying capacity, minus saturating
    # macrophage phagocytosis that virus suppresses.
    d/dt(bacteria) <-
      r_bact * bacteria * (1 - bacteria / (popmax_bacteria * (1 + slope_popmax_virus * virus))) -
      kkill_macrophage * phago_fn * macrophage_steady_state * bacteria * (1 - imax_phagocytosis_virus * virus / (ic50_phagocytosis_virus + virus))

    # Initial conditions (Table 2). Pneumococcus (bacteria) is introduced as a
    # dose into the bacteria compartment at the chosen coinfection day.
    target(0) <- target0
    eclipse(0) <- 0
    infected(0) <- 0
    virus(0) <- virus0
    bacteria(0) <- 0

    # Observables
    viral_titer <- virus
    bacterial_load <- bacteria
  })
}
