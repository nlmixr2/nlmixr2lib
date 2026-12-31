Chhetri_2022_covid19_qsp <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Three-state deterministic SARS-CoV-2",
    "within-host ODE model from the Comparative Effectiveness Study of",
    "Chhetri et al. (2022) (Equations 7.1-7.5, Tables 1, 3, 8, and 9).",
    "States track susceptible type II pneumocytes 'target' (S, cells/mL),",
    "infected type II pneumocytes 'infected' (I, cells/mL), and free viral",
    "load 'virus' (V, RNA copies/mL). Susceptible cells are produced at rate",
    "omega (kin_target), die naturally at rate mu (kdeath_target), and become",
    "infected at rate beta_eff * S * V; infected cells are cleared by six",
    "cytokine/chemokine pathways (d1-d6: d_infected1-d_infected6) plus natural",
    "death mu; free virus is produced by infected cells at burst rate",
    "alpha_eff and cleared by six cytokine/chemokine pathways (b1-b6:",
    "b_virus1-b_virus6) plus natural decay mu1 (kdeath_virus). Four antiviral",
    "interventions are toggled via binary covariates across all 16",
    "combinations of Table 9: umifenovir/Arbidol (TRT_UMIFENOVIR: eps1 = 0.7",
    "on alpha and gamma = 0.1 on beta; note prose above Table 8 prints 0.3",
    "for gamma whereas all 8 Arbidol rows of Table 9 correspond to 0.1),",
    "remdesivir (TRT_REMDESIVIR: eps2 = 0.38 on alpha), interferon beta-1a",
    "(TRT_IFNB1A: eps3 = 0.334 on alpha), and lopinavir/ritonavir",
    "(TRT_LOPINAVIR_RITONAVIR: eps4 = 0.313 on alpha). All 22 parameters are",
    "fixed literature/assumed constants with no PK, no IIV, and no residual",
    "error. Default initial conditions sit at the disease-free equilibrium",
    "E0 = (omega/mu, 0, 0) = (1000, 0, 0); supply a non-zero initial viral",
    "load via inits or a bolus into 'virus' to simulate infection dynamics.",
    "The paper's Pontryagin optimal-control problem (Equations 3.1-3.7) is",
    "not encoded because it is a two-point boundary-value problem with",
    "unreported control bounds and an omitted simulation parameter set."
  )
  reference <- paste(
    "Chhetri B, Bhagat VM, Vamsi DKK, Ananth VS, Prakash B, Muthusamy S,",
    "Deshmukh P, Sanjeevi CB. Optimal Drug Regimen and Combined Drug Therapy",
    "and Its Efficacy in the Treatment of COVID-19: A Within-Host Modeling",
    "Study. Acta Biotheor. 2022;70(2):16. doi:10.1007/s10441-022-09440-8"
  )
  vignette <- "Chhetri_2022_covid19_qsp"

  paper_specific_parameters <- c(
    "k_burst",
    "d_infected1",
    "d_infected2",
    "d_infected3",
    "d_infected4",
    "d_infected5",
    "d_infected6",
    "b_virus1",
    "b_virus2",
    "b_virus3",
    "b_virus4",
    "b_virus5",
    "b_virus6"
  )

  dosing <- "virus"
  units <- list(
    time = "day",
    dosing = "no dosing (antiviral interventions enter via binary TRT_* covariates; viral challenge can be supplied via inits or a bolus into virus)",
    concentration = "target and infected: cells/mL; virus: RNA copies/mL"
  )

  covariateData <- list(
    TRT_UMIFENOVIR = list(
      description = "Umifenovir (Arbidol) treatment indicator (1 = on umifenovir, 0 = off)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no umifenovir / Arbidol)",
      notes = paste(
        "Toggles both umifenovir antiviral mechanisms in the Comparative",
        "Effectiveness Study (Section 7, Table 9): multiplies viral burst rate",
        "alpha by (1 - eps_umifenovir) and infection rate beta by",
        "(1 - gamma_umifenovir)."
      ),
      source_name = "Arbidol (eps1, gamma)"
    ),
    TRT_REMDESIVIR = list(
      description = "Remdesivir treatment indicator (1 = on remdesivir, 0 = off)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no remdesivir)",
      notes = paste(
        "Multiplies viral burst rate alpha by (1 - eps_remdesivir) when 1",
        "(Section 'Comparative Effectiveness Study', Table 9)."
      ),
      source_name = "Remdesivir (eps2)"
    ),
    TRT_IFNB1A = list(
      description = "Interferon beta-1a treatment indicator (1 = on interferon beta-1a, 0 = off)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no interferon beta-1a)",
      notes = paste(
        "Multiplies viral burst rate alpha by (1 - eps_ifnb1a) when 1",
        "(Section 'Comparative Effectiveness Study', Table 9). Table 3 cites",
        "Davoudi-Monfared et al. (2020), establishing the agent as interferon",
        "beta-1a."
      ),
      source_name = "Interferon / INF (eps3)"
    ),
    TRT_LOPINAVIR_RITONAVIR = list(
      description = "Lopinavir/ritonavir treatment indicator (1 = on lopinavir/ritonavir, 0 = off)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no lopinavir/ritonavir)",
      notes = paste(
        "Multiplies viral burst rate alpha by (1 - eps_lopinavir_ritonavir)",
        "when 1 (Section 'Comparative Effectiveness Study', Table 9)."
      ),
      source_name = "Lopinavir/Ritonavir (eps4)"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "susceptible type II pneumocytes",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "infected type II pneumocytes",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "SARS-CoV-2 viral RNA",
      units = "RNA copies/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "COVID-19 (within-host SARS-CoV-2 infection of alveolar type II pneumocytes)",
    dose_range = paste(
      "No PK dosing; constant fractional drug efficacies for umifenovir",
      "(Arbidol), remdesivir, interferon beta-1a, and lopinavir/ritonavir."
    ),
    notes = paste(
      "Theoretical deterministic within-host QSP model; not fitted to",
      "individual patient data in this paper. Host and viral parameters are",
      "tabulated in Table 8 (biological definitions and units in Table 1).",
      "Relative drug efficacies were scaled from published clinical hazard",
      "ratios in Table 3: Arbidol HR = 0.183 (Liu et al. 2020), remdesivir",
      "HR = 0.33 (Grein et al. 2020), interferon beta-1a HR = 0.375",
      "(Davoudi-Monfared et al. 2020), and lopinavir/ritonavir HR = 0.4",
      "(Li et al. 2020)."
    )
  )

  ini({
    # Host cell and viral kinetic parameters (Table 1 and Table 8)
    kin_target <- fixed(10); label("Natural birth rate of susceptible type II pneumocytes omega (cells/mL/day)") # Table 1 & Table 8: omega = 10 cells mL^-1 day^-1
    kinfect <- fixed(0.05); label("Infection rate constant of healthy type II pneumocytes beta (mL/(copies*day))") # Table 1 & Table 8: beta = 0.05 (RNA copies/mL)^-1 day^-1
    kdeath_target <- fixed(0.01); label("Natural death rate constant of type II pneumocytes mu (1/day)") # Table 1, Table 8, and Section 'Comparative Effectiveness Study': mu = 0.01 day^-1
    kdeath_virus <- fixed(1.1); label("Natural death rate constant of free virus mu1 (1/day)") # Table 1 & Table 8: mu1 = 1.1 day^-1
    k_burst <- fixed(0.5); label("Viral burst rate constant per infected cell alpha; Table 1 prints 1/day (copies/cell/day)") # Table 1 & Table 8: alpha = 0.5 (Table 1 prints day^-1; dimensionally RNA copies/cell/day)

    # Infected type II pneumocyte removal rate constants due to cytokines/chemokines (Table 1 & Table 8: d1-d6)
    d_infected1 <- fixed(0.027); label("Infected pneumocyte removal rate constant d1 (1/day)") # Table 1 & Table 8: d1 = 0.027 day^-1
    d_infected2 <- fixed(0.22); label("Infected pneumocyte removal rate constant d2 (1/day)") # Table 1 & Table 8: d2 = 0.22 day^-1
    d_infected3 <- fixed(0.1); label("Infected pneumocyte removal rate constant d3 (1/day)") # Table 1 & Table 8: d3 = 0.1 day^-1
    d_infected4 <- fixed(0.428); label("Infected pneumocyte removal rate constant d4 (1/day)") # Table 1 & Table 8: d4 = 0.428 day^-1
    d_infected5 <- fixed(0.01); label("Infected pneumocyte removal rate constant d5 (1/day)") # Table 1 & Table 8: d5 = 0.01 day^-1
    d_infected6 <- fixed(0.01); label("Infected pneumocyte removal rate constant d6 (1/day)") # Table 1 & Table 8: d6 = 0.01 day^-1

    # Viral load removal rate constants due to cytokines/chemokines (Table 1 & Table 8: b1-b6)
    b_virus1 <- fixed(0.1); label("Viral load removal rate constant b1 (1/day)") # Table 1 & Table 8: b1 = 0.1 day^-1
    b_virus2 <- fixed(0.1); label("Viral load removal rate constant b2 (1/day)") # Table 1 & Table 8: b2 = 0.1 day^-1
    b_virus3 <- fixed(0.08); label("Viral load removal rate constant b3 (1/day)") # Table 1 & Table 8: b3 = 0.08 day^-1
    b_virus4 <- fixed(0.11); label("Viral load removal rate constant b4 (1/day)") # Table 1 & Table 8: b4 = 0.11 day^-1
    b_virus5 <- fixed(0.1); label("Viral load removal rate constant b5 (1/day)") # Table 1 & Table 8: b5 = 0.1 day^-1
    b_virus6 <- fixed(0.07); label("Viral load removal rate constant b6 (1/day)") # Table 1 & Table 8: b6 = 0.07 day^-1

    # Constant fractional antiviral efficacies (Section 'Comparative Effectiveness Study' & Table 9)
    efficacy_umifenovir <- fixed(0.7); label("Fractional inhibition of viral replication by umifenovir/Arbidol (fraction)") # Section 'Comparative Effectiveness Study': eps1 = 0.7
    efficacy_remdesivir <- fixed(0.38); label("Fractional inhibition of viral replication by remdesivir (fraction)") # Section 'Comparative Effectiveness Study': eps2 = 0.38 (44.5% below eps1)
    efficacy_ifnb1a <- fixed(0.334); label("Fractional inhibition of viral replication by interferon beta-1a (fraction)") # Section 'Comparative Effectiveness Study': eps3 = 0.334 (12% below eps2)
    efficacy_lopinavir_ritonavir <- fixed(0.313); label("Fractional inhibition of viral replication by lopinavir/ritonavir (fraction)") # Section 'Comparative Effectiveness Study': eps4 = 0.313 (6% below eps3)
    efficacy_binding_umifenovir <- fixed(0.1); label("Fractional blockade of viral binding by umifenovir/Arbidol (fraction)") # Table 9 (all 8 Arbidol rows match gamma = 0.1 to 0.00% on R0 reduction; prose above Table 8 prints 0.3 as an apparent misprint)
  })

  model({
    # Effective viral replication burst rate and infection rate under active
    # drug interventions (Section 'Comparative Effectiveness Study', Table 9).
    alpha_eff <- k_burst *
      (1 - efficacy_umifenovir * TRT_UMIFENOVIR) *
      (1 - efficacy_remdesivir * TRT_REMDESIVIR) *
      (1 - efficacy_ifnb1a * TRT_IFNB1A) *
      (1 - efficacy_lopinavir_ritonavir * TRT_LOPINAVIR_RITONAVIR)
    beta_eff <- kinfect * (1 - efficacy_binding_umifenovir * TRT_UMIFENOVIR)

    # Composite clearance rates of infected cells and free virus (Eqs. 7.2-7.3).
    d_total <- d_infected1 + d_infected2 + d_infected3 +
      d_infected4 + d_infected5 + d_infected6 + kdeath_target
    b_total <- b_virus1 + b_virus2 + b_virus3 +
      b_virus4 + b_virus5 + b_virus6 + kdeath_virus

    # Three-state within-host SARS-CoV-2 ODE system (Equations 7.1-7.3 with
    # Comparative Effectiveness drug-efficacy multipliers).
    d/dt(target) <- kin_target - beta_eff * target * virus - kdeath_target * target
    d/dt(infected) <- beta_eff * target * virus - d_total * infected
    d/dt(virus) <- alpha_eff * infected - b_total * virus

    # Disease-free equilibrium E0 = (omega/mu, 0, 0) (Equation 7.5).
    target(0) <- kin_target / kdeath_target
    infected(0) <- 0
    virus(0) <- 0

    # Analytical modified basic reproduction number R_E and endemic viral load
    # Vbar_E for the active intervention combination (Section 7 equations).
    R_eff <- alpha_eff * beta_eff * kin_target / (kdeath_target * b_total * d_total)
    V_endemic <- alpha_eff * kin_target / (b_total * d_total) - kdeath_target / beta_eff
  })
}
