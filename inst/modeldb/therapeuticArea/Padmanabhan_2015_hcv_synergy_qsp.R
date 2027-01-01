Padmanabhan_2015_hcv_synergy_qsp <- function() {
  description <- paste(
    "QSP (in vitro viral kinetics). Padmanabhan 2015 conceptual two-subpopulation",
    "model of hepatitis C virus (HCV) infection of cultured target cells under a",
    "combination of an entry inhibitor (EI) and a drug of another class (a",
    "direct-acting antiviral or host-targeting agent, the 'partner' drug). Target",
    "cells are split into a receptor-low subpopulation (`target_rlo`, the paper's",
    "T1) and a receptor-high subpopulation (`target_rhi`, T2) that differ only in",
    "their entry-receptor expression and hence in EI potency: the EI blocks",
    "infection of the receptor-low cells more effectively (lower IC50). Both",
    "subpopulations become productively infected (`infected_rlo`, `infected_rhi`)",
    "and shed a shared free-virus pool (`virus`). Five ODEs (Eqs 1-3) with system",
    "constants fixed to a published Huh-7.5 / JFH1 fit (Dahari 2007, reproduced in",
    "the Figure 3 legend): logistic target proliferation toward carrying capacity,",
    "second-order infection, enhanced death of infected cells, and first-order",
    "virion production and clearance. The EI and the partner drug act",
    "independently within each cell (combination index set to unity), giving a",
    "closed-form combined efficacy eps = D/(1+D) in each subpopulation because all",
    "Hill coefficients equal 1 (Fig 3); D is the sum of the two drugs'",
    "IC50-normalized concentrations. Drug exposures enter as IC50-normalized",
    "inputs cE and cA; the receptor-high EI potency is scaled by r_ic50 =",
    "IC50_EI_low / IC50_EI_high in (0,1]. Heterogeneity of EI potency across the",
    "two subpopulations (r_ic50 < 1) with a mixed population (0 < frac_hi < 1)",
    "produces population-level synergy even though the drugs act independently in",
    "every cell. Deterministic simulation with no between-cell variability and no",
    "residual error."
  )
  reference <- paste(
    "Padmanabhan P, Dixit NM.",
    "Modeling Suggests a Mechanism of Synergy Between Hepatitis C Virus Entry",
    "Inhibitors and Drugs of Other Classes.",
    "CPT Pharmacometrics Syst Pharmacol. 2015;4(8):445-453.",
    "doi:10.1002/psp4.12005.",
    "Conceptual model equations 1-6; system constants and initial conditions",
    "from the Figure 3 legend (Huh-7.5 / JFH1 fit, Dahari 2007).",
    sep = " "
  )
  vignette <- "Padmanabhan_2015_hcv_synergy"
  units <- list(
    time = "day",
    dosing = "not applicable (infection seeded by an initial free-virus inoculum)",
    concentration = "ffu/mL (viral titer); drug exposures are dimensionless, each normalized to its own IC50"
  )

  # Receptor-expression-stratified target / infected cell subpopulations are
  # mechanistic states of this paper, not canonical compartments; declare them
  # so checkModelConventions() does not flag them. `virus` is canonical.
  paper_specific_compartments <- c(
    "target_rlo",
    "target_rhi",
    "infected_rlo",
    "infected_rhi"
  )

  # QSP system constants and IC50-normalized drug inputs; none is a canonical
  # popPK parameter name.
  paper_specific_parameters <- c(
    "prolif_t",
    "death_inf",
    "p_vir",
    "c_vir",
    "tmax_cell",
    "r_ic50",
    "conc_normalized_entry_inhibitor",
    "conc_normalized_partner"
  )

  compartmentData <- list(
    target_rlo = list(
      analyte = "uninfected target cells with low entry-receptor expression (T1)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    target_rhi = list(
      analyte = "uninfected target cells with high entry-receptor expression (T2)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected_rlo = list(
      analyte = "productively infected cells derived from the receptor-low subpopulation",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected_rhi = list(
      analyte = "productively infected cells derived from the receptor-high subpopulation",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "free HCV virions (shared pool, titer in focus-forming units)",
      units = "ffu/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Huh-7.5 human hepatoma cell line, JFH1 HCVcc)",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "In vitro HCV cell-culture infection; no clinical population. The model is a conceptual demonstration of a synergy mechanism, not a data fit.",
    dose_range = "Drug exposures entered as IC50-normalized concentrations cE (entry inhibitor) and cA (partner drug); the paper sweeps both over several decades. Infection seeded by virus(0) = 1e5 ffu/mL.",
    regions = NA_character_,
    notes = "System constants (prolif_t, mu_t, death_inf, beta_inf, p_vir, c_vir, tmax_cell) are the published Huh-7.5 / JFH1 kinetic values reproduced in the Figure 3 legend (originally Dahari 2007). frac_hi (fraction of receptor-high cells, the paper's phi) and r_ic50 (receptor-low / receptor-high EI IC50 ratio) are the paper's independent variables, swept over [0,1] and (0,1] respectively; their defaults here (frac_hi = 0.5, r_ic50 = 0.1) are representative illustrative values, not a unique fitted estimate. All three Hill coefficients equal 1 (Fig 3), which collapses the Loewe-additivity combined-efficacy equation to the closed form used in model()."
  )

  ini({
    # === System constants (fixed; Fig 3 legend, Huh-7.5 / JFH1 fit, Dahari 2007) ===
    prolif_t <- fixed(0.44)
    label("Target-cell proliferation rate (1/day)") # Fig 3 legend: lambda = 0.44 d-1
    kdeath_target <- fixed(1.7e-4)
    label("Uninfected target-cell death rate (1/day)") # Fig 3 legend: mu = 1.7e-4 d-1
    death_inf <- fixed(1.1e-2)
    label("Infected-cell death rate (1/day)") # Fig 3 legend: delta = 1.1e-2 d-1
    kinfect <- fixed(1.2e-4)
    label("Second-order infection rate constant (mL/virion/day)") # Fig 3 legend: beta = 1.2e-4 mL/(ffu*d)
    p_vir <- fixed(2.78)
    label("Virion production rate per infected cell (virions/mL/day)") # Fig 3 legend: p = 2.78 ffu/(mL*d)
    c_vir <- fixed(23.2)
    label("Virion clearance rate (1/day)") # Fig 3 legend: c = 23.2 d-1
    tmax_cell <- fixed(7e6)
    label("Target-cell carrying capacity (cells/mL)") # Fig 3 legend: Tmax = 7e6 cells/mL

    # === Initial conditions (fixed; Fig 3 legend) ===
    rbase_target <- fixed(1e5)
    label("Initial total target-cell density (cells/mL)") # Fig 3 legend: T(0) = 1e5 cells/mL
    rbase_virus <- fixed(1e5)
    label("Initial free-virus inoculum (virions/mL)") # Fig 3 legend: V(0) = 1e5 ffu/mL

    # === Population-structure inputs (paper's independent variables; see population$notes) ===
    frac_hi <- fixed(0.5)
    label("Fraction of target cells with high receptor expression (unitless)") # Methods 'Framework' (paper's phi); swept over [0,1] in Fig 3f. Representative default
    r_ic50 <- fixed(0.1)
    label("Entry-inhibitor IC50 ratio, receptor-low to receptor-high (unitless)") # Fig 3f sweeps r in (0,1]; r=1 is homogeneous. Representative default

    # === Drug exposures (IC50-normalized; default = no drug) ===
    # All Hill coefficients = 1 (Fig 3), so the single-drug efficacy is the
    # Michaelis form c/(1+c) in IC50-normalized concentration c.
    conc_normalized_entry_inhibitor <- fixed(0)
    label("Entry-inhibitor concentration normalized to its receptor-low IC50 (unitless)") # Fig 3: concentrations normalized by IC50; default no drug
    conc_normalized_partner <- fixed(0)
    label("Partner-drug concentration normalized to its IC50 (unitless)") # Fig 3: concentrations normalized by IC50; default no drug
  })

  model({
    # Combined entry-inhibitor + partner-drug efficacy in each subpopulation.
    # The drugs act independently in every cell (combination index = 1, Eqs
    # 4-6). With all Hill coefficients equal to 1 (Fig 3), the implicit
    # Loewe-additivity equation cE/(IC50_E(1/eps-1)^-1) + cA/(IC50_A(1/eps-1)^-1)
    # = 1 solves in closed form to eps = D/(1+D), where D is the sum of the two
    # drugs' IC50-normalized concentrations. In the receptor-high subpopulation
    # the EI is weaker: its effective normalized concentration is cE*r_ic50
    # (r_ic50 = IC50_EI_low / IC50_EI_high <= 1).
    dLo <- conc_normalized_entry_inhibitor + conc_normalized_partner
    dHi <- conc_normalized_entry_inhibitor * r_ic50 + conc_normalized_partner
    eps_rlo <- dLo / (1 + dLo)
    eps_rhi <- dHi / (1 + dHi)

    # Viral kinetics (Eqs 1-3). Only uninfected target cells count toward the
    # carrying capacity; infected cells do not proliferate (HCV-induced cell
    # cycle arrest).
    tsum <- target_rlo + target_rhi
    d/dt(target_rlo) <- prolif_t * (1 - tsum / tmax_cell) * target_rlo -
      kdeath_target * target_rlo -
      kinfect * (1 - eps_rlo) * target_rlo * virus
    d/dt(target_rhi) <- prolif_t * (1 - tsum / tmax_cell) * target_rhi -
      kdeath_target * target_rhi -
      kinfect * (1 - eps_rhi) * target_rhi * virus
    d/dt(infected_rlo) <- kinfect * (1 - eps_rlo) * target_rlo * virus -
      death_inf * infected_rlo
    d/dt(infected_rhi) <- kinfect * (1 - eps_rhi) * target_rhi * virus -
      death_inf * infected_rhi
    d/dt(virus) <- p_vir * (infected_rlo + infected_rhi) - c_vir * virus

    # Initial conditions (Fig 3 legend): a fraction frac_hi of target cells is
    # receptor-high; infection is seeded by free virions only.
    target_rlo(0) <- (1 - frac_hi) * rbase_target
    target_rhi(0) <- frac_hi * rbase_target
    infected_rlo(0) <- 0
    infected_rhi(0) <- 0
    virus(0) <- rbase_virus

    # Derived outputs
    viral_load <- virus
    log10_viral_load <- log10(virus)
    total_infected <- infected_rlo + infected_rhi
  })
}
