CarrilloBustamante_2017_ribavirin_qsp <- function() {
  description <- paste(
    "QSP (mouse). Within-host viral-dynamics model of Lassa virus (LASV)",
    "infection in Ifnar-/- mice coupled to an aspartate-aminotransferase",
    "(AST) cell-damage biomarker, used by Carrillo-Bustamante et al. (2017)",
    "to discriminate ribavirin's mode of action against LASV. This file",
    "encodes the BIC-selected best model (Model C: ribavirin protects",
    "infected cells from dying). Four ODE states follow the standard",
    "target-cell-limited formulation extended with AST: uninfected target",
    "cells 'target' (T, cells/mL), productively infected cells 'infected'",
    "(I, cells/mL), free infectious virions 'virus' (V, FFU/mL) and the",
    "serum AST activity 'ast' (A, U/L). Free virions infect target cells",
    "at rate beta, infected cells die at rate delta and produce virions at",
    "rate p, virions are cleared at rate c; AST has a constant source sx,",
    "is released from dying infected cells with factor alpha and is cleared",
    "at rate cA. The infection rate is reparameterised through the basic",
    "reproductive number as beta = R0 * c * delta / (p * T0). Favipiravir",
    "reduces viral production p by a factor (1 - eps) and ribavirin (Model C)",
    "reduces the infected-cell death rate delta by a factor (1 - gamma),",
    "both dose-dependent Emax (Hill = 1) functions of the per-group mg/kg",
    "dose covariates DOSE_FAVIPIRAVIR_MGKG and DOSE_RIBAVIRIN_MGKG, active",
    "only during the treatment window [t_treat_start, t_treat_end]. c, cA,",
    "T0 and V0 are fixed; R0, delta, p, alpha, sx and the two ED50 values",
    "are estimated. The authors fitted log-normal between-subject",
    "variability with MONOLIX but report only population means; the omega",
    "values are not tabulated, so this is encoded as the typical-value form",
    "with the reported additive (log10 viral load) and proportional (AST)",
    "residual error. The AST state is declared via paper_specific_compartments.",
    sep = " "
  )

  reference <- paste(
    "Carrillo-Bustamante P, Nguyen THT, Oestereich L, Gunther S, Guedj J,",
    "Graw F. (2017). Determining Ribavirin's mechanism of action against",
    "Lassa virus infection. Sci Rep 7(1):11693.",
    "doi:10.1038/s41598-017-10198-0.",
    "Structural equations are Eqs (1)-(4) and the Model C treatment-effect",
    "forms in Materials and Methods; parameter values are the Model C column",
    "of Table 1. The underlying mouse-infection data are from Oestereich",
    "et al. (2016) PLoS Negl Trop Dis 10(5):e0004715.",
    sep = " "
  )

  vignette <- "CarrilloBustamante_2017_ribavirin_qsp"

  paper_specific_compartments <- c("ast")

  paper_specific_parameters <- c("lED50F", "lED50R", "t_treat_end", "t_treat_start", "lyield_ast_infected")
  units <- list(
    time = "day",
    dosing = paste(
      "no dosing (no PK compartment; drug effect enters as an Emax function",
      "of the per-group mg/kg dose covariates DOSE_FAVIPIRAVIR_MGKG and",
      "DOSE_RIBAVIRIN_MGKG, gated to the treatment window)"
    ),
    concentration = "virus FFU/mL; target/infected cells cells/mL; AST U/L"
  )

  covariateData <- list(
    DOSE_FAVIPIRAVIR_MGKG = list(
      description = paste(
        "Favipiravir dose administered to the group, in mg/kg. Drives the",
        "favipiravir Emax effectiveness eps = DF / (DF + ED50F) on the viral",
        "production rate p. 0 = no favipiravir (placebo and ribavirin-only",
        "groups)."
      ),
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-group constant, not a time-course. Doses used: 75, 150 or",
        "300 mg/kg twice daily per os (Methods, LASV infection data).",
        "Enters the model only during [t_treat_start, t_treat_end]."
      ),
      source_name = "DF"
    ),
    DOSE_RIBAVIRIN_MGKG = list(
      description = paste(
        "Ribavirin dose administered to the group, in mg/kg. Drives the",
        "ribavirin Emax effectiveness gamma = DR / (DR + ED50R) on the",
        "infected-cell death rate delta (Model C). 0 = no ribavirin (placebo",
        "and favipiravir-only groups)."
      ),
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-group constant, not a time-course. Doses used: 80 or 160 mg/kg",
        "daily by the i.p. route (Methods, LASV infection data). Enters the",
        "model only during [t_treat_start, t_treat_end]."
      ),
      source_name = "DR"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected LASV target cells (liver-resident Kupffer cells / macrophages)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively LASV-infected cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free infectious LASV virions (immunofocus titre)",
      units = "FFU/mL",
      specimen = "whole blood",
      verified = TRUE
    ),
    ast = list(
      analyte = "aspartate aminotransferase (AST) activity (cell-damage marker)",
      units = "U/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (chimeric Ifnar-/- B6 C57BL/6)",
    n_subjects = 37L,
    n_studies = 1L,
    age_range = "Not reported.",
    weight_range = "Approximately 20 g body weight (Methods, parameter estimation).",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not applicable (mouse).",
    disease_state = paste(
      "Mice infected intraperitoneally with 1000 FFU of Lassa virus Ba366,",
      "treated from day 4 post infection with ribavirin and/or favipiravir",
      "mono-therapy or left untreated (placebo)."
    ),
    dose_range = paste(
      "Ribavirin 80 (n=5) or 160 (n=5) mg/kg daily i.p.; favipiravir 75",
      "(n=5), 150 (n=5) or 300 (n=5) mg/kg twice daily per os; placebo PBS",
      "(n=12). Combination therapies tested for prediction (Fig. 5)."
    ),
    regions = "Germany (Bernhard Nocht Institute).",
    notes = paste(
      "The mono-therapy cohort used for parameter estimation comprises the",
      "placebo (n=12), ribavirin (n=10) and favipiravir (n=15) groups",
      "(37 mice). Viral load was quantified by immunofocus assay (FFU) with",
      "a 2 log10 FFU/mL limit of detection; AST was measured in blood.",
      "Parameters estimated in MONOLIX 4.2.6 (SAEM) accounting for data",
      "below the limit of detection. Experimental data described in",
      "Oestereich et al. (2016) PLoS Negl Trop Dis 10(5):e0004715."
    )
  )

  ini({
    # =========================================================================
    # Estimated structural / infection parameters (Table 1, Model C column).
    # r.s.e. (%) from the same column is noted for reference; it is the
    # uncertainty of the population estimate, not between-subject variability.
    # =========================================================================
    lreproduction_basic <- log(4.96)
    label("Basic reproductive number R0 (unitless)") # Table 1 Model C: R0 = 4.96 (r.s.e 13%)
    lkdeath_infected <- log(0.60)
    label("Infected-cell death rate delta (1/day)") # Table 1 Model C: delta_I = 0.60 /day (16%)
    lprod_virus <- log(1.82)
    label("Viral production rate p (FFU/day)") # Table 1 Model C: p = 1.82 FFU/day (22%)
    lyield_ast_infected <- log(18.0e-4)
    label("AST released per dying infected cell alpha (U*mL/L/cells)") # Table 1 Model C: alpha = 18.0 x10^-4 (15%)
    lksyn_ast <- log(66.80)
    label("Constant AST source rate sx (U/L/day)") # Table 1 Model C: s_x = 66.80 U/l (6%)
    lED50F <- log(3.9)
    label("Favipiravir dose for 50% production inhibition ED50F (mg/kg)") # Table 1 Model C: ED50F = 3.9 mg/kg (49%)
    lED50R <- log(6.71)
    label("Ribavirin dose for 50% cell protection ED50R (mg/kg)") # Table 1 Model C: ED50R = 6.71 mg/kg (37%)

    # =========================================================================
    # Fixed structural constants (Methods, Parameter estimation; Table 1).
    # c and cA are unidentifiable and fixed; T0 and V0 are fixed design
    # choices (sensitivity analysed in Tables 2-3 but not re-estimated).
    # =========================================================================
    lkel_virus <- fixed(log(20))
    label("Free-virion clearance rate c (1/day)") # Methods: c fixed to 20 /day
    lkel_ast <- fixed(log(1))
    label("AST clearance rate cA (1/day)") # Methods: cA fixed to 1 /day
    ltarget0 <- fixed(log(1e6))
    label("Initial target-cell density T0 (cells/mL)") # Methods/Table 1: T0 = 1e6 cells/ml
    lvirus0 <- fixed(log(10))
    label("Initial virion concentration V0 (FFU/mL)") # Methods/Table 1: V0 = 10 FFU/ml

    # =========================================================================
    # Treatment-window bounds (Methods, LASV infection data / Parameter
    # estimation). Treatment started day 4 p.i.; mono-therapy fits were
    # carried out until the last day of treatment, day 11. Fixed, but exposed
    # so a user can reproduce the longer combi window (day 4-15, Fig. 5c).
    # =========================================================================
    t_treat_start <- fixed(4)
    label("Treatment start time post infection (day)") # Methods: treatment started day 4 p.i.
    t_treat_end <- fixed(11)
    label("Treatment end time post infection (day)") # Methods: fits performed until day 11

    # =========================================================================
    # Residual error (Table 1, Model C column). sigma_a is additive on the
    # log10 viral load; sigma_b is proportional on AST (table footnote).
    # =========================================================================
    addSd_log10vl <- 0.71
    label("Additive residual SD on log10 viral load, log10 scale (unitless)") # Table 1 Model C: sigma_a = 0.71
    propSd_ast <- 0.22
    label("Proportional residual SD on AST (fraction)") # Table 1 Model C: sigma_b = 0.22
  })

  model({
    # =========================================================================
    # 1. Back-transform typical values. No between-subject etas: the paper
    # fitted log-normal IIV in MONOLIX but does not tabulate the omega
    # values, so the typical-value form is encoded (see vignette Errata).
    # =========================================================================
    reproduction_basic <- exp(lreproduction_basic)
    kdeath_infected <- exp(lkdeath_infected)
    prod_virus <- exp(lprod_virus)
    yield_ast_infected <- exp(lyield_ast_infected)
    ksyn_ast <- exp(lksyn_ast)
    ED50F <- exp(lED50F)
    ED50R <- exp(lED50R)
    kel_virus <- exp(lkel_virus)
    kel_ast <- exp(lkel_ast)
    target0 <- exp(ltarget0)
    virus0 <- exp(lvirus0)

    # =========================================================================
    # 2. Infection-rate constant beta from R0 (Methods: beta = R0 * c * delta
    # / (p * T0)). Only the product p * T0 is identifiable, so beta uses the
    # baseline (untreated) p and delta.
    # =========================================================================
    beta <- reproduction_basic * kel_virus * kdeath_infected / (prod_virus * target0)

    # =========================================================================
    # 3. Dose-dependent Emax (Hill = 1) drug effectiveness, gated to the
    # treatment window (Methods, Including treatment effects). When a dose
    # covariate is 0 the corresponding effectiveness is 0, so placebo and
    # the single-drug groups fall out naturally.
    #   eps   = DF / (DF + ED50F)   favipiravir, reduces production p
    #   gamma = DR / (DR + ED50R)   ribavirin, reduces death rate delta (Model C)
    # =========================================================================
    on_treat <- (t >= t_treat_start) * (t <= t_treat_end)
    eps <- on_treat * DOSE_FAVIPIRAVIR_MGKG / (DOSE_FAVIPIRAVIR_MGKG + ED50F)
    gamma <- on_treat * DOSE_RIBAVIRIN_MGKG / (DOSE_RIBAVIRIN_MGKG + ED50R)

    p_eff <- prod_virus * (1 - eps) # favipiravir reduces viral production
    delta_eff <- kdeath_infected * (1 - gamma) # Model C: ribavirin protects infected cells

    # =========================================================================
    # 4. ODE system (Eqs 1-4; Model C uses delta_eff in the I and A equations
    # and p_eff in the V equation).
    #   dT/dt = -beta * V * T
    #   dI/dt =  beta * V * T - delta_eff * I
    #   dV/dt =  p_eff * I - c * V
    #   dA/dt =  sx + alpha * delta_eff * I - cA * A
    # =========================================================================
    d/dt(target) <- -beta * virus * target
    d/dt(infected) <- beta * virus * target - delta_eff * infected
    d/dt(virus) <- p_eff * infected - kel_virus * virus
    d/dt(ast) <- ksyn_ast + yield_ast_infected * delta_eff * infected - kel_ast * ast

    # =========================================================================
    # 5. Initial conditions (Methods). All target cells uninfected; no
    # infected cells; V0 inoculum seeds the infection; AST at its infection-
    # free steady state sx / cA.
    # =========================================================================
    target(0) <- target0
    infected(0) <- 0
    virus(0) <- virus0
    ast(0) <- ksyn_ast / kel_ast

    # =========================================================================
    # 6. Observations (Methods, Parameter estimation): additive error on the
    # log10 viral load, proportional error on AST. The 1e-8 floor keeps
    # log10() finite if the solver undershoots to <= 0 (well below the
    # 2 log10 FFU/mL limit of detection).
    # =========================================================================
    log10vl <- log10(virus + 1e-8)
    log10vl ~ add(addSd_log10vl)
    ast ~ prop(propSd_ast)
  })
}
