Kleist_2022_ribavirin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment pharmacokinetic / viral-dynamics",
    "pharmacodynamic (PK/PD) model of ribavirin in Lassa virus-infected mice",
    "reported in Kleist et al. (PAGE 30, 2022, Abstr 10157). Combines the",
    "two-compartment rate-constant ribavirin PK model for wildtype Ent1(+/+)",
    "mice of Endres et al. (2009) (fixed) with the within-host Lassa virus",
    "and aspartate aminotransferase (AST) cell-protection PD model (Model C)",
    "of Carrillo-Bustamante et al. (2017) (see modellib('CarrilloBustamante_2017_ribavirin_qsp')),",
    "converted from days to hours and linked via an Emax cell-protective",
    "effect E = Cc / (Cc + EC50) reducing the infected-cell death rate",
    "deltaI. Four viral/AST ODE states (target, infected, virus, ast) are",
    "coupled to the two PK states (central, peripheral1). Because the",
    "abstract and poster report no absorption parameters, ribavirin dosing is",
    "encoded as central-compartment input (mg); mouse body weight is not",
    "stated (approx. 20 g gives 1.6 mg for an 80 mg/kg dose). Viral-load",
    "parameters remain fixed to literature values while alpha, Sx and EC50",
    "are re-estimated on group data from Oestereich et al. (2016). Neither",
    "inter-individual variability nor residual error is reported; both are",
    "encoded as fixed(0) (see vignette Errata).",
    sep = " "
  )
  reference <- "Kleist CJ, Oestereich L, Gunther S, Wicha SG. A PKPD model of ribavirin in Lassa virus infected mice. PAGE 30 (2022) Abstr 10157 [www.page-meeting.org/?abstract=10157]."
  vignette <- "Kleist_2022_ribavirin_mouse"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL (ribavirin plasma, Cc); log10 FFU/mL (log10_viral_load); U/L (ast)"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "ribavirin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ribavirin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    target = list(
      analyte = "uninfected Lassa virus target cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "Lassa virus-infected cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free infectious Lassa virions (immunofocus titre)",
      units = "FFU/mL",
      specimen = "whole blood",
      verified = TRUE
    ),
    ast = list(
      analyte = "aspartate aminotransferase (AST) activity",
      units = "U/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (Lassa virus-infected mice for PD; wildtype Ent1+/+ mice for PK)",
    n_subjects = 24L,
    n_studies = 2L,
    age_range = "Not reported in abstract or poster.",
    weight_range = "Not reported in abstract or poster (approx. 20 g assumed for mg/kg dose conversion, matching Carrillo-Bustamante 2017).",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not applicable (mouse).",
    disease_state = "Lassa virus-infected mice (experimental PD data of Oestereich et al. 2016); PK parameters fixed to wildtype Ent1(+/+) mice of Endres et al. (2009).",
    dose_range = "Placebo (days 0-7 or day 4 to death); 80 mg/kg/day ribavirin (days 0-7 or day 4 to death); 2 x 80 mg/kg/day ribavirin (days 4-11 post infection).",
    regions = "Germany (University of Hamburg and Bernhard Nocht Institute for Tropical Medicine).",
    notes = paste(
      "Poster Figures 2 and 3 display 24 individual mouse viral-load and AST",
      "profiles across five treatment groups from Oestereich et al. (2016):",
      "Group 1 placebo d0-7 (n=5), Group 2 80 mg/kg/day d0-7 (n=5), Group 3",
      "placebo d4-death (n=3), Group 4 80 mg/kg/day d4-death (n=5), Group 5",
      "2 x 80 mg/kg/day d4-11 (n=6). Ribavirin plasma concentrations were not",
      "measured in the infected mice; PK was fixed to Endres et al. (2009)",
      "Ent1(+/+) mice. The poster also notes an exploratory human simulation",
      "using an unreported PAIRR-study human PK model; only the mouse PKPD",
      "model (Table 1) is packaged here.",
      sep = " "
    )
  )

  paper_specific_parameters <- c("lprod_ast")

  ini({
    # =========================================================================
    # Fixed two-compartment mouse PK parameters (Poster Table 1, marked '*':
    # fixed to literature values for Ent1+/+ mice from Endres et al. 2009).
    # =========================================================================
    lvc <- fixed(log(19.5))
    label("Central volume of distribution V1 (mL)") # Poster Table 1 'V1 [mL]*' = 19.5
    lk12 <- fixed(log(2.34))
    label("Central-to-peripheral transfer rate constant k12 (1/h)") # Poster Table 1 'k12 [h-1]*' = 2.34
    lk21 <- fixed(log(0.72))
    label("Peripheral-to-central transfer rate constant k21 (1/h)") # Poster Table 1 'k21 [h-1]*' = 0.72
    lkel <- fixed(log(0.9))
    label("Central elimination rate constant k10 (1/h)") # Poster Table 1 'k10 [h-1]*' = 0.9

    # =========================================================================
    # Fixed viral-dynamics and AST turnover constants (Poster Table 1, marked
    # '*': fixed to literature values from Carrillo-Bustamante et al. 2017
    # Model C, converted from per-day to per-hour).
    # =========================================================================
    lvirus0 <- fixed(log(10))
    label("Initial viral inoculum VIR0 (FFU/mL)") # Poster Table 1 'initial viral inoculum (VIR0) [FFU/mL]*' = 10
    ltarget0 <- fixed(log(1e6))
    label("Initial available target cells T0 (cells/mL)") # Poster Table 1 'available target cells (T0) [cells/mL]*' = 10^6
    lkel_virus <- fixed(log(0.833))
    label("Clearance rate constant of free virions c (1/h)") # Poster Table 1 'clearance rate free virions (c) [h-1]*' = 0.833
    lkout_ast <- fixed(log(0.0417))
    label("Clearance rate constant of AST cA (1/h)") # Poster Table 1 'clearance rate AST (cA) [h-1]*' = 0.0417
    lreproduction_basic <- fixed(log(4.96))
    label("Basic reproduction number R0 (unitless)") # Poster Table 1 'basic reproduction number (R0)*' = 4.96
    lkdeath_infected <- fixed(log(0.025))
    label("Death rate constant of infected cells deltaI (1/h)") # Poster Table 1 'death rate of infected cells (deltaI) [h-1]*' = 0.025
    lprod_virus <- fixed(log(0.0758))
    label("Production rate of new infectious virions p; poster prints FFU/mL (FFU/cell/h)") # Poster Table 1 'production rate new infectious virions (p) [FFU/mL]*' = 0.0758

    # =========================================================================
    # Estimated PD parameters (Poster Table 1 and Abstract Results).
    # =========================================================================
    lprod_ast <- log(0.00141)
    label("AST release factor from dying infected cells alpha (U*mL/L/cells)") # Poster Table 1 'alpha' = 0.00141 (RSE 16%); Abstract Results 'alpha = 0.00141'
    lrbase_ast <- log(79.8)
    label("Constant AST source / pre-infection baseline AST Sx (U/L)") # Poster Table 1 'Sx' = 79.8 (RSE 9%); Abstract Results 's_x = 79.8 U/L'
    lec50 <- log(40.9)
    label("Ribavirin plasma concentration for half-maximal cell protection EC50 (ng/mL)") # Poster Table 1 'EC50 [ng/mL]' = 40.9 (RSE 61%); Abstract Results '0.0409 ug/mL'

    # =========================================================================
    # Inter-individual variability: not reported in abstract or poster
    # (group-level fits); encoded as fixed(0) rather than placeholder values.
    # =========================================================================
    etalprod_ast ~ fixed(0) # IIV not reported in abstract or poster
    etalrbase_ast ~ fixed(0) # IIV not reported in abstract or poster
    etalec50 ~ fixed(0) # IIV not reported in abstract or poster

    # =========================================================================
    # Residual unexplained variability: not reported in abstract or poster;
    # error structure follows Carrillo-Bustamante 2017 with SDs as fixed(0).
    # =========================================================================
    propSd <- fixed(0)
    label("Proportional residual SD on ribavirin plasma concentration; not reported (fraction)") # Not reported in abstract or poster; no PK observations in infected mice
    addSd_log10_viral_load <- fixed(0)
    label("Additive residual SD on log10 viral load; not reported (log10 FFU/mL)") # Not reported in abstract or poster; additive form per Carrillo-Bustamante 2017
    propSd_ast <- fixed(0)
    label("Proportional residual SD on AST concentration; not reported (fraction)") # Not reported in abstract or poster; proportional form per Carrillo-Bustamante 2017
  })

  model({
    # 1. Fixed PK parameters (Endres 2009 Ent1+/+ mouse, Poster Table 1)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- exp(lkel)

    # 2. Fixed and estimated PD parameters (Poster Table 1)
    virus0 <- exp(lvirus0)
    target0 <- exp(ltarget0)
    kel_virus <- exp(lkel_virus)
    kout_ast <- exp(lkout_ast)
    reproduction_basic <- exp(lreproduction_basic)
    kdeath_infected <- exp(lkdeath_infected)
    prod_virus <- exp(lprod_virus)
    prod_ast <- exp(lprod_ast + etalprod_ast)
    rbase_ast <- exp(lrbase_ast + etalrbase_ast)
    ec50 <- exp(lec50 + etalec50)

    # 3. Derived infection rate beta from basic reproduction number R0
    #    R0 = beta * p * T0 / (c * deltaI)  =>  beta = R0 * c * deltaI / (p * T0)
    beta <- reproduction_basic * kel_virus * kdeath_infected / (prod_virus * target0)

    # 4. Ribavirin plasma concentration (mg / mL * 1e6 = ng/mL) and cell-
    #    protective Emax effect (Poster Figure 1: E = conc / (conc + EC50))
    Cc <- (central / vc) * 1e6
    eff <- Cc / (Cc + ec50)
    delta_eff <- kdeath_infected * (1 - eff)

    # 5. Hourly constant AST source rate. In Carrillo-Bustamante 2017 (time in
    #    days, cA = 1/day), Sx = 66.8 U/L/day was numerically equal to baseline
    #    AST = Sx / cA = 66.8 U/L. Kleist 2022 retains Sx in U/L (79.8 U/L vs.
    #    literature 66.8 U/L) after converting cA to 1/24 = 0.0417 /h; multiplying
    #    by kout_ast restores U/L/h flux units and holds pre-infection AST(0)
    #    at 79.8 U/L (matching Poster Figures 3 mouse and human baselines).
    kin_ast <- kout_ast * rbase_ast

    # 6. ODE system: 2-compartment IV-bolus PK + Model C viral/AST dynamics
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(target) <- -beta * virus * target
    d/dt(infected) <- beta * virus * target - delta_eff * infected
    d/dt(virus) <- prod_virus * infected - kel_virus * virus
    d/dt(ast) <- kin_ast + prod_ast * delta_eff * infected - kout_ast * ast

    # 7. Initial conditions (Poster Table 1; AST at pre-infection steady state)
    target(0) <- target0
    infected(0) <- 0
    virus(0) <- virus0
    ast(0) <- rbase_ast

    # 8. Observations and residual error (all SDs fixed(0); see vignette Errata)
    log10_viral_load <- log10(max(virus, 0) + 1e-8)
    Cc ~ prop(propSd)
    log10_viral_load ~ add(addSd_log10_viral_load)
    ast ~ prop(propSd_ast)
  })
}
