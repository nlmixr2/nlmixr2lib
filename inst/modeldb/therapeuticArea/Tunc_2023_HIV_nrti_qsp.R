Tunc_2023_HIV_nrti_qsp <- function() {
  description <- paste(
    "QSP (within-host HIV-1 viral dynamics with NRTI pharmacokinetics).",
    "Deterministic single-strain form of the Tunc 2023 multi-strain model",
    "(Eq. 5): uninfected and infected CD4+ T cells, uninfected and infected",
    "macrophages and free virions, with homeostatic and virus-driven",
    "(Michaelis-Menten) proliferation of both target-cell types. Six",
    "nucleoside/nucleotide reverse transcriptase inhibitors (lamivudine,",
    "abacavir, zidovudine, stavudine, didanosine, tenofovir disoproxil",
    "fumarate) each have a one-compartment first-order-absorption plasma PK",
    "model (Dixit and Perelson 2004 form) whose concentration inhibits",
    "infection of both cell types through a hyperbolic efficacy with a",
    "strain-specific IC50 (wild-type IC50 times a fold change). Drugs",
    "combine by Bliss independence except zidovudine + stavudine and",
    "didanosine + tenofovir, which combine by Loewe additivity. A mutant",
    "strain is represented by its IC50 fold changes and a fitness cost;",
    "the defaults give the wild-type strain. The source's 131,072-strain",
    "stochastic mutation layer and its neural-network fold-change predictor",
    "are not included. Literature-parameterised simulation model: no IIV,",
    "no residual error."
  )
  reference <- paste(
    "Tunc H, Sari M, Kotil SE. Machine learning aided multiscale modelling",
    "of the HIV-1 infection in the presence of NRTI therapy. PeerJ.",
    "2023;11:e15033. doi:10.7717/peerj.15033. PMCID PMC10069423.",
    "Within-host model Eqs. (1) and (5) and Table 2 (values taken by the",
    "authors from Hernandez-Vargas EA, Middleton RH. Math Biosci.",
    "2013;246(1):143-160, doi:10.1016/j.mbs.2013.08.014, and",
    "Hernandez-Vargas EA, 2019); drug efficacy Eqs. (2)-(4), (7) and (8);",
    "drug-specific PK parameters and IC50 from Table 1 (also Supplemental",
    "Table S2), with the ka / ke derivation in Supplemental Information",
    "'Derivation of drug-specific parameters' (Eqs. S1-S4)."
  )
  vignette <- "Tunc_2023_HIV_nrti_qsp"

  # Doses are mg of the administered drug (Table 1 'D (mg)'; tenofovir is
  # dosed as mg of tenofovir disoproxil fumarate, as in the source). Plasma
  # drug concentrations are mg/L (the source works in mg/mL with volumes in
  # mL; both are converted by a factor of 1000, which leaves Cb / IC50
  # unchanged). Cell and virion states are counts per mL of blood (Table 2).
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  dosing <- c("depot_3tc", "depot_abc", "depot_zdv", "depot_d4t", "depot_ddi", "depot_tfv")

  paper_specific_compartments <- c(
    "tcell_uninfected",
    "tcell_infected",
    "macro_uninfected",
    "macro_infected"
  )
  paper_specific_parameters <- c(
    "fc_3tc",
    "fc_abc",
    "fc_d4t",
    "fc_ddi",
    "fc_tfv",
    "fc_zdv",
    "fitcost",
    "init_macro",
    "init_tcell",
    "init_virus",
    "kprol_macrophage",
    "kprol_t_cell",
    "k_infection_tcell",
    "k_infection_macrophage",
    "prod_virus_tcell",
    "prod_virus_macrophage"
  )

  covariateData <- list()

  compartmentData <- list(
    depot_3tc = list(analyte = "lamivudine", units = "mg", specimen = "administration site", verified = TRUE),
    central_3tc = list(analyte = "lamivudine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_abc = list(analyte = "abacavir", units = "mg", specimen = "administration site", verified = TRUE),
    central_abc = list(analyte = "abacavir", units = "mg", specimen = "plasma", verified = TRUE),
    depot_zdv = list(analyte = "zidovudine", units = "mg", specimen = "administration site", verified = TRUE),
    central_zdv = list(analyte = "zidovudine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_d4t = list(analyte = "stavudine", units = "mg", specimen = "administration site", verified = TRUE),
    central_d4t = list(analyte = "stavudine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_ddi = list(analyte = "didanosine", units = "mg", specimen = "administration site", verified = TRUE),
    central_ddi = list(analyte = "didanosine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_tfv = list(
      analyte = "tenofovir disoproxil fumarate",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_tfv = list(
      analyte = "tenofovir (in mg of tenofovir disoproxil fumarate dosed)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    tcell_uninfected = list(
      analyte = "uninfected CD4+ T cells",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    tcell_infected = list(
      analyte = "HIV-1 infected CD4+ T cells",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    macro_uninfected = list(
      analyte = "uninfected macrophages",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    macro_infected = list(
      analyte = "HIV-1 infected macrophages",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(analyte = "free HIV-1 virions", units = "virions/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0,
    n_studies = 0,
    disease_state = paste(
      "Simulated HIV-1 infection from the first infected cells, untreated or",
      "under mono or dual NRTI therapy started within the first year"
    ),
    dose_range = paste(
      "Standard adult oral regimens (Table 1): lamivudine 300 mg once daily,",
      "abacavir 300 mg twice daily, zidovudine 300 mg twice daily, stavudine",
      "40 mg twice daily, didanosine 400 mg once daily, tenofovir disoproxil",
      "fumarate 300 mg once daily"
    ),
    notes = paste(
      "Not fitted to patient data. Viral-dynamics parameters are literature",
      "values (Hernandez-Vargas and Middleton 2013); ka and ke were solved by",
      "least squares from published Cmax, AUC and tmax (FDA labels);",
      "wild-type IC50 values are geometric means from the Stanford HIV drug",
      "resistance genotype-phenotype database (1,354-1,693 isolates per",
      "drug). The source simulated 20 years after infection in a 3,000 mL",
      "plasma volume, with adherence alpha in [0, 1] (each day the drug is",
      "taken with probability alpha) and therapy start tau in [0, 365] days."
    )
  )

  ini({
    # ---- Drug PK (Table 1; rate constants in 1/day, D in mg, Vd in mL) -----
    # ka and ke were estimated by the authors by least squares from published
    # Cmax / AUC / tmax (Supplemental Eqs. S2-S4); F and Vd are label values.
    lka_3tc <- log(27.98); label("Lamivudine absorption rate constant ka (1/day)") # Table 1, 3TC ka = 27.98
    lkel_3tc <- log(3.44); label("Lamivudine elimination rate constant ke (1/day)") # Table 1, 3TC ke = 3.44
    lvc_3tc <- fixed(log(91)); label("Lamivudine volume of distribution Vd (L)") # Table 1, 3TC Vd = 91,000 mL
    lfdepot_3tc <- fixed(log(0.86)); label("Lamivudine oral bioavailability F (fraction)") # Table 1, 3TC F = 0.86

    lka_abc <- log(51.07); label("Abacavir absorption rate constant ka (1/day)") # Table 1, ABC ka = 51.07
    lkel_abc <- log(8.52); label("Abacavir elimination rate constant ke (1/day)") # Table 1, ABC ke = 8.52
    lvc_abc <- fixed(log(60.2)); label("Abacavir volume of distribution Vd (L)") # Table 1, ABC Vd = 60,200 mL
    lfdepot_abc <- fixed(log(0.83)); label("Abacavir oral bioavailability F (fraction)") # Table 1, ABC F = 0.83

    lka_zdv <- log(37.42); label("Zidovudine absorption rate constant ka (1/day)") # Table 1, AZT ka = 37.42
    lkel_zdv <- log(14.25); label("Zidovudine elimination rate constant ke (1/day)") # Table 1, AZT ke = 14.25
    lvc_zdv <- fixed(log(112)); label("Zidovudine volume of distribution Vd (L)") # Table 1, AZT Vd = 112,000 mL
    lfdepot_zdv <- fixed(log(0.64)); label("Zidovudine oral bioavailability F (fraction)") # Table 1, AZT F = 0.64

    lka_d4t <- log(54.29); label("Stavudine absorption rate constant ka (1/day)") # Table 1, D4T ka = 54.29
    lkel_d4t <- log(7.84); label("Stavudine elimination rate constant ke (1/day)") # Table 1, D4T ke = 7.84
    lvc_d4t <- fixed(log(46)); label("Stavudine volume of distribution Vd (L)") # Table 1, D4T Vd = 46,000 mL
    lfdepot_d4t <- fixed(log(0.86)); label("Stavudine oral bioavailability F (fraction)") # Table 1, D4T F = 0.86

    lka_ddi <- log(32.34); label("Didanosine absorption rate constant ka (1/day)") # Table 1, DDI ka = 32.34
    lkel_ddi <- log(47.30); label("Didanosine elimination rate constant ke (1/day)") # Table 1, DDI ke = 47.30
    lvc_ddi <- fixed(log(54)); label("Didanosine volume of distribution Vd (L)") # Table 1, DDI Vd = 54,000 mL
    lfdepot_ddi <- fixed(log(0.42)); label("Didanosine oral bioavailability F (fraction)") # Table 1, DDI F = 0.42

    lka_tfv <- log(8.36); label("Tenofovir (as TDF) absorption rate constant ka (1/day)") # Table 1, TDF ka = 8.36
    lkel_tfv <- log(16.58); label("Tenofovir (as TDF) elimination rate constant ke (1/day)") # Table 1, TDF ke = 16.58
    lvc_tfv <- fixed(log(87.5)); label("Tenofovir (as TDF) volume of distribution Vd (L)") # Table 1, TDF Vd = 87,500 mL
    lfdepot_tfv <- fixed(log(0.39)); label("Tenofovir (as TDF) oral bioavailability F (fraction)") # Table 1, TDF F = 0.39

    # ---- Wild-type IC50 (Table 1, x 1e-5 mg/mL; x 1000 to mg/L) -----------
    lic50_3tc <- fixed(log(0.0397)); label("Lamivudine wild-type IC50 (mg/L)") # Table 1, 3TC IC50 = 3.97e-5 mg/mL
    lic50_abc <- fixed(log(1.3264)); label("Abacavir wild-type IC50 (mg/L)") # Table 1, ABC IC50 = 132.64e-5 mg/mL
    lic50_zdv <- fixed(log(0.0187)); label("Zidovudine wild-type IC50 (mg/L)") # Table 1, AZT IC50 = 1.87e-5 mg/mL
    lic50_d4t <- fixed(log(0.0425)); label("Stavudine wild-type IC50 (mg/L)") # Table 1, D4T IC50 = 4.25e-5 mg/mL
    lic50_ddi <- fixed(log(1.1311)); label("Didanosine wild-type IC50 (mg/L)") # Table 1, DDI IC50 = 113.11e-5 mg/mL
    lic50_tfv <- fixed(log(0.1624)); label("Tenofovir (as TDF) wild-type IC50 (mg/L)") # Table 1, TDF IC50 = 16.24e-5 mg/mL

    # ---- Strain identity (Eq. 3 and the fitness-cost paragraph) -------------
    # IC50 fold change of the simulated strain relative to wild type, ANN_X(Y)
    # in Eq. 3. 1 = wild type; the source predicts mutant values with neural
    # networks whose weights are not published.
    fc_3tc <- fixed(1); label("Lamivudine IC50 fold change of the strain vs wild type (unitless)") # Eq. 3, ANN_X(WT) = 1
    fc_abc <- fixed(1); label("Abacavir IC50 fold change of the strain vs wild type (unitless)") # Eq. 3, ANN_X(WT) = 1
    fc_zdv <- fixed(1); label("Zidovudine IC50 fold change of the strain vs wild type (unitless)") # Eq. 3, ANN_X(WT) = 1
    fc_d4t <- fixed(1); label("Stavudine IC50 fold change of the strain vs wild type (unitless)") # Eq. 3, ANN_X(WT) = 1
    fc_ddi <- fixed(1); label("Didanosine IC50 fold change of the strain vs wild type (unitless)") # Eq. 3, ANN_X(WT) = 1
    fc_tfv <- fixed(1); label("Tenofovir IC50 fold change of the strain vs wild type (unitless)") # Eq. 3, ANN_X(WT) = 1
    # Fitness cost c_i: 0 for the wild type (Eq. 1 carries no (1 - c)
    # factor); the source uses c_i = 0.3015 for every mutant strain.
    fitcost <- fixed(0); label("Fitness cost of the strain c_i; 0 = wild type, 0.3015 = source value for every mutant (fraction)") # Eq. 1 (wild type); Methods, c_i = 0.3015 for i >= 2

    # ---- Within-host viral dynamics (Table 2; per mL of blood, 1/day) ------
    kprod_tcell_uninfected <- fixed(1e4); label("Homeostatic production of CD4+ T cells s_T (cells/mL/day)") # Table 2, s_T = 10^4
    kprod_macrophage_uninfected <- fixed(150); label("Homeostatic production of macrophages s_M (cells/mL/day)") # Table 2, s_M = 150
    k_infection_tcell <- fixed(4.5714e-8); label("Infection rate constant of CD4+ T cells k_T (mL/virion/day)") # Table 2, k_T = 4.5714e-8
    k_infection_macrophage <- fixed(4.3333e-11); label("Infection rate constant of macrophages k_M (mL/virion/day)") # Table 2, k_M = 4.3333e-11
    prod_virus_tcell <- fixed(38); label("Virion production per infected CD4+ T cell p_T (virions/cell/day)") # Table 2, p_T = 38
    prod_virus_macrophage <- fixed(35); label("Virion production per infected macrophage p_M (virions/cell/day)") # Table 2, p_M = 35
    kdeath_tcell <- fixed(0.01); label("Death rate of uninfected CD4+ T cells delta_T (1/day)") # Table 2, delta_T = 0.01
    kdeath_infected_tcell <- fixed(0.4); label("Death rate of infected CD4+ T cells delta_T* (1/day)") # Table 2, delta_T* = 0.4
    kdeath_macrophage <- fixed(0.001); label("Death rate of uninfected macrophages delta_M (1/day)") # Table 2, delta_M = 0.001
    kdeath_infected_macrophage <- fixed(0.001); label("Death rate of infected macrophages delta_M* (1/day)") # Table 2, delta_M* = 0.001
    kel_virus <- fixed(2.4); label("Clearance rate of free virions delta_V (1/day)") # Table 2, delta_V = 2.4
    kprol_t_cell <- fixed(0.01); label("Maximum virus-driven proliferation rate of CD4+ T cells rho_T (1/day)") # Table 2, rho_T = 0.01
    kprol_macrophage <- fixed(0.003); label("Maximum virus-driven proliferation rate of macrophages rho_M (1/day)") # Table 2, rho_M = 0.003
    ec50_virus_tcell_proliferation <- fixed(3e5); label("Virion level for half-maximal CD4+ T-cell proliferation c_T (virions/mL)") # Table 2, c_T = 3e5
    ec50_proliferation_macrophage <- fixed(2.2e5); label("Virion level for half-maximal macrophage proliferation c_M (virions/mL)") # Table 2, c_M = 2.2e5

    # ---- Initial conditions ('Details of model simulations') ---------------
    init_tcell <- fixed(1e6); label("Initial uninfected CD4+ T cells T(0) (cells/mL)") # Results 'Details of model simulations', 10^6 cell/ml
    init_macro <- fixed(150); label("Initial uninfected macrophages M(0) (cells/mL)") # Results 'Details of model simulations', 150 cell/ml
    init_virus <- fixed(1); label("Initial free virions V(0) (virions/mL)") # Results 'Details of model simulations', 1 virion/ml
    v_plasma <- fixed(3000); label("Host plasma volume holding one infected T cell and one infected macrophage at t = 0 (mL)") # Methods, 3,000 ml plasma; 'Measuring the therapy success', one infected CD4+ T cell and one infected macrophage
  })

  model({
    # ---- 1. Drug PK (Eq. 4 / Supplemental Eq. S1: one compartment, first-
    # order absorption; superposition of oral doses F*D every Id days) ------
    ka_3tc <- exp(lka_3tc)
    kel_3tc <- exp(lkel_3tc)
    vc_3tc <- exp(lvc_3tc)
    ka_abc <- exp(lka_abc)
    kel_abc <- exp(lkel_abc)
    vc_abc <- exp(lvc_abc)
    ka_zdv <- exp(lka_zdv)
    kel_zdv <- exp(lkel_zdv)
    vc_zdv <- exp(lvc_zdv)
    ka_d4t <- exp(lka_d4t)
    kel_d4t <- exp(lkel_d4t)
    vc_d4t <- exp(lvc_d4t)
    ka_ddi <- exp(lka_ddi)
    kel_ddi <- exp(lkel_ddi)
    vc_ddi <- exp(lvc_ddi)
    ka_tfv <- exp(lka_tfv)
    kel_tfv <- exp(lkel_tfv)
    vc_tfv <- exp(lvc_tfv)

    d/dt(depot_3tc) <- -ka_3tc * depot_3tc
    d/dt(central_3tc) <- ka_3tc * depot_3tc - kel_3tc * central_3tc
    d/dt(depot_abc) <- -ka_abc * depot_abc
    d/dt(central_abc) <- ka_abc * depot_abc - kel_abc * central_abc
    d/dt(depot_zdv) <- -ka_zdv * depot_zdv
    d/dt(central_zdv) <- ka_zdv * depot_zdv - kel_zdv * central_zdv
    d/dt(depot_d4t) <- -ka_d4t * depot_d4t
    d/dt(central_d4t) <- ka_d4t * depot_d4t - kel_d4t * central_d4t
    d/dt(depot_ddi) <- -ka_ddi * depot_ddi
    d/dt(central_ddi) <- ka_ddi * depot_ddi - kel_ddi * central_ddi
    d/dt(depot_tfv) <- -ka_tfv * depot_tfv
    d/dt(central_tfv) <- ka_tfv * depot_tfv - kel_tfv * central_tfv

    f(depot_3tc) <- exp(lfdepot_3tc)
    f(depot_abc) <- exp(lfdepot_abc)
    f(depot_zdv) <- exp(lfdepot_zdv)
    f(depot_d4t) <- exp(lfdepot_d4t)
    f(depot_ddi) <- exp(lfdepot_ddi)
    f(depot_tfv) <- exp(lfdepot_tfv)

    Cc_3tc <- central_3tc / vc_3tc
    Cc_abc <- central_abc / vc_abc
    Cc_zdv <- central_zdv / vc_zdv
    Cc_d4t <- central_d4t / vc_d4t
    Cc_ddi <- central_ddi / vc_ddi
    Cc_tfv <- central_tfv / vc_tfv

    # ---- 2. Drug efficacy (Eqs. 2-3) ----------------------------------------
    # eps = C / (FC * IC50_WT + C); r = eps / (1 - eps) = C / (FC * IC50_WT).
    r_3tc <- Cc_3tc / (fc_3tc * exp(lic50_3tc))
    r_abc <- Cc_abc / (fc_abc * exp(lic50_abc))
    r_zdv <- Cc_zdv / (fc_zdv * exp(lic50_zdv))
    r_d4t <- Cc_d4t / (fc_d4t * exp(lic50_d4t))
    r_ddi <- Cc_ddi / (fc_ddi * exp(lic50_ddi))
    r_tfv <- Cc_tfv / (fc_tfv * exp(lic50_tfv))
    eff_3tc <- r_3tc / (1 + r_3tc)
    eff_abc <- r_abc / (1 + r_abc)
    eff_zdv <- r_zdv / (1 + r_zdv)
    eff_d4t <- r_d4t / (1 + r_d4t)
    eff_ddi <- r_ddi / (1 + r_ddi)
    eff_tfv <- r_tfv / (1 + r_tfv)

    # ---- 3. Combination (Eqs. 7-8) ------------------------------------------
    # Remaining infectivity fraction. Bliss independence (Eq. 7) multiplies
    # (1 - eps) across drugs; Loewe additivity (Eq. 8) gives
    # 1 / (1 + r_X + r_Y) and applies to zidovudine + stavudine and to
    # didanosine + tenofovir (Jilek 2012, as cited). Grouping those two pairs
    # reproduces both equations for every mono and dual regimen: an undosed
    # drug has r = 0 and drops out.
    inhib <- 1 / ((1 + r_zdv + r_d4t) * (1 + r_ddi + r_tfv) * (1 + r_3tc) * (1 + r_abc))
    beta_t <- k_infection_tcell * (1 - fitcost) * inhib
    beta_m <- k_infection_macrophage * (1 - fitcost) * inhib

    # ---- 4. Within-host model (Eq. 5 with a single strain; Eq. 1 when no
    # drug is given and fitcost = 0) -----------------------------------------
    tcell_uninfected(0) <- init_tcell
    tcell_infected(0) <- 1 / v_plasma
    macro_uninfected(0) <- init_macro
    macro_infected(0) <- 1 / v_plasma
    virus(0) <- init_virus

    d/dt(tcell_uninfected) <- kprod_tcell_uninfected - beta_t * tcell_uninfected * virus -
      kdeath_tcell * tcell_uninfected +
      kprol_t_cell * virus / (ec50_virus_tcell_proliferation + virus) * tcell_uninfected
    d/dt(tcell_infected) <- beta_t * tcell_uninfected * virus -
      kdeath_infected_tcell * tcell_infected
    d/dt(macro_uninfected) <- kprod_macrophage_uninfected - beta_m * macro_uninfected * virus -
      kdeath_macrophage * macro_uninfected +
      kprol_macrophage * virus / (ec50_proliferation_macrophage + virus) * macro_uninfected
    d/dt(macro_infected) <- beta_m * macro_uninfected * virus -
      kdeath_infected_macrophage * macro_infected
    d/dt(virus) <- prod_virus_tcell * tcell_infected + prod_virus_macrophage * macro_infected - kel_virus * virus

    # ---- 5. Observations ----------------------------------------------------
    # CD4+ count in cells/uL; the source defines the AIDS phase as fewer than
    # 200 cells/uL of uninfected CD4+ T cells (Kitahata 2009, as cited).
    cd4_count <- tcell_uninfected / 1000
    viral_load <- virus
    log10_viral_load <- log10(virus)
  })
}
