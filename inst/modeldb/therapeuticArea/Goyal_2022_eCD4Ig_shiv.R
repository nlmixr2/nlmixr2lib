Goyal_2022_eCD4Ig_shiv <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). Coupled eCD4Ig pharmacokinetic / SHIV-AD8",
    "viral-dynamics QSP model of Goyal et al. (2022), used to estimate the in",
    "vivo neutralization potency (IC50) of the HIV entry inhibitor eCD4Ig in",
    "12 SHIV-AD8-infected rhesus macaques. The eCD4Ig PK layer is model M9",
    "(three states: eCD4Ig blood 'central' Ab, tissue 'peripheral1' At,",
    "anti-drug antibody 'ada' Ad) with the infected-animal typical values of",
    "Supplementary Table S7 (clearance cb and tissue-to-blood ktb differ from",
    "the uninfected fit). The viral-dynamics layer (five states: target cells",
    "'target' T, eclipse-phase infected cells 'eclipse' M, productively",
    "infected cells 'infected' I, free virus 'virus' V, effector cells",
    "'effector' E) is the best model MP6/MP11 of Supplementary Table S8 with",
    "median parameters from Supplementary Table S9. Target cells are produced",
    "at lambdaT and die at dT; infection flux beta*V*T creates eclipse cells",
    "that mature at rate a into productive cells; productive cells die at dI",
    "(cytopathic) and delIE*E (effector-mediated) and are also seeded by",
    "latent reactivation aL; virus is produced at p and cleared at c; effector",
    "cells are recruited by Omega*I*E/(I+I50) with basal production lambdaE and",
    "death dE. eCD4Ig in blood (concentration Cc = Ab/fb, fb = 60*WT mL) acts",
    "by neutralization, dividing beta by (1 + Cc/EC50), and by weak ADCC,",
    "multiplying dI by (1 + phi*Cc). The default scenario is primary infection",
    "with no ART (the 8-animal group 2 of Fig 6B). Two Heaviside scenario",
    "flags, both fixed(0) by default, reproduce the group-1 (ART then",
    "analytical treatment interruption) animals: artflag reduces infectivity",
    "to (1-epsart)*beta during ART and atiflag applies the post-interruption",
    "multipliers betastar (on beta) and diestar (on delIE). Typical values",
    "only: the paper reported log-normal IIV via Monolix but tabulated only",
    "median individual estimates, so no IIV or residual SDs are carried",
    "(fixed(0)).",
    sep = " "
  )

  reference <- paste(
    "Goyal A, Gardner M, Mayer BT, Jerome KR, Farzan M, Schiffer JT,",
    "Cardozo-Ojeda EF. Estimation of the in vivo neutralization potency of",
    "eCD4Ig and conditions for AAV-mediated production for SHIV long-term",
    "remission. Sci Adv. 2022;8(2):eabj5666. doi:10.1126/sciadv.abj5666.",
    "Structure: Methods 'Viral dynamics model' and 'Modeling ART and eCD4Ig",
    "treatment'; Supplementary Table S8 (model MP6). Viral parameters: median",
    "of Supplementary Table S9. eCD4Ig PK parameters: Supplementary Table S7",
    "(infected-animal typical values).",
    sep = " "
  )

  vignette <- "Goyal_2022_eCD4Ig_shiv_remission"

  paper_specific_compartments <- c("ada", "eclipse", "effector")

  paper_specific_parameters <- c(
    "k_eclipse_productive",
    "icells50_effector",
    "scale_kinfect_ati",
    "scale_kkill_infected_effector_ati",
    "artflag",
    "atiflag",
    "prod_virus"
  )

  units <- list(
    time = "day",
    dosing = "ug (eCD4Ig infused into blood; 30 mg/kg * WT)",
    concentration = paste(
      "copies/mL for SHIV RNA 'virus' (observed as log10); ug/mL for eCD4Ig",
      "Cc = central/fb (observed as log10); cells/uL for target, eclipse,",
      "infected and effector; ELISA absorbance for ADA"
    )
  )

  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight, used only to set blood volume fb = 60 * WT (mL)",
      units = "kg",
      source_name = "W",
      type = "continuous",
      notes = "Rhesus macaques; typical 8 kg (Supplementary Table S10 assumption)."
    )
  )

  compartmentData <- list(
    central = list(analyte = "eCD4Ig (blood)", units = "ug", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "eCD4Ig (tissue)", units = "ug", specimen = "tissue", verified = TRUE),
    ada = list(analyte = "anti-eCD4Ig drug antibody", units = "ELISA absorbance", specimen = "serum", verified = TRUE),
    target = list(
      analyte = "uninfected SHIV target cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (non-productive) infected cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    virus = list(analyte = "SHIV-AD8 RNA", units = "copies/mL", specimen = "plasma", verified = TRUE),
    effector = list(
      analyte = "virus-specific effector (CD8) cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = 12L,
    disease_state = "SHIV-AD8 infected",
    dose_range = "IV eCD4Ig 30 mg/kg (single infusion in 4 animals; three infusions 1 and 6 weeks apart in 8 animals)",
    notes = paste(
      "Group 1 (n=4): ART weeks 5-6 to ~30 weeks, then analytical treatment",
      "interruption (ATI), then a single eCD4Ig infusion ~25-28 weeks after",
      "ATI. Group 2 (n=8): no ART, first eCD4Ig infusion 12 weeks after",
      "SHIV-AD8 challenge, then two more infusions at 1 and 6 weeks. In vivo",
      "eCD4Ig IC50 estimated as ~25 ug/mL (median EC50 25.1, Table S9)."
    )
  )

  ini({
    # --- eCD4Ig PK (infected-animal typical values, Table S7) ---
    k12 <- fixed(0.63)
    label("Blood-to-tissue transfer rate kbt (1/day)") # Table S7: kbt = 0.63
    k21 <- fixed(0.25)
    label("Tissue-to-blood transfer rate ktb, infected (1/day)") # Table S7: ktb = 0.25 (infected)
    kel <- fixed(0.68)
    label("eCD4Ig blood clearance rate cb, infected (1/day)") # Table S7: cb = 0.68 (infected)
    kel_ada_mediated <- fixed(0.09)
    label("Maximum ADA-mediated eCD4Ig clearance rate kbd (1/day)") # Table S7: kbd = 0.09
    km_ada_elimination <- fixed(0.14)
    label("eCD4Ig concentration for half-maximal ADA-mediated clearance b50 (ug/mL)") # Table S7: b50 = 0.14
    kprod_ada_max <- fixed(93.3)
    label("Maximum ADA production rate rd (not stated)") # Table S7: rd = 93.3
    kprod_ada_baseline <- fixed(4.4)
    label("Basal ADA production rate lambdad (not stated)") # Table S7: lambda_d = 4.4
    kel_ada <- fixed(0.0495)
    label("ADA clearance rate cd (1/day)") # Table S7: c_d = 0.0495 (fixed)
    tlag_ada <- fixed(9.3)
    label("Delay before ADA expansion tau (day)") # Table S7: tau = 9.3
    ec50_ada_feedback <- fixed(0.08)
    label("eCD4Ig concentration for half-maximal ADA-production feedback d50 (ug/mL)") # Table S7: d50 = 0.08

    # --- SHIV viral dynamics (median, Table S9) ---
    kprod_target <- fixed(2.99e3)
    label("Target-cell production rate lambdaT (cells/uL/day)") # Table S9 median: lambda_T = 2.99e3
    kdeath_target <- fixed(0.1)
    label("Target-cell death rate dT (1/day)") # Table S9: d_T = 0.1 (estimated)
    kinfect <- fixed(0.9e-5)
    label("Viral infectivity beta (uL/virions/day)") # Table S9 median: beta = 0.9e-5
    k_eclipse_productive <- fixed(1)
    label("Eclipse-to-productive maturation rate a (1/day)") # Table S9: a = 1 (fixed)
    kprod_infected_reactivation <- fixed(1e-2)
    label("Latent reactivation rate aL (cells/uL/day)") # Table S9: a_L = 1e-2 (estimated)
    kdeath_infected <- fixed(0.4)
    label("Productively infected cell death rate dI (1/day)") # Table S9: d_I = 0.4 (fixed)
    kkill_infected_effector <- fixed(11.0)
    label("Effector-mediated infected-cell killing rate delIE (uL/day/cell)") # Table S9 median: delta_IE = 11.0
    prod_virus <- fixed(50000)
    label("Virion production rate p (virions/day/cell)") # Table S9: p = 50000 (fixed)
    kel_virus <- fixed(23)
    label("Virion clearance rate c (1/day)") # Table S9: c = 23 (fixed)
    kprod_effector <- fixed(1.44e-4)
    label("Basal effector-cell production rate lambdaE (cells/uL/day)") # Table S9 median: lambda_E = 1.44e-4
    kgrow_effector_max <- fixed(0.11)
    label("Effector-cell recruitment rate Omega (uL/day/cell)") # Table S9 median: Omega = 0.11
    icells50_effector <- fixed(39.4)
    label("Infected-cell level for half-maximal effector recruitment I50 (cells/uL)") # Table S9 median: I50 = 39.4
    kdeath_effector <- fixed(0.003)
    label("Effector-cell death rate dE (1/day)") # Table S9: d_E = 0.003 (fixed)
    ec50 <- fixed(25.1)
    label("In vivo eCD4Ig neutralization IC50 (ug/mL)") # Table S9 median: IC50 = 25.1
    slope_kill_infected <- fixed(2.0e-7)
    label("eCD4Ig ADCC killing-enhancement factor phi (unitless)") # Table S9 median: phi = 2.0e-7
    rbase_virus <- fixed(0.05 * 10^1.16)
    label("Initial plasma SHIV RNA V(0) (copies/mL)") # Methods step 3: V(0) = 0.05 * 10^1.16

    # --- ART / ATI scenario modifiers (fixed(0) = default primary infection) ---
    efficacy_art <- fixed(0.99)
    label("ART efficacy on infectivity epsart (fraction)") # Methods: epsilon_ART = 0.99
    scale_kinfect_ati <- fixed(8.0)
    label("Post-ATI infectivity multiplier betastar (unitless)") # Table S9 median: beta* = 8.0
    scale_kkill_infected_effector_ati <- fixed(14.6)
    label("Post-ATI effector-killing multiplier diestar (unitless)") # Table S9 median: delta_IE* = 14.6
    artflag <- fixed(0)
    label("Scenario flag: 1 during ART (reduce beta to (1-epsart)*beta) (unitless)")
    atiflag <- fixed(0)
    label("Scenario flag: 1 post-ATI (apply betastar, diestar) (unitless)")

    addSd_log10_virus <- fixed(0)
    label("Additive residual SD on log10 SHIV RNA; not reported (log10 copies/mL)")
    addSd_log10_Cc <- fixed(0)
    label("Additive residual SD on log10 eCD4Ig; not reported (log10 ug/mL)")
  })

  model({
    fb <- 60 * WT

    # eCD4Ig PK (ADA on/off switch r(t) = 0 for t < tau else rd)
    rt <- kprod_ada_max * (t >= tlag_ada)
    Cc <- central / fb
    d/dt(central) <- -k12 * central + k21 * peripheral1 -
      kel_ada_mediated * central * ada / (1 + central / (km_ada_elimination * fb)) -
      kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(ada) <- kprod_ada_baseline + rt * central / (ec50_ada_feedback * fb + central) - kel_ada * ada
    ada(0) <- kprod_ada_baseline / kel_ada

    # Infectivity by phase: primary (default), ART, or post-ATI.
    betaphase <- kinfect *
      (artflag * (1 - efficacy_art) + atiflag * scale_kinfect_ati + (1 - artflag - atiflag))
    # eCD4Ig neutralization (divides beta) and ADCC (multiplies dI).
    betaeff <- betaphase / (1 + Cc / ec50)
    delIEphase <- kkill_infected_effector * (atiflag * scale_kkill_infected_effector_ati + (1 - atiflag))
    dIeff <- kdeath_infected * (1 + slope_kill_infected * Cc)

    d/dt(target) <- kprod_target - kdeath_target * target - betaeff * virus * target
    d/dt(eclipse) <- betaeff * virus * target - k_eclipse_productive * eclipse - kdeath_target * eclipse
    d/dt(infected) <- kprod_infected_reactivation + k_eclipse_productive * eclipse - dIeff * infected -
      delIEphase * infected * effector
    d/dt(virus) <- prod_virus * infected - kel_virus * virus
    d/dt(effector) <- kprod_effector + kgrow_effector_max * infected * effector / (infected + icells50_effector) -
      kdeath_effector * effector

    target(0) <- kprod_target / kdeath_target # T(0) = lambda_T / d_T
    eclipse(0) <- 0
    infected(0) <- 0
    virus(0) <- rbase_virus
    effector(0) <- kprod_effector / kdeath_effector # E(0) = lambda_E / d_E

    log10_virus <- log10(virus)
    log10_Cc <- log10(Cc)
    log10_virus ~ add(addSd_log10_virus)
    log10_Cc ~ add(addSd_log10_Cc)
  })
}
