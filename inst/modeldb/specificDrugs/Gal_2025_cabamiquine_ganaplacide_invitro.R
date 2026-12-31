Gal_2025_cabamiquine_ganaplacide_invitro <- function() {
  description <- paste(
    "In vitro (HepG2/C3A human hepatic 3D spheroids infected with Plasmodium",
    "berghei ANKA-Luci-GFP). Nonlinear mixed-effects pharmacodynamic",
    "drug-drug interaction model for the combination of cabamiquine",
    "(DDD107498, M5717) and ganaplacide (KAF156) against liver-stage",
    "malaria parasites across 24 h of static drug exposure (24-48 h",
    "post-infection; Gal 2025 Table 2, Eqs 1-5). Hepatic parasite burden",
    "(luciferase bioluminescence readout N(t)) grows exponentially at rate",
    "kgrowth from initial readout N0 and is killed by two sigmoidal Emax",
    "terms combined under Bliss Independence, with no quantifiable",
    "synergistic or antagonistic interaction. Static well concentrations",
    "enter as exogenous covariates CONC_CABAMIQUINE_NM and",
    "CONC_GANAPLACIDE_NM (nM; 0 for control or monotherapy wells).",
    "Log-normal interexperiment variability applies to kgrowth (5.7% CV)",
    "and ganaplacide EC50 (101.5% CV), with proportional residual error",
    "(55.1%)."
  )
  reference <- paste(
    "Gal IR, Demarta-Gatsi C, Fontinha D, Arez F, Wicha SG, Rottmann M,",
    "Nunes-Cabaco H, Blais J, Jain JP, Lakshminarayana SB, Brito C,",
    "Prudencio M, Alves PM, Spangenberg T. Drug Interaction Studies of",
    "Cabamiquine:Ganaplacide Combination against Hepatic Plasmodium berghei.",
    "ACS Infect Dis. 2025;11(1):69-79.",
    "doi:10.1021/acsinfecdis.4c00563."
  )
  vignette <- "Gal_2025_cabamiquine_ganaplacide_invitro"
  units <- list(
    time = "h",
    dosing = "(no PK dosing; CONC_CABAMIQUINE_NM and CONC_GANAPLACIDE_NM are static in-vitro well concentrations in nM)",
    concentration = "RLU (arbitrary luciferase bioluminescence readout); nM (static drug covariates)"
  )

  compartmentData <- list(
    parasites = list(
      analyte = "Plasmodium berghei ANKA-Luci-GFP hepatic parasite load (luciferase bioluminescence readout)",
      units = "RLU",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_CABAMIQUINE_NM = list(
      description = "Static in-vitro cabamiquine concentration in the 3D HepG2 spheroid culture medium",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Held constant over the 24 h drug incubation (t = 0 to 24 h,",
        "corresponding to 24 to 48 h post-infection). Set to 0 for",
        "drug-free controls and ganaplacide monotherapy wells. Studied",
        "levels in Figure 1: 0, 0.385, 1.28, 3.78, 12.8, and 25.6 nM."
      ),
      source_name = "C_Cabamiquine"
    ),
    CONC_GANAPLACIDE_NM = list(
      description = "Static in-vitro ganaplacide concentration in the 3D HepG2 spheroid culture medium",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Held constant over the 24 h drug incubation (t = 0 to 24 h,",
        "corresponding to 24 to 48 h post-infection). Set to 0 for",
        "drug-free controls and cabamiquine monotherapy wells. Studied",
        "levels in Figure 1: 0, 1, 5, 10, 17.9, 25, 45.8, 50, 100, 170,",
        "458, 916, 1000, and 10000 nM."
      ),
      source_name = "C_Ganaplacide"
    )
  )

  population <- list(
    species = "in vitro (HepG2/C3A human hepatic 3D spheroids infected with Plasmodium berghei ANKA-Luci-GFP)",
    n_subjects = 4L,
    n_studies = 1L,
    n_experiments = 4L,
    cell_line = "HepG2/C3A (ATCC CRL-10741) cultured as 3D spheroids in low-glucose DMEM + 5% FBS at 37 C, 5% CO2",
    parasite_strain = "Plasmodium berghei ANKA-Luci-GFP sporozoites (1:2 cell:sporozoite ratio)",
    assay_window = "Drugs added at 24 h post-infection (model t = 0 h); luciferase bioluminescence read at 0, 6, 20, and 24 h after drug addition (24, 30, 44, and 48 hpi)",
    dose_range = "Static concentrations: cabamiquine 0-25.6 nM, ganaplacide 0-10000 nM, in monotherapy and checkerboard combinations (33 concentration scenarios in Figure 1)",
    notes = paste(
      "In-vitro 3D hepatic spheroid checkerboard PD interaction study;",
      "fitted simultaneously across 4 independent experiments in NONMEM 7.5",
      "(Methods, 'Checkerboard Interaction Assay'). Random effects (eta)",
      "represent interexperiment variability (n_subjects = 4 experiments),",
      "not human or animal inter-individual variability. Potential PD",
      "interactions tested via the General Pharmacodynamic Interaction",
      "(GPDI) model were not quantifiable, so the final model reduces to",
      "Bliss Independence additivity (Table 2, Figures 1-2, Figure S2)."
    )
  )

  ini({
    # Parasite growth model (Table 2, Eq 1)
    lrbase <- log(78.8); label("Initial parasite bioluminescence readout at t = 0 h, N0 (unitless)") # Table 2, row 'N0 [-]' = 78.8 (RSE 6%); Eq 1
    lkgrow <- log(0.107); label("First-order hepatic parasite growth rate constant kgrowth (1/h)") # Table 2, row 'kgrowth [h-1]' = 0.107 (RSE 5%); Eq 1

    # Cabamiquine killing parameters (Table 2, Eq 5)
    lemax_cabamiquine <- log(0.116); label("Cabamiquine maximum parasite killing rate Emax,Cabamiquine (1/h)") # Table 2, row 'Emax_cabamiquine [h-1]' = 0.116 (RSE 4%); Eq 5
    lec50_cabamiquine <- log(3.58); label("Cabamiquine concentration for half-maximal killing EC50,Cabamiquine (nM)") # Table 2, row 'EC50,cabamiquine [nM]' = 3.58 (RSE 7%); Eq 5
    hill_cabamiquine <- 2.48; label("Cabamiquine Hill steepness coefficient h_Cabamiquine (unitless)") # Table 2, row 'h_cabamiquine [-]' = 2.48 (RSE 27%); Eq 5

    # Ganaplacide killing parameters (Table 2, Eq 5)
    lemax_ganaplacide <- log(0.117); label("Ganaplacide maximum parasite killing rate Emax,Ganaplacide (1/h)") # Table 2, row 'Emax_ganaplacide [h-1]' = 0.117 (RSE 5%); Eq 5
    lec50_ganaplacide <- log(371); label("Ganaplacide concentration for half-maximal killing EC50,Ganaplacide (nM)") # Table 2, row 'EC50,ganaplacide [nM]' = 371 (RSE 57%); Eq 5
    hill_ganaplacide <- 0.908; label("Ganaplacide Hill steepness coefficient h_Ganaplacide (unitless)") # Table 2, row 'h_ganaplacide [-]' = 0.908 (RSE 13%); Eq 5

    # Interexperiment variability (Methods: log-normal distribution; Table 2 reports %CV; omega^2 = log(1 + CV^2))
    etalkgrow ~ log(1 + 0.057^2) # Table 2, row 'omega kgrowth [%CV]' = 5.7% (RSE 51%); log-normal variance = log(1 + 0.057^2)
    etalec50_ganaplacide ~ log(1 + 1.015^2) # Table 2, row 'omega EC50,ganaplacide [%CV]' = 101.5% (RSE 44%); log-normal variance = log(1 + 1.015^2)

    # Proportional residual error (Table 2, Eq 2: Y = N * (1 + eps))
    propSd_parasites <- 0.551; label("Proportional residual error SD on parasite bioluminescence readout (fraction)") # Table 2, row 'Prop. sigma [%]' = 55.1% (RSE 5%); Eq 2
  })

  model({
    # 1. Individual (per-experiment) parameters
    rbase <- exp(lrbase)
    kgrow <- exp(lkgrow + etalkgrow)

    emax_cabamiquine <- exp(lemax_cabamiquine)
    ec50_cabamiquine <- exp(lec50_cabamiquine)

    emax_ganaplacide <- exp(lemax_ganaplacide)
    ec50_ganaplacide <- exp(lec50_ganaplacide + etalec50_ganaplacide)

    # 2. Static in-vitro well concentrations (nM), floored at 0 for non-integer Hill exponents
    c_cab <- max(CONC_CABAMIQUINE_NM, 0)
    c_gan <- max(CONC_GANAPLACIDE_NM, 0)

    # 3. Monotherapy sigmoidal Emax killing rates (Eq 5)
    e_cabamiquine <- emax_cabamiquine * c_cab^hill_cabamiquine /
      (ec50_cabamiquine^hill_cabamiquine + c_cab^hill_cabamiquine)
    e_ganaplacide <- emax_ganaplacide * c_gan^hill_ganaplacide /
      (ec50_ganaplacide^hill_ganaplacide + c_gan^hill_ganaplacide)

    # 4. Combined drug effect under Bliss Independence (Eq 5)
    emax_ref <- max(emax_cabamiquine, emax_ganaplacide)
    e_comb <- e_cabamiquine + e_ganaplacide -
      (e_cabamiquine * e_ganaplacide) / emax_ref

    # 5. Hepatic parasite burden ODE and initial condition (Eqs 1 and 4)
    d/dt(parasites) <- (kgrow - e_comb) * parasites
    parasites(0) <- rbase

    # 6. Observation and proportional residual error (Eq 2)
    parasites ~ prop(propSd_parasites)
  })
}
