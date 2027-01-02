Aljayyoussi_2019_rifampicin_ethambutol <- function() {
  description <- paste(
    "Deterministic translational intracellular-PD (PDi) PK-PD model for oral",
    "rifampicin and ethambutol in adult pulmonary tuberculosis (Aljayyoussi 2019).",
    "Each drug follows one-compartment first-order oral PK (dose-band-specific",
    "CL/F and V/F for rifampicin at 10, 20, and 35/70 mg/kg) scaled by an",
    "algebraic ELF-to-plasma penetration ratio to drive concentration-dependent",
    "Emax killing of extracellular (mtb_extracellular, 95% of initial 1e7 CFU)",
    "and macrophage-resident intracellular (mtb_intracellular, 5%) Mycobacterium",
    "tuberculosis populations. Combination activity follows the highest",
    "instantaneous kill rate across drugs at each time point. Isoniazid and",
    "pyrazinamide are omitted because their absorption rate constants (ka) are",
    "unreported in the source; inter-individual and residual variability are",
    "fixed to zero because they are not tabulated (typical-value predictions)."
  )
  reference <- paste(
    "Aljayyoussi G, Donnellan S, Ward SA, Biagini GA. Intracellular PD",
    "Modelling (PDi) for the Prediction of Clinical Activity of Increased",
    "Rifampicin Dosing. Pharmaceutics. 2019;11(6):278.",
    "doi:10.3390/pharmaceutics11060278. PMID:31200534. PMCID:PMC6630509.",
    "Upstream PD kill parameters from Aljayyoussi G et al. Sci Rep.",
    "2017;7:502 (doi:10.1038/s41598-017-00529-6; see",
    "modellib('Aljayyoussi_2017_rifampicin_intracellular') and",
    "modellib('Aljayyoussi_2017_ethambutol_intracellular')); human PK point",
    "estimates from Boeree MJ et al. Lancet Infect Dis. 2017;17(1):39-49",
    "(doi:10.1016/S1473-3099(16)30274-2)."
  )
  vignette <- "Aljayyoussi_2019_rifampicin_ethambutol"
  dosing <- c("depot_rif", "depot_emb")
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ng/mL (Cc_rif, Celf_rif, Cc_emb, Celf_emb); CFU (cfu)"
  )

  paper_specific_parameters <- c(
    "lcl_rif_dose10mgkg",
    "lcl_rif_dose20mgkg",
    "lcl_rif_dose35mgkg",
    "lvc_rif_dose10mgkg",
    "lvc_rif_dose20mgkg",
    "lvc_rif_dose35mgkg",
    "lkgrow_extracellular",
    "lkgrow_intracellular",
    "lrbase_extracellular",
    "lrbase_intracellular",
    "lemax_extracellular_rif",
    "lec50_extracellular_rif",
    "lemax_intracellular_rif",
    "lec50_intracellular_rif",
    "lemax_extracellular_emb",
    "lec50_extracellular_emb",
    "lemax_intracellular_emb",
    "lec50_intracellular_emb"
  )

  compartmentData <- list(
    depot_rif = list(
      analyte = "rifampicin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_rif = list(
      analyte = "rifampicin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    depot_emb = list(
      analyte = "ethambutol",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_emb = list(
      analyte = "ethambutol",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    mtb_extracellular = list(
      analyte = "extracellular Mycobacterium tuberculosis",
      units = "CFU",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    mtb_intracellular = list(
      analyte = "intracellular Mycobacterium tuberculosis",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE_RIFAMPICIN_MGKG = list(
      description = paste(
        "Assigned oral rifampicin dose level in mg per kg body weight;",
        "selects the dose-band-specific rifampicin CL/F and V/F from",
        "Supplement Table 1"
      ),
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Selects rifampicin PK parameters: < 20 mg/kg uses the 10 mg/kg band",
        "(CL/F = 0.41 L/h/kg, V/F = 1.0 L/kg); >= 20 and < 35 mg/kg uses the",
        "20 mg/kg band (CL/F = 0.29 L/h/kg, V/F = 0.87 L/kg); >= 35 mg/kg",
        "(including hypothetical 70 mg/kg, Section 2.3) uses the 35 mg/kg band",
        "(CL/F = 0.21 L/h/kg, V/F = 0.75 L/kg). Actual administered dose enters",
        "via the event table amt column (mg/kg) into depot_rif."
      ),
      source_name = "Rifampicin dose band (Supplement Table 1; Section 2.3)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 186L,
    n_studies = 1L,
    disease_state = paste(
      "Pulmonary tuberculosis (Mycobacterium tuberculosis), modelled as 95%",
      "extracellular and 5% intracellular bacillary subpopulations with an",
      "initial total burden of 1e7 CFU (range 1e5-1e8 CFU)."
    ),
    dose_range = paste(
      "Rifampicin 10, 20, 35, and hypothetical 70 mg/kg orally once daily",
      "combined with ethambutol 15-20 mg/kg once daily (comparator clinical",
      "trial arms in Boeree et al. 2017: 123 standard HRZE and 63 RIF35HZE",
      "patients; 8-week intensive phase plus 18-week continuation phase)."
    ),
    notes = paste(
      "Translational simulation study combining clinical PK geometric-mean",
      "parameters from Boeree et al. (2017) (Supplement Table 1), ELF/plasma",
      "ratios from Kiem & Schentag (2008) / Conte et al., and in vitro",
      "macrophage/extracellular Mtb kill parameters from Aljayyoussi et al.",
      "(2017). No parameters were fitted in this paper; PK variability for",
      "Monte Carlo simulations was taken from external popPK reports (refs",
      "24-26) and is not tabulated in the paper or supplement."
    )
  )

  ini({
    # ===== Rifampicin PK (Supplement Table 1 and Table 3) =====
    lka_rif <- fixed(log(0.92))
    label("Rifampicin oral absorption rate constant ka (1/h)") # Supplement Table 3, 'Ka (RIF)' = 0.92 /h

    lcl_rif_dose10mgkg <- fixed(log(0.41))
    label("Rifampicin apparent clearance CL/F at 10 mg/kg (L/h/kg)") # Supplement Table 1, Rifampicin 'CL/F (L/h/kg) 10mg/kg' = 0.41
    lcl_rif_dose20mgkg <- fixed(log(0.29))
    label("Rifampicin apparent clearance CL/F at 20 mg/kg (L/h/kg)") # Supplement Table 1, Rifampicin 'CL/F (L/h/kg) 20mg/kg' = 0.29
    lcl_rif_dose35mgkg <- fixed(log(0.21))
    label("Rifampicin apparent clearance CL/F at 35 mg/kg and above (L/h/kg)") # Supplement Table 1, Rifampicin 'CL/F (L/h/kg) 35mg/kg' = 0.21; Section 2.3 applies 35 mg/kg PK to 70 mg/kg

    lvc_rif_dose10mgkg <- fixed(log(1.0))
    label("Rifampicin apparent central volume V/F at 10 mg/kg (L/kg)") # Supplement Table 1, Rifampicin 'V/F (L/kg) 10mg/kg' = 1.0
    lvc_rif_dose20mgkg <- fixed(log(0.87))
    label("Rifampicin apparent central volume V/F at 20 mg/kg (L/kg)") # Supplement Table 1, Rifampicin 'V/F (L/kg) 20mg/kg' = 0.87
    lvc_rif_dose35mgkg <- fixed(log(0.75))
    label("Rifampicin apparent central volume V/F at 35 mg/kg and above (L/kg)") # Supplement Table 1, Rifampicin 'V/F (L/kg) 35mg/kg' = 0.75

    lratio_elf_plasma_rif <- fixed(log(0.26))
    label("Rifampicin ELF-to-plasma concentration penetration ratio (unitless)") # Supplement Table 1, Rifampicin 'Plasma:ELF ratio' = 0.26 (verified as ELF/plasma multiplier against Fig 4 and Fig S2)

    # ===== Ethambutol PK (Supplement Table 1 and Table 3) =====
    lka_emb <- fixed(log(2.3))
    label("Ethambutol oral absorption rate constant ka (1/h)") # Supplement Table 3, 'Ka (EMB)' = 2.3 /h
    lcl_emb <- fixed(log(0.78))
    label("Ethambutol apparent clearance CL/F (L/h/kg)") # Supplement Table 1, Ethambutol 'CL/F (L/h/kg)' = 0.78
    lvc_emb <- fixed(log(10.3))
    label("Ethambutol apparent central volume V/F (L/kg)") # Supplement Table 1, Ethambutol 'V/F (L/kg)' = 10.3
    lratio_elf_plasma_emb <- fixed(log(1.03))
    label("Ethambutol ELF-to-plasma concentration penetration ratio (unitless)") # Supplement Table 1, Ethambutol 'Plasma:ELF ratio' = 1.03 (ELF/plasma multiplier)

    # ===== M. tuberculosis growth and initial burden (Methods 2.1, Supplement Table 1) =====
    lkgrow_extracellular <- fixed(log(0.0769))
    label("Extracellular M. tuberculosis growth rate constant kg_ex (1/h)") # Supplement Table 1, Control Extracellular 'Kg max' = 0.0769-0.045 /h (doubling time 9.0 h -> ln(2)/9 = 0.0770 /h)
    lkgrow_intracellular <- fixed(log(0.033))
    label("Intracellular M. tuberculosis growth rate constant kg_in (1/h)") # Supplement Table 1, Control Intracellular 'Kg max' = 0.033 /h (doubling time 21.0 h)
    lrbase_extracellular <- fixed(log(9.5e6))
    label("Initial extracellular M. tuberculosis burden (CFU)") # Methods 2.1: initial total burden 1e7 CFU at 95:5 extracellular:intracellular ratio -> 9.5e6 CFU
    lrbase_intracellular <- fixed(log(5.0e5))
    label("Initial intracellular M. tuberculosis burden (CFU)") # Methods 2.1: initial total burden 1e7 CFU at 95:5 extracellular:intracellular ratio -> 5.0e5 CFU

    # ===== Rifampicin PD kill parameters (Supplement Table 1; from Aljayyoussi 2017) =====
    lemax_extracellular_rif <- fixed(log(0.178))
    label("Rifampicin maximal extracellular kill rate Emax_ex (1/h)") # Supplement Table 1, Rifampicin Extracellular 'Emax (h-1)' = 0.178
    lec50_extracellular_rif <- fixed(log(5.60))
    label("Rifampicin extracellular ELF concentration for half-maximal kill EC50_ex (ng/mL)") # Supplement Table 1, Rifampicin Extracellular 'EC50 (ng/mL)' = 5.60
    lemax_intracellular_rif <- fixed(log(0.055))
    label("Rifampicin maximal intracellular kill rate Emax_in (1/h)") # Supplement Table 1, Rifampicin Intracellular 'Emax (h-1)' = 0.055
    lec50_intracellular_rif <- fixed(log(18.4))
    label("Rifampicin intracellular ELF concentration for half-maximal kill EC50_in (ng/mL)") # Supplement Table 1, Rifampicin Intracellular 'EC50 (ng/mL)' = 18.4

    # ===== Ethambutol PD kill parameters (Supplement Table 1; from Aljayyoussi 2017) =====
    lemax_extracellular_emb <- fixed(log(0.142))
    label("Ethambutol maximal extracellular kill rate Emax_ex (1/h)") # Supplement Table 1, Ethambutol Extracellular 'Emax (h-1)' = 0.142
    lec50_extracellular_emb <- fixed(log(264))
    label("Ethambutol extracellular ELF concentration for half-maximal kill EC50_ex (ng/mL)") # Supplement Table 1, Ethambutol Extracellular 'EC50 (ng/mL)' = 264
    lemax_intracellular_emb <- fixed(log(0.053))
    label("Ethambutol maximal intracellular kill rate Emax_in (1/h)") # Supplement Table 1, Ethambutol Intracellular 'Emax (h-1)' = 0.053
    lec50_intracellular_emb <- fixed(log(79.5))
    label("Ethambutol intracellular ELF concentration for half-maximal kill EC50_in (ng/mL)") # Supplement Table 1, Ethambutol Intracellular 'EC50 (ng/mL)' = 79.5

    # ===== Residual error (deterministic simulation model; no residual error reported) =====
    addSd_rif <- fixed(0)
    label("Additive residual SD on rifampicin plasma concentration; not reported (ng/mL)") # Deterministic simulation model; no residual error reported
    addSd_Celf_rif <- fixed(0)
    label("Additive residual SD on rifampicin ELF concentration; not reported (ng/mL)") # Deterministic simulation model; no residual error reported
    addSd_emb <- fixed(0)
    label("Additive residual SD on ethambutol plasma concentration; not reported (ng/mL)") # Deterministic simulation model; no residual error reported
    addSd_Celf_emb <- fixed(0)
    label("Additive residual SD on ethambutol ELF concentration; not reported (ng/mL)") # Deterministic simulation model; no residual error reported
    addSd_cfu <- fixed(0)
    label("Additive residual SD on total M. tuberculosis burden; not reported (CFU)") # Deterministic simulation model; no residual error reported
  })

  model({
    # 1. Rifampicin dose-band-specific PK parameters (Supplement Table 1; Section 2.3)
    ka_rif <- exp(lka_rif)
    cl_rif <- exp(lcl_rif_dose10mgkg)
    vc_rif <- exp(lvc_rif_dose10mgkg)
    if (DOSE_RIFAMPICIN_MGKG >= 20) {
      cl_rif <- exp(lcl_rif_dose20mgkg)
      vc_rif <- exp(lvc_rif_dose20mgkg)
    }
    if (DOSE_RIFAMPICIN_MGKG >= 35) {
      cl_rif <- exp(lcl_rif_dose35mgkg)
      vc_rif <- exp(lvc_rif_dose35mgkg)
    }
    kel_rif <- cl_rif / vc_rif
    ratio_elf_plasma_rif <- exp(lratio_elf_plasma_rif)

    # 2. Ethambutol PK parameters (Supplement Table 1 & Table 3)
    ka_emb <- exp(lka_emb)
    cl_emb <- exp(lcl_emb)
    vc_emb <- exp(lvc_emb)
    kel_emb <- cl_emb / vc_emb
    ratio_elf_plasma_emb <- exp(lratio_elf_plasma_emb)

    # 3. One-compartment oral PK ODEs (Equations 1-2)
    d/dt(depot_rif) <- -ka_rif * depot_rif
    d/dt(central_rif) <- ka_rif * depot_rif - kel_rif * central_rif

    d/dt(depot_emb) <- -ka_emb * depot_emb
    d/dt(central_emb) <- ka_emb * depot_emb - kel_emb * central_emb

    # 4. Plasma and ELF concentrations in ng/mL (Equations 3-4)
    # Doses in mg/kg divided by V/F in L/kg yield mg/L (ug/mL); x 1000 -> ng/mL.
    # ELF concentration equals plasma concentration multiplied by the ELF/plasma ratio.
    Cc_rif <- central_rif / vc_rif * 1000
    Celf_rif <- Cc_rif * ratio_elf_plasma_rif
    Cc_emb <- central_emb / vc_emb * 1000
    Celf_emb <- Cc_emb * ratio_elf_plasma_emb

    # 5. Bacterial growth and Emax kill parameters (Supplement Table 1)
    kgrow_extracellular <- exp(lkgrow_extracellular)
    kgrow_intracellular <- exp(lkgrow_intracellular)
    rbase_extracellular <- exp(lrbase_extracellular)
    rbase_intracellular <- exp(lrbase_intracellular)

    emax_extracellular_rif <- exp(lemax_extracellular_rif)
    ec50_extracellular_rif <- exp(lec50_extracellular_rif)
    emax_intracellular_rif <- exp(lemax_intracellular_rif)
    ec50_intracellular_rif <- exp(lec50_intracellular_rif)

    emax_extracellular_emb <- exp(lemax_extracellular_emb)
    ec50_extracellular_emb <- exp(lec50_extracellular_emb)
    emax_intracellular_emb <- exp(lemax_intracellular_emb)
    ec50_intracellular_emb <- exp(lec50_intracellular_emb)

    # Guard against tiny negative ODE integrator undershoot in the far trough
    celf_rif_pos <- max(Celf_rif, 0)
    celf_emb_pos <- max(Celf_emb, 0)

    # Highest-instantaneous-kill-rate combination rule (Methods Section 2.1)
    kill_extracellular_rif <- emax_extracellular_rif * celf_rif_pos /
      (ec50_extracellular_rif + celf_rif_pos)
    kill_extracellular_emb <- emax_extracellular_emb * celf_emb_pos /
      (ec50_extracellular_emb + celf_emb_pos)
    kill_extracellular <- max(kill_extracellular_rif, kill_extracellular_emb)

    kill_intracellular_rif <- emax_intracellular_rif * celf_rif_pos /
      (ec50_intracellular_rif + celf_rif_pos)
    kill_intracellular_emb <- emax_intracellular_emb * celf_emb_pos /
      (ec50_intracellular_emb + celf_emb_pos)
    kill_intracellular <- max(kill_intracellular_rif, kill_intracellular_emb)

    # 6. Extracellular and intracellular M. tuberculosis ODEs (Equations 5-6)
    # Printed Eqs. 5-6 omit the multiplicative bacterial-state factor on the
    # first-order kill rate (1/h); restored here for dimensional consistency
    # and consistency with Aljayyoussi 2017 Eq. 2 (see vignette Errata).
    mtb_extracellular(0) <- rbase_extracellular
    mtb_intracellular(0) <- rbase_intracellular
    d/dt(mtb_extracellular) <- (kgrow_extracellular - kill_extracellular) * mtb_extracellular
    d/dt(mtb_intracellular) <- (kgrow_intracellular - kill_intracellular) * mtb_intracellular

    # 7. Total bacillary burden and observations
    cfu <- mtb_extracellular + mtb_intracellular

    Cc_rif ~ add(addSd_rif)
    Celf_rif ~ add(addSd_Celf_rif)
    Cc_emb ~ add(addSd_emb)
    Celf_emb ~ add(addSd_Celf_emb)
    cfu ~ add(addSd_cfu)
  })
}
