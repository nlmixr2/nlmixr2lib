Boianelli_2022_lumasiran_mouse <- function() {
  description <- "Preclinical/clinical translational (mouse). Kinetic-pharmacodynamic (K-PD) model of the baseline-normalized circulating glycolate oxidase (GO) pharmacodynamic response to the liver-targeted GalNAc-conjugated siRNA Lumasiran (target HAO1 mRNA (hydroxyacid oxidase 1 / glycolate oxidase); ESC (enhanced stabilization chemistry)) in mouse, from the cross-species biophase-translation K-PD framework of Boianelli 2022. A virtual biophase (liver) compartment (dose in mg/kg, first-order elimination kel) drives a sigmoidal inhibition (Hill coefficient) of the zero-order synthesis of a dimensionless baseline-normalized indirect-response pool (kin = kout, baseline 1); the virtual drug-input rate dr = kel * depot_kpd and the half-maximal inhibitory dose rate IDK50 is in mg/kg/day. Deterministic naive-pooled typical-value reproduction of a maximum-likelihood fit to digitized group-mean PD time-course data (no between-subject variability); the residual is an additive SD of the normalized response. The fitted cohort is AGXT-knockout (AGXT KO) mouse."
  reference <- paste(
    "Boianelli A, Aoki Y, Ivanov M, Dahlen A, Gennemark P.",
    "Cross-Species Translation of Biophase Half-Life and Potency of",
    "GalNAc-Conjugated siRNAs.",
    "Nucleic Acid Ther. 2022;32(6):446-452. doi:10.1089/nat.2022.0010"
  )
  vignette <- "Boianelli_2022_galnac_sirna_kpd"
  units <- list(time = "day", dosing = "mg/kg", concentration = "fraction of baseline", dose_rate = "mg/kg/day")
  dosing <- "depot_kpd"

  compartmentData <- list(
    depot_kpd = list(analyte = "Lumasiran", units = "mg/kg", specimen = "administration site", verified = TRUE),
    response_norm = list(
      analyte = "circulating glycolate oxidase (GO)",
      units = "fraction of baseline",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    disease_state = "Translational analysis of the GalNAc-conjugated siRNA Lumasiran (target HAO1 mRNA (hydroxyacid oxidase 1 / glycolate oxidase)). PD biomarker: circulating glycolate oxidase (GO).",
    dose_range = "Dose normalized by body weight (70 kg assumed where not reported); IDK50 reported in mg/kg/day.",
    data_source = "Baseline- and control-corrected group-mean PD time-course digitized from published literature (MATLAB R2020a / WebPlotDigitizer 4.5); fit deterministically with a naive-pooled maximum-likelihood approach to the aggregated mean profile (no individual-level data).",
    notes = "One of 26 compound-species K-PD fits in Boianelli 2022 (11 GalNAc-conjugated siRNAs across mouse, monkey and human). Chemistry: ESC (enhanced stabilization chemistry). Biomarker: circulating glycolate oxidase (GO). Cohort: AGXT-knockout (AGXT KO) mouse. Body weight assumed 70 kg where not reported (Table 1 footnote)."
  )

  ini({
    lkel <- log(1.10e-1)
    label("Biophase (liver) first-order elimination rate kelim (1/day)") # Supplement Lumasiran mouse: kelim = 1.10e-1 /day
    hill <- 1.91
    label("Hill coefficient of the sigmoidal inhibition of synthesis (unitless)") # Supplement Lumasiran mouse: hill = 1.91
    ledk50 <- log(2.41e-2)
    label("Virtual drug-input dose rate giving half-maximal inhibition IDK50 (mg/kg/day)") # Supplement Lumasiran mouse: IDK50 = 2.41e-2 mg/kg/day
    lkout <- log(5.47e-2)
    label("Response-pool turnover rate kout = kin (1/day)") # Supplement Lumasiran mouse: kout = 5.47e-2 /day
    addSd <- 3.51e-3
    label("Additive residual SD of the normalized PD response (unitless)") # Supplement Lumasiran mouse: SIGMA_R = 3.51e-3
  })

  model({
    kel <- exp(lkel)
    edk50 <- exp(ledk50)
    kout <- exp(lkout)
    kin <- kout # eq 5: R(0) = kin/kout and R0 fixed to 1, so kin = kout

    # eq 1: virtual biophase amount, dose (mg/kg) enters depot_kpd, first-order loss.
    d/dt(depot_kpd) <- -kel * depot_kpd
    dr <- kel * depot_kpd # eq 2: virtual infusion rate IR(t) = kelim * A(t)

    # eq 3: sigmoidal inhibition of the synthesis rate constant (Emax = 1).
    E <- dr^hill / (edk50^hill + dr^hill)

    # eq 4/5: inhibitory indirect response, baseline-normalized (R(0) = 1).
    d/dt(response_norm) <- kin * (1 - E) - kout * response_norm
    response_norm(0) <- 1

    # Baseline-normalized response is the observed quantity; additive error model
    # (Methods: naive-pooled maximum likelihood with an additive error model).
    response_norm ~ add(addSd)
  })
}
