Boianelli_2022_inclisiran_human <- function() {
  description <- "Preclinical/clinical translational (human). Kinetic-pharmacodynamic (K-PD) model of the baseline-normalized circulating PCSK9 pharmacodynamic response to the liver-targeted GalNAc-conjugated siRNA Inclisiran (target PCSK9 mRNA (proprotein convertase subtilisin/kexin type 9); ESC (enhanced stabilization chemistry)) in human, from the cross-species biophase-translation K-PD framework of Boianelli 2022. A virtual biophase (liver) compartment (dose in mg/kg, first-order elimination kel) drives a sigmoidal inhibition (Hill coefficient) of the zero-order synthesis of a dimensionless baseline-normalized indirect-response pool (kin = kout, baseline 1); the virtual drug-input rate dr = kel * depot_kpd and the half-maximal inhibitory dose rate IDK50 is in mg/kg/day. Deterministic naive-pooled typical-value reproduction of a maximum-likelihood fit to digitized group-mean PD time-course data (no between-subject variability); the residual is an additive SD of the normalized response."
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
    depot_kpd = list(analyte = "Inclisiran", units = "mg/kg", specimen = "administration site", verified = TRUE),
    response_norm = list(
      analyte = "circulating PCSK9",
      units = "fraction of baseline",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "Translational analysis of the GalNAc-conjugated siRNA Inclisiran (target PCSK9 mRNA (proprotein convertase subtilisin/kexin type 9)). PD biomarker: circulating PCSK9.",
    dose_range = "Dose normalized by body weight (70 kg assumed where not reported); IDK50 reported in mg/kg/day.",
    data_source = "Baseline- and control-corrected group-mean PD time-course digitized from published literature (MATLAB R2020a / WebPlotDigitizer 4.5); fit deterministically with a naive-pooled maximum-likelihood approach to the aggregated mean profile (no individual-level data).",
    notes = "One of 26 compound-species K-PD fits in Boianelli 2022 (11 GalNAc-conjugated siRNAs across mouse, monkey and human). Chemistry: ESC (enhanced stabilization chemistry). Biomarker: circulating PCSK9. Body weight assumed 70 kg where not reported (Table 1 footnote)."
  )

  ini({
    lkel <- log(8.41e-3)
    label("Biophase (liver) first-order elimination rate kelim (1/day)") # Supplement Inclisiran human: kelim = 8.41e-3 /day
    hill <- 0.574
    label("Hill coefficient of the sigmoidal inhibition of synthesis (unitless)") # Supplement Inclisiran human: hill = 0.574
    ledk50 <- log(5.71e-3)
    label("Virtual drug-input dose rate giving half-maximal inhibition IDK50 (mg/kg/day)") # Supplement Inclisiran human: IDK50 = 5.71e-3 mg/kg/day
    lkout <- log(0.170)
    label("Response-pool turnover rate kout = kin (1/day)") # Supplement Inclisiran human: kout = 0.170 /day
    addSd <- 5.21e-4
    label("Additive residual SD of the normalized PD response (unitless)") # Supplement Inclisiran human: SIGMA_R = 5.21e-4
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
