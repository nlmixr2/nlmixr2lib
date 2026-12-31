vandenHaak_2023_nivolumab <- function() {
  description <- "Two-compartment population PK model for nivolumab (anti-PD-1 IgG4) in critically ill adults with sepsis, with body-weight power scaling of volumes and clearances (reference 80 kg) and a sigmoid PD-1 receptor-occupancy output (EC50 0.128 mg/L, Hill 1.86) used to propose a single low dose (van den Haak 2023)"
  reference <- paste(
    "van den Haak DAC, Otten LS, Koenen HJPM, Smeets RL, Piet B, Pickkers P,",
    "Kox M, ter Heine R. Evidence-based rationale for low dose nivolumab in",
    "critically ill patients with sepsis-induced immunosuppression.",
    "Clin Transl Sci. 2023;16:978-986. doi:10.1111/cts.13503.",
    "PK data digitised from Watanabe 2020 (Shock 53(6):686-694,",
    "doi:10.1097/shk.0000000000001443); body-weight exponents fixed from",
    "Bajaj 2017 (see modellib('Bajaj_2017_nivolumab')); receptor-occupancy",
    "data digitised from Brahmer 2010 (J Clin Oncol 28(19):3167-3175)."
  )
  vignette <- "vandenHaak_2023_nivolumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling of V1 and V2 (exponent 0.597) and of CL and Q (exponent 0.566), reference 80 kg (Supplementary Material S1 NONMEM control stream $PK, variable BBWT). In the fitted dataset every subject carried the mean weight of their dose group, because Watanabe 2020 did not report individual weights (Methods, Population pharmacokinetic modeling).",
      source_name = "BBWT"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "nivolumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "nivolumab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    disease_state = "Critically ill adults with sepsis-induced immunosuppression enrolled in the open-label Japanese phase 1/2 study of Watanabe 2020.",
    dose_range = "Single IV infusion of nivolumab 480 mg or 960 mg.",
    regions = "Japan (model development); United States (external validation, Hotchkiss 2019, n = 15).",
    weight_range = "Individual weights not reported; each subject was assigned the mean weight of their dose group in Watanabe 2020.",
    notes = "Individual concentration-time data of 13 Japanese patients were digitised from the supplementary plots of Watanabe 2020 with WebPlotDigitizer 4.5 and fitted with NONMEM 7.5 (FOCE-I). External validation against digitised mean (SD) concentrations of 15 US patients with sepsis (Hotchkiss 2019), simulated with mean weights of 79.07 kg (480 mg) and 77.11 kg (960 mg) from NHANES. The receptor-occupancy curve was fitted separately by least squares to ex vivo PD-1 occupancy on circulating T cells of cancer patients digitised from Brahmer 2010. van den Haak 2023 Methods and Supplementary Material S1."
  )

  ini({
    # Structural parameters at the 80 kg reference weight: Supplementary
    # Material S1 parameter table and NONMEM control stream $THETA; the same
    # values are in the main-text Results.
    lvc <- log(5.37); label("Central volume of distribution V1 at 80 kg (L)") # Suppl S1 table, central volume = 5.37 L; $THETA(1)
    lvp <- log(6.94); label("Peripheral volume of distribution V2 at 80 kg (L)") # Suppl S1 table, peripheral volume = 6.94 L; $THETA(2)
    lcl <- log(0.0221); label("Clearance CL at 80 kg (L/h)") # Suppl S1 table, clearance = 0.0221 L/h; $THETA(3)
    lq <- log(0.0362); label("Intercompartmental clearance Q at 80 kg (L/h)") # Suppl S1 table, intercompartmental clearance = 0.0362 L/h; $THETA(4)

    # Body-weight exponents fixed from Bajaj 2017. The control stream applies
    # 0.597 to V1 and V2 and 0.566 to CL and Q; the main-text Methods words it
    # the other way round ('flow and volume ... 0.597 and 0.566, respectively').
    # The control stream is followed, and it matches Bajaj 2017 (CL 0.566, VC 0.597).
    cov_wt_vc_vp <- fixed(0.597); label("Power exponent of WT on V1 and V2 (unitless)") # Suppl S1 control stream: TVV1, TVV2 = THETA * (BBWT/80)**0.597
    cov_wt_cl_q <- fixed(0.566); label("Power exponent of WT on CL and Q (unitless)") # Suppl S1 control stream: TVCL, TVQ = THETA * (BBWT/80)**0.566

    # PD-1 receptor occupancy (Supplementary Material S1, curve fitting and
    # control stream $ERROR). The paper writes
    # RO = min + (max - min) / (1 + 10^(n * (log10(C) - log10(EC50))))
    # with min = 0 and max = 100 fixed and n = -1.86; that is the same curve as
    # 100 * C^hill / (C^hill + EC50^hill) with hill = -n.
    lec50 <- log(0.12822423); label("Nivolumab concentration giving 50% PD-1 receptor occupancy (ug/mL)") # Suppl S1 control stream EC50 = 0.12822423; Results EC50 = 0.128 mg/L
    hill <- 1.85785021; label("Hill coefficient of the receptor-occupancy curve, equal to -n of the paper (unitless)") # Suppl S1 control stream NN = -1.85785021; Results n = -1.86

    # Inter-individual variability (diagonal OMEGA, variances); none on Q.
    # The main-text CVs (31.8%, 68.3%, 63.7%) are sqrt(omega^2).
    etalvc ~ 0.101 # Suppl S1 table, IIV V1 omega^2 = 0.101; $OMEGA 0.101
    etalvp ~ 0.466 # Suppl S1 table, IIV V2 omega^2 = 0.466; $OMEGA 0.466
    etalcl ~ 0.406 # Suppl S1 table, IIV CL omega^2 = 0.406; $OMEGA 0.406

    # Proportional residual error: $SIGMA 0.0462 is a variance, SD = 0.215
    # (main-text Results: 21.5%).
    propSd <- 0.2149419; label("Proportional residual error (fraction)") # Suppl S1 table sigma^2 = 0.0462 -> sqrt = 0.215; Results 21.5%
  })
  model({
    vc <- exp(lvc + etalvc) * (WT / 80)^cov_wt_vc_vp
    vp <- exp(lvp + etalvp) * (WT / 80)^cov_wt_vc_vp
    cl <- exp(lcl + etalcl) * (WT / 80)^cov_wt_cl_q
    q <- exp(lq) * (WT / 80)^cov_wt_cl_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # PD-1 receptor occupancy on circulating T cells (%), driven by the
    # individual predicted concentration (IPRED in the control stream).
    ec50 <- exp(lec50)
    RO <- 100 * Cc^hill / (Cc^hill + ec50^hill)

    Cc ~ prop(propSd)
  })
}
