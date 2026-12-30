Fudio_2023_doxorubicin <- function() {
  description <- paste(
    "Parent-metabolite population PK model for doxorubicin and",
    "doxorubicinol in adults with relapsed small-cell lung cancer receiving",
    "doxorubicin 40 mg/m^2 with lurbinectedin 2.0 mg/m^2 every 3 weeks",
    "(ATLANTIS experimental arm; Fudio 2023). Doxorubicin follows a",
    "three-compartment linear model (central V4, shallow V8 via Q8, deep V7",
    "via Q7); doxorubicinol is formed from the doxorubicin cleared from the",
    "central compartment and has one compartment with apparent clearance",
    "CLm/fm and apparent volume Vm/fm, the structure of Callies 2003 without",
    "its zosuquidar pathway. Log-normal IIV on doxorubicin CL, Q7 and V7 and",
    "on doxorubicinol CLm/fm and Vm/fm, and proportional residual errors",
    "whose magnitudes carry their own IIV. The individual doxorubicin AUC",
    "(Dose / CL) was the AUCDOX exposure metric of the Fudio 2023",
    "exposure-response analysis."
  )
  reference <- paste(
    "Fudio S, Perez-Ramos L, Asin-Prieto E, Zeaiter A, Lubomirov R. A model-based",
    "head-to-head comparison of single-agent lurbinectedin in the pivotal",
    "ATLANTIS Study. Front Oncol. 2023;13:1152371.",
    "doi:10.3389/fonc.2023.1152371. PMID 37397388. PMCID PMC10311440.",
    "Final estimates from Supplementary Table S2; structure from the",
    "Results ('Population PK models') and the reference model of Callies S",
    "et al. Cancer Chemother Pharmacol. 2003;51(2):107-118,",
    "doi:10.1007/s00280-002-0542-3."
  )
  vignette <- "Fudio_2023_lurbinectedin_doxorubicin"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  paper_specific_parameters <- c("lcle_doxol")

  compartmentData <- list(
    central = list(analyte = "doxorubicin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "doxorubicin", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "doxorubicin", units = "mg", specimen = "tissue", verified = TRUE),
    central_doxol = list(
      analyte = "doxorubicinol (amount scaled by 1/fm)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 288L,
    n_studies = 1L,
    disease_state = paste(
      "Relapsed small-cell lung cancer with a chemotherapy-free interval of",
      "at least 30 days (phase 3 ATLANTIS, experimental arm)"
    ),
    dose_range = "Doxorubicin 40 mg/m^2 with lurbinectedin 2.0 mg/m^2 on day 1 every 3 weeks",
    age_range = "Mean (SD) 63.0 (8.3) years",
    regions = "Multinational (ATLANTIS, NCT02566993)",
    notes = paste(
      "The paper gives the number of exposure-response patients in the",
      "ATLANTIS experimental arm (n = 288) but not the number with",
      "doxorubicin PK; n_subjects is that arm size. Table 1: BSA 1.8 (0.2)",
      "m^2, albumin 4.1 (0.4) g/dL, AAG 129.6 (50.3) mg/dL. PK samples:",
      "pre-dose, 5 min after the end of administration and 2 and 96 h",
      "later, in cycles 1 and 2, 3 or 4 (Supplementary Material). LLOQ",
      "1.0 ng/mL for both analytes. Population CLs of doxorubicin and",
      "doxorubicinol were 33.2% and 43.4% lower than the historical",
      "reference values (Discussion)."
    )
  )

  ini({
    lcl <- log(37.49)
    label("Doxorubicin total plasma clearance CL_DOX (L/h)") # Table S2 'CL_DOX' = 37.49 (RSE 1.45%)
    lvc <- log(15.64)
    label("Doxorubicin central volume V4 (L)") # Table S2 'V4' = 15.64 (RSE 2.1%)
    lq <- log(22.78)
    label("Doxorubicin intercompartmental clearance to the shallow compartment Q8 (L/h)") # Table S2 'Q8' = 22.78 (RSE 2.59%)
    lvp <- log(69.15)
    label("Doxorubicin shallow peripheral volume V8 (L)") # Table S2 'V8' = 69.15 (RSE 3.65%)
    lq2 <- log(44.95)
    label("Doxorubicin intercompartmental clearance to the deep compartment Q7 (L/h)") # Table S2 'Q7' = 44.95 (RSE 1.81%)
    lvp2 <- log(1600)
    label("Doxorubicin deep peripheral volume V7 (L)") # Table S2 'V7' = 1600 (RSE 4.28%)
    lcle_doxol <- log(152.4)
    label("Doxorubicinol apparent elimination clearance CLm/fm (L/h)") # Table S2 'CL_M doxorubicinol' = 152.4 (RSE 2.05%)
    lvc_doxol <- log(7734)
    label("Doxorubicinol apparent central volume Vm/fm, V5 (L)") # Table S2 'V5' = 7734 (RSE 2.45%)

    # Table S2 prints the IIV as standard deviations of eta (the bootstrap
    # column gives the matching variances: CL 0.22 -> 0.05, RV doxorubicin
    # 0.97 -> 0.93), so omega^2 = SD^2.
    etalcl ~ 0.0484 # Table S2 IIV 'CL_DOX' = 0.22 (bootstrap variance 0.05)
    etalq2 ~ 0.04 # Table S2 IIV 'Q7' = 0.2 (bootstrap variance 0.04)
    etalvp2 ~ 0.1444 # Table S2 IIV 'V7' = 0.38 (bootstrap variance 0.16)
    etalcle_doxol ~ 0.1156 # Table S2 IIV 'CL_M doxorubicinol' = 0.34 (bootstrap variance 0.11)
    etalvc_doxol ~ 0.1936 # Table S2 IIV 'V5' = 0.44 (bootstrap variance 0.19)

    propSd <- 0.31
    label("Doxorubicin proportional residual error at the median subject (fraction)") # Table S2 'RV doxorubicin' = 0.31 (RSE 4.99%)
    propSd_doxol <- 0.37
    label("Doxorubicinol proportional residual error at the median subject (fraction)") # Table S2 'RV doxorubicinol' = 0.37 (RSE 3.47%)
    etapropSd ~ 0.9409 # Table S2 IIV 'RV doxorubicin' = 0.97 (bootstrap variance 0.93)
    etapropSd_doxol ~ 0.3844 # Table S2 IIV 'RV doxorubicinol' = 0.62 (bootstrap variance 0.38)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2 + etalq2)
    vp2 <- exp(lvp2 + etalvp2)
    cle_doxol <- exp(lcle_doxol + etalcle_doxol)
    vc_doxol <- exp(lvc_doxol + etalvc_doxol)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    kel_doxol <- cle_doxol / vc_doxol

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1
    d / dt(peripheral2) <- k13 * central - k31 * peripheral2
    # All doxorubicin cleared from the central compartment enters
    # central_doxol; with apparent CLm/fm and Vm/fm the compartment holds the
    # doxorubicinol amount divided by fm and still gives the true
    # concentration, so fm itself is not needed.
    d / dt(central_doxol) <- kel * central - kel_doxol * central_doxol

    # mg/L * 1000 = ug/L (ng/mL)
    Cc <- 1000 * central / vc
    Cc_doxol <- 1000 * central_doxol / vc_doxol

    propSdInd <- propSd * exp(etapropSd)
    propSdInd_doxol <- propSd_doxol * exp(etapropSd_doxol)
    Cc ~ prop(propSdInd)
    Cc_doxol ~ prop(propSdInd_doxol)
  })
}
