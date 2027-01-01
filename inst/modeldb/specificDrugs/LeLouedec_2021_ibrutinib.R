LeLouedec_2021_ibrutinib <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for oral ibrutinib and its",
    "dihydrodiol metabolite (PCI-45227, DHD) in adults with lymphoid",
    "malignancies (CLL, MCL, Waldenstrom macroglobulinaemia), published as",
    "the NONMEM control stream used for MAP-Bayesian estimation of ibrutinib",
    "AUC in Le Louedec 2021 (model developed in Gallais 2020 on the same",
    "PK-E3i cohort). The dose enters a depot by a lagged zero-order input and",
    "leaves it by two parallel first-order routes, into the ibrutinib central",
    "compartment (presystemic-escape route) and directly into the DHD central",
    "compartment (first-pass formation). Ibrutinib is converted systemically",
    "to DHD by a formation clearance; both molecules have two-compartment",
    "disposition, and the DHD volumes are set equal to the ibrutinib volumes.",
    "All clearances and volumes are apparent (relative to the oral dose).",
    "Correlated log-normal IIV, inter-occasion variability on both",
    "elimination clearances, proportional residual error on each analyte."
  )
  reference <- paste(
    "Le Louedec F, Gallais F, Thomas F, White-Koning M, Allal B, Protin C,",
    "Ysebaert L, Chatelut E, Puisset F (2021). Limited Sampling Strategy for",
    "Determination of Ibrutinib Plasma Exposure: Joint Analyses with",
    "Metabolite Data. Pharmaceuticals (Basel) 14(2):162.",
    "doi:10.3390/ph14020162. Model developed in: Gallais F, Ysebaert L,",
    "Despas F, De Barros S, Dupre L, Quillet-Mary A, Protin C, Thomas F,",
    "Oberic L, Allal B, et al. (2020). Population Pharmacokinetics of",
    "Ibrutinib and Its Dihydrodiol Metabolite in Patients with Lymphoid",
    "Malignancies. Clin Pharmacokinet 59:1171-1183.",
    "doi:10.1007/s40262-020-00884-0."
  )
  vignette <- "LeLouedec_2021_ibrutinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  covariateData <- list(
    OCC = list(
      description = "Occasion index (PK sampling visit) for the inter-occasion variability on ibrutinib and DHD clearance.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by 'etaiov_lcl ~ ... | OCC' and 'etaiov_lcl_pci ~ ... | OCC'",
        "in ini(). The source control stream (Supplementary Table S2) builds",
        "occasion indicators OCC1 / OCC2 / OCC3 / OCC6 from the data column",
        "MONTH (months 1, 2, 3 and 6 of treatment) and adds one IOV eta per",
        "occasion (ETA(9)-ETA(12) on CLIBRU, ETA(13)-ETA(16) on CLDHD, each",
        "set SAME). Here one occasion level per sampling visit replaces the",
        "four indicators; in the source a record whose MONTH is none of",
        "1, 2, 3, 6 carries no IOV term. Needed in every event table."
      ),
      source_name = "MONTH"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ibrutinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ibrutinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ibrutinib", units = "mg", specimen = "plasma", verified = TRUE),
    central_pci = list(
      analyte = "dihydrodiol-ibrutinib (PCI-45227)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_pci = list(
      analyte = "dihydrodiol-ibrutinib (PCI-45227)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 89L,
    n_studies = 1L,
    age_range = "31-84 years (LSS development cohort, n = 85)",
    age_median = "69 years",
    weight_range = "40-106 kg",
    weight_median = "70 kg",
    height_median = "170 cm (range 148-187 cm)",
    sex_female_pct = 68,
    disease_state = paste(
      "Lymphoid malignancies treated with ibrutinib: chronic lymphocytic",
      "leukaemia (86%), mantle cell lymphoma (12%), Waldenstrom",
      "macroglobulinaemia (2%); 78% previously treated"
    ),
    dose_range = "Oral ibrutinib 140-560 mg once daily (82% at 420 mg on the PK day); PK sampled at steady state about one month after initiation",
    regions = "France (Toulouse)",
    notes = paste(
      "The population PK model was developed on 89 patients of the PK-E3i",
      "study (NCT02824159; Gallais 2020). Le Louedec 2021 Table 1 describes",
      "the 85 of them retained for the limited-sampling analysis (73 CLL,",
      "10 MCL, 2 WM; 58 female / 27 male as printed; median 32 days of",
      "treatment) and a separate validation cohort of 27 patients",
      "(140-420 mg; median 203 days of treatment). Full profiles: pre-dose",
      "and 0.5, 1, 2, 4 and 6 h after the dose; LLOQ 0.98 ng/mL for both",
      "analytes (Methods 4.2)."
    )
  )

  ini({
    # Supplementary Table S2 ($THETA). Every value carries FIXED there because
    # the control stream is the MAP-Bayesian run (MAXEVAL=0, Methods 4.5); the
    # values are the final estimates of the Gallais 2020 fit, so they are not
    # wrapped in fixed() here. Clearances and volumes are apparent (CL/F, V/F).
    lka <- log(1.55664); label("First-order rate constant from the depot into the ibrutinib central compartment, KAIBRU (1/h)") # Table S2 THETA(3) KA = 1.55664 (K12 = KA)
    lka_pci <- log(1.20812); label("First-order rate constant from the depot directly into the DHD central compartment, KADHD (1/h)") # Table S2 THETA(10) K14 = 1.20812
    ltlag <- log(0.238192); label("Absorption lag time of the depot input, ALAG1 (h)") # Table S2 THETA(6) ALAG1 = .238192
    ld1 <- log(0.988671); label("Duration of the zero-order input into the depot, D1 (h)") # Table S2 THETA(7) D1 = .988671
    lcl <- log(241.899); label("Apparent ibrutinib clearance other than DHD formation, CLIBRU/F (L/h)") # Table S2 THETA(8) CLIBRU = 241.899
    lcl_form_pci <- log(149.622); label("Apparent metabolic clearance of ibrutinib to DHD, CLMET/F (L/h)") # Table S2 THETA(1) CL MET = 149.622
    lvc <- log(1005.03); label("Apparent ibrutinib central volume, also the DHD central volume, V2/F (L)") # Table S2 THETA(2) V2 = 1005.03; V4 = V2
    lvp <- log(1481.01); label("Apparent ibrutinib peripheral volume, also the DHD peripheral volume, V3/F (L)") # Table S2 THETA(5) V3 = 1481.01; V5 = V3
    lq <- log(171.094); label("Apparent ibrutinib intercompartmental clearance, Q/F (L/h)") # Table S2 THETA(4) Q = 171.094
    lcl_pci <- log(180.972); label("Apparent DHD clearance, CLDHD/F (L/h)") # Table S2 THETA(9) CLDHD = 180.972
    lq_pci <- log(50.3012); label("Apparent DHD intercompartmental clearance, QDHD/F (L/h)") # Table S2 THETA(11) QDHD = 50.3012

    # Table S2 $OMEGA BLOCK(6), in source order V3, V2, CLDHD, CLIBRU, K14, CLMET
    # (variances on the log scale; 77.0, 81.8, 50.7, 66.5, 64.2, 64.4 %CV).
    etalvp + etalvc + etalcl_pci + etalcl + etalka_pci + etalcl_form_pci ~ c(
      0.465173,
      0.432131, 0.51233,
      0.220876, 0.217668, 0.228809,
      0.374779, 0.421162, 0.195424, 0.365818,
      0.298891, 0.287158, 0.156798, 0.248794, 0.345464,
      0, 0.000591386, 0.180014, 0.0217671, 0.129532, 0.347017
    ) # Table S2 OMEGA BLOCK(6) 'iiv V3, V2, CLDHD, CLIBRU, K14, CLMET'
    # Table S2 $OMEGA BLOCK(2): ALAG1, D1
    etaltlag + etald1 ~ c(
      0.501473,
      0.282336, 0.844851
    ) # Table S2 OMEGA BLOCK(2) 'iiv ALAG1, D1'
    etaiov_lcl ~ 0.197216 | OCC # Table S2 OMEGA BLOCK(1) 0.197216 'IOV CLIBRU' (occasions 2-4 SAME)
    etaiov_lcl_pci ~ 0.0637684 | OCC # Table S2 OMEGA BLOCK(1) 0.0637684 'IOV CLDHD' (occasions 2-4 SAME)

    # Table S2 $SIGMA: variances of EPS on Y = F + F*EPS; SD = sqrt(variance).
    propSd <- 0.3584634; label("Proportional residual error on ibrutinib concentration (fraction)") # Table S2 SIGMA(1) 0.128496 -> sqrt = 0.358
    propSd_pci <- 0.2529599; label("Proportional residual error on DHD concentration (fraction)") # Table S2 SIGMA(2) 0.0639887 -> sqrt = 0.253
  })

  model({
    # Individual parameters (Table S2 $PK)
    ka <- exp(lka)
    ka_pci <- exp(lka_pci + etalka_pci)
    tlag <- exp(ltlag + etaltlag)
    d1 <- exp(ld1 + etald1)
    cl <- exp(lcl + etalcl + etaiov_lcl)
    cl_form_pci <- exp(lcl_form_pci + etalcl_form_pci)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq)
    cl_pci <- exp(lcl_pci + etalcl_pci + etaiov_lcl_pci)
    q_pci <- exp(lq_pci)
    # V4 = V2 and V5 = V3 in the source: the DHD volumes are not identifiable
    # separately and are set equal to the ibrutinib volumes.
    vc_pci <- vc
    vp_pci <- vp

    # Micro-constants (ADVAN5: K12 = KA, K14, K23, K32, K24, K20, K40, K45, K54)
    kel <- cl / vc
    k_pci_form <- cl_form_pci / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_pci <- cl_pci / vc_pci
    k12_pci <- q_pci / vc_pci
    k21_pci <- q_pci / vp_pci

    d/dt(depot) <- -(ka + ka_pci) * depot
    d/dt(central) <- ka * depot - (kel + k_pci_form + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_pci) <- ka_pci * depot + k_pci_form * central -
      (kel_pci + k12_pci) * central_pci + k21_pci * peripheral1_pci
    d/dt(peripheral1_pci) <- k12_pci * central_pci - k21_pci * peripheral1_pci

    # Lagged zero-order input into the depot (ALAG1, D1); dose records need
    # rate = -2 so that dur() applies.
    alag(depot) <- tlag
    dur(depot) <- d1

    # S2 = V2/1000 and S4 = V4/1000: mg / L * 1000 = ng/mL. DHD amounts are in
    # mg of ibrutinib dosed (the source applies no molecular-weight factor).
    Cc <- central / vc * 1000
    Cc_pci <- central_pci / vc_pci * 1000

    Cc ~ prop(propSd)
    Cc_pci ~ prop(propSd_pci)
  })
}
