vanDyk_2025_atazanavir <- function() {
  description <- paste(
    "Two-compartment population PK model for oral ritonavir-boosted",
    "atazanavir (ATV/r) in children and adolescents with HIV on second-line",
    "antiretroviral therapy (CHAPAS-4 and VirTUAL trials; van Dyk 2025 PAGE",
    "abstract 11722 and poster). Absorption is an estimated absorption lag",
    "(1.01 h) followed by sequential zero-order input into a depot over D1",
    "(0.925 h) and first-order absorption (ka 2.91 1/h); elimination is",
    "first order. Clearance, intercompartmental clearance and both volumes",
    "are allometrically scaled on fat-free mass (FFM) with a 21 kg FFM",
    "reference (corresponding to a 26 kg child) and standard assumed fixed",
    "0.75 / 1 exponents (CL 4.69 L/h, Vc 40.6 L, Q 0.641 L/h, Vp 130 L).",
    "Non-fixed-dose-combination (non-FDC) tablets have 22.2% lower",
    "bioavailability than the 300/100 mg FDC tablet. Rifampicin effects are",
    "NOT estimated from these data: they are fixed adult-derived simulation",
    "assumptions from Kengo et al. (CL x3.12 and F -53% with once-daily",
    "ATV/r; CL x2.04 with twice-daily ATV/r). Random effects are BSV on CL",
    "(18.1% CV) and BOV on lag (65.2% CV), ka (149% CV) and F (33% CV),",
    "with BOV on F inflated 1.43-fold for unobserved doses. Residual error",
    "is proportional (13%) plus additive fixed to 20% of each study LLOQ",
    "(0.021 mg/L CHAPAS-4, 0.006 mg/L VirTUAL)."
  )
  reference <- paste(
    "van Dyk J, Waitt C, Mugerwa H, Wiesner L, Orrell C, Bamford A,",
    "Gibb DM, McIlleron HM, Colbers A, Burger DM, Denti P, Wasmann RE.",
    "Pharmacokinetics of ritonavir-boosted atazanavir in children and",
    "adolescents with HIV: Analysis of CHAPAS-4 and VirTUAL trials.",
    "PAGE 33 (2025) Abstr 11722 [www.page-meeting.org/?abstract=11722].",
    sep = " "
  )
  vignette <- "vanDyk_2025_atazanavir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "atazanavir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "atazanavir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "atazanavir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass (predicted in children via Al-Sallami et al. 2015)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor with a 21 kg FFM reference (abstract",
        "Results: 'Clearance and volume were allometrically scaled using",
        "fat-free mass scaled to 21 kg fat-free mass', citing Al-Sallami",
        "2015). Poster Table 4 and Figure 1 state 'Allometrically scaled for",
        "a 26 kg individual' without naming FFM; 26 kg is the CHAPAS-4",
        "median body weight (Table 3), whose Al-Sallami FFM is ~21 kg.",
        "Exponents are not printed in the abstract or poster and are set to",
        "standard fixed values (0.75 on CL and Q, 1 on Vc and Vp)."
      ),
      source_name = "fat-free mass"
    ),
    FORM_FDC = list(
      description = "Fixed-dose-combination tablet indicator (1 = atazanavir/ritonavir 300/100 mg fixed-dose combination tablet, 0 = separate atazanavir and ritonavir tablets)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (300/100 mg ATV/r fixed-dose combination; the typical-value reference of poster Table 4)",
      notes = paste(
        "The FDC arm is the bioavailability reference (F = 1 fixed); non-FDC",
        "tablets enter as a deviation, F x (1 - 0.222) when FORM_FDC = 0",
        "(poster Table 4: -22.2%, 95% CI -16.0 to -33.7%; abstract reported",
        "-25.7% on CHAPAS-4 alone). Poster Table 4 footnote b: non-FDC",
        "includes children < 25 kg receiving 2 x 100 mg ATV with 3 x 25 mg",
        "(footnote typo prints 4 x 25 mg) or 100 mg RTV tablets, and >= 25 kg",
        "participants receiving 150 or 200 mg ATV (footnote typo prints 200",
        "or 100 mg) with 100 mg RTV tablets. Confounded with smaller body",
        "size and lower ritonavir dose in CHAPAS-4."
      ),
      source_name = "formulation (non-FDC)"
    ),
    CONMED_RIF = list(
      description = "Concomitant rifampicin co-administration indicator (1 = on rifampicin at full induction, 0 = no rifampicin)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no rifampicin; all observed data)",
      notes = paste(
        "Simulation-only covariate. No atazanavir concentrations were",
        "collected with rifampicin; effects are fixed adult-derived",
        "assumptions extrapolated from Kengo et al. (poster Methods and",
        "Table 4 footnote c). Combined with REGI_BID it selects clearance",
        "x3.12 and bioavailability -53% with once-daily ATV/r, or clearance",
        "x2.04 and unchanged bioavailability with twice-daily ATV/r."
      ),
      source_name = "RIF (simulation scenario)"
    ),
    REGI_BID = list(
      description = "ATV/r dosing-regimen indicator (1 = twice daily, 0 = once daily)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (once-daily ATV/r)",
      notes = paste(
        "Interaction-only use: REGI_BID has no main effect and only switches",
        "which rifampicin induction factor applies (x2.04 on CL and no",
        "bioavailability penalty when twice daily, versus x3.12 on CL and",
        "-53% on F when once daily). All observed data were once daily;",
        "REGI_BID = 1 with CONMED_RIF = 0 selects the reference parameters."
      ),
      source_name = "OD / BD (simulation scenario)"
    ),
    OCC = list(
      description = "Integer dosing-occasion index (1-6) multiplexing the between-occasion random effects",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Poster Table 4 reports between-occasion variability (BOV) on lag,",
        "ka and bioavailability without specifying the number of occasions.",
        "Six occasion slots (OCC 1-6) are carried, matching VirTUAL (three",
        "visits with home and clinic doses) and CHAPAS-4 (pre-dose home dose",
        "and observed PK-day dose), and aligning with vanDyk_2026_atazanavir.",
        "OCC values outside 1-6 receive no between-occasion deviation."
      ),
      source_name = "OCC"
    ),
    SELFADMIN = list(
      description = "Self-administered (not directly observed) dosing-occasion indicator (1 = dose taken unobserved, 0 = directly observed)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (directly observed dose)",
      notes = paste(
        "Variance-model role: multiplies the between-occasion eta on",
        "bioavailability by the fixed scaling factor 1.43 for unobserved",
        "doses (poster Table 4 'Scaling factor on BOV for unobserved dose",
        "(-fold change): 1.43 FIX'). Applied to the bioavailability occasion",
        "eta on the standard-deviation scale, matching vanDyk_2026_atazanavir.",
        "Set SELFADMIN = 0 to simulate supervised dosing."
      ),
      source_name = "unobserved dose"
    ),
    STUDY_VIRTUAL = list(
      description = "VirTUAL study indicator (1 = VirTUAL, 0 = CHAPAS-4)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CHAPAS-4)",
      notes = paste(
        "Selects only the fixed additive residual error, set to 20% of each",
        "study assay LLOQ (poster Methods and Table 4: CHAPAS-4 LLOQ 0.105",
        "mg/L -> 0.021 mg/L; VirTUAL LLOQ 0.0300 mg/L -> 0.006 mg/L). Has no",
        "effect on typical-value or IPRED simulations."
      ),
      source_name = "study"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Tested alongside fat-free mass for allometric scaling in abstract",
        "Methods; fat-free mass (21 kg reference) was reported in abstract",
        "Results. Poster Table 4 reports a 26 kg reference individual (the",
        "CHAPAS-4 median weight in Table 3, corresponding to ~21 kg FFM).",
        "Total body weight (27 kg reference) was later adopted in the final",
        "publication vanDyk_2026_atazanavir."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 71L,
    n_studies = 2L,
    n_observations = 518L,
    age_range = "3-18 years (median 11; CHAPAS-4 3-16 median 10, VirTUAL 12-18 median 16)",
    age_median = "11 years",
    weight_range = "15-85 kg (median 30; CHAPAS-4 15-64 median 26, VirTUAL 33-85 median 47)",
    weight_median = "30 kg",
    ffm_range = "12-49 kg (abstract: CHAPAS-4 median 21 [12-44] kg, n=59; VirTUAL median 39 [27-49] kg, n=9)",
    sex_female_pct = 45,
    disease_state = paste(
      "Children and adolescents with HIV receiving ritonavir-boosted",
      "atazanavir (ATV/r) for second-line antiretroviral therapy (CHAPAS-4)",
      "or routine clinical care (VirTUAL)."
    ),
    dose_range = paste(
      "Once-daily ATV/r: 300/100 mg FDC (56%, n=40), 200/75 mg non-FDC",
      "(34%, n=24), 200/100 mg non-FDC (<25 kg: 5.6%, n=4; >=25 kg: 1.4%,",
      "n=1), or 150/100 mg non-FDC (2.8%, n=2) by WHO weight band (poster",
      "Tables 1-3)."
    ),
    notes = paste(
      "Poster Table 3: CHAPAS-4 (ISRCTN22964075) N = 60 (32 male, 53%),",
      "intensive 24-h sampling 6 weeks after starting second-line ART;",
      "VirTUAL (NCT03923231) N = 11 (7 male, 64%), opportunistic sampling",
      "across three clinic visits; overall N = 71 (39 male, 55%; 45% female).",
      "Abstract reported an earlier interim cut (CHAPAS-4 N = 59, 488 obs;",
      "VirTUAL N = 9, 30 obs; total 518 obs). Poster joint fit used both",
      "datasets (NONMEM 7.5.1 FOCE-I, M7+ BLQ handling)."
    )
  )

  ini({
    # Joint CHAPAS-4 + VirTUAL estimates from poster Table 4 (95% CIs in
    # comments). Disposition values are allometrically scaled to a 26 kg
    # child (~21 kg FFM per abstract Results) on the 300/100 mg FDC without
    # rifampicin. F is fixed to 1, so CL, Vc, Q and Vp are apparent values.
    lcl <- log(4.69)
    label("Apparent clearance CL/F at 21 kg FFM (L/h)") # Poster Table 4 CL/F 4.69 (4.22-5.09)
    lvc <- log(40.6)
    label("Apparent central volume Vc/F at 21 kg FFM (L)") # Poster Table 4 Vc/F 40.6 (37.2-45.1)
    lq <- log(0.641)
    label("Apparent intercompartmental clearance Q/F at 21 kg FFM (L/h)") # Poster Table 4 Q/F 0.641 (0.522-0.817)
    lvp <- log(130)
    label("Apparent peripheral volume Vp/F at 21 kg FFM (L)") # Poster Table 4 Vp/F 130 (69.4-201)
    ltlag <- log(1.01)
    label("Absorption lag time (h)") # Poster Table 4 lag 1.01 (0.970-1.15)
    ld1 <- log(0.925)
    label("Duration of zero-order input into the depot, D1 (h)") # Poster Table 4 D1 0.925 (0.745-1.11)
    lka <- log(2.91)
    label("First-order absorption rate constant (1/h)") # Poster Table 4 ka 2.91 (2.09-3.08)
    lfdepot <- fixed(log(1))
    label("Oral bioavailability of the fixed-dose combination (fraction)") # Poster Table 4 F 1 FIX

    cov_fdc0_fdepot <- -0.222
    label("Change in F with separate (non-FDC) ATV and RTV tablets (fraction)") # Poster Table 4 non-FDC change in F -22.2% (-16.0 to -33.7)

    # Rifampicin induction, adult-derived simulation assumptions from Kengo
    # et al. (poster Methods and Table 4 footnote c); not estimated here.
    cov_rif_qd_cl <- fixed(3.12)
    label("Fold-change in CL with rifampicin and once-daily ATV/r (unitless)") # Poster Table 4 CL change due to rifampicin (OD) 3.12 FIX
    cov_rif_bid_cl <- fixed(2.04)
    label("Fold-change in CL with rifampicin and twice-daily ATV/r (unitless)") # Poster Table 4 CL change due to rifampicin (BD) 2.04 FIX
    cov_rif_qd_fdepot <- fixed(-0.53)
    label("Change in F with rifampicin and once-daily ATV/r (fraction)") # Poster Table 4 F change due to rifampicin (OD) -53.0% FIX

    cov_selfadmin_iov <- fixed(1.43)
    label("Multiplier on the between-occasion eta of F after an unobserved dose (unitless)") # Poster Table 4 scaling factor on BOV for unobserved dose 1.43 FIX

    # Standard allometric exponents; not printed in abstract or poster.
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL and Q; assumed (unitless)") # Standard allometric exponent, unstated in abstract/poster
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on Vc and Vp; assumed (unitless)") # Standard allometric exponent, unstated in abstract/poster

    # Log-normal variance conversion: omega^2 = log((CV/100)^2 + 1).
    etalcl ~ 0.0322358 # Poster Table 4 BSV CL 18.1% CV (15.9-23.4); log(0.181^2 + 1)

    # Between-occasion variability: one shared variance per parameter across
    # six occasion slots; slots 2-6 are pinned to slot 1. Poster Table 4
    # reports BOV on lag, ka and F (no BOV on D1).
    etaiov_tlag_1 ~ 0.354245 # Poster Table 4 BOV lag 65.2% CV (55.9-77.2); log(0.652^2 + 1)
    etaiov_tlag_2 ~ fixed(0.354245)
    etaiov_tlag_3 ~ fixed(0.354245)
    etaiov_tlag_4 ~ fixed(0.354245)
    etaiov_tlag_5 ~ fixed(0.354245)
    etaiov_tlag_6 ~ fixed(0.354245)
    etaiov_ka_1 ~ 1.16941 # Poster Table 4 BOV ka 149% CV (123-191); log(1.49^2 + 1)
    etaiov_ka_2 ~ fixed(1.16941)
    etaiov_ka_3 ~ fixed(1.16941)
    etaiov_ka_4 ~ fixed(1.16941)
    etaiov_ka_5 ~ fixed(1.16941)
    etaiov_ka_6 ~ fixed(1.16941)
    etaiov_fdepot_1 ~ 0.103369 # Poster Table 4 BOV F 33% CV (27.6-38.8); log(0.33^2 + 1)
    etaiov_fdepot_2 ~ fixed(0.103369)
    etaiov_fdepot_3 ~ fixed(0.103369)
    etaiov_fdepot_4 ~ fixed(0.103369)
    etaiov_fdepot_5 ~ fixed(0.103369)
    etaiov_fdepot_6 ~ fixed(0.103369)

    propSd <- 0.13
    label("Proportional residual error (fraction)") # Poster Table 4 proportional error 13% (10-15)
    addSd_chapas4 <- fixed(0.021)
    label("Additive residual error, CHAPAS-4 assay (mg/L)") # Poster Table 4 20% LLOQ FIX; Methods CHAPAS-4 LLOQ 0.105 mg/L
    addSd_virtual <- fixed(0.006)
    label("Additive residual error, VirTUAL assay (mg/L)") # Poster Table 4 20% LLOQ FIX; Methods VirTUAL LLOQ 0.0300 mg/L
  })

  model({
    # Occasion multiplexing of the between-occasion etas.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    iov_tlag <- oc1 * etaiov_tlag_1 + oc2 * etaiov_tlag_2 + oc3 * etaiov_tlag_3 +
      oc4 * etaiov_tlag_4 + oc5 * etaiov_tlag_5 + oc6 * etaiov_tlag_6
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3 +
      oc4 * etaiov_ka_4 + oc5 * etaiov_ka_5 + oc6 * etaiov_ka_6
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4 +
      oc5 * etaiov_fdepot_5 + oc6 * etaiov_fdepot_6

    # An unobserved dose inflates the bioavailability occasion eta.
    iov_scale_f <- 1 + (cov_selfadmin_iov - 1) * SELFADMIN

    # Rifampicin regimen factors; all collapse to 1 when CONMED_RIF = 0.
    rif_qd <- CONMED_RIF * (1 - REGI_BID)
    rif_bid <- CONMED_RIF * REGI_BID
    cl_rif <- 1 + (cov_rif_qd_cl - 1) * rif_qd + (cov_rif_bid_cl - 1) * rif_bid
    fdepot_rif <- 1 + cov_rif_qd_fdepot * rif_qd

    # Separate tablets lower bioavailability relative to the FDC reference.
    fdepot_form <- 1 + cov_fdc0_fdepot * (1 - FORM_FDC)

    cl <- exp(lcl + etalcl) * (FFM / 21)^cov_ffm_cl * cl_rif
    vc <- exp(lvc) * (FFM / 21)^cov_ffm_vc
    q <- exp(lq) * (FFM / 21)^cov_ffm_cl
    vp <- exp(lvp) * (FFM / 21)^cov_ffm_vc
    tlag <- exp(ltlag + iov_tlag)
    d1 <- exp(ld1)
    ka <- exp(lka + iov_ka)
    fdepot <- exp(lfdepot + iov_fdepot * iov_scale_f) * fdepot_form * fdepot_rif

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Doses enter the depot after the lag as a zero-order input lasting D1
    # (dose records need rate = -2 so rxode2 uses the modelled duration).
    alag(depot) <- tlag
    dur(depot) <- d1
    f(depot) <- fdepot

    Cc <- central / vc

    addSdLLOQ <- addSd_chapas4 * (1 - STUDY_VIRTUAL) + addSd_virtual * STUDY_VIRTUAL
    Cc ~ add(addSdLLOQ) + prop(propSd)
  })
}
