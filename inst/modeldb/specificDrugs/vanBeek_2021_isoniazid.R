vanBeek_2021_isoniazid <- function() {
  description <- paste(
    "Joint population PK model for oral isoniazid (INH) and its metabolite",
    "acetylisoniazid (AcINH) in adults with pulmonary tuberculosis pooled",
    "from seven studies in Tanzania, South Africa, Indonesia and the",
    "Netherlands (van Beek 2021), built for model-informed precision dosing.",
    "The dose passes through four transit compartments (all transfers at",
    "rate ka) into a well-stirred liver compartment (VH 1 L, hepatic plasma",
    "flow 49.5 L/h, fu 0.9, all fixed); from the liver INH returns to a",
    "two-compartment plasma disposition or is cleared by a NAT2 acetylation",
    "intrinsic clearance (forming AcINH) and a second, non-NAT2 intrinsic",
    "clearance. A two-class mixture on the acetylation clearance (fast",
    "32.7 L/h vs slow 4.31 L/h; 43.4% fast) is carried by the MIX_FAST_ELIM",
    "class column. AcINH has one compartment and first-order elimination.",
    "All clearances and volumes scale allometrically on fat-free mass",
    "(exponents 0.75 and 1, reference 45 kg). Proportional residual error",
    "on each analyte.",
    sep = " "
  )
  reference <- paste(
    "van Beek SW, ter Heine R, Alffenaar JWC, Magis-Escurra C, Aarnoutse RE,",
    "Svensson EM; Isoniazid Precision Dosing Group. A Model-Informed Method",
    "for the Purpose of Precision Dosing of Isoniazid in Pulmonary",
    "Tuberculosis. Clin Pharmacokinet. 2021;60(7):943-953.",
    "doi:10.1007/s40262-020-00971-2.",
    sep = " "
  )
  vignette <- "vanBeek_2021_isoniazid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of every clearance (CL, CLO, Q, CLM, QH;",
        "exponent 0.75) and volume (V, VP, VM, VH; exponent 1) term with",
        "reference 45 kg (ESM 3 $PK: FFM2 = FFM; FCL = (FFM2/45)**0.75,",
        "FV = (FFM2/45)**1). The size descriptor follows the control-stream",
        "column FFM. The paper text says instead that total body weight was",
        "used and that fat-free mass 'was not considered because height is",
        "not always readily available in TDM practice'; the paper does not",
        "say which FFM equation produced the column. A missing value was",
        "imputed as the 45 kg reference in the fit (IF(FFM.EQ.-99) FFM2 = 45).",
        "See the vignette.",
        sep = " "
      ),
      source_name = "FFM"
    ),
    MIX_FAST_ELIM = list(
      description = paste(
        "Mixture-model class indicator for NAT2 acetylator status:",
        "1 = fast acetylator (typical NAT2 intrinsic clearance 32.7 L/h at",
        "45 kg FFM), 0 = slow acetylator (4.31 L/h at 45 kg FFM)",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (slow acetylator)",
      notes = paste(
        "Not a measured covariate: NAT2 genotype was not determined in any",
        "included study, and the class is the latent subpopulation of a",
        "two-component NONMEM $MIX block (ESM 3: P(1) = THETA(8) for the",
        "fast class, MIXNUM = 1). Fast and intermediate acetylators were",
        "grouped because a trimodal mixture could not be estimated",
        "(Methods; Results). Table 2 'Proportion fast acetylators' = 0.434.",
        "For a virtual cohort draw MIX_FAST_ELIM ~ Bernoulli(0.434) per",
        "subject; for typical-value work simulate each class separately.",
        sep = " "
      ),
      source_name = "MIXNUM"
    )
  )

  covariatesDataExcluded <- list(
    FORM = list(
      description = "Isoniazid formulation",
      units = "(categorical)",
      type = "categorical",
      notes = "Tested; 'no effect could be identified' (Methods, Pharmacokinetic Model Development)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "isoniazid", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "isoniazid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "isoniazid", units = "mg", specimen = "not applicable", verified = TRUE),
    central_acinh = list(analyte = "acetylisoniazid", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 466L,
    n_studies = 7L,
    n_observations = "2546 isoniazid and 2236 acetylisoniazid concentrations (Table 1)",
    disease_state = "Pulmonary tuberculosis (all seven studies).",
    dose_range = paste(
      "Oral isoniazid as part of standard tuberculosis treatment in five",
      "clinical trials and two therapeutic-drug-monitoring (TDM) cohorts;",
      "the dose levels are not tabulated in the paper.",
      sep = " "
    ),
    regions = "Tanzania (4 studies), Tanzania and South Africa (1), Indonesia (1), the Netherlands (2 TDM cohorts)",
    notes = paste(
      "Studies: Semvua (n = 23), Tostmann (40), Burhan (180), Aarnoutse",
      "(62), Magis-Escurra (14), Boeree (97), van Beek (52) (Table 1).",
      "Four studies sampled intensively (9-11 samples over 0-24 h), three",
      "sparsely (1-3 samples). Age, weight and sex distributions are not",
      "reported. NAT2 genotype was not determined. Concentrations below the",
      "limit of quantification (6.0% INH, 10.9% AcINH) were handled with",
      "Beal's M6 method.",
      sep = " "
    )
  )

  ini({
    # Final estimates are Table 2; they equal the ESM 3 $THETA / $OMEGA /
    # $SIGMA values, which therefore hold the final rather than the initial
    # estimates. Typical values are at the 45 kg reference fat-free mass.

    # Absorption: dose -> 4 transit compartments -> liver, five first-order
    # transfers all at rate KA (ESM 3: K13 = K34 = K45 = K56 = K68 = KA;
    # Fig. 1 legend: KA = (number of transit compartments + 1) / MTT).
    lka <- log(5.42); label("Transit / absorption rate constant KA (1/h)") # Table 2 'Absorption constant, KA (/h)' = 5.42; ESM 3 THETA(3)

    # INH disposition
    lvc <- log(57.5); label("INH central volume V at 45 kg FFM (L)") # Table 2 'Central volume, V (L)' = 57.5; ESM 3 THETA(1)
    lvp <- log(18.7); label("INH peripheral volume VP at 45 kg FFM (L)") # Table 2 'Peripheral volume, VP (L)' = 18.7; ESM 3 THETA(4)
    lq <- log(2.48); label("INH inter-compartmental clearance Q at 45 kg FFM (L/h)") # Table 2 'Inter-compartmental clearance, Q (L/h)' = 2.48; ESM 3 THETA(5)

    # Hepatic intrinsic clearances. EH = (CL + CLO) * FU / ((CL + CLO) * FU
    # + QH) (ESM 3), so both are unbound intrinsic clearances; Results call
    # them 'intrinsic NAT2 clearance'. The slow class is the reference
    # (MIX_FAST_ELIM = 0); the fast class is reached through the log ratio.
    lclint <- log(4.31); label("NAT2 acetylation intrinsic clearance, slow acetylators, at 45 kg FFM (L/h)") # Table 2 'Slow acetylators, CLS' = 4.31; ESM 3 THETA(9)
    cov_mix_fast_elim_clint <- log(32.7 / 4.31); label("Log ratio of fast- to slow-acetylator NAT2 intrinsic clearance (unitless)") # Table 2 'Fast acetylators, CLF' = 32.7 and 'Slow acetylators, CLS' = 4.31; ESM 3 THETA(2), THETA(9)
    lclint_other <- log(12.1); label("Non-NAT2 intrinsic clearance CLO at 45 kg FFM (L/h)") # Table 2 'Other clearance pathways, CLO' = 12.1; ESM 3 THETA(10)

    # Well-stirred liver, all fixed (Results: 'The volume of the liver
    # compartment and hepatic plasma flow were fixed to 1 L and 49.5 L/h').
    lv_liver <- fixed(log(1)); label("Liver compartment volume VH at 45 kg FFM (L)") # Results; ESM 3 'VH = 1 * FV'
    lq_liver <- fixed(log(0.55 * 90)); label("Hepatic plasma flow QH at 45 kg FFM (L/h)") # Results '49.5 L/h'; ESM 3 'QH = 0.55 * 90 * FCL'
    fu <- fixed(0.9); label("Fraction of isoniazid unbound in plasma (fraction)") # ESM 3 'FU = 0.9'

    # Acetylisoniazid
    lvc_acinh <- log(39.2); label("AcINH central volume VM at 45 kg FFM (L)") # Table 2 'Central volume, VM (L)' = 39.2; ESM 3 THETA(6)
    lcl_acinh <- log(6.65); label("AcINH clearance CLM at 45 kg FFM (L/h)") # Table 2 'Clearance, CLM (L/h)' = 6.65; ESM 3 THETA(7)

    # Allometric scaling on fat-free mass, reference 45 kg (ESM 3 $PK).
    cov_ffm_cl <- fixed(0.75); label("Allometric exponent of fat-free mass on clearances and flows (unitless)") # Methods 'exponent of ... 0.75'; ESM 3 FCL = (FFM2/45)**0.75
    cov_ffm_vc <- fixed(1); label("Allometric exponent of fat-free mass on volumes (unitless)") # Methods 'exponent of 1'; ESM 3 FV = (FFM2/45)**1

    # IIV. Table 2 %CV = 100 * sqrt(omega^2) (sqrt(0.0697) = 0.264), so the
    # $OMEGA variances are used directly. ESM 3 $OMEGA order is V, KA,
    # F (0 FIX, unused), CLM, VM, then BLOCK(2) CL, CLO.
    etalvc ~ 0.0697 # Table 2 'IIV V (%CV)' = 26.4; ESM 3 $OMEGA 1
    etalka ~ 0.692 # Table 2 'IIV KA (%CV)' = 83.2; ESM 3 $OMEGA 2
    etalcl_acinh ~ 0.135 # Table 2 'IIV CLM (%CV)' = 36.7; ESM 3 $OMEGA 4
    etalvc_acinh ~ 0.0107 # Table 2 'IIV VM (%CV)' = 10.3; ESM 3 $OMEGA 5
    # One eta shared by the fast and slow NAT2 clearances (Table 2 footnote a),
    # correlated with the non-NAT2 clearance eta.
    etalclint + etalclint_other ~ c(
      0.331,
      0.0312, 0.144
    ) # Table 2 'IIV CLF/CLS' = 57.5 %CV, 'IIV CLO' = 37.9 %CV, correlation 0.143; ESM 3 $OMEGA BLOCK(2)

    # Residual error: proportional on each analyte (ESM 3 $ERROR
    # Y = IPRED + IPRED * ERR). The two proportional epsilons are correlated
    # (0.601); rxode2 cannot correlate residual errors across endpoints, so
    # they are independent here (see the vignette).
    propSd <- sqrt(0.141); label("Proportional residual error, isoniazid (fraction)") # Table 2 'Proportional error (%)' INH = 37.5; ESM 3 $SIGMA 1 = 0.141
    propSd_acinh <- sqrt(0.0544); label("Proportional residual error, acetylisoniazid (fraction)") # Table 2 'Proportional error (%)' AcINH = 23.3; ESM 3 $SIGMA 2 = 0.0544
  })
  model({
    # Molecular weights (g/mol) used to keep AcINH formation molar: one mg of
    # INH acetylated gives 179.18 / 137.14 mg of AcINH. The paper modelled
    # molar concentrations (Methods); the masses are from the molecular
    # formulas C6H7N3O and C8H9N3O2.
    mw_inh <- 137.14
    mw_acinh <- 179.18

    fcl <- (FFM / 45)^cov_ffm_cl
    fv <- (FFM / 45)^cov_ffm_vc

    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc) * fv
    vp <- exp(lvp) * fv
    q <- exp(lq) * fcl
    clint <- exp(lclint + cov_mix_fast_elim_clint * MIX_FAST_ELIM + etalclint) * fcl
    clint_other <- exp(lclint_other + etalclint_other) * fcl
    v_liver <- exp(lv_liver) * fv
    q_liver <- exp(lq_liver) * fcl
    vc_acinh <- exp(lvc_acinh + etalvc_acinh) * fv
    cl_acinh <- exp(lcl_acinh + etalcl_acinh) * fcl

    # Well-stirred liver as written in ESM 3. The total extraction ratio sets
    # the return flow to plasma; the acetylation route uses its own
    # extraction ratio, and the non-NAT2 route leaves the liver at CLO / VH.
    eh <- (clint + clint_other) * fu / ((clint + clint_other) * fu + q_liver)
    eh_acinh <- clint * fu / (clint * fu + q_liver)
    cl_form_acinh <- eh_acinh * q_liver

    kliver_central <- q_liver * (1 - eh) / v_liver
    kcentral_liver <- q_liver / vc
    kform_acinh <- cl_form_acinh / v_liver
    kliver_other <- clint_other / v_liver
    k12 <- q / vc
    k21 <- q / vp
    kel_acinh <- cl_acinh / vc_acinh

    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1
    d/dt(transit2) <- ka * transit1 - ka * transit2
    d/dt(transit3) <- ka * transit2 - ka * transit3
    d/dt(transit4) <- ka * transit3 - ka * transit4
    d/dt(liver) <- ka * transit4 + kcentral_liver * central -
      (kliver_central + kform_acinh + kliver_other) * liver
    d/dt(central) <- kliver_central * liver - kcentral_liver * central -
      k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_acinh) <- kform_acinh * liver * mw_acinh / mw_inh -
      kel_acinh * central_acinh

    Cc <- central / vc
    Cc_acinh <- central_acinh / vc_acinh

    Cc ~ prop(propSd)
    Cc_acinh ~ prop(propSd_acinh)
  })
}
