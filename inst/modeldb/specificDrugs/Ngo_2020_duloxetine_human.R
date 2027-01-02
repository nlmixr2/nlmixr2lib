Ngo_2020_duloxetine_human <- function() {
  description <- "Joint one-compartment parent-plus-metabolite population PK model for duloxetine (DLX) and its major metabolite 4-hydroxy duloxetine (4-HD) in humans, with a propolis (PPL) drug-drug-interaction covariate (Ngo 2020). Parameters were NOT fitted to human data: the structural model and the propolis effects come from a rat popPK fit (Ngo 2020, the sibling model Ngo_2020_duloxetine_rat) and were extrapolated to a 70 kg human by simple allometry with exponent 1.00 for the volumes (Vp/Fp, Vm/Fm) and by liver-blood-flow (LBF) scaling for the clearances (CLp, CLpm, CLm) following Ward and Smith, with LBF 85 (rat) and 21 (human) mL/min/kg; the absorption rate constant Ka was predicted from the Ka-Ke-Tmax relationship using a literature human Tmax, and a 2 h absorption lag (Tlag) was added for the enteric-coated formulation (FDA Cymbalta label). The propolis effects, the inter-individual variability and the residual error were assumed identical to the rat fit. DLX is absorbed first-order from a single depot that splits by a pre-systemic first-pass conversion fraction Fpm (a fraction 1 - Fpm to DLX central, the fraction Fpm converted pre-systemically to 4-HD); in the systemic circulation DLX is cleared non-metabolically (CLp) and by conversion to 4-HD (CLpm), and 4-HD is eliminated with apparent clearance CLm/Fm. Propolis, a CYP1A2 inhibitor, reduces both conversion routes through Michaelis-Menten / Imax terms in the co-administered propolis dose (mg/kg). Simulating DLX 40 or 60 mg once or twice daily with 0, 5000 or 15,000 mg/day propolis reproduces the paper's predicted interaction: at the highest propolis dose DLX AUCss rises 28.0% and Cmax,ss 20.2% (once daily) or 24.6% (twice daily), and a single 40 or 60 mg dose gives Cmax 12.9 or 19.4 ng/mL and AUC0-t 294 or 441 h*ng/mL (Ngo 2020 Table 4)."
  reference <- "Ngo TL, Lee C-H, Han N, Back H-M, Rhee S-J, Noh K, Yun H-Y, Kang W, Chae J-W. Application of an Inter-Species Extrapolation Method for the Prediction of Drug Interactions between Propolis and Duloxetine in Humans. Int J Mol Sci. 2020;21(5):1862. doi:10.3390/ijms21051862 (Table 3, Table 4, Figures 5-6, Equations 1-5, 10-14 and Sections 2.4-2.5, 4.5-4.6). The underlying rat popPK estimates (Table 2) are extracted in the sibling model Ngo_2020_duloxetine_rat. The interspecies clearance scaling follows Ward KW, Smith BR. A comprehensive quantitative and qualitative evaluation of extrapolation of intravenous pharmacokinetic parameters from rat, dog, and monkey to humans. Drug Metab Dispos. 2004 (liver-blood-flow method, reference [27] of Ngo 2020); the 2 h absorption lag is from the FDA Cymbalta (duloxetine hydrochloride) product information (reference [17])."
  vignette <- "Ngo_2020_duloxetine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    DOSE_PROPOLIS_MGKG = list(
      description = "Co-administered propolis (PPL) dose on the current dose record, expressed as the equivalent amount of natural propolis normalised to body weight (mg/kg). The clinical daily regimens of 0, 5000 and 15,000 mg/day enter as 0, 71.43 and 214.29 mg/kg after dividing by the 70 kg reference body weight.",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed over each simulated regimen. Drives the two Michaelis-Menten / Imax inhibition terms (Ngo 2020 Equations 1-2), assumed species-invariant: on the systemic formation clearance CLpm (imax_cl_met = 1.00, ed50_cl_met = 276 mg/kg) and on the pre-systemic conversion fraction Fpm (imax_fm = 0.147, ed50_fm = 538 mg/kg). The ID50 values are in mg/kg (rat units), so the human daily propolis dose must be divided by 70 kg before it enters the model; supplying 5000 or 15,000 directly would under-predict the interaction by a factor of 70. One propolis capsule holds up to 500 mg dry extract equivalent to up to 5000 mg fresh natural propolis; the recommended regimen is one to three capsules daily (Ngo 2020 Discussion).",
      source_name = "Dose PPL (the equivalent amount of natural propolis, mg/day divided by 70 kg to mg/kg)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "duloxetine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "duloxetine", units = "mg", specimen = "plasma", verified = TRUE),
    central_4oh = list(analyte = "4-hydroxy duloxetine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1000L,
    n_studies = 1L,
    weight_median = "70 kg (assumed reference human body weight for the allometric and LBF extrapolation; Ngo 2020 Section 4.5)",
    disease_state = "Simulated healthy adults. No human subjects were studied: the cohort is a Monte-Carlo simulation from the extrapolated typical values and the rat-derived IIV (Ngo 2020 Sections 2.4-2.5, 4.6).",
    dose_range = "DLX 40 or 60 mg orally, once or twice daily, with or without co-administered propolis at 0, 5000 or 15,000 mg/day (Ngo 2020 Section 4.6). 60 mg/day is the recommended DLX dose for major depressive disorder and neuropathic pain; 40 mg twice daily is used for stress urinary incontinence, with up to 120 mg/day on dose adjustment.",
    regions = "Not applicable (simulation). The underlying rat study was conducted at Chungnam National University, Daejeon, Republic of Korea.",
    notes = "PARAMETER PROVENANCE: this model was never fitted to human concentration data. Disposition parameters are the rat estimates of Ngo_2020_duloxetine_rat carried through interspecies scaling (Ngo 2020 Table 3): volumes by simple allometry with exponent 1.00 and BW_human / BW_rat, clearances by liver-blood-flow scaling with LBF_human / LBF_rat = 21 / 85 mL/min/kg, both then taken to the 70 kg human. The absorption rate constant Ka = 0.687 1/h was predicted from Tmax = 4 h (literature) and the extrapolated elimination rate via Tmax = (ln Ka - ln Ke)/(Ka - Ke) (Ngo 2020 Equations 4, 13); a 2 h absorption lag from the enteric-coated formulation is added (FDA Cymbalta label). The propolis effects, IIV and residual error are assumed identical to the rat fit (Ngo 2020 Section 4.6). The extrapolation was judged successful against published human DLX PK (apparent clearance about 136 L/h and volume about 2487 L after converting from the post-first-pass values 55.9 L/h and 1022 L; literature apparent plasma clearance 33-261 L/h, volume about 1640 L; Ngo 2020 Discussion)."
  )

  ini({
    # ====================================================================
    # Structural PK parameters -- Ngo 2020 Table 3, extrapolated to a 70 kg
    # human from the rat fit (Table 2). None were fitted to human data:
    #   Volumes, simple allometry (exponent 1.00), BW_human / BW_rat:
    #     Vp/Fp : 14.6 L/kg * 70 kg                    = 1022 L
    #     Vm/Fm : 84.2 L/kg * 70 kg                    = 5894 L
    #   Clearances, liver-blood-flow scaling (Ward and Smith), LBF 21/85
    #   mL/min/kg, then to 70 kg:
    #     CLp   : 1.97 L/h/kg * (21/85) * 70 kg        =  34.1 L/h
    #     CLpm  : 1.26 L/h/kg * (21/85) * 70 kg        =  21.8 L/h
    #     CLm   : 12.3 L/h/kg * (21/85) * 70 kg        =  212  L/h
    # The estimates are therefore absolute (already scaled to 70 kg); there
    # is no WT multiplier in this model, unlike the rat sibling.
    # ====================================================================
    lka <- log(0.687)
    label("First-order absorption rate constant Ka of DLX (1/h)")  # Ngo 2020 Table 3: Ka = 0.687 1/h, predicted from Tmax = 4 h and Ke via Eq. 4 (the Discussion text rounds it to 0.697; the Table value is self-consistent with Ke = 0.0547 and Tmax = 4 h -- see vignette Errata)
    ltlag <- fixed(log(2))
    label("Absorption lag time Tlag of the enteric-coated DLX formulation (h)")  # Ngo 2020 Discussion: median 2 h lag before absorption begins, from the FDA Cymbalta label [17]
    lcl_nonmet <- log(34.1)
    label("Apparent non-metabolic DLX clearance CLp/Fp (all routes except conversion to 4-HD) (L/h)")  # Ngo 2020 Table 3: CLp/Fp = 34.1 L/h (from rat 1.97 L/h/kg by LBF scaling)
    lcl_met <- log(21.8)
    label("Apparent systemic metabolic-formation clearance CLpm/Fp (DLX converted to 4-HD) without propolis (L/h)")  # Ngo 2020 Table 3: CLpm/Fp = 21.8 L/h (from rat 1.26 L/h/kg by LBF scaling)
    lvc <- log(1022)
    label("Apparent DLX central volume of distribution Vp/Fp (L)")  # Ngo 2020 Table 3: Vp/Fp = 1022 L (from rat 14.6 L/kg by simple allometry)
    lcl_4oh <- log(212)
    label("Apparent 4-HD clearance CLm/Fm (L/h)")  # Ngo 2020 Table 3: CLm/Fm = 212 L/h (from rat 12.3 L/h/kg by LBF scaling)
    lvc_4oh <- log(5894)
    label("Apparent 4-HD volume of distribution Vm/Fm (L)")  # Ngo 2020 Table 3: Vm/Fm = 5894 L (from rat 84.2 L/kg by simple allometry; printed as a second 'CLm/Fm' row in Table 3)
    lfm <- log(0.589)
    label("Pre-systemic first-pass conversion fraction Fpm of DLX to 4-HD at the depot, without propolis (unitless)")  # Ngo 2020 Table 2: Fpm = 0.589, assumed species-invariant

    # ====================================================================
    # Propolis drug-drug-interaction parameters (Ngo 2020 Equations 1-2),
    # assumed identical in humans and rats (Ngo 2020 Section 4.6). The
    # co-administered propolis dose enters in mg/kg (daily mg / 70 kg).
    #   CLpm = TVCLpm * (1 - imax_cl_met * Dose / (Dose + ed50_cl_met))
    #   Fpm  = TVFpm  * (1 - imax_fm     * Dose / (Dose + ed50_fm))
    # ====================================================================
    imax_cl_met <- fixed(1.00)
    label("Maximum fractional inhibition by propolis of the systemic formation clearance CLpm (unitless)")  # Ngo 2020 Table 2: Emax_CLpm = 1.00; blank RSE and bootstrap 95% CI [1.00, 1.00] indicate it was held constant
    led50_cl_met <- log(276)
    label("Propolis dose giving half-maximal inhibition of CLpm (mg/kg)")  # Ngo 2020 Table 2: IC50_CLpm = 276 mg/kg, RSE 77.2%
    imax_fm <- 0.147
    label("Maximum fractional inhibition by propolis of the pre-systemic conversion fraction Fpm (unitless)")  # Ngo 2020 Table 2: Emax_Fpm = 0.147, RSE 85.7%
    led50_fm <- log(538)
    label("Propolis dose giving half-maximal inhibition of Fpm (mg/kg)")  # Ngo 2020 Table 2: IC50_Fpm = 538 mg/kg, RSE 358%

    # ====================================================================
    # Inter-individual variability and residual error, assumed identical to
    # the rat fit (Ngo 2020 Section 4.6). Only CLp carries IIV, 7.90% CV,
    # converted to the log-scale variance by omega^2 = log(CV^2 + 1).
    # ====================================================================
    etalcl_nonmet ~ log(0.0790^2 + 1)  # Ngo 2020 Table 2: IIV CLp = 7.90% CV -> omega^2 = 0.006222

    propSd <- 0.199
    label("Proportional residual error on plasma DLX concentration (fraction)")  # Ngo 2020 Table 2: Prop_p (DLX) = 19.9%
    propSd_4oh <- 0.240
    label("Proportional residual error on plasma 4-HD concentration (fraction)")  # Ngo 2020 Table 2: Prop_m (4-HD) = 24.0%
  })

  model({
    # ====================================================================
    # Individual PK parameters. Human estimates are absolute (already
    # scaled to 70 kg), so no WT multiplier appears. Only CLp carries IIV.
    # ====================================================================
    cl_nonmet <- exp(lcl_nonmet + etalcl_nonmet)
    cl_met0 <- exp(lcl_met)
    vc <- exp(lvc)
    cl_4oh <- exp(lcl_4oh)
    vc_4oh <- exp(lvc_4oh)
    ka <- exp(lka)
    tlag <- exp(ltlag)
    fm0 <- exp(lfm)
    ed50_cl_met <- exp(led50_cl_met)
    ed50_fm <- exp(led50_fm)

    # Propolis Michaelis-Menten / Imax inhibition of both conversion
    # routes (Ngo 2020 Equations 1-2); DOSE_PROPOLIS_MGKG is the
    # co-administered propolis dose in mg/kg (daily mg / 70 kg).
    cl_met <- cl_met0 *
      (1 - imax_cl_met * DOSE_PROPOLIS_MGKG / (DOSE_PROPOLIS_MGKG + ed50_cl_met))
    fm <- fm0 *
      (1 - imax_fm * DOSE_PROPOLIS_MGKG / (DOSE_PROPOLIS_MGKG + ed50_fm))

    # ====================================================================
    # Joint one-compartment DLX + 4-HD disposition (Ngo 2020 Figure 1).
    # The oral DLX dose enters the depot after a 2 h enteric-coating lag
    # and is absorbed first-order. At absorption the depot flux splits: the
    # fraction 1 - Fpm reaches the DLX central compartment and the fraction
    # Fpm is converted pre-systemically to 4-HD (first-pass metabolism). In
    # the systemic circulation DLX is cleared non-metabolically (CLp) and
    # by conversion to 4-HD (CLpm); the conversion flux feeds the 4-HD
    # compartment, which is eliminated with clearance CLm.
    # ====================================================================
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot * (1 - fm) - (cl_nonmet + cl_met) / vc * central
    d/dt(central_4oh) <- ka * depot * fm + cl_met / vc * central -
      cl_4oh / vc_4oh * central_4oh

    alag(depot) <- tlag

    # Doses are in mg and volumes in L, so central / vc is mg/L = ug/mL;
    # the factor 1000 converts to the ng/mL units of the reported
    # concentrations, Cmax and AUC.
    Cc <- central / vc * 1000
    Cc_4oh <- central_4oh / vc_4oh * 1000

    Cc ~ prop(propSd)
    Cc_4oh ~ prop(propSd_4oh)
  })
}
