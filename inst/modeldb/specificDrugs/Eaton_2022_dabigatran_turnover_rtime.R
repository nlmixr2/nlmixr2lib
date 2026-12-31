Eaton_2022_dabigatran_turnover_rtime <- function() {
  description <- "Preclinical (rabbit). Integrated two-compartment IV pharmacokinetic plus indirect-response (turnover) pharmacodynamic model for dabigatran describing the thromboelastographic reaction time (R-time) in New Zealand White rabbits. The coagulation response turns over towards a plasma-concentration-driven sigmoid Emax set point. Parameters are allometrically standardised to a 70 kg body weight for cross-species comparison (Eaton 2022 Tables 1 and 3 and the supplementary NM-TRAN turnover control stream)."
  reference <- "Eaton MP, Nadtochiy SM, Stefanos T, LeMoine D, Anderson BJ. Delayed concentration effect models for dabigatran anticoagulation. Paediatr Anaesth. 2022;32(10):1113-1120. doi:10.1111/pan.14511"
  vignette <- "Eaton_2022_dabigatran"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")
  # Dabigatran doses into `central` (15 mg/kg IV). Declared explicitly because
  # buildModelDb()'s heuristic only recognises `depot` / `central`.
  dosing <- c("central")

  # `response` is a paper-mechanistic latent state holding the coagulation
  # response (R-time) itself, not a drug amount; it has no canonical
  # compartment role.
  paper_specific_compartments <- c("response")

  # Issue #482: what each ODE state holds. Verified against the supplementary
  # NM-TRAN turnover $MODEL / $DES (COMP(DIGAB), COMP(PERIPH), COMP(TRNOVR)).
  compartmentData <- list(
    central = list(analyte = "dabigatran", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dabigatran", units = "mg", specimen = "tissue", verified = TRUE),
    response = list(
      analyte = "thromboelastographic reaction time (coagulation response)",
      units = "min",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric size descriptor, reference weight 70 kg. Exponent 0.75 on CL and Q, 1 on Vc and Vp (Eaton 2022 Methods, 'Pharmacokinetics', Eq. 1), and -0.25 on kout -- the NM-TRAN control stream scales the turnover HALF-TIME TRNOVR by FSZT = (WT/70)^0.25, which is the same as scaling kout by (WT/70)^-0.25. Rabbit body weights were 4-4.5 kg (Methods); the 70 kg standard is a reporting convention, not a studied weight.",
      source_name = "WT"
    )
  )

  population <- list(
    species = "rabbit (New Zealand White)",
    n_subjects = 10L, # Eaton 2022 Methods, 'Animals and materials': ten male rabbits
    n_studies = 1L, # Single-centre study, University of Rochester
    age_range = "not reported", # Not stated in Eaton 2022
    weight_range = "4-4.5 kg", # Eaton 2022 Methods, 'Animals and materials'
    sex_female_pct = 0, # Eaton 2022 Methods: ten MALE rabbits
    race_ethnicity = NULL, # Not applicable (animal study)
    disease_state = "Healthy New Zealand White rabbits; the study models dabigatran anticoagulation to inform cardiopulmonary-bypass dosing. No bypass was run during the PKPD study itself.",
    dose_range = "Dabigatran 15 mg/kg IV, injected manually over 15 s at time 0 (a novel intravenous preparation).",
    regions = "USA (University of Rochester Medical Center).",
    n_observations = "Plasma dabigatran, activated clotting time and thromboelastographic R-time at baseline and 5, 15, 30, 60, 120, 180, 300 and 420 min (Eaton 2022 Methods).",
    notes = "Demographics from Eaton 2022 Methods ('Animals and materials'). Parameter estimates were obtained in NONMEM 7.4 (ADVAN6, FOCE with INTERACTION) using a sequential PPP&D approach; the full control stream is reproduced in the article's Supplementary NM-TRAN Code. The paper reports that the R-time turnover model showed some deviation from data near 1 h, and that the effect-compartment model fit slightly better."
  )

  ini({
    # -----------------------------------------------------------------
    # Dabigatran pharmacokinetics -- standardised to a 70 kg body weight
    # (Eaton 2022 Table 1). Shared with the effect-compartment models.
    # -----------------------------------------------------------------
    lcl <- log(0.135); label("Clearance standardised to 70 kg (L/min)")                     # Eaton 2022 Table 1: CLstd = 0.135 L/min/70 kg (95% CI 0.109-0.157)
    lvc <- log(12.3);  label("Central volume of distribution standardised to 70 kg (L)")    # Eaton 2022 Table 1: V1std = 12.3 L/70 kg (95% CI 11.4-12.4)
    lq  <- log(0.33);  label("Intercompartmental clearance standardised to 70 kg (L/min)")  # Eaton 2022 Table 1: Qstd = 0.33 L/min/70 kg (95% CI 0.291-0.349)
    lvp <- log(30.1);  label("Peripheral volume of distribution standardised to 70 kg (L)") # Eaton 2022 Table 1: V2std = 30.1 L/70 kg (95% CI 25.9-38.7)

    cov_wt_cl_q  <- fixed(0.75); label("Shared allometric exponent on CL and Q (unitless)")  # Eaton 2022 Methods Eq. 1; supplement FSZCL = (WT/70)**0.75
    cov_wt_vc_vp <- fixed(1);    label("Shared allometric exponent on Vc and Vp (unitless)") # Eaton 2022 Methods Eq. 1; supplement FSZV = WT/70

    # -----------------------------------------------------------------
    # Dabigatran pharmacodynamics -- indirect response (turnover) model
    # (Eaton 2022 Table 3, turnover columns; Figure 1 lower panel). The
    # measured R-time turns over with first-order rate kout = ln(2)/TRNOVR
    # towards a plasma-concentration-driven set point
    # PD = E0 + Emax*Cp^N/(Cp50^N + Cp^N):  dR/dt = kout*(PD - R), R(0) = E0.
    #
    # Reconstruction note: the supplementary NM-TRAN turnover $DES drives the
    # sigmoid from the turnover state itself (DCOF = A(3)), which makes the
    # response drug-independent and cannot reproduce the paper's Figure 3. The
    # paper's own PD equation writes Cp50 (the PLASMA concentration producing
    # half-maximal effect), so the set point is driven by the plasma
    # concentration Cc here -- the minimal correction to the published code,
    # recorded in the vignette's "Assumptions and deviations" section.
    # -----------------------------------------------------------------
    le0   <- fixed(log(0.4)); label("Baseline thromboelastographic R-time in the absence of drug (min)") # Eaton 2022 Table 3: E0 = 0.4 min FIX (turnover model)
    lemax <- fixed(log(34));  label("Maximum drug-attributable increase in R-time (min)")                # Eaton 2022 Table 3: Emax = 34 min FIX (turnover model)
    lec50 <- log(47.6);       label("Plasma concentration producing half of Emax (mg/L)")                # Eaton 2022 Table 3: Cp50 = 47.6 mg/L (turnover model)
    hill  <- 0.917;           label("Hill coefficient of the concentration-response curve (unitless)")   # Eaton 2022 Table 3: N = 0.917 (turnover model); supplement HILL = THETA (natural scale)

    lkout     <- log(log(2) / 1.38); label("Turnover first-order rate constant kout (1/min)") # Eaton 2022 Table 3: TRNOVR = 1.38 min (turnover model) -> kout = ln(2)/1.38
    cov_wt_kout <- fixed(-0.25);       label("Allometric exponent on kout (unitless)")          # supplement: FSZT = (WT/70)**0.25 applied to TRNOVR, i.e. -0.25 on kout

    # -----------------------------------------------------------------
    # Between-subject variability (omega^2 = (%BSV/100)^2; see the ACT
    # effect-compartment model for the convention and the diagonal-only note).
    # E0, Emax and the Hill coefficient carry no BSV (supplement $OMEGA 0 FIX).
    # -----------------------------------------------------------------
    etalcl   ~ 0.061009        # Eaton 2022 Table 1: %BSV CL   = 24.7 -> 0.247^2
    etalvc   ~ 0.015129        # Eaton 2022 Table 1: %BSV V1   = 12.3 -> 0.123^2
    etalq    ~ 0.006084        # Eaton 2022 Table 1: %BSV Q    = 7.8  -> 0.078^2
    etalvp   ~ fixed(0.01)     # Eaton 2022 Table 1: %BSV V2   = 10   -> 0.10^2; supplement $OMEGA BLOCK(4) carries PPVV2 as FIX
    etalec50 ~ 0.068644        # Eaton 2022 Table 3: %BSV Cp50  = 26.2 -> 0.262^2 (turnover model)
    etalkout ~ 0.014884        # Eaton 2022 Table 3: %BSV TRNOVR = 12.2 -> 0.122^2 (variance of log kout = variance of log TRNOVR)

    # -----------------------------------------------------------------
    # Residual unidentified variability. In the turnover $ERROR the PD
    # proportional term scales with the response prediction itself
    # (PROPD = COF*RUV_CVPD, Y = COF), so it maps directly onto prop() here.
    # Proportional RUV is a fraction (the "(%)" column / 100).
    # -----------------------------------------------------------------
    addSd  <- 1.31;  label("Additive residual error on dabigatran concentration (mg/L)")         # Eaton 2022 Table 1: RUVADD = 1.31 mg/L (95% CI 0.05-1.48)
    propSd <- 0.009; label("Proportional residual error on dabigatran concentration (fraction)") # Eaton 2022 Table 1: RUVPROP = 0.9% (95% CI 0.02-9%)

    addSd_Rtime  <- 0.09;  label("Additive residual error on R-time (min)")                       # Eaton 2022 Table 3: RUVADD = 0.09 min (turnover model)
    propSd_Rtime <- 0.193; label("Proportional residual error on R-time (fraction)")              # Eaton 2022 Table 3: RUVPROP = 19.3% (turnover model)
  })
  model({
    # 1. Individual parameters, allometrically scaled to the 70 kg standard.
    cl   <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    q    <- exp(lq + etalq) * (WT / 70)^cov_wt_cl_q
    vc   <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    vp   <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp
    kout <- exp(lkout + etalkout) * (WT / 70)^cov_wt_kout

    e0   <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)

    # 2. Two-compartment dabigatran disposition (supplement $DES).
    d/dt(central)     <- q * (peripheral1 / vp) - (cl + q) * (central / vc)
    d/dt(peripheral1) <- q * (central / vc) - q * (peripheral1 / vp)
    Cc                <- central / vc

    # 3. Indirect-response turnover of the coagulation response towards a
    #    plasma-concentration-driven set point (see the ini() reconstruction
    #    note). The guard keeps Cc^N finite for the below-1 Hill coefficient.
    cstim <- max(Cc, 1e-10)
    pdset <- e0 + emax * cstim^hill / (ec50^hill + cstim^hill)
    d/dt(response) <- kout * pdset - kout * response
    response(0)    <- e0
    Rtime          <- response

    # 4. Residual error. PK: combined additive + proportional. PD: combined
    #    additive + proportional (turnover proportional scales with the
    #    prediction, so prop() reproduces the $ERROR structure).
    Cc    ~ add(addSd) + prop(propSd)
    Rtime ~ add(addSd_Rtime) + prop(propSd_Rtime)
  })
}
