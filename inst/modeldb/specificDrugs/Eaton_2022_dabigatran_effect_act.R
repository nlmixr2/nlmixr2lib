Eaton_2022_dabigatran_effect_act <- function() {
  description <- "Preclinical (rabbit). Integrated two-compartment IV pharmacokinetic plus effect-compartment sigmoid Emax pharmacodynamic model for dabigatran describing the activated clotting time (ACT) in New Zealand White rabbits. Parameters are allometrically standardised to a 70 kg body weight for cross-species comparison (Eaton 2022 Tables 1-2 and the supplementary NM-TRAN effect-compartment control stream)."
  reference <- "Eaton MP, Nadtochiy SM, Stefanos T, LeMoine D, Anderson BJ. Delayed concentration effect models for dabigatran anticoagulation. Paediatr Anaesth. 2022;32(10):1113-1120. doi:10.1111/pan.14511"
  vignette <- "Eaton_2022_dabigatran"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")
  # Dabigatran doses into `central` (15 mg/kg IV). Declared explicitly because
  # buildModelDb()'s heuristic only recognises `depot` / `central`.
  dosing <- c("central")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Verified against the supplementary NM-TRAN $MODEL /
  # $DES / $ERROR blocks (COMP(DIGAB), COMP(PERIPH), COMP(EFFECT); S1 = V1 and
  # S2 = V2, so states 1-2 are amounts, while state 3 is scaled by the NONMEM
  # default S3 = 1 and is therefore already a concentration).
  compartmentData <- list(
    central = list(analyte = "dabigatran", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dabigatran", units = "mg", specimen = "tissue", verified = TRUE),
    effect = list(analyte = "dabigatran", units = "mg/L", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric size descriptor, reference weight 70 kg. Exponent 0.75 on CL and Q, 1 on Vc and Vp (Eaton 2022 Methods, 'Pharmacokinetics', Eq. 1), and -0.25 on ke0 -- the NM-TRAN control stream scales the equilibration HALF-TIME T1/2keo by FSZT = (WT/70)^0.25, which is the same as scaling ke0 by (WT/70)^-0.25. Rabbit body weights were 4-4.5 kg (Methods); the 70 kg standard is a reporting convention, not a studied weight.",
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
    notes = "Demographics from Eaton 2022 Methods ('Animals and materials'). Parameter estimates were obtained in NONMEM 7.4 (ADVAN6, FOCE with INTERACTION) using a sequential PPP&D approach for the pharmacodynamic parameters; the full control stream is reproduced in the article's Supplementary NM-TRAN Code."
  )

  ini({
    # -----------------------------------------------------------------
    # Dabigatran pharmacokinetics -- standardised to a 70 kg body weight
    # (Eaton 2022 Table 1, 'Standardized dabigatran population
    # pharmacokinetic parameter estimates').
    # -----------------------------------------------------------------
    lcl <- log(0.135); label("Clearance standardised to 70 kg (L/min)")                     # Eaton 2022 Table 1: CLstd = 0.135 L/min/70 kg (95% CI 0.109-0.157)
    lvc <- log(12.3);  label("Central volume of distribution standardised to 70 kg (L)")    # Eaton 2022 Table 1: V1std = 12.3 L/70 kg (95% CI 11.4-12.4)
    lq  <- log(0.33);  label("Intercompartmental clearance standardised to 70 kg (L/min)")  # Eaton 2022 Table 1: Qstd = 0.33 L/min/70 kg (95% CI 0.291-0.349)
    lvp <- log(30.1);  label("Peripheral volume of distribution standardised to 70 kg (L)") # Eaton 2022 Table 1: V2std = 30.1 L/70 kg (95% CI 25.9-38.7)

    # Allometric exponents, reference weight 70 kg. Eaton 2022 Methods
    # ('Pharmacokinetics', Eq. 1): Pi = PSTD*(Wi/WSTD)^EXP with "The EXP
    # exponent was 0.75 for clearance and 1 for distribution volumes".
    # Supplement $PK: FSZV = WT/70, FSZCL = FSZV**0.75, applied as
    # CL = FSZCL*CL, Q = FSZCL*Q, V1 = FSZV*V1, V2 = FSZV*V2.
    cov_wt_cl_q  <- fixed(0.75); label("Shared allometric exponent on CL and Q (unitless)")  # Eaton 2022 Methods Eq. 1; supplement FSZCL = (WT/70)**0.75
    cov_wt_vc_vp <- fixed(1);    label("Shared allometric exponent on Vc and Vp (unitless)") # Eaton 2022 Methods Eq. 1; supplement FSZV = WT/70

    # -----------------------------------------------------------------
    # Dabigatran pharmacodynamics -- sigmoid Emax on ACT driven by the
    # effect-site concentration (Eaton 2022 Table 2, effect-compartment
    # model; Effect = E0 + Emax*Ce^N/(Ce50^N + Ce^N)).
    # -----------------------------------------------------------------
    le0   <- fixed(log(100)); label("Baseline activated clotting time in the absence of drug (s)")       # Eaton 2022 Table 2: E0 = 100 s FIX
    lemax <- fixed(log(899)); label("Maximum drug-attributable increase in activated clotting time (s)") # Eaton 2022 Table 2: Emax = 899 s FIX
    lec50 <- log(20.1);       label("Effect-site concentration producing half of Emax (mg/L)")           # Eaton 2022 Table 2: Ce50 = 20.1 mg/L (95% CI 19.7-22.6)
    hill  <- 0.66;            label("Hill coefficient of the concentration-response curve (unitless)")   # Eaton 2022 Table 2: N = 0.66 (95% CI 0.58-0.77); supplement HILL = THETA (natural scale), CE**HILL

    # Plasma / effect-site equilibration. The paper reports the half-time
    # T1/2keo = 1.4 min (Table 2); ke0 = ln(2)/T1/2keo. The supplementary
    # control stream computes exactly this (TEQ then KEQ = LN2/TEQ) and scales
    # the HALF-TIME allometrically by FSZT = (WT/70)**0.25, which is an
    # exponent of -0.25 on ke0 itself.
    lke0     <- log(log(2) / 1.4); label("Effect-compartment equilibration rate constant ke0 (1/min)") # Eaton 2022 Table 2: T1/2keo = 1.4 min (95% CI 0.74-1.79) -> ke0 = ln(2)/1.4
    cov_wt_ke0 <- fixed(-0.25);      label("Allometric exponent on ke0 (unitless)")                      # supplement: FSZT = (WT/70)**0.25 applied to T1/2keo, i.e. -0.25 on ke0

    # -----------------------------------------------------------------
    # Between-subject variability. Eaton 2022 reports %BSV in Tables 1-2;
    # omega^2 = (%BSV/100)^2 is used (the approximate-CV convention the
    # supplement's $OMEGA initial estimates confirm: PK %BSV CL 24.7 ->
    # 0.0610 vs supplement 0.0612, Q 7.8 -> 0.00608 vs 0.0062). The authors
    # fit OMEGA BLOCK(4) on PK and BLOCK(2) on C50/T1/2keo, but no final
    # off-diagonal estimates are published, so only the diagonals are encoded
    # -- see the vignette's "Assumptions and deviations" section. E0, Emax and
    # the Hill coefficient carry no BSV (supplement $OMEGA ... 0 FIX).
    # -----------------------------------------------------------------
    etalcl   ~ 0.061009        # Eaton 2022 Table 1: %BSV CL   = 24.7 -> 0.247^2
    etalvc   ~ 0.015129        # Eaton 2022 Table 1: %BSV V1   = 12.3 -> 0.123^2
    etalq    ~ 0.006084        # Eaton 2022 Table 1: %BSV Q    = 7.8  -> 0.078^2
    etalvp   ~ fixed(0.01)     # Eaton 2022 Table 1: %BSV V2   = 10   -> 0.10^2; supplement $OMEGA BLOCK(4) carries PPVV2 as FIX
    etalec50 ~ 0.000049        # Eaton 2022 Table 2: %BSV Ce50 = 0.7  -> 0.007^2
    etalke0  ~ 0.026244        # Eaton 2022 Table 2: %BSV T1/2keo = 16.2 -> 0.162^2 (variance of log ke0 = variance of log T1/2keo)

    # -----------------------------------------------------------------
    # Residual unidentified variability. The supplementary $ERROR block builds
    # a combined SD as SQRT((PROP*PROP)+(ADD*ADD)) against a $SIGMA fixed to 1,
    # which is nlmixr2's default combined2 parameterisation for add() + prop().
    # Both tables print the proportional RUV under a "(%)" header, so the
    # fraction is that number / 100.
    #
    # The PK proportional term scales with the predicted plasma concentration
    # (supplement $ERROR: PROPP = CP*RUV_CVCP), so it maps directly onto prop().
    # The effect-compartment PD proportional term, however, scales with the
    # effect-site CONCENTRATION rather than with the predicted ACT (supplement
    # $ERROR: PROPD = CE*RUV_CVPD, while the prediction is FX = the Emax effect).
    # nlmixr2's prop() scales with the prediction, and 135% of a predicted ACT
    # of several hundred seconds is not what the authors fit, so only the
    # additive PD residual is carried here -- see the vignette's "Assumptions
    # and deviations" section.
    # -----------------------------------------------------------------
    addSd  <- 1.31;  label("Additive residual error on dabigatran concentration (mg/L)")           # Eaton 2022 Table 1: RUVADD = 1.31 mg/L (95% CI 0.05-1.48)
    propSd <- 0.009; label("Proportional residual error on dabigatran concentration (fraction)")   # Eaton 2022 Table 1: RUVPROP = 0.9% (95% CI 0.02-9%)

    addSd_ACT <- 22.5; label("Additive residual error on activated clotting time (s)")             # Eaton 2022 Table 2: RUVADD = 22.5 s (effect-compartment model)
  })
  model({
    # 1. Individual parameters, allometrically scaled to the 70 kg standard
    #    (supplement $PK: CL = FSZCL*CL*EXP(PPVCL), V1 = FSZV*V1*EXP(PPVV1),
    #    TEQ = FSZT*TEQ, KEQ = LN2/TEQ).
    cl  <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    q   <- exp(lq + etalq) * (WT / 70)^cov_wt_cl_q
    vc  <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    vp  <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp
    ke0 <- exp(lke0 + etalke0) * (WT / 70)^cov_wt_ke0

    e0   <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)

    # 2. Two-compartment dabigatran disposition. Supplement $DES:
    #    DADT(1) = -DCP*CL - DCP*Q + DC2*Q, DADT(2) = Q*DCP - DC2*Q,
    #    with DCP = A(1)/V1 and DC2 = A(2)/V2.
    d/dt(central)     <- q * (peripheral1 / vp) - (cl + q) * (central / vc)
    d/dt(peripheral1) <- q * (central / vc) - q * (peripheral1 / vp)
    Cc                <- central / vc

    # 3. Effect compartment. Supplement $DES: DADT(3) = KEQ*(DCP - DCE) with
    #    DCE = A(3); NONMEM's default S3 = 1 makes state 3 a concentration, so
    #    no volume scaling is applied here. The lower guard mirrors
    #    "IF (CE.LE.0) CE = 1D-10" in $ERROR and is load-bearing because the
    #    Hill coefficient is below 1.
    d/dt(effect) <- ke0 * (Cc - effect)
    Ce           <- max(effect, 1e-10)

    # 4. Observed activated clotting time is the dabigatran sigmoid Emax effect
    #    (Eaton 2022 Table 2 / Figure 1: Effect = E0 + Emax*Ce^N/(Ce50^N + Ce^N)).
    ACT <- e0 + emax * Ce^hill / (ec50^hill + Ce^hill)

    # 5. Residual error. PK: combined additive + proportional (combined2 form).
    #    PD: additive only (see the ini() note on the effect-site-scaled
    #    proportional term).
    Cc  ~ add(addSd) + prop(propSd)
    ACT ~ add(addSd_ACT)
  })
}
