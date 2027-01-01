Eaton_2026_dabigatran_idarucizumab_sheep_cpb <- function() {
  description <- paste(
    "Preclinical (sheep). Integrated population PK/PD model for dabigatran and",
    "its reversal agent idarucizumab in anaesthetised sheep, pooled across an",
    "earlier non-bypass study and a new cohort undergoing cardiopulmonary",
    "bypass (CPB). Dabigatran disposition is two-compartment with an added CPB",
    "circuit compartment that exchanges with plasma only while on bypass; the",
    "peripheral volume expands 2.25-fold during bypass. A sigmoid Emax effect",
    "compartment drives thromboelastographic reaction time (R-time).",
    "Idarucizumab is carried as its own one-compartment PK (clearance and",
    "volume fixed from human estimates, because no idarucizumab assay was",
    "available) and antagonises the dabigatran effect competitively, shifting",
    "the apparent potency. Structural PK parameters are allometrically",
    "standardised to a 70 kg body weight for cross-species comparison",
    "(Eaton 2026 Tables 1-2 and the supplementary NM-TRAN control stream)."
  )
  reference <- paste(
    "Eaton MP, Nadtochiy SM, Stefanos T, Anderson BJ.",
    "Dabigatran-idarucizumab pharmacokinetics-pharmacodynamics in sheep",
    "undergoing cardiopulmonary bypass. Perfusion. 2026.",
    "doi:10.1177/02676591251406086"
  )
  vignette <- "Eaton_2026_dabigatran_idarucizumab_sheep_cpb"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")

  # Dabigatran doses into `central` (IV); the CPB circuit prime dose goes into
  # `circuit_plasma`; idarucizumab doses into `central_ida`. Declared
  # explicitly because buildModelDb()'s heuristic only recognises
  # `depot` / `central`.
  dosing <- c("central", "circuit_plasma", "central_ida")

  # What each ODE state holds, in what amount units, in what biological matrix.
  # Verified against the supplementary NM-TRAN $MODEL / $DES / $ERROR blocks
  # (COMP(DIGAB), COMP(PERIPH), COMP(PUMP), COMP(EFFECT), COMP(IDA); S1 = V1,
  # S2 = V2, S3 = V3, so states 1-3 and 5 are amounts, while state 4 is scaled
  # by the NONMEM default S4 = 1 and is therefore already a concentration).

  compartmentData <- list(
    central = list(analyte = "dabigatran", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dabigatran", units = "mg", specimen = "tissue", verified = TRUE),
    circuit_plasma = list(analyte = "dabigatran", units = "mg", specimen = "whole blood", verified = TRUE),
    effect = list(analyte = "dabigatran", units = "mg/L", specimen = "not applicable", verified = TRUE),
    central_ida = list(analyte = "idarucizumab", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor, reference weight 70 kg. Exponent 0.75 on",
        "CL and Q, 1 on Vc and Vp (Eaton 2026 Methods 'Dabigatran",
        "pharmacokinetics', Eq. 1), and -0.25 on ke0 -- the NM-TRAN control",
        "stream scales the equilibration HALF-TIME T1/2keo by (WT/70)^0.25",
        "(FSZT), which is the same as scaling ke0 by (WT/70)^-0.25. The CPB",
        "circuit flow and volume are device quantities and are NOT weight",
        "scaled here. Sheep body weights were 24.4-41.8 kg (Methods); the 70 kg",
        "standard is a reporting convention, not a studied weight."
      ),
      source_name = "WT"
    ),
    CPB_ON = list(
      description = "Cardiopulmonary bypass phase indicator (before rewarming begins)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (off the bypass circuit)",
      notes = paste(
        "Time-varying. The NM-TRAN single data item CPB turns the CPB circuit",
        "compartment on (CPB = 1) and the peripheral-volume expansion on while",
        "on bypass; the paper does not split out rewarming. The circuit is",
        "connected whenever CPB_ON + CPB_REWARM == 1, which is the switch the",
        "model uses. The five non-bypass sheep of the pooled dataset carry",
        "CPB_ON = 0 throughout; a user with no rewarming record sets CPB_ON = 1",
        "for the whole time on bypass and CPB_REWARM = 0."
      ),
      source_name = "CPB"
    ),
    CPB_REWARM = list(
      description = "Cardiopulmonary bypass rewarming phase indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not in the rewarming phase)",
      notes = paste(
        "Time-varying. The patient remains on the bypass circuit during",
        "rewarming, so the model's circuit switch is CPB_ON + CPB_REWARM.",
        "Mutually exclusive with CPB_ON. Eaton 2026 records a single CPB",
        "indicator and does not resolve rewarming, so it is set to 0 throughout",
        "for this paper; carried so a later cardiac-surgery model can supply it."
      ),
      source_name = "CPB"
    ),
    Q_CPB = list(
      description = "Cardiopulmonary bypass circuit blood flow rate",
      units = "L/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Blood flow pumped through the CPB circuit while on bypass; drives the",
        "circuit exchange clearance qcircuit = fcircuit * Q_CPB (NM-TRAN",
        "Q3 = POP_Q3 * FLOW with POP_Q3 = 1 FIX). Methods: flow rates were",
        "maintained between 60-80 mL/kg/min for 120 min, i.e. roughly",
        "1.5-2 L/min for a 25 kg sheep. Meaningful only while on the circuit;",
        "off bypass the exchange is switched off regardless of the column value.",
        "Time-varying in principle; treated as a representative per-run flow",
        "here."
      ),
      source_name = "FLOW"
    )
  )

  population <- list(
    species = "sheep",
    n_subjects = 11L, # Eaton 2026 Methods 'Animals and materials': 233 observations from 11 sheep
    n_studies = 2L, # Pooled: study 1 (5 non-bypass sheep) + study 2 (6 CPB sheep)
    n_observations = 233L, # Eaton 2026 Methods 'Animals and materials'
    age_range = NULL, # Not reported in Eaton 2026 (the non-bypass sheep were 6 months in Eaton 2025)
    weight_range = "24.4-41.8 kg", # Eaton 2026 Methods: study 1 28.7-41.8 kg, study 2 24.4-28.7 kg
    sex_female_pct = NULL, # Not reported in Eaton 2026 (the non-bypass sheep were all female in Eaton 2025)
    race_ethnicity = NULL, # Not applicable (animal study)
    disease_state = paste(
      "Healthy sheep under general anaesthesia (ketamine 4 mg/kg plus",
      "midazolam 0.4 mg/kg induction, isoflurane 1-3% maintenance). Study 2",
      "sheep underwent 120 min of cardiopulmonary bypass (circuit prime",
      "volume 0.45 L, flow 60-80 mL/kg/min, target MAP > 50 mmHg); study 1",
      "sheep did not undergo bypass."
    ),
    dose_range = paste(
      "Non-bypass arm: dabigatran 4 mg/kg IV over 1 min at time 0; idarucizumab",
      "15 mg/kg IV over 30 s at 120 min. Bypass arm: dabigatran 0.25 mg/kg",
      "loading then 0.0175 mg/kg/min for 30 min and 0.0075 mg/kg/min for 90",
      "min, with the 0.45 L circuit primed to 5 mg/L; idarucizumab 50 mg/kg IV",
      "loading then 50 mg/kg over 1 h after bypass."
    ),
    regions = "USA (University of Rochester Medical Center).",
    notes = paste(
      "Pooled analysis of two sheep studies. Parameter estimates were obtained",
      "in NONMEM 7.5 (ADVAN13, FOCE with INTERACTION) using a simultaneous",
      "PPPD approach for the pharmacodynamic parameters; the full control",
      "stream is reproduced in the article's Supplementary NM-TRAN Code.",
      "Parameter uncertainty was determined by bootstrap."
    )
  )

  paper_specific_parameters <- c("lki_idarucizumab")

  ini({
    # -----------------------------------------------------------------
    # Dabigatran pharmacokinetics -- standardised to a 70 kg body weight
    # (Eaton 2026 Table 1, 'Standardized dabigatran population
    # pharmacokinetic parameter estimates'; corroborated by the
    # supplementary NM-TRAN $THETA).
    # -----------------------------------------------------------------
    lcl <- log(0.0509); label("Clearance standardised to 70 kg (L/min)")                     # Eaton 2026 Table 1: CL_STD = 0.0509 L/min/70 kg (95% CI 0.048-0.076); S3 THETA POP_CL
    lvc <- log(3.89);   label("Central volume of distribution standardised to 70 kg (L)")    # Eaton 2026 Table 1: V1_STD = 3.89 L/70 kg (95% CI 3.52-6.12); S3 THETA POP_V1
    lq  <- log(0.229);  label("Intercompartmental clearance standardised to 70 kg (L/min)")  # Eaton 2026 Table 1: Q_STD = 0.229 L/min/70 kg (95% CI 0.187-0.325); S3 THETA POP_Q
    lvp <- log(11.4);   label("Peripheral volume of distribution standardised to 70 kg (L)") # Eaton 2026 Table 1: V2_STD = 11.4 L/70 kg (95% CI 9.63-18.9); S3 THETA POP_V2

    # Allometric exponents, reference weight 70 kg. Eaton 2026 Methods
    # ('Dabigatran pharmacokinetics', Eq. 1): Pi = PSTD * (Wi/WSTD)^EXP, with
    # 'The EXP exponent was 0.75 for clearance and 1 for distribution volumes'.
    # Supplement NM-TRAN: FSZV = WT/70, FSZCL = FSZV**0.75.
    cov_wt_cl_q  <- fixed(0.75); label("Shared allometric exponent on CL and Q (unitless)")  # Eaton 2026 Methods Eq. 1; supplement FSZCL = (WT/70)**0.75
    cov_wt_vc_vp <- fixed(1);    label("Shared allometric exponent on Vc and Vp (unitless)") # Eaton 2026 Methods Eq. 1; supplement FSZV = WT/70

    # Cardiopulmonary-bypass effect on the peripheral volume of distribution.
    # Eaton 2026 Table 1: FV2 = 2.25 (95% CI 1.84-16.3). Supplement NM-TRAN:
    # V2 = FSZV*POP_V2*FV2*EXP(PPV_V2) with FV2 = F_V2 (2.25) when CPB == 1 and
    # 1 otherwise; F_CL, F_Q, F_V1 were all fixed to 1 (not retained), so only
    # the peripheral volume carries a bypass effect.
    cov_cpbon_vp <- 2.25; label("Fold-change in peripheral volume during cardiopulmonary bypass (unitless)") # Eaton 2026 Table 1: FV2 = 2.25 (95% CI 1.84-16.3); S3 THETA F_V2

    # Cardiopulmonary-bypass circuit compartment. Supplement NM-TRAN:
    # V3 = POP_V3*EXP(PPV_V3) with POP_V3 = 0.45 FIX (the 0.45 L circuit prime
    # volume), and Q3 = POP_Q3*FLOW*EXP(PPV_Q3) with POP_Q3 = 1 FIX (a unitless
    # proportionality turning the measured pump flow Q_CPB into the exchange
    # clearance). Encoded with the canonical circuit factor fcircuit on the
    # flow and a fixed vcircuit on the volume (Eaton scales the two separately,
    # unlike Gebreyesus 2024, which uses one fcircuit for both).
    v_circuit <- fixed(0.45); label("Cardiopulmonary bypass circuit volume (L)")                          # Eaton 2026 Methods 'circuit (volume 0.45 L)'; S3 THETA POP_V3 = 0.45 FIX
    fcircuit <- fixed(1);    label("Scaling factor turning CPB circuit flow into exchange clearance (unitless)") # supplement S3 THETA POP_Q3 = 1 FIX (Q3 = POP_Q3*FLOW)

    # -----------------------------------------------------------------
    # Dabigatran pharmacodynamics -- sigmoid Emax on R-time driven by the
    # effect-site concentration (Eaton 2026 Table 2 and Eq. 2).
    # -----------------------------------------------------------------
    le0   <- log(0.584);      label("Baseline R-time in the absence of drug (min)")                    # Eaton 2026 Table 2: E0 = 0.584 min (95% CI 0.469-0.682)
    lemax <- fixed(log(180)); label("Maximum drug-attributable increase in R-time (min)")              # Eaton 2026 Table 2: Emax = 180 min FIX; supplement $THETA EMAX FIX
    lec50 <- log(40.8);       label("Effect-site concentration producing half of Emax (mg/L)")         # Eaton 2026 Table 2: Ce50 = 40.8 mg/L (95% CI 38.2-49.9)
    lhill <- fixed(log(1));   label("Hill coefficient of the concentration-response curve (unitless)") # Eaton 2026 Table 2: N = 1 FIX

    # Plasma / effect-site equilibration. The paper reports the half-time
    # T1/2keo = 0.011 min (Table 2); ke0 = ln(2)/T1/2keo. The supplementary
    # control stream computes exactly this (TEQ then KEQ = LN2/TEQ) and scales
    # the HALF-TIME allometrically by FSZT = (WT/70)**0.25, an exponent of
    # -0.25 on ke0 itself. Fixed because Table 2 reports neither a CI nor a
    # %BSV for T1/2keo and the supplement $THETA TEQ carries FIX.
    lke0     <- fixed(log(log(2) / 0.011)); label("Effect-compartment equilibration rate constant ke0 (1/min)") # Eaton 2026 Table 2: T1/2keo = 0.011 min -> ke0 = ln(2)/0.011; supplement TEQ FIX
    cov_wt_ke0 <- fixed(-0.25);               label("Allometric exponent on ke0 (unitless)")                      # supplement: FSZT = (WT/70)**0.25 applied to T1/2keo, i.e. -0.25 on ke0

    # -----------------------------------------------------------------
    # Idarucizumab pharmacokinetics. Eaton 2026 Methods
    # ('Dabigatran-idarucizumab interaction'): 'No concentration assays were
    # available for idarucizumab and so these were estimated based on reported
    # parameter estimates in humans (CL 0.0394 L/min, V 6.47 L)' (Wang Adv Ther
    # 2020). Carried as a one-compartment disposition dosed into central_ida.
    # Both fixed. (Table 1 prints the VIDA header as 'L/kg', but the Methods
    # text and the NM-TRAN both use VI = 6.47 L as a bare volume with no weight
    # scaling; the header is a misprint -- see the vignette Errata.)
    # -----------------------------------------------------------------
    lcl_ida <- fixed(log(0.0394)); label("Idarucizumab clearance (L/min)")               # Eaton 2026 Table 1: CL_IDA = 0.0394 L/min FIX; supplement POP_CLI FIX
    lvc_ida <- fixed(log(6.47));   label("Idarucizumab volume of distribution (L)")       # Eaton 2026 Table 1: V_IDA = 6.47 L FIX (header 'L/kg' is a misprint); supplement POP_VI FIX

    # Competitive dabigatran-idarucizumab interaction. Eaton 2026 Eq. 3 and
    # supplement $ERROR: ANTAG = 1 + CIDA/EA50 multiplies the apparent Ce50,
    # shifting the concentration-response to the right (reducing the dabigatran
    # effect) as idarucizumab concentration rises.
    lki_idarucizumab <- log(29.9); label("Idarucizumab competitive-antagonist potency (mg/L)") # Eaton 2026 Table 2: EA50 = 29.9 mg/L (95% CI 19.9-94.3); supplement $THETA EA50

    # -----------------------------------------------------------------
    # Between-subject variability. The PK OMEGA BLOCK(4) is taken from the
    # supplement's final $OMEGA; its diagonals equal the Table-1 %BSV squared
    # (CL 42.9 -> 0.184, V1 62.7 -> 0.393, Q 69.5 -> 0.483, V2 36.6 -> 0.134),
    # confirming it is the final run, so the published off-diagonal covariances
    # are used as well. Order CL, V1, Q, V2 = etalcl, etalvc, etalq, etalvp.
    # -----------------------------------------------------------------
    etalcl + etalvc + etalq + etalvp ~ c(
      0.184,
      0.0199, 0.393,
      -0.116, -0.219, 0.483,
      0.113, -0.00988, 0.0175, 0.134
    ) # Eaton 2026 supplement $OMEGA BLOCK(4) 'PPV_CL/PPV_V1/PPV_Q/PPV_V2'

    # PD between-subject variability from the supplement's final $OMEGA. Table 2
    # reprints the earlier (non-bypass) paper's BSV% (15.1 / 19.9 / 105.4), so
    # the authors' own final stream is used instead; E0 carries no IIV
    # (PPVE0 = 0 FIX). See the vignette Errata.
    etalec50 ~ 0.0785  # Eaton 2026 supplement $OMEGA 'PPVC50' = 0.0785
    etalki_idarucizumab ~ 3.55    # Eaton 2026 supplement $OMEGA 'PPVEA'  = 3.55

    # -----------------------------------------------------------------
    # Residual unidentified variability. Supplement $ERROR builds a combined
    # SD as SQRT(PROP*PROP + ADD*ADD) against a $SIGMA fixed to 1, which is
    # nlmixr2's combined2 parameterisation for `add() + prop()`.
    # -----------------------------------------------------------------
    addSd  <- 0.0078; label("Additive residual error on dabigatran concentration (mg/L)")      # Eaton 2026 Table 1: RUV_ADD = 0.0078 mg/L (95% CI 0.001-0.0129) (supplement initial 0.00708; table wins)
    propSd <- 0.227;  label("Proportional residual error on dabigatran concentration (fraction)") # Eaton 2026 Table 1: RUV_PROP = 22.7% (95% CI 19.2-25.9%); supplement RUV_CVCP

    addSd_Rtime  <- 0.119; label("Additive residual error on R-time (min)")          # Eaton 2026 Table 2: RUV_ADD = 0.119 (95% CI 0.107-0.167); supplement RUV_SDPD
    propSd_Rtime <- 0.535; label("Proportional residual error coefficient on R-time (fraction)") # Eaton 2026 Table 2: RUV_PROP = 53.5% (95% CI 48.3-74.5%); supplement RUV_CVPD -- see Errata: multiplies effect-site Ce, not R-time
  })
  model({
    # Circuit connected whenever on the bypass circuit (NM-TRAN CPB == 1).
    cpb_switch <- CPB_ON + CPB_REWARM

    # 1. Individual parameters, allometrically scaled to the 70 kg standard,
    #    with the peripheral volume expanded 2.25-fold while on bypass
    #    (supplement $PK: V2 = FSZV*POP_V2*FV2*EXP(PPV_V2)).
    cl  <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    q   <- exp(lq + etalq) * (WT / 70)^cov_wt_cl_q
    vc  <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    vp  <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp * cov_cpbon_vp^cpb_switch
    ke0 <- exp(lke0) * (WT / 70)^cov_wt_ke0

    e0   <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)
    hill <- exp(lhill)
    ki_idarucizumab <- exp(lki_idarucizumab + etalki_idarucizumab)

    cl_ida <- exp(lcl_ida)
    vc_ida <- exp(lvc_ida)

    # CPB circuit exchange (supplement $PK: Q3 = POP_Q3*FLOW; $DES uses Q3*CPB).
    qcircuit <- fcircuit * Q_CPB
    k_central_circuit <- qcircuit / vc
    k_circuit_central <- qcircuit / v_circuit

    # 2. Two-compartment dabigatran disposition plus the gated CPB circuit.
    #    Supplement $DES: DADT(1) = DC2*Q + DC3*Q3*CPB - DCP*(CL+Q+Q3*CPB),
    #    DADT(2) = Q*(DCP-DC2), DADT(3) = DCP*Q3*CPB - DC3*Q3*CPB, with
    #    DCP = A(1)/V1, DC2 = A(2)/V2, DC3 = A(3)/V3.
    d/dt(central) <- q * (peripheral1 / vp) - (cl + q) * (central / vc) +
      cpb_switch * (k_circuit_central * circuit_plasma - k_central_circuit * central)
    d/dt(peripheral1) <- q * (central / vc) - q * (peripheral1 / vp)
    d/dt(circuit_plasma) <- cpb_switch * (k_central_circuit * central - k_circuit_central * circuit_plasma)
    Cc <- central / vc

    # 3. Effect compartment. Supplement $DES: DADT(4) = KEQ*(DCP - DCE) with
    #    DCE = A(4); NONMEM's default S4 = 1 makes state 4 a concentration, so
    #    no volume scaling is applied here either. The lower guard mirrors
    #    'IF (CE.LE.0) CE = 1D-10' in $ERROR.
    d/dt(effect) <- ke0 * (Cc - effect)
    Ce <- max(effect, 1e-10)

    # 4. Idarucizumab one-compartment PK. Supplement $DES: DADT(5) = -DCI*CLI
    #    with DCI = A(5)/VI. Dose amounts (mg) go into central_ida.
    d/dt(central_ida) <- -(central_ida / vc_ida) * cl_ida
    Cc_ida <- central_ida / vc_ida

    # 5. Observed R-time: sigmoid Emax driven by the effect-site concentration
    #    with the apparent Ce50 shifted competitively by idarucizumab
    #    (supplement $ERROR: ANTAG = 1 + CI/EA50, FX = E0 + EMAX*CEN/(C50N*ANTAG+CEN)).
    antag <- 1 + Cc_ida / ki_idarucizumab
    Rtime <- e0 + emax * Ce^hill / (ec50^hill * antag + Ce^hill)

    # 6. Residual error. Dabigatran concentration is the standard combined2
    #    form. R-time is encoded verbatim from the supplement $ERROR, where the
    #    proportional term multiplies the effect-site dabigatran CONCENTRATION
    #    (Ce, mg/L) rather than the predicted R-time (min) -- a dimensional
    #    anomaly carried as-fitted so RUV_CVPD = 0.535 keeps its meaning (see
    #    the vignette Errata; author query recorded).
    Cc ~ add(addSd) + prop(propSd) + combined2()
    sd_rtime <- sqrt((Ce * propSd_Rtime)^2 + addSd_Rtime^2)
    Rtime ~ add(sd_rtime)
  })
}
