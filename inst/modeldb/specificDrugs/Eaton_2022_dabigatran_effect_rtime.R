Eaton_2022_dabigatran_effect_rtime <- function() {
  description <- "Preclinical (rabbit). Integrated two-compartment IV pharmacokinetic plus effect-compartment sigmoid Emax pharmacodynamic model for dabigatran describing the thromboelastographic reaction time (R-time) in New Zealand White rabbits. Parameters are allometrically standardised to a 70 kg body weight for cross-species comparison (Eaton 2022 Tables 1 and 3 and the supplementary NM-TRAN effect-compartment control stream)."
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
    # (Eaton 2022 Table 1). Identical to the activated-clotting-time model;
    # the pharmacodynamic parameters below are the R-time fit (Table 3).
    # -----------------------------------------------------------------
    lcl <- log(0.135); label("Clearance standardised to 70 kg (L/min)")                     # Eaton 2022 Table 1: CLstd = 0.135 L/min/70 kg (95% CI 0.109-0.157)
    lvc <- log(12.3);  label("Central volume of distribution standardised to 70 kg (L)")    # Eaton 2022 Table 1: V1std = 12.3 L/70 kg (95% CI 11.4-12.4)
    lq  <- log(0.33);  label("Intercompartmental clearance standardised to 70 kg (L/min)")  # Eaton 2022 Table 1: Qstd = 0.33 L/min/70 kg (95% CI 0.291-0.349)
    lvp <- log(30.1);  label("Peripheral volume of distribution standardised to 70 kg (L)") # Eaton 2022 Table 1: V2std = 30.1 L/70 kg (95% CI 25.9-38.7)

    cov_wt_cl_q  <- fixed(0.75); label("Shared allometric exponent on CL and Q (unitless)")  # Eaton 2022 Methods Eq. 1; supplement FSZCL = (WT/70)**0.75
    cov_wt_vc_vp <- fixed(1);    label("Shared allometric exponent on Vc and Vp (unitless)") # Eaton 2022 Methods Eq. 1; supplement FSZV = WT/70

    # -----------------------------------------------------------------
    # Dabigatran pharmacodynamics -- sigmoid Emax on R-time driven by the
    # effect-site concentration (Eaton 2022 Table 3, effect-compartment
    # model; Effect = E0 + Emax*Ce^N/(Ce50^N + Ce^N)).
    # -----------------------------------------------------------------
    le0   <- fixed(log(0.4)); label("Baseline thromboelastographic R-time in the absence of drug (min)") # Eaton 2022 Table 3: E0 = 0.4 min FIX
    lemax <- fixed(log(34));  label("Maximum drug-attributable increase in R-time (min)")                # Eaton 2022 Table 3: Emax = 34 min FIX
    lec50 <- log(65.3);       label("Effect-site concentration producing half of Emax (mg/L)")           # Eaton 2022 Table 3: Ce50 = 65.3 mg/L (95% CI 51.7-83.9)
    hill  <- 0.80;            label("Hill coefficient of the concentration-response curve (unitless)")   # Eaton 2022 Table 3: N = 0.80 (95% CI 0.72-0.86); supplement HILL = THETA (natural scale), CE**HILL

    lke0     <- log(log(2) / 2.04); label("Effect-compartment equilibration rate constant ke0 (1/min)") # Eaton 2022 Table 3: T1/2keo = 2.04 min (95% CI 1.28-2.47) -> ke0 = ln(2)/2.04
    cov_wt_ke0 <- fixed(-0.25);       label("Allometric exponent on ke0 (unitless)")                      # supplement: FSZT = (WT/70)**0.25 applied to T1/2keo, i.e. -0.25 on ke0

    # -----------------------------------------------------------------
    # Between-subject variability (omega^2 = (%BSV/100)^2; see the ACT model
    # for the convention and the diagonal-only note). E0, Emax and the Hill
    # coefficient carry no BSV (supplement $OMEGA ... 0 FIX).
    # -----------------------------------------------------------------
    etalcl   ~ 0.061009        # Eaton 2022 Table 1: %BSV CL   = 24.7 -> 0.247^2
    etalvc   ~ 0.015129        # Eaton 2022 Table 1: %BSV V1   = 12.3 -> 0.123^2
    etalq    ~ 0.006084        # Eaton 2022 Table 1: %BSV Q    = 7.8  -> 0.078^2
    etalvp   ~ fixed(0.01)     # Eaton 2022 Table 1: %BSV V2   = 10   -> 0.10^2; supplement $OMEGA BLOCK(4) carries PPVV2 as FIX
    etalec50 ~ 0.000049        # Eaton 2022 Table 3: %BSV Ce50 = 0.7  -> 0.007^2
    etalke0  ~ 0.026244        # Eaton 2022 Table 3: %BSV T1/2keo = 16.2 -> 0.162^2 (variance of log ke0 = variance of log T1/2keo)

    # -----------------------------------------------------------------
    # Residual unidentified variability. PK proportional scales with the
    # predicted concentration (supplement PROPP = CP*RUV_CVCP). The
    # effect-compartment PD proportional term scales with the effect-site
    # CONCENTRATION rather than the predicted R-time (supplement
    # PROPD = CE*RUV_CVPD), which nlmixr2's prediction-scaled prop() cannot
    # express, so only the additive PD residual is carried -- see the
    # vignette's "Assumptions and deviations" section.
    # -----------------------------------------------------------------
    addSd  <- 1.31;  label("Additive residual error on dabigatran concentration (mg/L)")         # Eaton 2022 Table 1: RUVADD = 1.31 mg/L (95% CI 0.05-1.48)
    propSd <- 0.009; label("Proportional residual error on dabigatran concentration (fraction)") # Eaton 2022 Table 1: RUVPROP = 0.9% (95% CI 0.02-9%)

    addSd_Rtime <- 0.116; label("Additive residual error on R-time (min)")                       # Eaton 2022 Table 3: RUVADD = 0.116 min (95% CI 0.06-0.15; effect-compartment model)
  })
  model({
    # 1. Individual parameters, allometrically scaled to the 70 kg standard.
    cl  <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    q   <- exp(lq + etalq) * (WT / 70)^cov_wt_cl_q
    vc  <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    vp  <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp
    ke0 <- exp(lke0 + etalke0) * (WT / 70)^cov_wt_ke0

    e0   <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)

    # 2. Two-compartment dabigatran disposition (supplement $DES).
    d/dt(central)     <- q * (peripheral1 / vp) - (cl + q) * (central / vc)
    d/dt(peripheral1) <- q * (central / vc) - q * (peripheral1 / vp)
    Cc                <- central / vc

    # 3. Effect compartment (supplement $DES: DADT(3) = KEQ*(DCP - DCE)); the
    #    lower guard mirrors "IF (CE.LE.0) CE = 1D-10" and is load-bearing
    #    because the Hill coefficient is below 1.
    d/dt(effect) <- ke0 * (Cc - effect)
    Ce           <- max(effect, 1e-10)

    # 4. Observed R-time is the dabigatran sigmoid Emax effect (Eaton 2022
    #    Table 3 / Figure 1: Effect = E0 + Emax*Ce^N/(Ce50^N + Ce^N)).
    Rtime <- e0 + emax * Ce^hill / (ec50^hill + Ce^hill)

    # 5. Residual error. PK: combined additive + proportional. PD: additive only.
    Cc    ~ add(addSd) + prop(propSd)
    Rtime ~ add(addSd_Rtime)
  })
}
