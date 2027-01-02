Valenzuela_2025_nipocalimab <- function() {
  description <- "Integrated PK/RO/IgG/MG-ADL QSS TMDD model for nipocalimab in healthy adults and generalized myasthenia gravis (Valenzuela 2025)"
  reference <- "Valenzuela B, Neyens M, Zhu Y, Ramchandren S, Dosne AG, Leu JH, Faelens R, Ling LE, Perez-Ruixo JJ. Nipocalimab Dose Selection in Generalized Myasthenia Gravis. CPT Pharmacometrics Syst Pharmacol. 2025;14(12):2074-2085. doi:10.1002/psp4.70109"
  vignette <- "Valenzuela_2025_nipocalimab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c(
    "lfcrn0",
    "frigg0_m281_004",
    "pow_mgadl_slope_igg",
    "idecplacebo",
    "pow_mgadl_placebo",
    "splacebo",
    "lratio_recycled_degraded_igg"
  )

  compartmentData <- list(
    central = list(analyte = "nipocalimab", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "nipocalimab", units = "mg", specimen = "plasma", verified = FALSE),
    target_total = list(analyte = "target antigen", units = "mg", specimen = "not applicable", verified = FALSE),
    igg_total = list(analyte = "IgG", units = "mg", specimen = "plasma", verified = FALSE),
    effect = list(analyte = "myasthenia gravis effect", units = "mg", specimen = "not applicable", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed (baseline); allometric scaling (WT/75)^exponent on CL, Q, Vc, Vp with exponents fixed at 0.75 (CL, Q) and 1 (Vc, Vp).",
      source_name = "WT"
    ),
    ELISA = list(
      description = "Bioanalytical assay indicator: 1 = ELISA (LLOQ 0.150 ug/mL), 0 = ECLIA (LLOQ 0.010 ug/mL)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECLIA)",
      notes = "Switches the additive PK residual magnitude. Assay is study-fixed: ELISA for studies MOM-M281-001, MOM-M281-007, MOM-M281-010; ECLIA for studies EDI1001, EDI1002, and MOM-M281-004 (Vivacity-MG).",
      source_name = "ELISA"
    ),
    STUDY_NIPOCALIMAB_PHASE1 = list(
      description = "Study-phase indicator: 1 = Phase 1 study (healthy participants), 0 = Phase 2 Vivacity-MG study in gMG",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 2 MOM-M281-004 / Vivacity-MG)",
      notes = "Switches the proportional PK residual magnitude (0.0834 for Phase 1 vs 0.367 for Phase 2). Renamed from generic canonical PHASE1 to paper-specific STUDY_NIPOCALIMAB_PHASE1 on 2026-06-19 per the canonical-register standardization audit (the maintainers decided this because the generic PHASE1 token collided with Farrell 2012's PHASE2 canonical that picks the opposite reference category).",
      source_name = "PHASE1"
    ),
    STUDY_M281_004 = list(
      description = "Vivacity-MG study indicator: 1 = subject enrolled in MOM-M281-004 (NCT03772587), 0 = other study",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Vivacity-MG studies)",
      notes = "Scales IgG baseline by FRIgG0_M281_004 = 0.777 for MOM-M281-004 participants; IgG baseline is equal to IgG0 (typical 11.4 g/L) for other studies.",
      source_name = "M281_004"
    ),
    SCORE_MGADL = list(
      description = "Baseline Myasthenia Gravis Activities of Daily Living score (0-24; higher = more severe)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed (baseline); power-form effect (SCORE_MGADL/7)^E_IgG on sigg and (SCORE_MGADL/7)^E_ADL on IDec_placebo. Set SCORE_MGADL = 0 for healthy participants so that MG-ADL response predictions collapse to 0. Vivacity-MG participants ranged 6-24 points (mean 9.8).",
      source_name = "SCORE_MGADL"
    )
  )

  population <- list(
    n_subjects = 228L,
    n_studies = 6L,
    age_range = "18-83 years",
    age_median = "41.3 years (mean; SD 16.2)",
    weight_range = "45-188 kg",
    weight_median = "75.9 kg (mean; SD 19.2)",
    sex_female_pct = 52.6,
    race_ethnicity = c(White = 68.0, Black = 3.51, Asian = 25.0, Other = 3.51),
    disease_state = "Pooled healthy adult participants (160) and adult participants with generalized myasthenia gravis (68, from Vivacity-MG / MOM-M281-004)",
    dose_range = "0.3-60 mg/kg single IV dose; 5-60 mg/kg IV Q4W or Q2W (gMG cohort)",
    regions = "Pooled phase 1 (healthy) and phase 2 (gMG) studies; populations include Japanese (study MOM-M281-010) and Chinese (study EDI1002) healthy participants",
    n_subjects_healthy = 160L,
    n_subjects_gmg = 68L,
    mgadl_range_gmg = "6-24 points (mean 9.8; Vivacity-MG baseline)",
    notes = "Demographics from Valenzuela 2025 Table 2. Trials: NCT02828046 (MOM-M281-001), sequential-dose phase 1 (MOM-M281-007), dose-ranging Japanese phase 1 (MOM-M281-010), NCT04848558 (EDI1001), NCT05151692 (EDI1002), NCT03772587 (MOM-M281-004 / Vivacity-MG)."
  )

  ini({
    # ---- PK disposition (Table 3; reference body weight 75 kg) ----
    lcl     <- log(0.655);  label("Linear serum clearance for a 75 kg adult (L/day)")                     # Table 3: CL = 0.655 L/d
    lvc     <- log(3.23);   label("Central volume of distribution for a 75 kg adult (L)")                 # Table 3: Vc = 3.23 L
    lq      <- log(0.250);  label("Intercompartmental clearance for a 75 kg adult (L/day)")               # Table 3: Q = 0.250 L/d
    lvp     <- log(0.622);  label("Peripheral volume of distribution for a 75 kg adult (L)")              # Table 3: Vp = 0.622 L
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on CL and Q (unitless)")                         # Eq. 3; fixed per paper footnote
    cov_wt_vc_vp <- fixed(1);   label("Allometric exponent on Vc and Vp (unitless)")                        # Eq. 3; fixed per paper footnote

    # ---- FcRn target turnover (Table 3) ----
    # FcRn0 reported in nmol/L by the paper; converted to ug/mL inside model()
    # using nipocalimab MW 142 kDa so all drug-FcRn QSS arithmetic is carried
    # out in a single ug/mL scale consistent with dosing in mg and volumes in L.
    lfcrn0  <- log(143);    label("Total FcRn concentration at baseline; converted to ug/mL inside model (nmol/L)") # Table 3: FcRn0 = 143 nmol/L (= 20.3 ug/mL)
    frmax   <- 0.947;       label("Maximal fraction of FcRn available for nipocalimab binding (fraction)") # Table 3: FRmax = 0.947
    lkss    <- log(6.05);   label("Quasi-steady-state dissociation constant (ug/mL)")                      # Table 3: Kss = 6.05 ug/mL
    lkint   <- log(62.4);   label("Internalization rate of nipocalimab-FcRn complex (1/day)")             # Table 3: kint = 62.4 1/d
    lkdeg   <- log(1.3);    label("Degradation rate of free FcRn (1/day)")                                # Table 3: kdeg = 1.3 1/d (fixed per paper)

    # ---- IgG indirect-response (Table 3) ----
    lrbase_igg          <- log(11.4);   label("IgG baseline concentration in non-Vivacity-MG studies (g/L)")    # Table 3: IgG0 = 11.4 g/L
    frigg0_m281_004 <- 0.777;      label("Fractional scaling of IgG baseline for study MOM-M281-004 (fraction)") # Table 3: FR_IgG0,M281-004 = 0.777
    lkdeg_IgG      <- log(0.217);  label("IgG degradation rate in absence of FcRn recycling (1/day)")     # Table 3: kdeg,IgG = 0.217 1/d
    lratio_recycled_degraded_igg           <- log(5.08);   label("FcRn-mediated IgG recycling parameter IgK (unitless)")          # Table 3: IgK = 5.08 (treated on log scale for exponential IIV)

    # ---- MG-ADL PD (Table 3) ----
    lke0        <- log(0.414); label("IgG effect-compartment rate constant for MG-ADL (1/day)")           # Table 3: ke0 = 0.414 1/d
    slope_mgadl_igg        <- -0.216;     label("Slope between MG-ADL change and IgG reduction; points per 10% IgG reduction (1/(10 %))") # Table 3: S_IgG = -0.216 pts/10%reduction; note the 10x unit conversion in model()
    pow_mgadl_slope_igg        <- 0.871;      label("Exponent of MG-ADL baseline effect on S_IgG (unitless)")            # Table 3: E_IgG = 0.871
    idecplacebo <- -1.08;      label("Typical initial placebo decrease in MG-ADL after treatment start (unitless)") # Table 3: IDec_placebo = -1.08 pts
    pow_mgadl_placebo        <- 1.23;       label("Exponent of MG-ADL baseline effect on IDec_placebo (unitless)")      # Table 3: E_ADL = 1.23
    splacebo    <- -0.0594;    label("Slope of placebo effect over time on MG-ADL; points/week (1/week)")          # Table 3: S_placebo = -0.0594 pts/week

    # ---- IIV (exponential on PK / FcRn / IgG params; additive on MG-ADL params) ----
    # omega^2 = log(CV^2 + 1) for log-normal parameters:
    #   CV 24.1% -> 0.05644   (CL)
    #   CV 15.0% -> 0.02225   (Vc)
    #   CV 25.0% -> 0.06062   (FcRn0)
    #   CV 21.9% -> 0.04686   (IgG0)
    #   CV 16.9% -> 0.02816   (kdeg_IgG)
    #   CV 26.3% -> 0.06690   (IgK)
    etalcl       ~ 0.05644    # Table 3 IIV CV 24.1%
    etalvc       ~ 0.02225    # Table 3 IIV CV 15.0%
    etalfcrn0    ~ 0.06062    # Table 3 IIV CV 25.0%
    etalrbase_igg     ~ 0.04686    # Table 3 IIV CV 21.9%
    etalkdeg_IgG ~ 0.02816    # Table 3 IIV CV 16.9%
    etalratio_recycled_degraded_igg      ~ 0.06690    # Table 3 IIV CV 26.3%

    # MG-ADL additive IIV values reported in Table 3 (1.89 and 3.76 under "IIV, CV%" column
    # but MG-ADL model uses additive IIV per paper Methods; values are interpreted as NONMEM
    # OMEGA variances in squared parameter units). Correlation between etaidecplacebo and
    # etasigg is -0.733; covariance = -0.733 * sqrt(1.89) * sqrt(3.76) = -1.954.
    etaidecplacebo + etaslope_mgadl_igg ~ c(1.89,
                                 -1.954, 3.76)
    etasplacebo ~ 0.125     # Table 3 IIV (additive; variance in (pts/week)^2)

    # ---- Residual error (Table 3) ----
    # Paper reports PK additive RUVs in nmol/L; converted to ug/mL here using
    # nipocalimab MW 142 kDa so the residual applies directly to Cc (ug/mL).
    addSd_Cc_elisa   <- 0.0632; label("Additive PK residual SD for ELISA-assay observations (ug/mL)")        # Table 3: 0.445 nmol/L x 142/1000 = 0.0632 ug/mL
    addSd_Cc_eclia   <- 0.00486; label("Additive PK residual SD for ECLIA-assay observations (ug/mL)")       # Table 3: 0.0342 nmol/L x 142/1000 = 0.00486 ug/mL
    propSd_Cc_phase1 <- 0.0834; label("Proportional PK residual for Phase 1 observations (fraction)")        # Table 3
    propSd_Cc_phase2 <- 0.367;  label("Proportional PK residual for Phase 2 observations (fraction)")        # Table 3

    addSd_pctUnoccupiedFcRn  <- 2.98;  label("Additive residual SD for % unoccupied FcRn (%)")        # Table 3
    propSd_pctUnoccupiedFcRn <- 0.227; label("Proportional residual for % unoccupied FcRn (fraction)")       # Table 3

    propSd_IgG_obs <- 0.0858; label("Proportional residual for total serum IgG (fraction)")                  # Table 3
    addSd_dMGADL   <- 1.50;   label("Additive residual SD for MG-ADL change from baseline (unitless)")          # Table 3
  })

  model({
    # ---- Physical constants ----
    # Nipocalimab MW derived from paper: 15 mg/kg x 75 kg = 1125 mg; paper states this delivers 7.92 umol.
    # MW = 1125 mg / 7.92e-3 mmol = 142045 g/mol; rounded to 142000 g/mol (~142 kDa).
    MW <- 142000             # Nipocalimab molecular weight, g/mol (derived from paper results section)

    # ---- Individual PK parameters with allometric weight scaling (reference 75 kg) ----
    cl <- exp(lcl + etalcl) * (WT / 75)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 75)^cov_wt_vc_vp
    q  <- exp(lq)           * (WT / 75)^cov_wt_cl_q
    vp <- exp(lvp)          * (WT / 75)^cov_wt_vc_vp

    # ---- Individual FcRn target parameters ----
    # FcRn0 stored in nmol/L (paper reporting unit); converted to ug/mL here so
    # all drug-FcRn QSS arithmetic runs on one consistent mass-concentration
    # scale (drug Cc is in ug/mL with dosing in mg and volumes in L).
    # 143 nmol/L * MW[g/mol] / 1e6 = 143 * 142000 / 1e6 = 20.3 ug/mL.
    FcRn0 <- exp(lfcrn0 + etalfcrn0) * MW / 1e6        # ug/mL (total FcRn at baseline)
    kint  <- exp(lkint)                                # 1/day
    kdeg  <- exp(lkdeg)                                # 1/day
    kss   <- exp(lkss)                                 # ug/mL (paper reports Kss in ug/mL directly)

    # Ksyn from steady-state constraint on the accessible FcRn pool:
    #   dtotal_target/dt|t=0 = 0 -> Ksyn = kdeg * total_target(0) = kdeg * FcRn0 * FRmax
    ksyn <- kdeg * FcRn0 * frmax

    # ---- Individual IgG parameters ----
    # IgG baseline: IgG0 for non-Vivacity-MG subjects; IgG0 * FRIgG0_M281_004 for MOM-M281-004 subjects.
    IgG_BL <- exp(lrbase_igg + etalrbase_igg) * (1 - (1 - frigg0_m281_004) * STUDY_M281_004)
    kdeg_IgG <- exp(lkdeg_IgG + etalkdeg_IgG)                 # 1/day
    IgK_i <- exp(lratio_recycled_degraded_igg + etalratio_recycled_degraded_igg)                              # unitless
    # FcRn-mediated IgG recycling rate (Eq. 5): krec = kdeg * IgK / (1 + IgK).
    krec_IgG <- kdeg_IgG * IgK_i / (1 + IgK_i)
    # Steady-state IgG synthesis (Eq. 4): ksyn_IgG = (kdeg_IgG - krec_IgG) * IgG_baseline.
    ksyn_IgG <- (kdeg_IgG - krec_IgG) * IgG_BL

    # ---- Individual MG-ADL parameters ----
    ke0         <- exp(lke0)
    idec_i      <- (idecplacebo + etaidecplacebo) * (SCORE_MGADL / 7)^pow_mgadl_placebo
    sigg_i      <- (slope_mgadl_igg + etaslope_mgadl_igg)
    splacebo_i  <- (splacebo + etasplacebo)

    # Dose in mg (rxode2 convention) goes directly into the central compartment
    # as an amount in mg; with vc in L, Cc = central/vc is in mg/L = ug/mL.

    # ---- Initial conditions for endogenous states ----
    # Accessible FcRn pool at baseline (Eq. 2: Rtotal(time 0) = Rtotal,0 * FRmax):
    target_total(0) <- FcRn0 * frmax
    # Total IgG at baseline:
    igg_total(0) <- IgG_BL
    # effect (IgG effect compartment for MG-ADL) starts at 0 (no IgG reduction yet).
    effect(0) <- 0

    # ---- QSS TMDD relations in the central compartment ----
    # Ctotal = central / vc (ug/mL; total drug concentration, free + FcRn-bound).
    Cc_total  <- central / vc
    disc  <- Cc_total - target_total - kss
    Cc_unbound <- 0.5 * (disc + sqrt(disc * disc + 4 * kss * Cc_total))
    complex <- target_total * Cc_unbound / (kss + Cc_unbound)

    # ---- Drug, FcRn, and IgG ODEs (Supplement Equations 1, 4) ----
    # Central total drug (mg): elimination via linear CL on Cfree, TMDD internalization on complex,
    # and distribution to peripheral (Q on Cfree; return as Q/Vp on peripheral1).
    d/dt(central)      <- -cl * Cc_unbound - kint * vc * complex - q * Cc_unbound + (q / vp) * peripheral1
    d/dt(peripheral1)  <-  q * Cc_unbound - (q / vp) * peripheral1
    # Accessible FcRn pool (ug/mL). Eq. 1 rewritten with complex = total_target*cfree/(kss+cfree).
    d/dt(target_total) <-  ksyn - kdeg * target_total - (kint - kdeg) * complex
    # Total serum IgG (g/L). Eq. 4; F_free is the fraction of accessible FcRn still free vs baseline.
    f_fcrn_unbound <- (target_total - complex) / (FcRn0 * frmax)
    d/dt(igg_total)    <-  ksyn_IgG - (kdeg_IgG - krec_IgG * f_fcrn_unbound) * igg_total
    # IgG effect compartment (dimensionless fraction, 0 -> 1 at full blockade). Supplement Eq. 6.
    d/dt(effect)       <-  ke0 * ((1 - igg_total / IgG_BL) - effect)

    # ---- Observation variables ----
    # Total nipocalimab concentration (ug/mL) -- ELISA/ECLIA assays measure total drug.
    Cc <- Cc_total

    # Percent unoccupied FcRn (Eq. 2). Includes the inaccessible (1-FRmax) fraction in the
    # numerator so the observation matches the paper's "% unoccupied FcRn" scale (100% at baseline,
    # near 0% at full RO). Unit-agnostic ratio, so ug/mL vs nmol/L makes no difference here.
    FcRn_unbound <- target_total - complex + FcRn0 * (1 - frmax)
    pctUnoccupiedFcRn <- FcRn_unbound / FcRn0 * 100

    # Total serum IgG (g/L).
    IgG_obs <- igg_total

    # MG-ADL absolute change from baseline (points). Placebo effect turns on after first dose
    # (t > 0 gate). IgG-driven effect: S_IgG is reported per 10% IgG reduction; multiply by 10
    # to convert the fractional effect-compartment output to "number of 10% reductions".
    placebo_cfb <- (t > 0) * (idec_i + splacebo_i * t / 7)
    igg_cfb     <- 10 * sigg_i * effect * (SCORE_MGADL / 7)^pow_mgadl_slope_igg
    dMGADL      <- placebo_cfb + igg_cfb

    # ---- Residual-error models (per-assay / per-phase switches on PK; single form on others) ----
    addSd   <- addSd_Cc_elisa   * ELISA  + addSd_Cc_eclia   * (1 - ELISA)
    propSd  <- propSd_Cc_phase1 * STUDY_NIPOCALIMAB_PHASE1 + propSd_Cc_phase2 * (1 - STUDY_NIPOCALIMAB_PHASE1)

    Cc                ~ add(addSd) + prop(propSd)
    pctUnoccupiedFcRn ~ add(addSd_pctUnoccupiedFcRn) + prop(propSd_pctUnoccupiedFcRn)
    IgG_obs           ~ prop(propSd_IgG_obs)
    dMGADL            ~ add(addSd_dMGADL)
  })
}
