Jost_2020_mercaptopurine <- function() {
  description <- "Semi-mechanistic PK/PD model of oral 6-mercaptopurine (6MP) myelosuppression during maintenance therapy for childhood acute lymphoblastic leukemia (Jost 2020, final model, Equation 1). A FIXED first-order-absorption 6MP plasma layer (ka, k20) feeds an active-metabolite 6-thioguanine-nucleotide (6-TGN) compartment via the fractional metabolic pathway FM3 * kme, with a body-surface-area-dependent 6-TGN clearance CL6tgn = 0.219 * BSA^1.16 L/day; the 6-TGN concentration then drives a linear effect Edrug = slope * 6-TGN that suppresses the proliferation rate of a Friberg-style myelosuppression chain (proliferating pool, three transit compartments, circulating neutrophils) with power-law rebound feedback (Base / ANC)^gamma. The entire PK layer is fixed from the 6MP model of Hawwa 2008 (ka = 31.2, k20 = 12.72, kme = 9.9216 1/day, F = 0.22, FM3 = 0.019); only the four PD parameters Base, ktr (= kprol), slope and gamma are estimated, each with log-normal IIV, and a proportional residual error on the absolute neutrophil count. Fitted to 4747 ANC measurements from 116 children; methotrexate PK was dropped because the constant 6MP:MTX dosing ratio made a separate MTX effect unidentifiable. Doses are in mg of 6MP, ANC is in G/L."
  reference <- paste(
    "Jost F, Zierk J, Le TTT, Raupach T, Rauh M, Suttorp M, Stanulla M, Metzler M, Sager S.",
    "Model-Based Simulation of Maintenance Therapy of Childhood Acute Lymphoblastic Leukemia.",
    "Front Physiol. 2020;11:217. doi:10.3389/fphys.2020.00217.",
    "PD estimates from Table 5 (in-sample / whole-data-set column); ODE structure from Equation 1.",
    "PK component (fixed): Hawwa AF, Collier PS, Millership JS, McCarthy A, Dempsey S, Cairns C, McElnay JC.",
    "Population pharmacokinetic and pharmacogenetic analysis of 6-mercaptopurine in paediatric patients",
    "with acute lymphoblastic leukaemia. Br J Clin Pharmacol. 2008;66(6):826-837.",
    "doi:10.1111/j.1365-2125.2008.03281.x (reproduced in Jost 2020 Table 2).",
    "Myelosuppression structure: Friberg LE, Henningsson A, Maas H, Nguyen L, Karlsson MO.",
    "J Clin Oncol. 2002;20(24):4713-4721. doi:10.1200/JCO.2002.02.140.",
    "The 6MP PK-only arm is modellib('Hawwa_2008_mercaptopurine').",
    sep = " "
  )
  vignette <- "Jost_2020_mercaptopurine"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mg/L",
    anc = "G/L"
  )

  # What each ODE state holds. The 6MP depot and central states carry drug
  # amount in mg; the 6-TGN compartment holds the active metabolite as an
  # apparent concentration (mg/L) with an apparent volume fixed to 1 L, which
  # is the ADVAN6 convention of the Hawwa 2008 PK model this layer is taken
  # from (the clearance term CL6tgn * x6tgn of Jost 2020 Equation 1 then has
  # mass-flow units). The five Friberg states hold neutrophil counts in G/L.
  compartmentData <- list(
    depot = list(analyte = "6-mercaptopurine (6MP)", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "6-mercaptopurine (6MP)", units = "mg", specimen = "plasma", verified = TRUE),
    central_tgn = list(
      analyte = "6-thioguanine nucleotides (6-TGN)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    precursor1 = list(analyte = "neutrophils", units = "G/L", specimen = "not applicable", verified = TRUE),
    precursor2 = list(analyte = "neutrophils", units = "G/L", specimen = "not applicable", verified = TRUE),
    precursor3 = list(analyte = "neutrophils", units = "G/L", specimen = "not applicable", verified = TRUE),
    precursor4 = list(analyte = "neutrophils", units = "G/L", specimen = "not applicable", verified = TRUE),
    circ = list(analyte = "neutrophils", units = "G/L", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area, computed from height and weight by the Mosteller formula (Jost 2020 section 2.1).",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the apparent clearance of the active metabolite 6-TGN as a power law anchored to BSA = 1 m^2: CL6tgn = 0.219 * BSA^1.16 L/day (Jost 2020 Table 2 / Equation 2; the Equation 2 coefficient 0.00914 is the same clearance on the 1/h scale, 0.00914 * 24 = 0.219 1/day). Cohort median 0.82 m^2, range 0.47-1.98 m^2 (Jost 2020 Table 1). Time-fixed at baseline within the source model.",
      source_name = "BSA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 116L,
    n_studies = 1L,
    age_range = "1.1-17.1 years (median 4.75)",
    weight_range = "10-90 kg (median 22)",
    height_range = "80-182.7 cm (median 112.45)",
    bsa_range = "0.47-1.98 m^2 (median 0.82)",
    sex_female_pct = 44.8,
    disease_state = "Children with de novo precursor-B-cell or T-cell acute lymphoblastic leukemia during oral maintenance therapy with daily 6-mercaptopurine plus weekly oral methotrexate, treated on the AIEOP-BFM 2000 and 2009 protocols.",
    dose_range = "6-Mercaptopurine 5-150 mg daily by mouth (median 40 mg; roughly 43 mg/m^2/day); concurrent methotrexate 1.25-60 mg weekly (median 15 mg). Chemotherapy was titrated to keep the white-blood-cell count in 1.5-3 G/L and reduced when ANC fell below 0.5 G/L.",
    regions = "Germany (university hospitals Erlangen and Dresden)",
    observations = "4747 ANC measurements retained after excluding 1150 measurements within 2 weeks of a C-reactive-protein level > 5 mg/L (probable infection); 56% of retained ANCs were below 2 G/L and 2% below 0.5 G/L. Mean follow-up 459 days (range 200-581).",
    notes = "A subset (WBC counts from nine patients) was also used by Le et al. 2018, whose PK/PD model Jost 2020 modified. The 6MP PK model (Hawwa 2008) is fixed and 6MP plasma was not measured in this cohort; only ANC was fitted. The estimated mean maturation time ntr/ktr = 20.3 days (487 h) is biologically implausibly long, which the authors discuss as a known limitation of the model class. Parameter estimation used NONMEM 7.4, FOCE with eta-epsilon interaction."
  )

  ini({
    # =========================================================================
    # PK layer -- FIXED from the 6MP model of Hawwa 2008 as reproduced in Jost
    # 2020 Table 2. All rate constants are on the 1/day scale used by Equation
    # 1 (the whole system runs in days; ANC is sampled weekly over ~459 days).
    # 6MP plasma was not measured in this cohort, so no PK parameter is
    # estimated. The 6MP central apparent volume is not identifiable and is
    # fixed to 1 L (ADVAN6 convention of the Hawwa 2008 model), so the central
    # clearance is numerically k20 = 12.72 1/day.
    # =========================================================================
    lka     <- fixed(log(31.2))
    label("ka: 6MP first-order absorption rate constant (1/day)")                  # Jost 2020 Table 2: ka = 31.2 1/day (Hawwa 2008; = 1.3 1/h)
    lfdepot <- fixed(log(0.22))
    label("F: oral bioavailability of 6MP (unitless)")                             # Jost 2020 Table 2: F = 0.22 (Hawwa 2008)
    lvc     <- fixed(log(1))
    label("V: 6MP central apparent volume; 1 L (not identifiable, 6MP not observed) (L)") # ADVAN6 convention of the Hawwa 2008 PK model (see vignette Errata)
    lcl     <- fixed(log(12.72))
    label("CL: 6MP total apparent clearance; = k20 * V (L/day)")                   # Jost 2020 Table 2: k20 = 12.72 1/day (Hawwa 2008; = 0.53 1/h); CL = k20 * 1 L
    fm  <- fixed(0.78)
    label("kme / k20: fraction of 6MP elimination that is metabolic (fraction)")   # Jost 2020 Table 2: kme = 9.9216 1/day = 0.78 * k20 (Hawwa 2008)
    lfm_6tgn    <- fixed(log(0.019))
    label("FM3: fractional metabolic transformation of 6MP into 6-TGN (unitless)") # Jost 2020 Table 2: FM3 = 0.019 (Hawwa 2008)

    # 6-TGN active-metabolite compartment. Apparent volume fixed to 1 L (same
    # ADVAN6 convention); the BSA-dependent clearance is the only BSA covariate
    # effect in the model.
    lvc_tgn <- fixed(log(1))
    label("V6tgn: 6-TGN apparent volume; 1 L (not identifiable) (L)")              # ADVAN6 convention of the Hawwa 2008 PK model (see vignette Errata)
    lcl_tgn <- fixed(log(0.219))
    label("CL6tgn: 6-TGN apparent clearance at BSA = 1 m^2 (L/day)")               # Jost 2020 Table 2 / Equation 2: CL6tgn = 0.219 * BSA^1.16 L/day (= 0.00914 * 24)
    cov_bsa_cl_tgn <- fixed(1.16)
    label("Power-law BSA exponent on 6-TGN apparent clearance (unitless)")         # Jost 2020 Equation 2: CL6tgn = 0.219 * BSA^1.16

    # Circulating-neutrophil elimination rate, FIXED (Jost 2020 Table 2: kma =
    # 2.3765 1/day, death rate of matured neutrophils). The proliferation rate
    # kprol is set equal to the estimated transition rate ktr for homeostasis
    # (Jost 2020 section 2.2), so no separate kprol parameter is estimated.
    lkout <- fixed(log(2.3765))
    label("kma: circulating-neutrophil elimination rate constant (1/day)")         # Jost 2020 Table 2: kma = 2.3765 1/day

    # =========================================================================
    # PD layer -- the ONLY estimated parameters (Jost 2020 Table 5, in-sample /
    # whole-data-set column; relative standard errors in parentheses there).
    # =========================================================================
    lrbase_anc <- log(2.34)
    label("Base: drug-free baseline absolute neutrophil count (10^9 cells/L)")     # Jost 2020 Table 5 in-sample: Base = 2.34 G/L (RSE 1%)
    lktr       <- log(0.148)
    label("ktr: transit rate through the maturation chain; = kprol (1/day)")       # Jost 2020 Table 5 in-sample: ktr = 0.148 1/day (RSE 0.4%)
    lslope     <- log(0.242)
    label("slope: linear drug-effect coefficient on 6-TGN concentration (L/mg)")   # Jost 2020 Table 5 in-sample: slope = 0.242 (RSE 0.2%)
    lpow_feedback     <- log(0.769)
    label("gamma: exponent of the (Base / ANC) rebound-feedback term (unitless)")  # Jost 2020 Table 5 in-sample: gamma = 0.769 (RSE 0.1%)

    # IIV. Jost 2020 Table 5 reports interindividual variability as coefficients
    # of variation of a log-normal model (Equations 5-8: param_i = param *
    # exp(eta_i)); for that model CV = sqrt(exp(omega^2) - 1), so omega^2 =
    # log(CV^2 + 1). The inversion is written out inline so it is auditable.
    etalrbase_anc ~ log(0.231^2 + 1)  # Jost 2020 Table 5 in-sample: CV(Base)  = 23.1% -> omega^2 = 0.051986
    etalktr       ~ log(0.165^2 + 1)  # Jost 2020 Table 5 in-sample: CV(ktr)   = 16.5% -> omega^2 = 0.026861
    etalslope     ~ log(0.449^2 + 1)  # Jost 2020 Table 5 in-sample: CV(slope) = 44.9% -> omega^2 = 0.183692
    etalpow_feedback     ~ log(0.107^2 + 1)  # Jost 2020 Table 5 in-sample: CV(gamma) = 10.7% -> omega^2 = 0.011384

    # Residual error. Jost 2020 Equation 9 is a purely proportional model on the
    # ANC, y = xma + xma * eps with eps ~ N(0, sigma^2); Table 5 reports
    # sigma^2 = 0.226 as a variance, so the proportional SD is sqrt(0.226).
    propSd_ANC <- sqrt(0.226)
    label("Proportional residual SD on ANC (fraction)")                            # Jost 2020 Table 5 in-sample: residual variance sigma^2 = 0.226 (RSE 2%); Equation 9 proportional
  })

  model({
    # ---- 1. PK parameters (all fixed, no IIV) ----
    ka     <- exp(lka)
    vc     <- exp(lvc)
    cl     <- exp(lcl)
    fmet   <- fm
    fm_6tgn    <- exp(lfm_6tgn)
    vc_tgn <- exp(lvc_tgn)
    cl_tgn <- exp(lcl_tgn) * BSA^cov_bsa_cl_tgn

    # ---- 2. PD individual parameters (estimated, log-normal IIV) ----
    rbase_anc <- exp(lrbase_anc + etalrbase_anc)
    ktr       <- exp(lktr + etalktr)
    slope     <- exp(lslope + etalslope)
    pow_feedback     <- exp(lpow_feedback + etalpow_feedback)
    kout      <- exp(lkout)

    # ---- 3. Micro-constants ----
    kel <- cl / vc    # k20 = 12.72 1/day
    kme <- fmet * kel # 0.78 * k20 = 9.9216 1/day (6MP metabolic rate)

    # ---- 4. PK ODEs (Jost 2020 Equation 1, 6MP -> 6-TGN; Hawwa 2008, day scale) ----
    # 6MP is eliminated from central only by k20 (total); the fraction FM3 * kme
    # of that flux forms the active metabolite 6-TGN, exactly as Hawwa 2008
    # implements its ADVAN6 model (the 6-methylmercaptopurine branch is not
    # tracked by Jost 2020). The 6-TGN compartment is cleared by the
    # BSA-dependent CL6tgn.
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <- ka * depot - kel * central
    d/dt(central_tgn) <- fm_6tgn * kme * central - (cl_tgn / vc_tgn) * central_tgn
    f(depot) <- exp(lfdepot)

    # 6-TGN apparent concentration (mg/L; apparent volume 1 L).
    Cc_tgn <- central_tgn / vc_tgn

    # ---- 5. Linear PD effect (Jost 2020 Equation 3) ----
    edrug <- slope * Cc_tgn

    # ---- 6. Friberg myelosuppression chain (Jost 2020 Equation 1) ----
    # X_pr -> precursor1 (proliferating pool), X_tr1..X_tr3 -> precursor2..4
    # (maturation transit chain), X_ma -> circ (circulating neutrophils = ANC).
    # kprol is fixed equal to ktr, so a single ktr drives proliferation and
    # transit. The drug impairs proliferation via (1 - edrug); rebound feedback
    # is (Base / ANC)^gamma.
    fb <- (rbase_anc / circ)^pow_feedback
    d/dt(precursor1) <- ktr * precursor1 * (1 - edrug) * fb - ktr * precursor1
    d/dt(precursor2) <- ktr * (precursor1 - precursor2)
    d/dt(precursor3) <- ktr * (precursor2 - precursor3)
    d/dt(precursor4) <- ktr * (precursor3 - precursor4)
    d/dt(circ)       <- ktr * precursor4 - kout * circ

    # ---- 7. Initial conditions (drug-free steady state; Jost 2020 Table 2) ----
    # X_pr(0) = X_tr1(0) = X_tr2(0) = X_tr3(0) = Base * kma / ktr; X_ma(0) = Base.
    precursor1(0) <- rbase_anc * kout / ktr
    precursor2(0) <- rbase_anc * kout / ktr
    precursor3(0) <- rbase_anc * kout / ktr
    precursor4(0) <- rbase_anc * kout / ktr
    circ(0)       <- rbase_anc

    # ---- 8. Observation ----
    # ANC (G/L) is the only observed endpoint; Cc_tgn (defined above) is exposed
    # for inspection of the fixed 6-TGN layer but is not observed in this study.
    ANC <- circ
    ANC ~ prop(propSd_ANC)
  })
}
