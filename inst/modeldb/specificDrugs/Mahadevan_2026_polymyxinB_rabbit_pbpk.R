Mahadevan_2026_polymyxinB_rabbit_pbpk <- function() {
  description <- "Preclinical (rabbit, New Zealand White). PBPK (whole-body, NONMEM 7.5 ADVAN13, FOCE-I). Polymyxin B (PMB) disposition after subcutaneous (SC) and intratracheal (IT) administration in rabbits -- the base model of Mahadevan 2026, transcribed from the deposited rabbit NONMEM control stream (Supplementary 'RABBIT PBPK NONMEM MODEL CODE'). Eighteen amount states: venous and arterial blood, eight perfusion-limited organs (brain, heart, muscle, skin, adipose, gut, lung, liver, spleen plus a lumped 'remainder'), a permeability-limited epithelial-lining-fluid (ELF) compartment coupled to the lung, a first-order SC depot, and a four-state kidney (vascular, tubular lumen, extravascular, and a non-specific deep-binding pool) that reproduces the prolonged renal accumulation of polymyxins. Perfusion-limited tissues distribute only the unbound, partition-corrected drug (concentration / tissue:plasma Kp); the lung Kp and unbound-Kp carry estimated route-specific scalars. Renal handling: glomerular filtration (fup*GFR) into the tubular lumen, first-order tubular reabsorption (Clreab = 9*urine flow) back into the extravascular space, passive vascular<->extravascular diffusion (Pappkidney*SAkidney), and reversible deep binding (Kbind/Kunbind). Hepatic (non-renal) elimination is a well-stirred intrinsic-clearance term derived from plasma clearance and the fraction excreted in urine. PARAMETERS DEFAULT TO THE INTRATRACHEAL (inhaled) FIT -- the paper's deliverable; the subcutaneous base-fit lung scalars, mucociliary clearance and residual error are given in the vignette and Errata and are reproduced by overriding five parameters. Deterministic typical-value simulator: no IIV was estimated ($OMEGA all FIX 0)."
  reference <- paste(
    "Mahadevan R, Yeshwante S, Sharma R, Valle Q, Cheng C, Sellers RS,",
    "Ramirez MS, Li J, Zhou QT, D'Argenio DZ, Rao GG. (2026).",
    "Physiologically Based Pharmacokinetic Modeling of Inhaled Polymyxin B:",
    "From Rabbit Optimization to Human Predictions.",
    "Pharm Res. doi:10.1007/s11095-026-04194-1. PMID 42754780. PMCID PMC13736267.",
    "Structure and ODEs: Supplementary 'RABBIT PBPK NONMEM MODEL CODE' (ADVAN13, NCOMP=18).",
    "Physiology: Supplementary Table S1. Drug-specific parameters: Supplementary Table S2.",
    "Estimated parameters and residual error: Table 1.",
    sep = " "
  )
  vignette <- "Mahadevan_2026_polymyxinB"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    amount = "mg",
    weight = "kg"
  )

  # SC doses enter the first-order `depot`; IT (inhaled) doses enter `a_elf`
  # directly. An IV arm (not studied in rabbits) would dose `a_venous`.
  dosing <- c("depot", "a_elf", "a_venous")

  # Whole-body PBPK organ states are genuinely paper-mechanistic; every amount
  # state carries the `a_` prefix (the SC `depot` is the one canonical state).
  paper_specific_compartment_pattern <- "^a_"

  # Every state is an AMOUNT in mg (the NONMEM $MODEL compartments). Tissue
  # concentrations are derived in model() as amount / organ volume. The blood
  # and ELF matrices are genuine assay specimens; organ states are homogenate
  # tissue. The kidney is split across four bookkeeping sub-states, none of
  # which is assayed on its own, so they carry specimen 'tissue' with the
  # physical interpretation in the analyte text.
  paper_specific_parameters <- c(
    "clp",
    "clreab",
    "deb",
    "fvol_kidney_vascular",
    "fvol_tubule",
    "kasc",
    "k_binding_kidney",
    "kunbind",
    "sa_kid",
    "skp_lung",
    "skpu_lung",
    "wt"
  )

  compartmentData <- list(
    a_venous = list(analyte = "polymyxin B", units = "mg", specimen = "plasma", verified = TRUE),
    a_arterial = list(analyte = "polymyxin B", units = "mg", specimen = "plasma", verified = TRUE),
    a_brain = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_heart = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_muscle = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_skin = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_adipose = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_gut = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_lung = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_spleen = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_kidney_vascular = list(
      analyte = "polymyxin B (renal vascular sub-compartment)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_kidney_tubule = list(
      analyte = "polymyxin B (renal tubular lumen / filtrate)",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    ),
    a_kidney_ev = list(
      analyte = "polymyxin B (renal extravascular / interstitial-cellular space)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_kidney_bound = list(
      analyte = "polymyxin B (non-specifically bound renal deep pool)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_rest = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    depot = list(analyte = "polymyxin B", units = "mg", specimen = "administration site", verified = TRUE),
    a_elf = list(analyte = "polymyxin B", units = "mg", specimen = "epithelial lining fluid", verified = TRUE)
  )

  # No covariates. Rabbit physiology is a fixed 3.2 kg reference animal
  # (Supplementary Table S1); every organ fraction is hard-coded in the
  # deposited control stream. Users wanting a different body weight override
  # `wt` via rxSolve(params = c(wt = ...)), which rescales every volume and
  # flow consistently.
  covariateData <- list()

  population <- list(
    species = "rabbit (New Zealand White)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "4-6 months",
    weight_range = "3.31 +/- 0.31 kg (study animals); 3.2 kg reference in the model",
    weight_median = "3.2 kg",
    sex_female_pct = NA_real_,
    disease_state = "Healthy rabbits (kinetic study, no disease model)",
    dose_range = "2 mg/kg single dose, subcutaneous (n=3) or intratracheal (n=3)",
    notes = paste(
      "Male and female New Zealand White rabbits with indwelling jugular-vein catheters.",
      "Plasma sampled at 0.25, 0.5, 1, 1.5, 2, 4 and 6 h; tissues (lung, kidney, liver, spleen)",
      "and ELF collected post-euthanasia at 0.5, 2 and 6 h (n=3-4 per time point, 3Rs sparse design).",
      "PMB B1 and B2 quantified by LC-MS/MS; LLOQ 0.055 mg/L. Reference physiology 3.2 kg,",
      "hematocrit 0.36 (Supplementary Table S1)."
    )
  )

  ini({
    # ================================================================
    # Rabbit physiology -- Supplementary Table S1 and the deposited $PK block.
    # All literature-sourced or study-design constants are fixed().
    # ================================================================
    wt <- fixed(3.2); label("Body weight (kg)")                                              # Table S1 Weight = 3.2 kg; $PK WT = 3.2
    hct <- fixed(0.36); label("Hematocrit (fraction)")                                       # Table S1 Hematocrit = 0.36; $PK HT = 0.36
    deb <- fixed(15.96); label("Cardiac output coefficient (L/h/kg^0.75)")                   # $PK DEB = 15.96; Table S1 cardiac output 38.185 L/h = 15.96*3.2^0.75
    gfr <- fixed(0.62); label("Glomerular filtration rate (L/h)")                            # Table S1 GFR = 0.62 L/h; $PK GFR = 0.62

    fq_brain <- fixed(0.018); label("Fraction of plasma flow to brain (unitless)")           # Table S1 FQ brain = 0.018
    fq_heart <- fixed(0.036); label("Fraction of plasma flow to heart (unitless)")           # Table S1 FQ heart = 0.036
    fq_skin <- fixed(0.077); label("Fraction of plasma flow to skin (unitless)")             # Table S1 FQ skin = 0.077
    fq_muscle <- fixed(0.293); label("Fraction of plasma flow to muscle (unitless)")         # Table S1 FQ muscle = 0.293
    fq_adipose <- fixed(0.060); label("Fraction of plasma flow to adipose (unitless)")       # Table S1 FQ adipose = 0.060
    fq_gut <- fixed(0.131); label("Fraction of plasma flow to gut (unitless)")               # Table S1 FQ GI = 0.131
    fq_spleen <- fixed(0.017); label("Fraction of plasma flow to spleen (unitless)")         # Table S1 FQ spleen = 0.017
    fq_hepatic_artery <- fixed(0.07); label("Fraction of plasma flow to hepatic artery (unitless)")  # Table S1 FQ hepatic artery = 0.07
    fq_kidney <- fixed(0.174); label("Fraction of plasma flow to kidney (unitless)")         # Table S1 FQ kidney = 0.174

    fvol_arterial <- fixed(0.02); label("Arterial blood volume as a fraction of body weight (unitless)")   # Table S1 FV artery = 0.02
    fvol_venous <- fixed(0.048); label("Venous blood volume as a fraction of body weight (unitless)")      # Table S1 FV venous = 0.048
    fvol_lung <- fixed(0.0068); label("Lung volume as a fraction of body weight (unitless)")               # Table S1 FV lung = 0.0068
    fvol_brain <- fixed(0.0056); label("Brain volume as a fraction of body weight (unitless)")             # Table S1 FV brain = 0.0056
    fvol_heart <- fixed(0.0024); label("Heart volume as a fraction of body weight (unitless)")             # Table S1 FV heart = 0.0024
    fvol_muscle <- fixed(0.54); label("Muscle volume as a fraction of body weight (unitless)")             # Table S1 FV muscle = 0.54
    fvol_skin <- fixed(0.044); label("Skin volume as a fraction of body weight (unitless)")                # Table S1 FV skin = 0.044
    fvol_adipose <- fixed(0.0375); label("Adipose volume as a fraction of body weight (unitless)")         # Table S1 FV adipose = 0.0375
    fvol_liver <- fixed(0.0287); label("Liver volume as a fraction of body weight (unitless)")             # Table S1 FV liver = 0.0287
    fvol_gut <- fixed(0.027); label("Gut volume as a fraction of body weight (unitless)")                  # Table S1 FV GI = 0.027
    fvol_spleen <- fixed(0.0004); label("Spleen volume as a fraction of body weight (unitless)")           # Table S1 FV spleen = 0.0004
    fvol_kidney <- fixed(0.0052); label("Kidney volume as a fraction of body weight (unitless)")           # Table S1 FV kidney = 0.0052
    fvol_kidney_vascular <- fixed(0.142); label("Vascular fraction of kidney volume (unitless)")           # Table S1 FV kidney,vascular = 0.142
    fvol_tubule <- fixed(0.2); label("Tubular fraction of kidney volume (unitless)")                       # Table S1 FV kidney_tubular = 0.2
    v_elf <- fixed(0.00122); label("Epithelial lining fluid volume (L)")                                 # Table S1 V ELF = 0.00122 L
    sa_kid <- fixed(133200); label("Surface area of kidney proximal tubular cells (cm^2)")               # Table 1 SAkidney,PTC = 133200 cm^2; $PK uses 133200

    # ================================================================
    # Drug-specific parameters.
    # Tissue:plasma partition coefficients (Rodgers-Rowland, Supplementary
    # Table S2) carried on the log scale per the lkp_<tissue> convention. The
    # $PK block prints them to more decimals than Table S2 rounds to, so the
    # $PK values are used.
    # ================================================================
    fu <- fixed(0.42); label("Fraction unbound in plasma (unitless)")                       # Table S2 fup = 0.42; $PK FUP = 0.42
    fe <- fixed(0.04); label("Fraction of dose excreted unchanged in urine (unitless)")      # Table S2 Fraction excreted in urine = 0.04; $PK fe = 0.04

    lkp_lung <- fixed(log(0.14112)); label("Lung:plasma partition coefficient, base (unitless)")        # $PK KLUN = 0.14112*SCALAR; Table S2 Kp lung = 0.141
    lkp_spleen <- fixed(log(0.08694)); label("Spleen:plasma partition coefficient (unitless)")          # $PK KSPL = 0.08694; Table S2 Kp spleen = 0.087
    lkp_liver <- fixed(log(0.06762)); label("Liver:plasma partition coefficient (unitless)")            # $PK KLIV = 0.06762; Table S2 Kp liver = 0.068
    lkp_brain <- fixed(log(0.06804)); label("Brain:plasma partition coefficient (unitless)")            # $PK KBRA = 0.06804; Table S2 Kp brain = 0.068
    lkp_heart <- fixed(log(0.1344)); label("Heart:plasma partition coefficient (unitless)")             # $PK KHRT = 0.1344; Table S2 Kp heart = 0.134
    lkp_skin <- fixed(log(0.16044)); label("Skin:plasma partition coefficient (unitless)")              # $PK KSKN = 0.16044; Table S2 Kp skin = 0.160
    lkp_muscle <- fixed(log(0.04956)); label("Muscle:plasma partition coefficient (unitless)")          # $PK KMUS = 0.04956; Table S2 Kp muscle = 0.050
    lkp_adipose <- fixed(log(0.0567)); label("Adipose:plasma partition coefficient (unitless)")         # $PK KADI = 0.0567; Table S2 Kp adipose = 0.057
    lkp_gut <- fixed(log(0.11844)); label("Gut:plasma partition coefficient (unitless)")                # $PK KGI = 0.11844; Table S2 Kp GI = 0.118

    # Carried from the deposited SC 1-compartment plasma fit and held fixed in
    # the PBPK run (NONMEM $THETA ... FIX); Table 1 reports them as estimates
    # with the sub-fit RSE.
    kasc <- fixed(6.55); label("First-order SC absorption rate constant (1/h)")              # Table 1 KaSC = 6.55 (RSE 16.3%); $THETA 6.55 FIX
    clp <- fixed(0.184); label("Plasma clearance (L/h)")                                      # $THETA CLP = 0.184 FIX; Table 1 rounds to 0.18 (RSE 5.4%)
    clreab <- fixed(0.0563); label("Tubular reabsorption clearance (L/h)")                    # $THETA CLREAB = 0.0563 FIX; Table 1 Clreab = 0.06 = 9*urine flow
    k_binding_kidney <- fixed(0.091); label("Renal non-specific binding rate constant (1/h)")           # $THETA KBIND = 0.091 FIX; Table 1 Kbind = 0.091
    kunbind <- fixed(0.0145); label("Renal non-specific unbinding rate constant (1/h)")      # $THETA KUNBIND = 0.0145 FIX; Table 1 Kunbind = 0.0145
    ps_lung_elf <- fixed(1.99); label("Lung<->ELF permeability-rate product (L/h)")                 # $THETA PSELF = 1.99 FIX; Table 1 = Papplung*SAlung*3.6 = 1.99

    # ----------------------------------------------------------------
    # Estimated parameters (NONMEM $THETA without FIX).
    # ----------------------------------------------------------------
    lkp_rest <- log(0.4); label("Remainder-tissue:plasma partition coefficient (unitless)")  # Table 1 Kprem = 0.4 (RSE 8.7%), Estimated; $THETA TVKPREM = 0.4
    # Pappkidney: Table 1 reports the final estimate 6.02e-7 cm/s (RSE 3%). The
    # $PK derives the renal passive-diffusion flow as Pappkidney*SAkidney*3.6;
    # with 6.02e-7 that is 0.29 L/h. Table 1 ALSO prints 'Passive diffusion ...
    # 0.60 L/h' via the same equation, which instead implies 1.25e-6 (the
    # $THETA initial 10^-5.9048). The two Table 1 entries are internally
    # inconsistent by ~2x; the reported final ESTIMATE (the value carrying the
    # 3% RSE) is used here. See vignette Errata.
    papp_kid <- 6.02e-7; label("Apparent permeability in kidney (cm/s)")                      # Table 1 Pappkidney = 6.02e-7 (RSE 3%), Estimated

    # Route-specific lung Kp scalars. DEFAULT = intratracheal (IT) fit (the
    # paper's inhaled deliverable). Subcutaneous base-fit values are
    # skp_lung = 0.67 and skpu_lung = 6.68 (Table 1 SKp,lun / SKpu,lun) --
    # override them (and clELF, addSd, propSd) for an SC simulation.
    skp_lung <- 10.1; label("Scalar on the lung:plasma partition coefficient (unitless)")              # Table 1 IT SKp,lun,IT = 10.1 (RSE 1%); SC fit 0.67
    skpu_lung <- 0.92; label("Scalar on the unbound lung:plasma partition coefficient (unitless)")     # Table 1 IT SKpu,lun,IT = 0.92 (RSE 2.7%); SC fit 6.68

    # Mucociliary clearance from ELF. Only estimated for the IT fit; the SC
    # control stream carries no such term (set clELF = 0 to reproduce SC).
    cl_elf <- 0.02; label("Mucociliary clearance from ELF (L/h)")                             # Table 1 IT ClELF = 0.02 (RSE 12.7%)

    # ----------------------------------------------------------------
    # Residual error (combined additive + proportional, Eq. 4). Table 1 reports
    # NONMEM $SIGMA VARIANCES: the proportional entry 0.2 (SC) equals the $SIGMA
    # EPS(2) initial 0.2, and the additive entries track the EPS(1) initial 0.1,
    # so the tabulated numbers are variances. add()/prop() take SDs, hence the
    # sqrt(). DEFAULT = IT fit; SC fit is addSd = sqrt(0.08), propSd = sqrt(0.2).
    # ----------------------------------------------------------------
    addSd <- sqrt(2.04); label("Additive residual error (mg/L)")                             # Table 1 IT additive variance 2.04 (RSE 27.8%); SD = sqrt(2.04)
    propSd <- sqrt(0.33); label("Proportional residual error (fraction)")                    # Table 1 IT proportional variance 0.33 (RSE 18.7%); SD = sqrt(0.33)
  })

  model({
    # ================================================================
    # 1. Plasma flows (L/h). Cardiac output is corrected to total plasma flow
    #    with hematocrit (CO = DEB*WT^0.75*(1-HCT)). Every organ flow is a
    #    fraction of CO; the remainder flow closes the circulation.
    # ================================================================
    co <- deb * wt^0.75 * (1 - hct)
    q_brain <- fq_brain * co
    q_heart <- fq_heart * co
    q_skin <- fq_skin * co
    q_muscle <- fq_muscle * co
    q_adipose <- fq_adipose * co
    q_gut <- fq_gut * co
    q_spleen <- fq_spleen * co
    q_hepart <- fq_hepatic_artery * co
    q_kidney <- fq_kidney * co
    q_liver <- q_hepart + q_gut + q_spleen
    q_rest <- co - (q_muscle + q_kidney + q_heart + q_liver + q_brain + q_skin + q_adipose)
    q_lung <- co

    # ================================================================
    # 2. Organ volumes (L). Remainder closes total body volume by subtraction.
    # ================================================================
    v_arterial <- fvol_arterial * wt
    v_venous <- fvol_venous * wt
    v_lung <- fvol_lung * wt
    v_brain <- fvol_brain * wt
    v_heart <- fvol_heart * wt
    v_muscle <- fvol_muscle * wt
    v_skin <- fvol_skin * wt
    v_adipose <- fvol_adipose * wt
    v_liver <- fvol_liver * wt
    v_gut <- fvol_gut * wt
    v_spleen <- fvol_spleen * wt
    v_kidney <- fvol_kidney * wt
    v_kidney_vascular <- fvol_kidney_vascular * v_kidney
    v_tubule <- fvol_tubule * v_kidney
    v_kidney_ev <- v_kidney - (v_kidney_vascular + v_tubule)
    v_rest <- wt - (v_arterial + v_venous + v_lung + v_brain + v_heart +
      v_skin + v_muscle + v_adipose + v_gut + v_liver + v_kidney + v_spleen)

    # ================================================================
    # 3. Partition coefficients, binding and clearances.
    #    The unbound lung Kp base is Kp_lung/fup (0.14112/0.42 = 0.336 in $PK).
    #    fu_ELF = fup / (0.6 + 0.4*fup) (Supplementary Eq. 3; 0.5469 for fup 0.42).
    # ================================================================
    kp_lung <- exp(lkp_lung) * skp_lung
    kpu_lung <- exp(lkp_lung) / fu * skpu_lung
    kp_spleen <- exp(lkp_spleen)
    kp_liver <- exp(lkp_liver)
    kp_brain <- exp(lkp_brain)
    kp_heart <- exp(lkp_heart)
    kp_skin <- exp(lkp_skin)
    kp_muscle <- exp(lkp_muscle)
    kp_adipose <- exp(lkp_adipose)
    kp_gut <- exp(lkp_gut)
    kp_rest <- exp(lkp_rest)

    fu_elf <- fu / (0.6 + 0.4 * fu)

    # Renal passive vascular<->extravascular diffusion (L/h): Pappkidney * SA * 3.6.
    psdiff <- papp_kid * sa_kid * 3.6

    # Hepatic (non-renal) intrinsic clearance from plasma clearance and fe,
    # well-stirred model ($PK CLH / CLINT / CLR block). The IF branch guards
    # the degenerate case CLH >= Q_liver (never reached in rabbit; retained for
    # faithfulness and for the allometrically scaled human sibling).
    clh <- clp * (1 - fe)
    if (clh >= q_liver) {
      clint <- (0.99 * q_liver) * q_liver / ((q_liver - 0.99 * q_liver) * fu)
      clr <- clp - (clint * fu * q_liver / (clint * fu + q_liver))
    } else {
      clint <- clh * q_liver / ((q_liver - clh) * fu)
      clr <- clp * fe
    }
    # Glomerular filtration clearance of unbound drug.
    clrpmb <- fu * gfr

    # ================================================================
    # 4. Tissue concentrations (mg/L).
    # ================================================================
    cven <- a_venous / v_venous
    cart <- a_arterial / v_arterial
    cbra <- a_brain / v_brain
    chrt <- a_heart / v_heart
    cmus <- a_muscle / v_muscle
    cskn <- a_skin / v_skin
    cadi <- a_adipose / v_adipose
    cgi <- a_gut / v_gut
    clun <- a_lung / v_lung
    cliv <- a_liver / v_liver
    cspl <- a_spleen / v_spleen
    ckidvas <- a_kidney_vascular / v_kidney_vascular
    ctub <- a_kidney_tubule / v_tubule
    ckidcel <- a_kidney_ev / v_kidney_ev
    crest <- a_rest / v_rest
    celf <- a_elf / v_elf

    # ================================================================
    # 5. ODE system -- 18 mass-balance amount states (mg), transcribed from the
    #    deposited $DES. Blood circulation: venous -> lung -> arterial ->
    #    organs -> venous. Perfusion-limited organs exchange the
    #    partition-corrected tissue concentration (C_tissue / Kp_tissue).
    #    The IT (inhaled) model adds mucociliary clearance -clELF*celf on the
    #    ELF state; the SC control stream omits it (clELF = 0).
    # ================================================================
    d/dt(a_venous) <- q_liver * (cliv / kp_liver) + q_kidney * ckidvas +
      q_rest * (crest / kp_rest) + q_brain * (cbra / kp_brain) +
      q_heart * (chrt / kp_heart) + q_muscle * (cmus / kp_muscle) +
      q_skin * (cskn / kp_skin) + q_adipose * (cadi / kp_adipose) -
      q_lung * cven + kasc * depot
    d/dt(a_arterial) <- q_lung * (clun / kp_lung) - q_lung * cart
    d/dt(a_brain) <- q_brain * cart - q_brain * (cbra / kp_brain)
    d/dt(a_heart) <- q_heart * cart - q_heart * (chrt / kp_heart)
    d/dt(a_muscle) <- q_muscle * cart - q_muscle * (cmus / kp_muscle)
    d/dt(a_skin) <- q_skin * cart - q_skin * (cskn / kp_skin)
    d/dt(a_adipose) <- q_adipose * cart - q_adipose * (cadi / kp_adipose)
    d/dt(a_gut) <- q_gut * cart - q_gut * (cgi / kp_gut)
    d/dt(a_lung) <- q_lung * cven - q_lung * (clun / kp_lung) -
      ps_lung_elf * (clun / kpu_lung) + ps_lung_elf * celf * fu_elf
    d/dt(a_liver) <- q_hepart * cart + q_spleen * (cspl / kp_spleen) +
      q_gut * (cgi / kp_gut) - q_liver * (cliv / kp_liver) -
      clint * fu * (cliv / kp_liver)
    d/dt(a_spleen) <- q_spleen * cart - q_spleen * (cspl / kp_spleen)
    d/dt(a_kidney_vascular) <- q_kidney * cart - clrpmb * ckidvas -
      q_kidney * ckidvas - psdiff * ckidvas + psdiff * ckidcel
    d/dt(a_kidney_tubule) <- clrpmb * ckidvas - clreab * ctub - clr * ctub
    d/dt(a_kidney_ev) <- clreab * ctub - k_binding_kidney * a_kidney_ev +
      kunbind * a_kidney_bound + psdiff * ckidvas - psdiff * ckidcel
    d/dt(a_kidney_bound) <- k_binding_kidney * a_kidney_ev - kunbind * a_kidney_bound
    d/dt(a_rest) <- q_rest * cart - q_rest * (crest / kp_rest)
    d/dt(depot) <- -kasc * depot
    d/dt(a_elf) <- ps_lung_elf * (clun / kpu_lung) - ps_lung_elf * celf * fu_elf - cl_elf * celf

    # ================================================================
    # 6. Observations. Plasma (venous) is the error-bearing endpoint; the
    #    tissue and ELF concentrations are reported as derived outputs. The
    #    paper applied the same combined error (Eq. 4) to all six assayed
    #    outputs (plasma, lung, kidney, liver, spleen, ELF) with one $SIGMA
    #    pair; here only Cc carries it (see vignette Errata).
    #    Total kidney concentration sums the four renal sub-states / V_kidney.
    # ================================================================
    Clung <- clun
    Cliver <- cliv
    Cspleen <- cspl
    Celf <- celf
    Ckidney <- (a_kidney_vascular + a_kidney_tubule + a_kidney_ev + a_kidney_bound) / v_kidney
    Cc <- cven
    Cc ~ add(addSd) + prop(propSd)
  })
}
