Demin_2013_celiacDisease_qsp <- function() {
  description <- "QSP (celiac disease immune response; 16 ODEs, 34 reaction rates, 54 parameters). Demin 2013 mechanistic model of the innate and adaptive mucosal immune response to dietary gluten in celiac disease: gluten transport across the epithelium, TG-2 deamidation, antigen presentation on DQ2/DQ8 APCs, IEL/T-cell activation, IL-15 and IFN-g/IL-21 cytokine loops, anti-gluten/anti-TG-2 antibody synthesis, zonulin-driven permeability, and the resulting intestinal villous-area loss. Deterministic (no IIV, no residual error). Default parameter set is a celiac patient on a gluten-containing diet; the vignette shows the gluten-free-diet, healthy, and candidate-drug (TG-2 inhibitor, anti-IFN-g, anti-IL-15, permeability inhibitor, DQ2-blocking peptide) scenarios by parameter change."
  reference <- paste(
    "Demin O, Smirnov S, Sokolov V, Cucurull-Sanchez L, Pichardo-Almarza C,",
    "Flores MV, Benson N, Demin O.",
    "Modeling of celiac disease immune response and the therapeutic effect of potential drugs.",
    "BMC Syst Biol. 2013;7:56.",
    "doi:10.1186/1752-0509-7-56. PMCID: PMC3706242.",
    "State variables from Additional file 1 Table 1;",
    "parameter values from Additional file 1 Table 2;",
    "steady-state targets from Additional file 1 Tables 3-4;",
    "ODE system and reaction rate laws from Additional file 1 (MathType equations).",
    sep = " "
  )
  vignette <- "Demin_2013_celiacDisease"
  dosing <- c("ggut")

  paper_specific_parameters <- c(
    "EC50_deam",
    "EC50_muc",
    "EC50_tg",
    "Ka_iel",
    "Kab_ta",
    "Kact_iec",
    "Kd_ab",
    "Kd_iel",
    "Kd_if21",
    "Ke_ab",
    "Kinh_iec",
    "Kinh_il15",
    "Km_tg",
    "Kstim_apc",
    "Kstim_t",
    "k_ieca_iec",
    "kab_ta",
    "kinflux",
    "kperm",
    "kr_apc",
    "ks1_if21",
    "ks2_if21",
    "ktransport_gluten",
    "shape_villous_area"
  )
  units <- list(
    time = "h",
    dosing = "pM (no dosing events in the published scenarios; the driver is the constant gluten influx kinflux in pM/h. A bolus of gluten concentration may be added to ggut in pM)",
    concentration = "pM (all species; cell populations expressed as pM, per the paper)"
  )

  # Every state is a species of the published immune-response reaction network;
  # none maps onto a canonical PK compartment role. Names are lowercase forms
  # of the Additional file 1 Table 1 variables.
  paper_specific_compartments <- c(
    "ggut",
    "iec",
    "ieca",
    "il15",
    "iel",
    "iela",
    "gmuc",
    "gd",
    "apc",
    "apca",
    "tcell",
    "ti",
    "if21",
    "ab",
    "ta",
    "zln"
  )

  # Issue #482 schema: analyte / amount units / intestinal matrix. analyte
  # from Additional file 1 Table 1; units in pM (all species); specimen uses
  # the nearest allowed value ('tissue' for the lamina propria, 'not
  # applicable' for the gut lumen, which has no standard bioanalytical matrix).
  # verified = TRUE: each checked against Table 1 of the source.
  compartmentData <- list(
    ggut = list(analyte = "native gluten peptides (lumen)", units = "pM", specimen = "not applicable", verified = TRUE),
    iec = list(
      analyte = "non-activated intestinal epithelial cells",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    ieca = list(analyte = "activated intestinal epithelial cells", units = "pM", specimen = "tissue", verified = TRUE),
    il15 = list(analyte = "interleukin-15", units = "pM", specimen = "tissue", verified = TRUE),
    iel = list(
      analyte = "non-activated intraepithelial lymphocytes",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    iela = list(
      analyte = "activated intraepithelial lymphocytes (natural killers)",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    gmuc = list(
      analyte = "native gluten peptides (lamina propria)",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    gd = list(
      analyte = "deamidated gluten peptides (lamina propria)",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    apc = list(
      analyte = "non-activated DQ2/DQ8 antigen-presenting cells",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    apca = list(
      analyte = "activated DQ2/DQ8 antigen-presenting cells",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    tcell = list(
      analyte = "non-activated T cells (T helper 1 + 17)",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    ti = list(analyte = "intermediate (transient) T cells", units = "pM", specimen = "tissue", verified = TRUE),
    if21 = list(
      analyte = "interferon-gamma + interleukin-21 (merged)",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    ab = list(analyte = "anti-gluten + anti-TG-2 antibodies", units = "pM", specimen = "tissue", verified = TRUE),
    ta = list(analyte = "activated T cells", units = "pM", specimen = "tissue", verified = TRUE),
    zln = list(analyte = "zonulin (lumen)", units = "pM", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 0,
    n_studies = 0,
    disease_state = "Celiac disease (autoimmune enteropathy triggered by dietary gluten in DQ2/DQ8 individuals). Default parameter set represents a celiac patient on a gluten-containing diet.",
    dose_range = "Not a dosing model. The driver is the constant gluten influx into the lumen (kinflux): gluten-containing diet (750000 pM/h) vs gluten-free diet (7500 pM/h); candidate drugs are modeled by altering the corresponding mechanistic rate constant.",
    regions = "n/a (no clinical trial; parameters compiled and fitted from in vitro / ex vivo / clinical literature, Additional file 1 Table 2)",
    notes = "Deterministic mechanistic QSP; no IIV, no residual error. Baseline (t = 0) initial conditions are the resting (healthy) cell levels of Additional file 1 Table 3 with all activated species, cytokines, antibodies and zonulin equal to zero; integrating forward under the gluten-containing influx drives the system to the celiac steady state of Additional file 1 Table 4."
  )

  ini({
    # === Compartment volumes (Additional file 1, 'Estimation of compartmental volumes') ===
    v_gut_lumen <- fixed(4.95)
    label("lumen volume (L)")
    v_lamina_propria <- fixed(2.18)
    label("lamina propria volume (L)")

    # === Gluten influx and lumen handling ===
    # Reaction 1 influx. Table 2 gives '750000/7500 pM/h' for the two diets:
    # 750000 pM/h = gluten-containing diet (default), 7500 pM/h = gluten-free
    # diet. Both reproduce the Table-4 steady states; see vignette Errata for the
    # reconciliation with the main-text wording (750 nM/h and 750 uM/h).
    kinflux <- fixed(750000)
    label("gluten influx into lumen, gluten-containing diet (pM/h)")
    kd_gut <- fixed(0.26) # reaction 2 [ref 15]
    label("lumen gluten degradation (1/h)")

    # === IEC (intestinal epithelial cells), reactions 3-6, 27 ===
    km_iec <- fixed(0.0001315) # reaction 3 [healthy steady state]
    label("IEC maturation (pM/h)")
    Kinh_iec <- fixed(3490802) # reaction 3
    label("antibody inhibition of IEC maturation (pM)")
    kd_iec <- fixed(0.015462) # reaction 4,6 [in vitro ref 14, Fig S9]
    label("IEC death (1/h)")
    Kd_ab <- fixed(3846978) # reaction 4,6
    label("antibody term in IEC death (pM)")
    Kd_iel <- fixed(0.003) # reaction 4,6
    label("activated-IEL term in IEC death (pM)")
    Kd_if21 <- fixed(43.39) # reaction 4,6
    label("IF-21 term in IEC death (pM)")
    kact_iec <- fixed(0.5) # reaction 5
    label("IEC activation by gluten (1/h)")
    Kact_iec <- fixed(5000) # reaction 5 [ref 29]
    label("gluten binding constant for IEC activation (pM)")
    # reaction 5 receptor counts P = 3, N = 10 [ref 30] are fixed integer
    # exponents baked into the occupancy polynomial in model(), not ini parameters.
    k_ieca_iec <- fixed(1.46) # reaction 27
    label("IEC inactivation, activated to resting (1/h)")

    # === IL-15, reactions 7-8 ===
    ksyn_il15_iec <- fixed(219) # reaction 7
    label("IL-15 synthesis by activated IEC (1/h)")
    ksyn_il15_apc <- fixed(275) # reaction 7
    label("IL-15 synthesis by activated APC (1/h)")
    kdeg_il15 <- fixed(0.5794) # reaction 8 [in vitro ref 11, Fig S5]
    label("IL-15 breakdown (1/h)")

    # === IEL (intraepithelial lymphocytes), reactions 9-12 ===
    km_iel <- fixed(0.00009) # reaction 9 [healthy steady state]
    label("IEL maturation (pM/h)")
    kd_iel <- fixed(0.05492) # reaction 10,12 [in vitro ref 12, Fig S6]
    label("IEL death (1/h)")
    Kinh_il15 <- fixed(1152.5) # reaction 10,12 [ref 12, Fig S7]
    label("IL-15 inhibition of IEL death (pM)")
    kact_iel <- fixed(1.69) # reaction 11
    label("IEL activation by IL-15 (1/h)")
    Ka_iel <- fixed(11.11) # reaction 11
    label("IL-15 half-saturation for IEL activation (pM)")

    # === Gluten transport across epithelium, reaction 13 ===
    ktransport_gluten <- fixed(0.6411) # reaction 13 [ex vivo ref 15, Fig S10]
    label("gluten transport rate (1/h)")
    ec50_zonulin_permeability <- fixed(1.13) # reaction 13 [ref 19-21, Fig S13]
    label("zonulin half-effect on permeability (pM)")
    kperm <- fixed(0.8) # reaction 13 [ref 19-21], value < 1
    label("zonulin maximal permeability factor (unitless)")

    # === Lamina gluten degradation, reactions 14-15 ===
    kd_muc <- fixed(0.26) # reaction 14 [ref 15]
    label("native lamina gluten degradation (1/h)")
    kd_deam <- fixed(0.26) # reaction 15 [ref 15]
    label("deamidated gluten degradation (1/h)")

    # === APC (DQ2/DQ8 antigen-presenting cells), reactions 16-19 ===
    kr_apc <- fixed(0.0000096) # reaction 16 [healthy steady state]
    label("APC recruitment (pM/h)")
    Kstim_apc <- fixed(2.32) # reaction 16
    label("IL-15 stimulation of APC recruitment (pM)")
    kd_apc <- fixed(0.0096) # reaction 17,19 [ref 31]
    label("APC death (1/h)")
    kact_apc <- fixed(0.35) # reaction 18
    label("APC activation by antigen (1/h)")

    # === Antigen EC50s (shared by APC activation r18 and Ab synthesis r25) [ref 32,33] ===
    EC50_tg <- fixed(700000) # reaction 18,25
    label("EC50 of deamidated-TG2 complex for antigen presentation (pM)")
    EC50_deam <- fixed(700000) # reaction 18,25
    label("EC50 of deamidated gluten for antigen presentation (pM)")
    EC50_muc <- fixed(3500000) # reaction 18,25; 5x higher = less immunogenic
    label("EC50 of native gluten for antigen presentation (pM)")

    # === T cells, reactions 20-22, 28, 34 ===
    kprod_tcell <- fixed(0.0000058) # reaction 20 [healthy steady state]
    label("T-cell maturation (pM/h)")
    kdeath_tcell <- fixed(0.00675) # reaction 21,28 [in vitro ref 16, Fig S11]
    label("T-cell death (1/h)")
    kact_tcell <- fixed(1.95) # reaction 22
    label("T-cell activation by activated APC (1/(pM*h))")
    Kstim_t <- fixed(147) # reaction 22
    label("IF-21 stimulation of T-cell activation (pM)")
    kact_t2 <- fixed(0.01) # reaction 34 [assumed]
    label("intermediate to activated T cell (1/h)")

    # === IF-21 (IFN-gamma + IL-21 merged), reactions 23-24 ===
    ks1_if21 <- fixed(3303.1) # reaction 23 [in vitro ref 13, Fig S8]
    label("IF-21 synthesis by activated IEL (1/h)")
    ks2_if21 <- fixed(12071) # reaction 23 (sum IFN-g 9256.74 + IL-21 2814.39)
    label("IF-21 synthesis by activated T cells (1/h)")
    kd_if21 <- fixed(0.15) # reaction 24 (average of IFN-g and IL-21)
    label("IF-21 breakdown (1/h)")

    # === Antibodies, reactions 25-26, 29-30 ===
    ksyn_antibody <- fixed(1.66) # reaction 25
    label("base antibody synthesis (pM/h)")
    kab_ta <- fixed(114703) # reaction 25
    label("activated-T-cell stimulation factor of Ab synthesis (unitless)")
    Kab_ta <- fixed(0.0042) # reaction 25
    label("activated-T half-saturation for Ab synthesis (pM)")
    kdeg_antibody <- fixed(0.001375) # reaction 26 [ref 34]
    label("antibody breakdown (1/h)")
    kdeg_antibody_antigen_complex <- fixed(0.00811) # reaction 29 [ref 35,36]
    label("Ab-native-peptide complex turnover (1/h)")
    kd_antibody_antigen <- fixed(3573320) # reaction 29,30
    label("Ab-antigen binding constant (pM)")
    kaff <- fixed(1.5) # reaction 30 [ref 1]
    label("deamidated-peptide greater Ab affinity factor (unitless)")

    # === Zonulin, reactions 31-32 ===
    ksyn_zonulin <- fixed(3327155) # reaction 31
    label("zonulin synthesis by activated IEC (1/h)")
    kdeg_zonulin <- fixed(0.56) # reaction 32
    label("zonulin breakdown (1/h)")

    # === TG-2 deamidation (Michaelis-Menten), reaction 33 ===
    kcat_tg <- fixed(1140) # reaction 33 [ref 37]
    label("TG-2 catalytic constant (1/h)")
    e0_tg <- fixed(35087.72) # reaction 33 [ref 38]
    label("total TG-2 concentration (pM)")
    Ke_ab <- fixed(147292.3) # reaction 33 [in vitro ref 17,18, Fig S12]
    label("antibody inhibition of TG-2 (pM)")
    Km_tg <- fixed(250000000) # reaction 33 [ref 37]
    label("deamidation Michaelis constant (pM)")

    # === Villous-area empirical function (Additional file 1, VA function) ===
    shape_villous_area <- fixed(48.23) # [in vivo ref 28, Fig S14]
    label("villous-area shape constant (unitless)")
    rbase_iec <- fixed(0.0085) # [ref 26,27]
    label("healthy total-IEC concentration (pM)")

    # Deterministic QSP: nominal residual error only.
    propSd <- fixed(0.001)
    label("nominal proportional residual error (fraction)")
  })

  model({
    # volume ratio (only non-cancelling volume factor: lumen vs lamina reactions)
    rr <- v_lamina_propria / v_gut_lumen
    iec_total <- iec + ieca

    # --- TG-2 deamidation and the deamidated-peptide/TG-2 complex (antibody-inhibited) ---
    tgInh <- 1 / (1 + ab / Ke_ab)
    tgComplex <- e0_tg * gmuc * tgInh / (Km_tg + gmuc) # enzyme-substrate complex (quasi-steady-state)

    # --- antigen-presentation load (shared by APC activation and Ab synthesis) ---
    agLoad <- tgComplex / (EC50_tg + tgComplex) + gd / (EC50_deam + gd) + gmuc / (EC50_muc + gmuc)

    # --- epithelial permeability and gluten transport (reaction 13) ---
    perm <- 1 - (1 + kperm * zln / ec50_zonulin_permeability) / (1 + zln / ec50_zonulin_permeability)
    jtrans <- ktransport_gluten * ((1 - (iec_total / rbase_iec)^3) + perm) * (ggut - gmuc)

    # --- IEC receptor-occupancy activation function (reaction 5) ---
    # fraction of IEC with at least P = 3 of N = 10 CXCR3 receptors occupied by
    # gluten; written as the geometric-sum ratio sum(x^3..x^10)/sum(x^0..x^10)
    # (equals the paper's closed form but has no removable singularity at x = 1).
    xocc <- ggut / Kact_iec
    numOcc <- xocc^3 * (1 + xocc + xocc^2 + xocc^3 + xocc^4 + xocc^5 + xocc^6 + xocc^7)
    denOcc <- 1 + xocc + xocc^2 + xocc^3 + xocc^4 + xocc^5 + xocc^6 + xocc^7 + xocc^8 + xocc^9 + xocc^10
    focc <- numOcc / denOcc

    # --- reaction rates (each already divided by its compartment volume) ---
    iecDeath <- 1 + ab / Kd_ab + iela / Kd_iel + if21 / Kd_if21
    il15Inh <- 1 / (1 + il15 / Kinh_il15)

    v1 <- kinflux
    v2 <- kd_gut * ggut
    v3 <- km_iec * (1 / (1 + ab / Kinh_iec))
    v4 <- kd_iec * iec * iecDeath
    v5 <- kact_iec * iec * focc
    v6 <- kd_iec * ieca * iecDeath
    v7 <- ksyn_il15_iec * ieca + ksyn_il15_apc * apca
    v8 <- kdeg_il15 * il15
    v9 <- km_iel
    v10 <- kd_iel * iel * il15Inh
    v11 <- kact_iel * il15 * iel / (il15 + Ka_iel)
    v12 <- kd_iel * iela * il15Inh
    v14 <- kd_muc * gmuc
    v15 <- kd_deam * gd
    v16 <- kr_apc * (1 + il15 / Kstim_apc)
    v17 <- kd_apc * apc
    v18 <- kact_apc * apc * agLoad
    v19 <- kd_apc * apca
    v20 <- kprod_tcell
    v21 <- kdeath_tcell * tcell
    v22 <- kact_tcell * tcell * apca * (1 + if21 / Kstim_t)
    v23 <- ks1_if21 * iela + ks2_if21 * ta
    v24 <- kd_if21 * if21
    v25 <- ksyn_antibody * (1 + kab_ta * ta / (Kab_ta + ta)) * agLoad
    v26 <- kdeg_antibody * ab
    v27 <- k_ieca_iec * ieca
    v28 <- kdeath_tcell * ta
    v29 <- kdeg_antibody_antigen_complex * gmuc * ab / kd_antibody_antigen
    v30 <- kdeg_antibody_antigen_complex * kaff * gd * ab / kd_antibody_antigen
    v31 <- ksyn_zonulin * ieca
    v32 <- kdeg_zonulin * zln
    v33 <- kcat_tg * e0_tg * gmuc * tgInh / (Km_tg + gmuc)
    v34 <- kact_t2 * ti

    # --- ODE system (dx/dt = (sum of reaction fluxes)/V_compartment) ---
    d/dt(ggut) <- v1 - v2 - rr * jtrans
    d/dt(iec) <- v3 - v4 - v5 + v27
    d/dt(ieca) <- v5 - v6 - v27
    d/dt(il15) <- v7 - v8
    d/dt(iel) <- v9 - v10 - v11
    d/dt(iela) <- v11 - v12
    d/dt(gmuc) <- jtrans - v14 - v29 - v33
    d/dt(gd) <- v33 - v15 - v30
    d/dt(apc) <- v16 - v17 - v18
    d/dt(apca) <- v18 - v19
    d/dt(tcell) <- v20 - v21 - v22
    d/dt(ti) <- v22 - v34
    d/dt(if21) <- v23 - v24
    d/dt(ab) <- v25 - v26 - v29 - v30
    d/dt(ta) <- v34 - v28
    d/dt(zln) <- rr * (v31 - v32)

    # --- initial conditions: resting (healthy) baseline, Table 3 ---
    iec(0) <- 0.0085 # healthy total IEC [ref 26,27]
    iel(0) <- 0.0017 # healthy IEL [ref 25]
    apc(0) <- 0.001 # healthy APC [ref 24]
    tcell(0) <- 0.00085 # healthy T cells [ref 25]
    # all activated species, cytokines, antibodies, zonulin and gluten start at 0

    # --- outputs ---
    # villous area (% of healthy); 100% at iectot = IEC0, 0% at iectot = 0
    VA <- shape_villous_area^(1 - iec_total / rbase_iec) * (iec_total / rbase_iec)^4 * 100
    # primary observation: antibody level (pM)
    Cc <- ab
    Cc ~ prop(propSd)
  })
}
