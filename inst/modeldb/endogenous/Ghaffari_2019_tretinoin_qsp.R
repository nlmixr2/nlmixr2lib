Ghaffari_2019_tretinoin_qsp <- function() {
  description <- paste(
    "QSP. Thrombomodulin (TM) upregulation by all-trans retinoic acid",
    "(tretinoin, RA) in cancer patients (Ghaffari 2019): a two-compartment",
    "oral RA pharmacokinetic model (Eqs 6-8) coupled to a gene-expression",
    "turnover model of TM and its mRNA (TMR; Eqs 1-5) and a soluble-TM (sTM)",
    "release model (Eqs 10-11). Free RA (1% of total plasma RA) drives the",
    "TM-gene transcription rate through a receptor/promoter-occupancy Hill",
    "term (Eq 3). Six ODE states: depot (RA dose, g), central and peripheral1",
    "(total RA concentration, M), tmr and tm (molar TMR and cellular TM) and",
    "stm (plasma soluble TM, M). Concentration-based PK ODEs: the central and",
    "peripheral states hold molar RA concentration, so dose only in the depot",
    "(oral). Deterministic: the paper reports no IIV or residual error.",
    "The downstream coagulation-cascade / thrombin-generation layer (ref 39,",
    "Sagar & Varner) is a separate published model, is not reproduced here,",
    "so Figs 13-15 are out of scope; this file reproduces the RA / TM / TMR /",
    "sTM dynamics (Figs 5, 7, 12).",
    sep = " "
  )
  reference <- paste(
    "Ghaffari P, Vafaei Sadr A, Jonker DM, Suenderhauf C, et al.; Analysis of",
    "the role of thrombomodulin in all-trans retinoic acid treatment of",
    "coagulation disorders in cancer patients. Theor Biol Med Model.",
    "2019;16(1):3. doi:10.1186/s12976-019-0099-z. PMID: 30764845.",
    "PMCID: PMC6376718. Model equations are in the main text (Eqs 1-11) and",
    "Additional file 1 (Eqs S1-S19); the pharmacokinetic point estimates and",
    "the Imax / IC_TMR / [REC1t] estimates are in Additional file 1 (Section 3",
    "and Figs S3-S4).",
    sep = " "
  )
  vignette <- "Ghaffari_2019_tretinoin_qsp"

  paper_specific_compartments <- c("tmr", "tm", "stm")

  paper_specific_parameters <- c("conc_transcription_factor_total", "raplasma_phys")

  units <- list(
    time = "h",
    dosing = "g",
    concentration = "M"
  )

  compartmentData <- list(
    depot = list(
      analyte = "all-trans retinoic acid (oral depot, amount)",
      units = "g",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "all-trans retinoic acid (total plasma/central concentration)",
      units = "M",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "all-trans retinoic acid (total peripheral concentration)",
      units = "M",
      specimen = "tissue",
      verified = TRUE
    ),
    tmr = list(
      analyte = "thrombomodulin mRNA (TMR)",
      units = "M",
      specimen = "tissue",
      verified = TRUE
    ),
    tm = list(
      analyte = "cellular thrombomodulin (TM)",
      units = "M",
      specimen = "tissue",
      verified = TRUE
    ),
    stm = list(
      analyte = "soluble thrombomodulin (sTM)",
      units = "M",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Cancer patients receiving oral all-trans retinoic acid (tretinoin).",
      "No individual patient data were fitted directly: the pharmacokinetic",
      "model was fit to literature plasma-RA curves (45 and 110 mg/m^2 oral",
      "doses) and the gene-expression model was trained on in vitro BxPC-3",
      "cell data (Horie et al.).",
      sep = " "
    ),
    dose_range = paste(
      "Oral RA 45 or 110 mg/m^2. With the assumed average body surface area of",
      "1.75 m^2 the dose amount placed in the depot is 0.07875 g (45 mg/m^2) or",
      "0.1925 g (110 mg/m^2).",
      sep = " "
    ),
    notes = paste(
      "Mechanistic QSP model. Gene-expression rate constants kdm, kdp, kd1 and",
      "kd2 are literature values (Table 1). The three PSO-estimated parameters",
      "(imax, ictmr, rec1t) are the medians of 150 valid solutions digitised",
      "by the maintainers from Additional file 1 Fig S3; the translation rate",
      "ktrans and basal transcription rate i0 are derived from the pre-dose",
      "steady state (Eqs 4-5), and the sTM release rate c1 from the sTM steady",
      "state (Eq 11). The problem is non-identifiable (the authors report an",
      "ensemble, not a unique solution); this file encodes one representative",
      "ensemble-median member.",
      sep = " "
    )
  )

  ini({
    # --- Two-compartment RA pharmacokinetics (Additional file 1, Section 3) ---
    # nlmefista maximum-likelihood fit to the plasma-RA data of Fig 5.
    lka <- fixed(log(0.62)); label("Oral absorption rate constant (1/h)") # Add. file 1 Sec 3: ka = 0.62 1/h
    lkel <- fixed(log(0.56)); label("First-order elimination (degradation) rate constant from central (1/h)") # Add. file 1 Sec 3: kd = 0.56 1/h
    lq <- fixed(log(0.011)); label("Intercompartmental clearance Q_cp (L/h)") # Add. file 1 Sec 3: Qcp = 0.011 L/h (Eqs S18-S19)
    lvc <- fixed(log(81.92)); label("Central volume of distribution (L)") # Add. file 1 Sec 3: Vc = 81.92 L
    lvp <- fixed(log(3.01)); label("Peripheral volume of distribution (L)") # Add. file 1 Sec 3: Vp = 3.01 L
    mw_ra <- fixed(300.4); label("Molar mass of all-trans retinoic acid (g/mol)") # Methods (Eq 7 text): M = 300.4 g/mol
    fu_ra <- fixed(0.01); label("Unbound fraction of RA in plasma / medium (fraction)") # Eq 9, Methods: free RA = 1% of total [45, 46]

    # --- TM gene-expression model (main text Eqs 1-5, Table 1) ---------------
    ksyn_tmr_max <- fixed(2.7e-10); label("Maximal TM-gene transcription rate (M/h)") # Add. file 1 Fig S3: median of 150 solutions ~2.7e-10 M/h (range 1.6e-12-1.6e-9, Table 1)
    kdeg_tmr <- fixed(0.256); label("TMR degradation rate constant (1/h)") # Table 1: k_dm = 0.256 1/h [71]
    kdeg_tm <- fixed(0.0845); label("TM degradation rate constant (1/h)") # Table 1: k_dp = 0.0845 1/h [72]
    kd_retinoic_acid_receptor <- fixed(8e-9); label("RA-to-retinoic-acid-receptor dissociation constant (M)") # Table 1: k_d1 = 8e-9 M [75]
    kd_dna_transcription_factor <- fixed(15e-9); label("DNA-transcription-factor-complex dissociation constant (M)") # Table 1: k_d2 = 15e-9 M [76]
    rbase_tmr <- fixed(4e-10); label("Pre-dose TMR concentration, also tmr(0) (M)") # Add. file 1 Fig S3: median ~4e-10 M (range 1.6e-11-1.6e-8, Table 1)
    rbase_tm <- fixed(1.895e-5); label("Pre-dose TM concentration, also tm(0) (M)") # Table 1: IC_TM in 1.65e-5-2.14e-5 M [40]; midpoint 1.895e-5 (consistent with ktrans median, Fig S4)
    conc_transcription_factor_total <- fixed(7e-8); label("Total transcription-factor concentration [REC1t] (M)") # Add. file 1 Sec 2.1 & Fig S3: mean ~7e-8 M

    # --- sTM release model (main text Eqs 10-11) ----------------------------
    kel_stm <- fixed(0.1); label("sTM elimination rate constant from plasma (1/h)") # Eq 10 text: c2 = 0.1 1/h [56]
    rbase_stm <- fixed(1e-9); label("Physiological soluble-TM concentration, also stm(0) (M)") # Eq 11 text: [sTM]0 = 1 nM
    raplasma_phys <- fixed(5e-9); label("Physiological plasma RA concentration used to set TM baseline (M)") # Eq 11 text: RA_plasma = 5 nM [46]
  })

  model({
    # Back-transform the log-scale PK parameters
    ka <- exp(lka)
    kel <- exp(lkel)
    q <- exp(lq)
    vc <- exp(lvc)
    vp <- exp(lvp)

    # Derived gene-expression parameters from the pre-dose (RA = 0) steady
    # state of Eqs 1-2 (main text Eqs 4-5 / Add. file 1 Eqs S9-S10)
    i0 <- kdeg_tmr * rbase_tmr # Eq 5: basal transcription rate (M/h)
    ktrans <- kdeg_tm * rbase_tm / rbase_tmr # Eq 4: translation rate constant (1/h)

    # Free RA driving transcription (Eq 9): 1% of the total central RA
    Cc_unbound <- fu_ra * central

    # TM-gene transcription rate (Eq 3 / Add. file 1 Eq S8): receptor-binding
    # and promoter-occupancy Hill term in free RA.
    itm <- ksyn_tmr_max * (Cc_unbound * conc_transcription_factor_total) /
      (Cc_unbound * conc_transcription_factor_total + kd_dna_transcription_factor * (Cc_unbound + kd_retinoic_acid_receptor))

    # Soluble-TM release rate constant c1 from the sTM steady state (Eq 11):
    # c1 = c2 * [sTM]0 / [TM]0, where [TM]0 is the steady-state cellular TM at
    # the physiological plasma RA (RA_plasma = 5 nM).
    conc_retinoic_acid_physiological_unbound <- fu_ra * raplasma_phys
    iphys <- ksyn_tmr_max * (conc_retinoic_acid_physiological_unbound * conc_transcription_factor_total) /
      (conc_retinoic_acid_physiological_unbound * conc_transcription_factor_total + kd_dna_transcription_factor * (conc_retinoic_acid_physiological_unbound + kd_retinoic_acid_receptor))
    tmr_ss_phys <- (iphys + i0) / kdeg_tmr
    tm0 <- ktrans * tmr_ss_phys / kdeg_tm
    c1 <- kel_stm * rbase_stm / tm0

    # Two-compartment RA pharmacokinetics in molar concentration units
    # (main text Eqs 6-8). kcp = q/vc and kpc = q/vp (Add. file 1 Eqs S18-S19);
    # the absorbed flux ka*depot/(vc*mw_ra) converts the depot amount (g) to a
    # molar central-concentration rate. Dose only in the depot compartment.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot / (vc * mw_ra) -
      (kel + q / vc) * central + (q / vc) * peripheral1
    d/dt(peripheral1) <- (q / vp) * central - (q / vp) * peripheral1

    # TM-gene expression (Eqs 1-2)
    d/dt(tmr) <- itm + i0 - kdeg_tmr * tmr
    d/dt(tm) <- ktrans * tmr - kdeg_tm * tm

    # Soluble-TM release (Eq 10)
    d/dt(stm) <- c1 * tm - kel_stm * stm

    # Pre-dose steady-state / physiological initial conditions
    tmr(0) <- rbase_tmr
    tm(0) <- rbase_tm
    stm(0) <- rbase_stm

    # Outputs
    Cc <- central # total plasma RA concentration (M)
    TMfold <- tm / rbase_tm # cellular TM fold-change vs pre-dose baseline (Fig 4)
  })
}
