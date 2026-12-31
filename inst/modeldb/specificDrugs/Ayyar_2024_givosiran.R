Ayyar_2024_givosiran <- function() {
  description <- "Mechanistic translational PK model for the GalNAc-siRNA givosiran (Ayyar & Song 2024) parameterized for human (70 kg adult). 22-ODE system covering SC depot, central plasma (parent + AS(N-1)3' active metabolite), competitive ASGPR receptor binding (free target, parent-target complex, metabolite-target complex), receptor-mediated hepatocyte internalization, endolysosomal sequestration / degradation / endosomal escape, free cytoplasmic siRNA, RISC-loaded siRNA (combined parent + metabolite), kidney vascular and tissue distribution with a deep bound pool and GFR elimination - for parent and metabolite. Pharmacodynamic ALAS1 mRNA silencing (rat-only in the paper) is not included in the human parameterization."
  reference <- "Ayyar VS, Song D. Mechanistic Pharmacokinetics and Pharmacodynamics of GalNAc-siRNA: Translational Model Involving Competitive Receptor-Mediated Disposition and RISC-Dependent Gene Silencing Applied to Givosiran. J Pharm Sci. 2024;113(1):176-190. doi:10.1016/j.xphs.2023.10.026"
  vignette <- "Ayyar_2024_givosiran"
  paper_specific_compartments <- c("cyto", "cyto_asn1", "risc")
  paper_specific_parameters <- c(
    "lrisc_total",
    "lkassk",
    "lkdisk",
    "lkassl",
    "lkdisl",
    "lf_escape_endosome",
    "lkdege",
    "lk_cleavage_galnac",
    "lkonapp",
    "lkcomplx",
    "lkdegc"
  )

  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    depot = list(analyte = "givosiran", units = "nmol", specimen = "administration site", verified = FALSE),
    central = list(analyte = "givosiran", units = "nmol", specimen = "plasma", verified = FALSE),
    central_asn1 = list(
      analyte = "AS(N-1)3' givosiran metabolite",
      units = "nmol",
      specimen = "plasma",
      verified = FALSE
    ),
    target = list(analyte = "ASGPR receptor", units = "nmol", specimen = "not applicable", verified = FALSE),
    complex = list(
      analyte = "givosiran - ASGPR complex",
      units = "nmol",
      specimen = "not applicable",
      verified = FALSE
    ),
    complex_asn1 = list(
      analyte = "AS(N-1)3' givosiran metabolite - ASGPR complex",
      units = "nmol",
      specimen = "not applicable",
      verified = FALSE
    ),
    liver = list(analyte = "givosiran", units = "nmol", specimen = "tissue", verified = FALSE),
    liver_asn1 = list(
      analyte = "AS(N-1)3' givosiran metabolite",
      units = "nmol",
      specimen = "tissue",
      verified = FALSE
    ),
    liver_endo = list(analyte = "givosiran", units = "nmol", specimen = "tissue", verified = FALSE),
    liver_endo_asn1 = list(
      analyte = "AS(N-1)3' givosiran metabolite",
      units = "nmol",
      specimen = "tissue",
      verified = FALSE
    ),
    liver_deep = list(analyte = "givosiran", units = "nmol", specimen = "tissue", verified = FALSE),
    liver_deep_asn1 = list(
      analyte = "AS(N-1)3' givosiran metabolite",
      units = "nmol",
      specimen = "tissue",
      verified = FALSE
    ),
    cyto = list(analyte = "givosiran", units = "nmol", specimen = "not applicable", verified = FALSE),
    cyto_asn1 = list(
      analyte = "AS(N-1)3' givosiran metabolite",
      units = "nmol",
      specimen = "not applicable",
      verified = FALSE
    ),
    risc = list(
      analyte = "RISC-loaded siRNA (givosiran + AS(N-1)3' metabolite)",
      units = "nmol",
      specimen = "not applicable",
      verified = FALSE
    ),
    kidney_vas = list(analyte = "givosiran", units = "nmol", specimen = "tissue", verified = FALSE),
    kidney_vas_asn1 = list(
      analyte = "AS(N-1)3' givosiran metabolite",
      units = "nmol",
      specimen = "tissue",
      verified = FALSE
    ),
    kidney = list(analyte = "givosiran", units = "nmol", specimen = "tissue", verified = FALSE),
    kidney_asn1 = list(
      analyte = "AS(N-1)3' givosiran metabolite",
      units = "nmol",
      specimen = "tissue",
      verified = FALSE
    ),
    kidney_deep = list(analyte = "givosiran", units = "nmol", specimen = "tissue", verified = FALSE),
    kidney_deep_asn1 = list(
      analyte = "AS(N-1)3' givosiran metabolite",
      units = "nmol",
      specimen = "tissue",
      verified = FALSE
    )
  )

  covariateData <- list()

  population <- list(
    n_subjects = NA_integer_,
    n_studies = 1,
    age_range = "adult",
    weight_range = "70 kg reference adult (model parameters scaled / calibrated to a 70 kg human)",
    sex_female_pct = NA_real_,
    species = "Human (70 kg). The paper additionally fits a rat (0.25 kg) parameterization including the ALAS1 mRNA silencing PD layer and a cynomolgus monkey parameterization; both are summarized in the assumptions section of the validation vignette but are not packaged in this file.",
    disease_state = "Adults with acute hepatic porphyria (AHP) - validation cohort is the published Phase 1 SC dose-ranging study (Ayyar 2024 reference 26).",
    dose_range = "0.35, 1, 2.5, 5 mg/kg SC single dose (validation cohort, Fig 6). Model is structurally suitable for IV bolus / short infusion as well; SC bioavailability fixed F = 0.9.",
    regions = "Multi-source - rat and monkey datasets digitized from published literature; human single-dose PK from a published Phase 1 study (ENVISION program for givosiran).",
    notes = "Pooled time-course data fit with the Nelder-Mead simplex algorithm (without inter-individual variability) in Monolix 2020R1; final human predictions in Fig 6 use Monte Carlo simulations with assumed 20% CV on ka, Vc, and kint (Ayyar 2024 p.184-185, Methods). The packaged model retains those 20% CV IIV terms and otherwise operates as a typical-value mechanistic simulator.",
    scope_note = "Mechanistic translational PK model: parameters are mechanistic constants. Human values are scaled allometrically from rat (or monkey) and calibrated within < ~20% to match observed Phase 1 plasma profiles. No residual error is fitted to the human cohort - the published prediction interval (Fig 6 shaded region) is generated from the IIV terms alone. PD (ALAS1 mRNA silencing in liver) was characterized in rat only and is not included in this human-parameter file."
  )

  ini({
    # =============================================================
    # ASGPR (asialoglycoprotein receptor) - Table 1, ASGPR section
    # Human values, scaled / calibrated as noted; see footnotes a, c.
    # =============================================================
    ltarget_total   <- log(340);     label("Baseline ASGPR density in liver (nM)")                     # Table 1, human: 340 (footnote a, see Ayyar 2021)
    lkdeg   <- log(1.9);     label("ASGPR turnover (degradation) rate constant (1/h)")          # Table 1, human (calibrated 1.9; initial scale-up 2.4); footnote b: kdeg = kint
    lkoff   <- log(1.32);    label("Tris-GalNAc-ASGPR dissociation rate constant (1/h)")        # Table 1, shared across species: 1.32 (Ayyar 2021)
    lkint   <- log(1.9);     label("Tris-GalNAc-ASGPR complex internalization rate (1/h)")      # Table 1, human (calibrated 1.9; initial scale-up 2.4)
    lkd     <- log(27.7);    label("Tris-GalNAc-ASGPR equilibrium dissociation constant (nM)")  # Table 1, shared rat/human: 27.7 (30% RSE in rat fit)

    # =============================================================
    # Central compartment - Table 1, Central compartment section
    # =============================================================
    lka     <- log(0.036);   label("SC absorption rate constant (1/h)")                         # Table 1, human (calibrated, footnote c; initial allometric 0.03 with babs=-0.27)
    lfdepot <- log(0.9);     label("SC bioavailability (fraction)")                             # Table 1, fixed in all species at 0.9
    lvc     <- log(2.8);     label("Central volume of distribution (L)")                        # Table 1, human (calibrated 2.8 ~ human plasma volume; initial scale-up 3.13)
    lcl_formation_elimination_asn1    <- log(3.7);     label("Metabolite (AS(N-1)3') formation / elimination clearance (L/h)") # Table 1, human (footnote c, calibrated to human plasma PK)

    # =============================================================
    # Kidney - Table 1, Kidney section
    # All physiological values fixed; no estimation.
    # =============================================================
    lq_kidney   <- log(23.5);    label("Renal plasma flow Q_kid (L/h)")                             # Table 1, human (physiological)
    lv_kidney     <- log(0.296);   label("Kidney interstitial and cellular volume V_k (L)")           # Table 1, human (physiological)
    lv_kidney_vascular  <- log(0.0182);  label("Kidney plasma vascular volume V_k_vas (L)")                 # Table 1, human (physiological)
    lgfr    <- log(7.20);    label("Glomerular filtration rate GFR (L/h)")                      # Table 1, human (physiological)
    lfu_kidney    <- log(0.04);    label("Kidney free fraction f_u_k (unitless)")                     # Table 1, shared (35% RSE rat fit)
    lfu_gfr  <- log(1);       label("Fraction renally filtered f_u_GFR (unitless)")              # Table 1, footnote g: free non-ASGPR-bound siRNA assumed subject to GFR
    lkassk  <- log(2.9);     label("Kidney binding association constant k_ass_k (1/h)")         # Table 1, shared rat/human: 2.9 (18% RSE)
    lkdisk  <- log(0.004);   label("Kidney binding dissociation constant k_dis_k (1/h)")        # Table 1, shared rat/human: 0.004 (8% RSE)

    # =============================================================
    # Liver (hepatocyte) - Table 1, Liver section
    # =============================================================
    lkassl   <- log(0.00035); label("Liver binding association constant k_ass_l (1/h)")          # Table 1, shared rat/human: 0.00035 (58% RSE)
    lkdisl   <- log(0.0036);  label("Liver binding dissociation constant k_dis_l (1/h)")         # Table 1, shared rat/human: 0.0036 (29% RSE)
    lv_hepatocyte    <- log(0.69);    label("Liver hepatocyte cellular volume V_hep (L)")                # Table 1, human (allometric exponent b_vol=1.0; rat 0.00272 L)
    lf_escape_endosome    <- log(0.01);    label("Escaped fraction of endosomal siRNA f_esc (unitless)")      # Table 1, fixed at 0.01 (1%); paper text p.180
    lkdege   <- log(0.007);   label("Endosomal degradation rate constant k_deg_e (1/h)")         # Table 1, human (allometric, b_deg=-0.24; rat 0.028, monkey 0.013)
    lk_cleavage_galnac    <- log(1.32);    label("GalNAc cleavage rate from GalNAc-siRNA k_cle (1/h)")        # Table 1, shared across species: 1.32 (= k_off; Ayyar 2021)
    lkonapp  <- log(1.4e-5);  label("RISC association rate constant k_on_app (1/(nM*h))")        # Table 1, shared rat/human: 1.4e-5 (36% RSE)
    lrisc_total <- log(30);      label("Total liver RISC concentration RISC_tot (nM)")              # Table 1, fixed across species: 30 (paper Table 1)
    lkcomplx <- log(0.042);   label("RISC-loaded siRNA degradation rate k_complx (1/h)")         # Table 1, shared rat/human: 0.042 (31% RSE)
    lkdegc   <- log(0.01);    label("Cytosolic free-siRNA degradation rate k_deg_c (1/h)")       # Table 1, shared across species: 0.01

    # =============================================================
    # IIV - 20% CV assumed by paper for human Monte Carlo simulation
    # (Ayyar 2024 p.184: "Monte Carlo simulations, incorporating
    # variability and uncertainty in ka, Vc, and kint, were performed
    # to predict the plasma PK of givosiran and AS(N-1)3' givosiran in
    # 500 simulated subjects"; assumed 20% CV stated in same paragraph
    # and in the Discussion p.187).
    # omega^2 = log(CV^2 + 1) = log(1.04) = 0.0392.
    # =============================================================
    etalka   ~ 0.0392
    etalvc   ~ 0.0392
    etalkint ~ 0.0392
  })

  model({
    # 1. Individual parameters
    target_total    <- exp(ltarget_total)
    kdeg    <- exp(lkdeg)
    koff    <- exp(lkoff)
    kint    <- exp(lkint + etalkint)
    kd      <- exp(lkd)
    ka      <- exp(lka + etalka)
    vc      <- exp(lvc + etalvc)
    cl_formation_elimination_asn1     <- exp(lcl_formation_elimination_asn1)
    q_kidney    <- exp(lq_kidney)
    v_kidney      <- exp(lv_kidney)
    v_kidney_vascular   <- exp(lv_kidney_vascular)
    gfr     <- exp(lgfr)
    fu_kidney     <- exp(lfu_kidney)
    fu_gfr   <- exp(lfu_gfr)
    kassk   <- exp(lkassk)
    kdisk   <- exp(lkdisk)
    kassl   <- exp(lkassl)
    kdisl   <- exp(lkdisl)
    v_hepatocyte    <- exp(lv_hepatocyte)
    f_escape_endosome    <- exp(lf_escape_endosome)
    kdege   <- exp(lkdege)
    k_cleavage_galnac    <- exp(lk_cleavage_galnac)
    konapp  <- exp(lkonapp)
    risc_total <- exp(lrisc_total)
    kcomplx <- exp(lkcomplx)
    kdegc   <- exp(lkdegc)

    # 2. Secondary parameters (Table 1 footnotes)
    # k_syn = k_deg * R_tot (steady-state ASGPR turnover; nM/h)
    # k_on  = k_off / K_D   (1/(nM h))
    ksyn <- kdeg * target_total
    kon  <- koff / kd

    # 3. Concentrations derived from amount states
    # Plasma (parent + metabolite) live in central volume Vc:
    Cp     <- central / vc
    Cp_m   <- central_asn1 / vc
    # Free ASGPR and receptor complexes are also tracked in the central
    # volume Vc - the paper's simplifying assumption (text p.180:
    # "GalNAc-siRNA concentrations in plasma closely reflect those
    # available for binding ASGPR in liver interstitial fluid"):
    Rf     <- target / vc
    RC     <- complex / vc
    RCm    <- complex_asn1 / vc
    # Cytoplasmic and RISC concentrations live in V_hep:
    cytoC  <- cyto / v_hepatocyte
    cytoCm <- cyto_asn1 / v_hepatocyte
    RISC   <- risc / v_hepatocyte
    # Kidney compartments:
    Ckvas   <- kidney_vas / v_kidney_vascular
    Ckvas_m <- kidney_vas_asn1 / v_kidney_vascular
    Ck      <- kidney / v_kidney
    Ck_m    <- kidney_asn1 / v_kidney

    # 4. Receptor-binding fluxes (nmol/h) - parent and metabolite
    flux_par_bind   <- kon * Cp   * Rf  * vc
    flux_par_unbind <- koff * complex
    flux_par_int    <- kint * complex
    flux_met_bind   <- kon * Cp_m * Rf  * vc
    flux_met_unbind <- koff * complex_asn1
    flux_met_int    <- kint * complex_asn1

    # RISC-loading fluxes (nmol/h)
    RISC_unbound <- risc_total - RISC
    flux_par_risc <- konapp * cyto      * RISC_unbound
    flux_met_risc <- konapp * cyto_asn1 * RISC_unbound

    # 5. ODE system (paper Eqs 1-20 in amount form)
    # SC absorption depot
    d/dt(depot) <- -ka * depot

    # Eq 1: parent givosiran in central plasma (nmol)
    d/dt(central) <- ka * depot -
                     flux_par_bind + flux_par_unbind -
                     cl_formation_elimination_asn1 * Cp -
                     q_kidney * Cp + q_kidney * Ckvas

    # Eq 2: AS(N-1)3' metabolite in central plasma (nmol)
    d/dt(central_asn1) <- cl_formation_elimination_asn1 * Cp -
                          flux_met_bind + flux_met_unbind -
                          cl_formation_elimination_asn1 * Cp_m -
                          q_kidney * Cp_m + q_kidney * Ckvas_m

    # Eq 3: free ASGPR (target, nmol) - amount form of dRf/dt * Vc
    d/dt(target) <- ksyn * vc - kdeg * target -
                    flux_par_bind + flux_par_unbind -
                    flux_met_bind + flux_met_unbind

    # Eq 4: parent-ASGPR complex (nmol)
    d/dt(complex) <- flux_par_bind - flux_par_unbind - flux_par_int

    # Eq 5: metabolite-ASGPR complex (nmol)
    d/dt(complex_asn1) <- flux_met_bind - flux_met_unbind - flux_met_int

    # Eq 6: internalized parent-ASGPR complex (nmol)
    d/dt(liver) <- flux_par_int - k_cleavage_galnac * liver

    # Eq 7: internalized metabolite-ASGPR complex (nmol)
    d/dt(liver_asn1) <- flux_met_int - k_cleavage_galnac * liver_asn1

    # Eq 8: free endosomal parent siRNA (nmol)
    # Two kdeg_e terms: degradation and escape-to-cytosol; both retained
    # exactly as in paper Eq 8.
    d/dt(liver_endo) <- k_cleavage_galnac * liver -
                      kdege * liver_endo - f_escape_endosome * kdege * liver_endo -
                      kassl * liver_endo + kdisl * liver_deep

    # Eq 9: free endosomal metabolite siRNA (nmol)
    d/dt(liver_endo_asn1) <- k_cleavage_galnac * liver_asn1 -
                           kdege * liver_endo_asn1 - f_escape_endosome * kdege * liver_endo_asn1 -
                           kassl * liver_endo_asn1 + kdisl * liver_deep_asn1

    # Eq 10: liver endosomal parent bound pool (nmol)
    d/dt(liver_deep) <- kassl * liver_endo - kdisl * liver_deep

    # Eq 11: liver endosomal metabolite bound pool (nmol)
    d/dt(liver_deep_asn1) <- kassl * liver_endo_asn1 - kdisl * liver_deep_asn1

    # Eq 12: free cytoplasmic parent siRNA (nmol; paper concentration form * Vhep)
    d/dt(cyto) <- f_escape_endosome * kdege * liver_endo -
                  kdegc * cyto -
                  flux_par_risc

    # Eq 13: free cytoplasmic metabolite siRNA (nmol)
    d/dt(cyto_asn1) <- f_escape_endosome * kdege * liver_endo_asn1 -
                       kdegc * cyto_asn1 -
                       flux_met_risc

    # Eq 14: combined RISC-loaded siRNA (nmol)
    d/dt(risc) <- flux_par_risc + flux_met_risc - kcomplx * risc

    # Eq 15: parent in kidney vasculature (nmol)
    d/dt(kidney_vas) <- q_kidney * Cp + q_kidney * fu_kidney * Ck -
                     2 * q_kidney * Ckvas -
                     gfr * fu_gfr * Ckvas

    # Eq 16: metabolite in kidney vasculature (nmol)
    d/dt(kidney_vas_asn1) <- q_kidney * Cp_m + q_kidney * fu_kidney * Ck_m -
                          2 * q_kidney * Ckvas_m -
                          gfr * fu_gfr * Ckvas_m

    # Eq 17: parent in kidney tissue (nmol)
    d/dt(kidney) <- q_kidney * Ckvas - q_kidney * fu_kidney * Ck -
                 kassk * fu_kidney * kidney + kdisk * kidney_deep

    # Eq 18: metabolite in kidney tissue (nmol)
    d/dt(kidney_asn1) <- q_kidney * Ckvas_m - q_kidney * fu_kidney * Ck_m -
                      kassk * fu_kidney * kidney_asn1 + kdisk * kidney_deep_asn1

    # Eq 19: kidney bound pool parent (nmol)
    d/dt(kidney_deep) <- kassk * fu_kidney * kidney - kdisk * kidney_deep

    # Eq 20: kidney bound pool metabolite (nmol)
    d/dt(kidney_deep_asn1) <- kassk * fu_kidney * kidney_asn1 - kdisk * kidney_deep_asn1

    # 6. Bioavailability for SC depot (paper Eq 1: Input = ka * Dose * F)
    f(depot) <- exp(lfdepot)

    # 7. Initial conditions - free ASGPR at steady state.
    # State amount target(0) = R_tot * Vc (since Rf is treated as a
    # concentration in the central volume; see receptor section above).
    target(0) <- target_total * vc

    # 8. Observations - molar plasma concentrations (nmol/L = nM)
    # Convert to ng/mL externally with: ng_per_mL = nM * MW_giv / 1000
    # = nM * 16.3 (MW_givosiran = MW_AS(N-1)3' = 16,300 g/mol; paper p.179
    # Eq 23 / Eq 26).
    Cc      <- Cp
    Cc_asn1 <- Cp_m
  })
}
