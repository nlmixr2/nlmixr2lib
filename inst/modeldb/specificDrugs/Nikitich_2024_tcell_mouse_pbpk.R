Nikitich_2024_tcell_mouse_pbpk <- function() {
  description <- paste(
    "PBPK. Preclinical (mouse). Nikitich 2024 physiologically-based",
    "compartmental model of T cell recirculation: endogenous T cell",
    "homeostasis and the kinetics of an intravenous dose of exogenously",
    "administered (adoptively transferred, e.g. CAR-T) T cells. Sixteen ODEs",
    "track two independent T cell populations across blood, lungs, spleen,",
    "liver, a generalized lymph-node (LN) compartment and a regional LN",
    "compartment. Endogenous T cells enter blood from the thymus at a",
    "zero-order rate, proliferate homeostatically in the spleen",
    "(Michaelis-Menten in the splenic count) and die by first-order apoptosis",
    "in blood; they start at their analytical steady state. Exogenous T cells",
    "share the organ-to-blood rate constants, are lost by apoptosis in blood",
    "and degradation in the lungs, do not proliferate, and pass through",
    "first-order 'delay' sub-compartments in spleen, liver, generalized LN and",
    "regional LN. Migration from blood into the LNs is limited to the CCR7+",
    "fraction and migration into lungs and liver to the CCR7- fraction.",
    "Deterministic typical-value model fitted by nonlinear fixed-effects",
    "regression (Monolix 2020R1); no IIV and no residual-error magnitude are",
    "reported. Two values the source never prints (the exogenous blood-to-LN",
    "rate constant mu15ex and the regional-LN volume) were back-solved from",
    "the paper's own Table 2 predictions; see the vignette.",
    sep = " "
  )
  reference <- paste(
    "Nikitich A, Helmlinger G, Peskov K, Bocharov G (2024).",
    "Mathematical modeling of endogenous and exogenously administered T cell",
    "recirculation in mouse and its application to pharmacokinetic studies",
    "of cell therapies. Front Immunol 15:1357706.",
    "doi:10.3389/fimmu.2024.1357706. PMCID: PMC11155669.",
    "Equations 1-16 and Table 1 of the article; thymic-output derivation,",
    "steady-state data (Table S1) and the concentration mapping (Eq. S4) from",
    "the Supplementary Material.",
    sep = " "
  )
  vignette <- "Nikitich_2024_tcell_mouse_pbpk"

  # Every state is a T cell count in a named organ; none maps onto a canonical
  # PK compartment role. Names are the lower-case snake_case forms of the
  # paper's state names (Tblood -> t_blood, Tex_del_spleen -> tex_del_spleen).
  paper_specific_compartments <- c(
    "t_blood",
    "tex_blood",
    "t_lung",
    "tex_lung",
    "t_liver",
    "tex_liver",
    "tex_del_liver",
    "t_spleen",
    "tex_spleen",
    "tex_del_spleen",
    "tex_ln",
    "t_ln",
    "t_regln",
    "tex_regln",
    "tex_del_ln",
    "tex_del_regln"
  )
  paper_specific_parameters <- c(
    "fccr7",
    "fccr7_ex",
    "lk_lymphoid_delay_exogenous",
    "lk_liver_delay_exogenous",
    "lk_blood_lung",
    "lk_blood_lung_exogenous",
    "lk_blood_spleen",
    "lk_blood_spleen_exogenous",
    "lk_blood_liver",
    "lk_blood_ln",
    "lk_blood_ln_exogenous",
    "lk_blood_regln",
    "lk_blood_regln_exogenous",
    "lk_lung_blood",
    "lk_lung_ln",
    "lk_spleen_blood",
    "lk_liver_blood",
    "lk_liver_ln",
    "lk_ln_blood",
    "lk_regln_ln",
    "lvinf_thymus"
  )

  # Exogenous T cells are given as an intravenous bolus into blood; the
  # endogenous states are not dosed.
  dosing <- "tex_blood"

  units <- list(
    time = "h",
    dosing = "cells (exogenous T cells; intravenous bolus into tex_blood)",
    concentration = "cells/mL (organ T cell count divided by the organ volume)"
  )

  covariateData <- list()

  compartmentData <- list(
    t_blood = list(analyte = "endogenous T cells", units = "cells", specimen = "whole blood", verified = TRUE),
    tex_blood = list(analyte = "exogenous T cells", units = "cells", specimen = "whole blood", verified = TRUE),
    t_lung = list(analyte = "endogenous T cells", units = "cells", specimen = "tissue", verified = TRUE),
    tex_lung = list(analyte = "exogenous T cells", units = "cells", specimen = "tissue", verified = TRUE),
    t_liver = list(analyte = "endogenous T cells", units = "cells", specimen = "tissue", verified = TRUE),
    tex_liver = list(analyte = "exogenous T cells", units = "cells", specimen = "tissue", verified = TRUE),
    tex_del_liver = list(analyte = "exogenous T cells", units = "cells", specimen = "tissue", verified = TRUE),
    t_spleen = list(analyte = "endogenous T cells", units = "cells", specimen = "tissue", verified = TRUE),
    tex_spleen = list(analyte = "exogenous T cells", units = "cells", specimen = "tissue", verified = TRUE),
    tex_del_spleen = list(analyte = "exogenous T cells", units = "cells", specimen = "tissue", verified = TRUE),
    tex_ln = list(analyte = "exogenous T cells", units = "cells", specimen = "lymph", verified = TRUE),
    t_ln = list(analyte = "endogenous T cells", units = "cells", specimen = "lymph", verified = TRUE),
    t_regln = list(analyte = "endogenous T cells", units = "cells", specimen = "lymph", verified = TRUE),
    tex_regln = list(analyte = "exogenous T cells", units = "cells", specimen = "lymph", verified = TRUE),
    tex_del_ln = list(analyte = "exogenous T cells", units = "cells", specimen = "lymph", verified = TRUE),
    tex_del_regln = list(analyte = "exogenous T cells", units = "cells", specimen = "lymph", verified = TRUE)
  )

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    n_studies = 3L,
    disease_state = paste(
      "Healthy mice under non-inflammatory conditions (endogenous T cell",
      "steady state); exogenous T cell kinetics from autologous",
      "51Cr-labeled splenic T cells injected intravenously (Khot et al. 2019).",
      sep = " "
    ),
    dose_range = paste(
      "Single intravenous dose of exogenous T cells. Calibration: Khot et al.",
      "2019, about 2 x 10^7 activated splenic T cells per mouse (dose stated",
      "in Khot 2019, packaged as Khot_2019_tcell_mouse). External validation:",
      "89Zr-labeled T or CAR-T cells at 1.0, 1.9, 7.1, 16.8 and 20 x 10^6",
      "cells per mouse. Simulated: 1 to 100 x 10^6 cells per mouse.",
      sep = " "
    ),
    notes = paste(
      "Aggregate (mean) data only, curated from the literature: three",
      "calibration studies with 30 measurements (25 mean exogenous T cell",
      "concentrations over time in blood, lungs, spleen, regional LN and",
      "liver, and 5 endogenous steady-state concentrations, Supplementary",
      "Table S1) and three external-validation studies with 24 timepoints",
      "(Methods, 'Experimental data'). Tissue data reported as %ID/g were",
      "converted to cells/mL with Supplementary Eq. S4.",
      sep = " "
    )
  )

  ini({
    # ---- Endogenous T cell migration (Table 1; fitted, stage 1) ----
    lk_blood_lung <- log(2.66)
    label("Rate constant of T cell migration from blood to lungs; mu12 (1/h)") # Table 1 mu12 = 2.66 1/h (RSE 1.32)
    lk_blood_spleen <- log(0.92)
    label("Rate constant of endogenous T cell migration from blood to spleen; mu13 (1/h)") # Table 1 mu13 = 0.92 1/h (RSE 1.42)
    lk_blood_liver <- log(1.05)
    label("Rate constant of T cell migration from blood to liver; mu14 (1/h)") # Table 1 mu14 = 1.05 1/h (RSE 1.30)
    lk_blood_ln <- log(2.4)
    label("Rate constant of endogenous T cell migration from blood to generalized LNs; mu15 (1/h)") # Table 1 mu15 = 2.4 1/h (RSE 1.42)
    lk_blood_regln <- log(0.048)
    label("Rate constant of endogenous T cell migration from blood to regional LNs; mu16 (1/h)") # Table 1 mu16 = 0.048 1/h (RSE 1.42)
    lk_lung_ln <- log(0.51)
    label("Rate constant of T cell migration from lungs to generalized LNs; mu25 (1/h)") # Table 1 mu25 = 0.51 1/h (RSE 1.70)
    lk_liver_ln <- log(0.54)
    label("Rate constant of T cell migration from liver to generalized LNs; mu45 (1/h)") # Table 1 mu45 = 0.54 1/h (RSE 1.71)
    lkdeath_tcell_blood <- log(0.004)
    label("Rate constant of T cell apoptosis in blood; kapo (1/h)") # Table 1 kapo = 0.004 1/h (RSE 1.00)
    lvmax_pro <- log(12281)
    label("Maximal rate of homeostatic T cell proliferation in spleen; Vmaxpro (cells/h)") # Table 1 Vmaxpro = 12281 (RSE 1.77); unit not printed, cells/h from Eq. 8 dimensions

    # ---- Calculated / assumed (Table 1, no RSE) ----
    lk_lung_blood <- fixed(log(2.31))
    label("Rate constant of T cell migration from lungs to blood; mu21 (1/h)") # Table 1 mu21 = 2.31 1/h, from t1/2 in lung (ref 20)
    lk_spleen_blood <- fixed(log(0.17))
    label("Rate constant of T cell migration from spleen to blood; mu31 (1/h)") # Table 1 mu31 = 0.17 1/h, from t1/2 in spleen (ref 20)
    lk_liver_blood <- fixed(log(0.63))
    label("Rate constant of T cell migration from liver to blood; mu41 (1/h)") # Table 1 mu41 = 0.63 1/h, from t1/2 in liver (ref 20)
    lk_ln_blood <- fixed(log(0.20))
    label("Rate constant of T cell migration from generalized LNs to blood; mu51 (1/h)") # Table 1 mu51 = 0.20 1/h, thoracic-duct flow (refs 39-42)
    lk_regln_ln <- fixed(log(0.077))
    label("Rate constant of T cell migration from regional to generalized LNs; mu65 (1/h)") # Table 1 mu65 = 0.077 1/h, from t1/2 in lymph node (ref 20)
    lvinf_thymus <- fixed(log(3130))
    label("Rate of T cell influx from thymus into blood; Vinf_thymus (cells/h)") # Table 1 Vinf_thymus = 3.13*10^3 cells/h; Supplement: 1% of 7.5*10^6 thymocytes per day
    lec50_pro <- fixed(log(1e6))
    label("Splenic T cell count giving half-maximal proliferation; EC50pro (cells)") # Table 1 EC50pro = 10^6 cells, assumed (ref 34)
    fccr7 <- fixed(0.75)
    label("Fraction of CCR7+ cells among endogenous T cells; fccr7 (fraction)") # Table 1 fccr7 = 0.75, fixed (ref 44)

    # ---- Exogenous T cell migration (Table 1; fitted, stage 2) ----
    lk_blood_lung_exogenous <- log(3.99)
    label("Rate constant of exogenous T cell migration from blood to lungs; mu12ex (1/h)") # Table 1 mu12ex = 3.99 1/h (RSE 2.19)
    lk_blood_spleen_exogenous <- log(0.064)
    label("Rate constant of exogenous T cell migration from blood to spleen; mu13ex (1/h)") # Table 1 mu13ex = 0.064 1/h (RSE 10.7)
    lk_blood_regln_exogenous <- log(0.000086)
    label("Rate constant of exogenous T cell migration from blood to regional LNs; mu16ex (1/h)") # Table 1 mu16ex = 0.000086 1/h (RSE 13.7)
    lk_lymphoid_delay_exogenous <- log(3.55)
    label("Rate constant of exogenous T cell entry into the splenic delay compartment; kdel3 (1/h)") # Table 1 kdel3 = 3.55 1/h (RSE 24.8); shared with kdel5 and kdel6
    lk_liver_delay_exogenous <- log(72.06)
    label("Rate constant of exogenous T cell entry into the hepatic delay compartment; kdel4 (1/h)") # Table 1 kdel4 = 72.06 1/h (RSE 22.2)
    lk_blood_ln_exogenous <- fixed(log(0.065))
    label("Rate constant of exogenous T cell migration from blood to generalized LNs; mu15ex (1/h)") # estimated in the source (Results, stage 2) but not printed; back-solved by the maintainers from Table 2 spleen, liver, generalized- and regional-LN AUCs (see vignette)
    lkdeg <- fixed(log(0.84))
    label("Rate constant of exogenous T cell degradation in lungs; kdeg (1/h)") # Table 1 kdeg = 0.84 1/h, fixed from Khot et al. Table 2
    fccr7_ex <- fixed(0.75)
    label("Fraction of CCR7+ cells among exogenous T cells; fccr7_ex (fraction)") # Table 1 fccr7_ex = 0.75, fixed (ref 44)

    # ---- Organ volumes (Table 1, mouse, ref 45) ----
    lv_blood <- fixed(log(2.15))
    label("Blood volume; V_blood (mL)") # Table 1 V_blood = 2.15 ml
    lv_lung <- fixed(log(0.204))
    label("Lung volume; V_lung (mL)") # Table 1 V_lung = 0.204 ml
    lv_spleen <- fixed(log(0.127))
    label("Spleen volume; V_spleen (mL)") # Table 1 V_spleen = 0.127 ml
    lv_liver <- fixed(log(1.93))
    label("Liver volume; V_liver (mL)") # Table 1 V_liver = 1.93 ml
    lv_lnode <- fixed(log(0.113))
    label("Generalized lymph-node volume; V_ln (mL)") # Table 1 V_ln = 0.113 ml
    lv_lymph_node <- fixed(log(0.00512))
    label("Regional lymph-node volume (mL)") # not printed in the source; back-solved by the maintainers from the Table 2 regional-LN AUC column (see vignette)
  })

  model({
    k_blood_lung <- exp(lk_blood_lung)
    k_blood_spleen <- exp(lk_blood_spleen)
    k_blood_liver <- exp(lk_blood_liver)
    k_blood_ln <- exp(lk_blood_ln)
    k_blood_regln <- exp(lk_blood_regln)
    k_lung_blood <- exp(lk_lung_blood)
    k_lung_ln <- exp(lk_lung_ln)
    k_spleen_blood <- exp(lk_spleen_blood)
    k_liver_blood <- exp(lk_liver_blood)
    k_liver_ln <- exp(lk_liver_ln)
    k_ln_blood <- exp(lk_ln_blood)
    k_regln_ln <- exp(lk_regln_ln)
    kdeath_tcell_blood <- exp(lkdeath_tcell_blood)
    vinf_thymus <- exp(lvinf_thymus)
    vmax_pro <- exp(lvmax_pro)
    ec50_pro <- exp(lec50_pro)
    k_blood_lung_exogenous <- exp(lk_blood_lung_exogenous)
    k_blood_spleen_exogenous <- exp(lk_blood_spleen_exogenous)
    k_blood_ln_exogenous <- exp(lk_blood_ln_exogenous)
    k_blood_regln_exogenous <- exp(lk_blood_regln_exogenous)
    kdeg <- exp(lkdeg)
    k_lymphoid_delay_exogenous <- exp(lk_lymphoid_delay_exogenous)
    k_liver_delay_exogenous <- exp(lk_liver_delay_exogenous)
    v_blood <- exp(lv_blood)
    v_lung <- exp(lv_lung)
    v_spleen <- exp(lv_spleen)
    v_liver <- exp(lv_liver)
    v_lnode <- exp(lv_lnode)
    v_lymph_node <- exp(lv_lymph_node)

    # Table 1 assumptions: kdel5 and kdel6 equal kdel3 (Results: "we assumed
    # the same value for these three parameters"); each delay outflow rate
    # equals the organ-to-blood (or regional-to-generalized LN) rate constant
    # of its organ (koff3 = mu31, koff4 = mu41, koff5 = mu51, koff6 = mu65;
    # Table 1 prints koff6 as "the same as mu61", the regional-LN outflow
    # that Eqs. 12-14 write as mu65, and both are 0.077 1/h).
    kdel5 <- k_lymphoid_delay_exogenous
    kdel6 <- k_lymphoid_delay_exogenous
    koff3 <- k_spleen_blood
    koff4 <- k_liver_blood
    koff5 <- k_ln_blood
    koff6 <- k_regln_ln

    # Endogenous T cells, Eqs. 1, 3, 5, 8, 12, 13
    d/dt(t_blood) <- vinf_thymus -
      t_blood * ((1 - fccr7) * k_blood_lung + k_blood_spleen + (1 - fccr7) * k_blood_liver + fccr7 * k_blood_ln + fccr7 * k_blood_regln) +
      k_lung_blood * t_lung + k_liver_blood * t_liver + k_ln_blood * t_ln + k_spleen_blood * t_spleen - kdeath_tcell_blood * t_blood
    # Exogenous T cells in blood, Eq. 2
    d/dt(tex_blood) <- -tex_blood *
      ((1 - fccr7_ex) * k_blood_lung_exogenous + (1 - fccr7_ex) * k_blood_liver + k_blood_spleen_exogenous + fccr7_ex * k_blood_ln_exogenous + fccr7_ex * k_blood_regln_exogenous) +
      k_lung_blood * tex_lung + k_liver_blood * tex_liver + k_ln_blood * tex_ln + k_spleen_blood * tex_spleen - kdeath_tcell_blood * tex_blood
    d/dt(t_lung) <- (1 - fccr7) * k_blood_lung * t_blood - k_lung_blood * t_lung - k_lung_ln * t_lung # Eq. 3
    d/dt(tex_lung) <- (1 - fccr7_ex) * k_blood_lung_exogenous * tex_blood - k_lung_blood * tex_lung - k_lung_ln * tex_lung - kdeg * tex_lung # Eq. 4
    d/dt(t_liver) <- (1 - fccr7) * k_blood_liver * t_blood - k_liver_blood * t_liver - k_liver_ln * t_liver # Eq. 5
    d/dt(tex_liver) <- (1 - fccr7_ex) * k_blood_liver * tex_blood - k_liver_blood * tex_liver - k_liver_ln * tex_liver +
      koff4 * tex_del_liver - k_liver_delay_exogenous * tex_liver # Eq. 6
    d/dt(tex_del_liver) <- k_liver_delay_exogenous * tex_liver - koff4 * tex_del_liver # Eq. 7
    d/dt(t_spleen) <- k_blood_spleen * t_blood - k_spleen_blood * t_spleen + vmax_pro * t_spleen / (ec50_pro + t_spleen) # Eq. 8
    d/dt(tex_spleen) <- k_blood_spleen_exogenous * tex_blood - k_spleen_blood * tex_spleen - k_lymphoid_delay_exogenous * tex_spleen + koff3 * tex_del_spleen # Eq. 9
    d/dt(tex_del_spleen) <- k_lymphoid_delay_exogenous * tex_spleen - koff3 * tex_del_spleen # Eq. 10
    d/dt(tex_ln) <- fccr7_ex * k_blood_ln_exogenous * tex_blood + k_liver_ln * tex_liver + k_lung_ln * tex_lung - k_ln_blood * tex_ln -
      kdel5 * tex_ln + koff5 * tex_del_ln + k_regln_ln * tex_regln # Eq. 11
    d/dt(t_ln) <- fccr7 * k_blood_ln * t_blood + k_liver_ln * t_liver + k_lung_ln * t_lung - k_ln_blood * t_ln + k_regln_ln * t_regln # Eq. 12
    d/dt(t_regln) <- fccr7 * k_blood_regln * t_blood - k_regln_ln * t_regln # Eq. 13
    d/dt(tex_regln) <- fccr7_ex * k_blood_regln_exogenous * tex_blood - k_regln_ln * tex_regln - kdel6 * tex_regln +
      koff6 * tex_del_regln # Eq. 14
    d/dt(tex_del_ln) <- kdel5 * tex_ln - koff5 * tex_del_ln # Eq. 15
    d/dt(tex_del_regln) <- kdel6 * tex_regln - koff6 * tex_del_regln # Eq. 16

    # Endogenous T cells start at the analytical steady state of Eqs. 1, 3,
    # 5, 8, 12, 13 (Results: "Concentrations of endogenous T cells were at
    # steady-state"). Summing those equations gives
    # kapo * t_blood = vinf_thymus + splenic proliferation, and the spleen
    # balance mu31 * S = mu13 * t_blood + proliferation then reduces to a
    # quadratic in the splenic count S, whose positive root is used.
    a_ss <- k_blood_spleen / kdeath_tcell_blood
    b_ss <- k_spleen_blood * ec50_pro - a_ss * vinf_thymus - (1 + a_ss) * vmax_pro
    t_spleen_ss <- (-b_ss + sqrt(b_ss^2 + 4 * k_spleen_blood * a_ss * vinf_thymus * ec50_pro)) / (2 * k_spleen_blood)
    t_blood_ss <- (vinf_thymus + vmax_pro * t_spleen_ss / (ec50_pro + t_spleen_ss)) / kdeath_tcell_blood
    t_lung_ss <- (1 - fccr7) * k_blood_lung * t_blood_ss / (k_lung_blood + k_lung_ln)
    t_liver_ss <- (1 - fccr7) * k_blood_liver * t_blood_ss / (k_liver_blood + k_liver_ln)
    t_regln_ss <- fccr7 * k_blood_regln * t_blood_ss / k_regln_ln
    t_ln_ss <- (fccr7 * k_blood_ln * t_blood_ss + k_liver_ln * t_liver_ss + k_lung_ln * t_lung_ss + k_regln_ln * t_regln_ss) / k_ln_blood
    t_blood(0) <- t_blood_ss
    t_lung(0) <- t_lung_ss
    t_liver(0) <- t_liver_ss
    t_spleen(0) <- t_spleen_ss
    t_ln(0) <- t_ln_ss
    t_regln(0) <- t_regln_ss

    # Outputs (cells/mL): count / organ volume. Organ concentrations of
    # exogenous T cells include the organ's delay compartment, which is
    # intra-tissue (Figure 1B) and so inside the measured organ.
    Cblood <- t_blood / v_blood
    Clung <- t_lung / v_lung
    Cliver <- t_liver / v_liver
    Cspleen <- t_spleen / v_spleen
    Clnode <- t_ln / v_lnode
    Cregln <- t_regln / v_lymph_node
    Cex_blood <- tex_blood / v_blood
    Cex_lung <- tex_lung / v_lung
    Cex_liver <- (tex_liver + tex_del_liver) / v_liver
    Cex_spleen <- (tex_spleen + tex_del_spleen) / v_spleen
    Cex_lnode <- (tex_ln + tex_del_ln) / v_lnode
    Cex_regln <- (tex_regln + tex_del_regln) / v_lymph_node

    # No residual-error model: the source estimated a log-normal residual
    # error in Monolix but reports no magnitude, and there is no IIV.
  })
}
