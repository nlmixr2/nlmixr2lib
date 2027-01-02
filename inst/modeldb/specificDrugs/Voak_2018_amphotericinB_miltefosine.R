# Nonlinear mixed-effects pharmacodynamic time-kill model for amphotericin B
# (deoxycholate Fungizone and liposomal AmBisome) and miltefosine against
# intracellular Leishmania donovani amastigotes in primary mouse macrophages
# (Voak et al., 2018, J Antimicrob Chemother 73(5):1314-1323;
# doi:10.1093/jac/dky014).
#
# Structure (Methods, 'PD and time-kill studies', Eqns 1-2; Table 1):
#   (Eqn 1) CI   = Cp * t^gamma / (t^gamma + t50^gamma)
#   (Eqn 2) F(t) = FB - FB * CI^lambda / (CI^lambda + EC50^lambda)
# fitted jointly in NONMEM 7.3 across amphotericin B (Fungizone and AmBisome
# pooled, confirmed by Table 1 and identical VPC curves in Figures 1b and 1d)
# and miltefosine, with a shared baseline infected fraction FB, shared
# logit-scale inter-experiment variability on FB, and shared logit-scale
# residual error.
#
# Source discrepancies resolved and documented in vignette Errata and
# author_queries/Voak_2018_amphotericinB_miltefosine.yaml:
#   1. Amphotericin B EC50 (item q1): Abstract, Results, and Table 1 print
#      0.65 uM (24.4% RSE), which cannot reproduce Figures 1b and 1d (even at
#      t -> Inf, Cp = 0.037 uM cannot drop below 58.7% infected vs ~15-16% in
#      the published VPCs). A 100-fold decimal correction to 0.0065 uM (6.5 nM)
#      reproduces all seven concentration panels (0.004-3 uM) of Figures 1b
#      and 1d within ~1 percentage point.
#   2. Inter-experiment variability on logit(FB) (item q2): Methods state that
#      inter-experiment variability was estimated on FB using a logit
#      transformation, but Table 1 omits the estimate. Figure 1b/1d/1f VPC
#      2.5th-97.5th prediction intervals at Cp = 0 (32%-88%, total logit
#      variance ~0.48) minus the logit residual error variance (0.26) imply
#      omega^2 ~= 0.22 (SD ~= 0.47), encoded here as fixed(0.22) and annotated
#      as digitised from Figure 1.

Voak_2018_amphotericinB_miltefosine <- function() {
  description <- paste(
    "In vitro (BALB/c mouse primary macrophages infected with Leishmania",
    "donovani). Joint nonlinear mixed-effects algebraic time-kill",
    "pharmacodynamic model for amphotericin B (Fungizone deoxycholate and",
    "AmBisome liposomal pooled) and miltefosine against intracellular L.",
    "donovani amastigotes in primary mouse macrophages (Voak 2018). Apparent",
    "intracellular drug concentration rises sigmoidally with exposure time",
    "t (Eqn 1: CI = Cp * t^gamma / (t^gamma + t50^gamma)), and drives a",
    "sigmoidal reduction in the fraction of infected macrophages from a",
    "shared baseline FB = 0.65 (Eqn 2: F(t) = FB * (1 - CI^lambda /",
    "(CI^lambda + EC50^lambda))). Logit-normal residual error (variance 0.26,",
    "SD 0.510) and logit-scale inter-experiment variability on FB (variance",
    "0.22, digitised from the Figure 1 VPC bands because omitted from Table",
    "1) bound predictions to (0, 1). Amphotericin B EC50 is encoded as",
    "0.0065 umol/L (100-fold decimal correction of the 0.65 umol/L printed",
    "in Table 1, which contradicts Figures 1b and 1d; 0.0065 umol/L",
    "reproduces all seven VPC panels within ~1 percentage point).",
    sep = " "
  )
  reference <- paste(
    "Voak AA, Standing JF, Sepulveda N, Harris A, Croft SL, Seifert K.",
    "Pharmacodynamics and cellular accumulation of amphotericin B and",
    "miltefosine in Leishmania donovani-infected primary macrophages.",
    "J Antimicrob Chemother. 2018;73(5):1314-1323.",
    "doi:10.1093/jac/dky014.",
    sep = " "
  )
  vignette <- "Voak_2018_amphotericinB_miltefosine"
  units <- list(
    time = "h",
    dosing = "(none; static in vitro time-kill PD model driven by extracellular concentration covariates in umol/L)",
    concentration = "fraction (fraction of macrophages infected with L. donovani amastigotes, bounded in (0, 1))"
  )

  paper_specific_compartments <- c("frac_infected")

  covariateData <- list(
    CONC_AMPHOTERICINB_UM = list(
      description = paste(
        "Static extracellular amphotericin B concentration in culture medium",
        "(Fungizone deoxycholate or AmBisome liposomal), supplied as a",
        "covariate."
      ),
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Voak 2018 Methods ('PD and time-kill studies') and Figure 1: tested",
        "at 3-fold serial dilutions from 0.004 to 1 umol/L (and 3 umol/L in",
        "selected Fungizone experiments) plus 0 umol/L untreated control.",
        "Medium and drug dilutions were refreshed at 72 h. Set to 0 when",
        "simulating untreated controls or miltefosine arms. Amphotericin B",
        "MW = 924.08 g/mol."
      ),
      source_name = "Cp"
    ),
    CONC_MILTEFOSINE_UM = list(
      description = paste(
        "Static extracellular miltefosine concentration in culture medium,",
        "supplied as a covariate."
      ),
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Voak 2018 Methods ('PD and time-kill studies') and Figure 1: tested",
        "at 3-fold serial dilutions from 0.123 to 30 umol/L plus 0 umol/L",
        "untreated control. Medium and drug dilutions were refreshed at 72 h.",
        "Set to 0 when simulating untreated controls or amphotericin B arms.",
        "Miltefosine MW = 407.57 g/mol."
      ),
      source_name = "Cp"
    )
  )

  population <- list(
    species = "in vitro (BALB/c mouse primary macrophages infected with Leishmania donovani)",
    n_subjects = 14L,
    n_studies = 1L,
    host_cells = paste(
      "Primary female BALB/c mouse (6-11 weeks old) bone marrow-derived",
      "macrophages (BMDMs) and starch-elicited peritoneal exudate cells",
      "(PECs), plated at 4 x 10^4 macrophages/well in 16-well chamber slides",
      "in RPMI 1640 + 10% heat-inactivated FBS."
    ),
    parasite_strain = paste(
      "Leishmania donovani amastigotes (MHOM/ET/67/HU3 or",
      "MHOM/Sudan/09/SUKA001), harvested from Rag-1-knockout (B6) mouse",
      "spleen and added at 10 amastigotes per macrophage overnight."
    ),
    disease_state = "In vitro intracellular Leishmania donovani infection of primary mouse macrophages (visceral leishmaniasis assay)",
    dose_range = paste(
      "Amphotericin B (Fungizone or AmBisome): 0, 0.004, 0.012, 0.037, 0.111,",
      "0.333, 1, and (selected Fungizone runs) 3 umol/L; miltefosine: 0,",
      "0.123, 0.370, 1.111, 3.333, 10, and 30 umol/L (quadruplicate wells",
      "per concentration)."
    ),
    sampling = paste(
      "Microscopic count of 100 Giemsa-stained macrophages per well at 6, 12,",
      "24, 48, 72, and 120 h post drug addition (medium and drug dilutions",
      "refreshed at 72 h)."
    ),
    regions = "United Kingdom (London School of Hygiene & Tropical Medicine; UCL Great Ormond Street Institute of Child Health)",
    notes = paste(
      "14 separate time-kill experiments pooled in one joint NONMEM 7.3 fit:",
      "6 with Fungizone (amphotericin B deoxycholate), 3 with AmBisome",
      "(liposomal amphotericin B), and 5 with miltefosine (Figure 1 caption).",
      "Fungizone and AmBisome share identical PD parameters (Table 1; Figures",
      "1b and 1d). Each concentration and untreated control was tested in",
      "quadruplicate."
    )
  )

  ini({
    # Shared baseline fraction of infected macrophages (Table 1)
    logit_ref <- log(0.65 / (1 - 0.65))
    label("Logit baseline fraction of infected macrophages FB (unitless)")  # Voak 2018 Table 1: FB = 0.65 (3.7% RSE); logit(0.65) = 0.6190

    # Apparent intracellular penetration time-course parameters (Eqn 1, Table 1)
    let50_amphotericinb <- log(55.72)
    label("Log time to 50% of maximum apparent penetration for amphotericin B (h)")  # Voak 2018 Table 1: t50 amphotericin = 55.72 h (15.5% RSE)

    let50_miltefosine <- log(100.01)
    label("Log time to 50% of maximum apparent penetration for miltefosine (h)")  # Voak 2018 Table 1: t50 miltefosine = 100.01 h (40.6% RSE)

    hill_time_amphotericinb <- 2.55
    label("Hill shape parameter for time-dependent penetration of amphotericin B (unitless)")  # Voak 2018 Table 1: gamma amphotericin = 2.55 (8% RSE); natural-scale estimate

    hill_time_miltefosine <- 2.09
    label("Hill shape parameter for time-dependent penetration of miltefosine (unitless)")  # Voak 2018 Table 1: gamma miltefosine = 2.09 (17.2% RSE); natural-scale estimate

    # Concentration-effect pharmacodynamic parameters (Eqn 2, Table 1)
    # 100-fold decimal correction of printed 0.65 umol/L; verified against
    # Figures 1b and 1d VPCs (see author_queries/Voak_2018_amphotericinB_miltefosine.yaml item q1)
    lec50_amphotericinb <- log(0.0065)
    label("Log apparent intracellular EC50 for amphotericin B; corrected from printed 0.65 (umol/L)")  # Voak 2018 Table 1 prints 0.65 uM (24.4% RSE), contradicting Fig 1b/1d; 0.0065 uM reproduces all 7 VPC panels within ~1%

    lec50_miltefosine <- log(1.26)
    label("Log apparent intracellular EC50 for miltefosine (umol/L)")  # Voak 2018 Table 1: EC50 miltefosine = 1.26 uM (19.1% RSE)

    hill_amphotericinb <- 0.78
    label("Hill shape parameter for concentration-effect curve of amphotericin B (unitless)")  # Voak 2018 Table 1: lambda amphotericin = 0.78 (6.3% RSE); natural-scale estimate

    hill_miltefosine <- 1.12
    label("Hill shape parameter for concentration-effect curve of miltefosine (unitless)")  # Voak 2018 Table 1: lambda miltefosine = 1.12 (17.4% RSE); natural-scale estimate

    # Inter-experiment variability on logit(FB)
    # Digitised from Figures 1b, 1d, and 1f VPC 2.5th-97.5th PI bands;
    # see author_queries/Voak_2018_amphotericinB_miltefosine.yaml item q2
    etalogit_ref ~ fixed(0.22)  # Digitised from Fig 1b/1d/1f VPC at Cp = 0 (32%-88%, total logit var ~0.48 minus residual var 0.26); Methods state IIV on logit(FB) but omitted from Table 1

    # Logit-scale residual error (Table 1; variance reading confirmed by Fig 1 VPC PI width)
    addSd <- sqrt(0.26)
    label("Additive residual error SD on the logit scale (unitless)")  # Voak 2018 Table 1: residual error (logit estimate) = 0.26 (13% RSE), variance scale so SD = sqrt(0.26) = 0.5099
  })

  model({
    # 1. Baseline infected fraction with logit-scale inter-experiment variability
    logit_fbase <- logit_ref + etalogit_ref
    fbase <- expit(logit_fbase)

    # 2. Back-transformed drug-specific structural parameters
    et50_amphotericinb <- exp(let50_amphotericinb)
    et50_miltefosine <- exp(let50_miltefosine)
    ec50_amphotericinb <- exp(lec50_amphotericinb)
    ec50_miltefosine <- exp(lec50_miltefosine)

    # 3. Apparent intracellular concentrations over time (Voak 2018 Eqn 1)
    ci_amphotericinb <- CONC_AMPHOTERICINB_UM *
      (time^hill_time_amphotericinb) /
      (time^hill_time_amphotericinb + et50_amphotericinb^hill_time_amphotericinb)
    ci_miltefosine <- CONC_MILTEFOSINE_UM *
      (time^hill_time_miltefosine) /
      (time^hill_time_miltefosine + et50_miltefosine^hill_time_miltefosine)

    # 4. Fractional antiparasitic kill and infected macrophage fraction (Eqn 2)
    # In Voak 2018 each well receives either amphotericin B or miltefosine
    # (never both simultaneously); with one covariate at 0, the product form
    # reduces identically to F(t) = FB - FB * CI^lambda / (CI^lambda + EC50^lambda).
    eff_amphotericinb <- (ci_amphotericinb^hill_amphotericinb) /
      (ci_amphotericinb^hill_amphotericinb + ec50_amphotericinb^hill_amphotericinb)
    eff_miltefosine <- (ci_miltefosine^hill_miltefosine) /
      (ci_miltefosine^hill_miltefosine + ec50_miltefosine^hill_miltefosine)

    frac_infected <- fbase * (1 - eff_amphotericinb) * (1 - eff_miltefosine)

    # 5. Observation and logit-normal residual error bounded in (0, 1)
    frac_infected ~ logitNorm(addSd, 0, 1)
  })
}
