Cento_2017_hcv_viral_kinetics <- function() {
  description <- paste0(
    "Biphasic HCV RNA viral-kinetic model (Neumann 1998 constant-target-cell form) ",
    "over the first 4 weeks of therapy in adults with genotype-1 HCV and cirrhosis ",
    "treated with all-oral direct-acting antiviral regimens (paritaprevir/ritonavir + ",
    "ombitasvir + dasabuvir, daclatasvir + asunaprevir, daclatasvir + sofosbuvir, ",
    "sofosbuvir + simeprevir) or telaprevir + pegylated interferon alfa + ribavirin ",
    "(Cento 2017, n = 111). Tracks productively infected hepatocytes (`infected`) and ",
    "free virions (`virus`) with target cells held at the pre-treatment steady state ",
    "and virion production normalised to 1 (so infected(0) = c * V0 and beta * T0 = ",
    "delta * c). Constant antiviral effectiveness in blocking virion production from ",
    "time 0, no delay. An NS5A-inhibitor-containing regimen increases free-virion ",
    "clearance c and lowers the infected-cell loss rate delta; a pegylated-interferon ",
    "regimen raises the effectiveness; genotype 1b lowers baseline viral load. ",
    "No drug PK is modelled. Companion ALT model: Cento_2017_hcv_alt."
  )

  reference <- paste(
    "Cento V, Nguyen THT, Di Carlo D, Biliotti E, Gianserra L, Lenci I,",
    "Di Paolo D, Calvaruso V, Teti E, Cerrone M, Romagnoli D, Melis M,",
    "Danieli E, Menzaghi B, Polilli E, Siciliano M, Nicolini LA, Di Biagio A,",
    "Magni CF, Bolis M, Antonucci FP, Di Maio VC, Alfieri R, Sarmati L,",
    "Casalino P, Bernardini S, Micheli V, Rizzardini G, Parruti G, Quirino T,",
    "Puoti M, Babudieri S, D'Arminio Monforte A, Andreoni M, Craxi A,",
    "Angelico M, Pasquazzi C, Taliani G, Guedj J, Perno CF,",
    "Ceccherini-Silberstein F.",
    "Improvement of ALT decay kinetics by all-oral HCV treatment: Role of",
    "NS5A inhibitors and differences with IFN-based regimens.",
    "PLoS One. 2017;12(5):e0177352. doi:10.1371/journal.pone.0177352.",
    "Model equations from S1 Supplementary Material; estimates from Table 2.",
    sep = " "
  )

  vignette <- "Cento_2017_hcv_alt_viral_kinetics"

  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; the regimen acts through constant effectiveness from time 0)",
    concentration = "HCV RNA IU/mL (virus state); log10_viral_load in log10 IU/mL"
  )

  compartmentData <- list(
    infected = list(
      analyte = "HCV-infected hepatocytes",
      units = "IU/mL/day",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "HCV RNA",
      units = "IU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    HCV_GT1B = list(
      description = "HCV genotype-1 subtype: 1 = genotype 1b, 0 = genotype 1a",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (genotype 1a)",
      notes = "Time-fixed. Multiplies the typical baseline log10 viral load VL0 by 5.61/5.98 (Table 2 rows 'VL0 GT 1a' 5.98 and 'GT 1b' 5.61 log10 IU/mL, p = 0.00086). 68 of 111 patients were genotype 1b (Table 1).",
      source_name = "HCV genotype (1a / 1b)"
    ),
    TRT_NS5A_INHIBITOR = list(
      description = "Regimen contains an HCV NS5A inhibitor (1 = ombitasvir or daclatasvir in the regimen, 0 = NS5A-free regimen)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NS5A-free: sofosbuvir + simeprevir, or telaprevir + pegylated interferon alfa + ribavirin)",
      notes = "Time-fixed regimen class. 1 for paritaprevir/ritonavir + ombitasvir + dasabuvir (n = 32), daclatasvir + asunaprevir (n = 9) and daclatasvir + sofosbuvir (n = 5); 0 for sofosbuvir + simeprevir (n = 35) and telaprevir + pegylated interferon alfa + ribavirin (n = 30). Raises the free-virion clearance c from 5.28 to 7.88 /day (p = 0.00071) and lowers the infected-cell loss rate delta from 0.27 to 0.21 /day (p = 0.0012) (Table 2).",
      source_name = "NS5A-inhibitor administration"
    ),
    TRT_PEGINTERFERON_ALFA = list(
      description = "Regimen contains pegylated interferon alfa (1 = telaprevir + pegylated interferon alfa + ribavirin, 0 = all-oral DAA regimen)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all-oral, interferon-free DAA regimen)",
      notes = "Time-fixed regimen class, 1 throughout the 4-week window for the telaprevir + pegylated interferon alfa + ribavirin group (n = 30). Raises the antiviral effectiveness from 0.998 to 0.999 (Table 2, p = 0.01); enters on log(logit(effectiveness)).",
      source_name = "TVR+PR vs All-DAA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 111L,
    n_studies = 1L,
    age_range = "group medians 53-65 years (IQR 50-68 across groups, Table 1)",
    weight_range = "not reported",
    sex_female_pct = 28.8,
    race_ethnicity = "not reported (Italian clinical cohort)",
    disease_state = "Chronic HCV genotype 1 (43 genotype 1a, 68 genotype 1b) with cirrhosis (liver biopsy or Fibroscan >= 12.5 kPa) and raised baseline ALT (> 55 IU/L in men, > 45 IU/L in women); 21 percent treatment-naive, the rest interferon-experienced",
    dose_range = "Approved regimens: paritaprevir/ritonavir + ombitasvir + dasabuvir with ribavirin (n = 32), daclatasvir + asunaprevir (n = 9), daclatasvir + sofosbuvir (n = 5), sofosbuvir + simeprevir (n = 35), telaprevir + pegylated interferon alfa + ribavirin (n = 30)",
    regions = "Italy",
    notes = "Only HCV RNA data from the first 4 weeks of treatment were modelled (MONOLIX 4.3.3, extended SAEM handling data below the LLOQ of 12 or 15 IU/mL). Baseline HCV RNA medians 5.5-6.0 log10 IU/mL by group (Table 1). Covariates screened (S1 Supplementary Material): NS5A inhibitor, protease inhibitor, interferon, ribavirin, sex, HCV subtype, treatment experience and HCV RNA assay."
  )

  ini({
    lrbase <- log(5.98)
    label("Baseline viral load VL0, genotype 1a (log10 IU/mL)") # Table 2 'VL0 GT 1a' 5.98 (RSE 2%)
    cov_hcv_gt1b_rbase <- log(5.61 / 5.98)
    label("Log ratio of baseline log10 viral load, genotype 1b vs 1a (unitless)") # Table 2 'VL0 GT 1b' 5.61 (RSE 1%), p = 0.00086

    lkel_virus <- log(5.28)
    label("Free-virion clearance rate c, NS5A-free regimen (1/day)") # Table 2 'c SOF+SMV and TVR+PR' 5.28 (RSE 9%)
    cov_trt_ns5a_inhibitor_kel_virus <- log(7.88 / 5.28)
    label("Log ratio of c, NS5A-inhibitor regimen vs NS5A-free (unitless)") # Table 2 'c NS5A-containing' 7.88 (RSE 8%), p = 0.00071

    lkdeath_infected <- log(0.27)
    label("Infected-cell loss rate delta, NS5A-free regimen (1/day)") # Table 2 'delta NS5A-free' 0.27 (RSE 5%); Results text 0.273
    cov_trt_ns5a_inhibitor_kdeath_infected <- log(0.21 / 0.27)
    label("Log ratio of delta, NS5A-inhibitor regimen vs NS5A-free (unitless)") # Table 2 'delta NS5A-containing' 0.21 (RSE 6%), p = 0.0012

    llogitefficacy <- log(logit(0.998))
    label("Log of logit of effectiveness in blocking virion production, all-oral DAA (unitless)") # Table 2 'eps All-DAA' 0.998 (RSE 2%); logit(0.998) = 6.21
    cov_trt_peginterferon_alfa_logitefficacy <- log(logit(0.999) / logit(0.998))
    label("Log ratio of logit(effectiveness), pegIFN regimen vs all-oral DAA (unitless)") # Table 2 'eps TVR+PR' 0.999 (RSE 4%), p = 0.01

    etalrbase ~ 0.009801 # Table 2 VL0 SD 0.099 (RSE 7%); 0.099^2
    etalkel_virus ~ 0.1156 # Table 2 c SD 0.34 (RSE 15%); 0.34^2
    etalkdeath_infected ~ 0.172225 # Table 2 delta SD 0.415 (RSE 8%); 0.415^2
    etallogitefficacy ~ 0.0256 # Table 2 eps SD 0.16 (RSE 10%) on log(logitepsilon), S1/S2 Figs; 0.16^2

    addSd_log10_viral_load <- 0.288
    label("Additive residual error on log10 HCV RNA (log10 IU/mL)") # Table 2 'Additive residual errors' 0.288 (RSE 4%)
  })

  model({
    # Monolix log-normal parameters; VL0 is log-normal on the log10 scale.
    rbase <- exp(lrbase + cov_hcv_gt1b_rbase * HCV_GT1B + etalrbase)
    v0 <- 10^rbase
    kel_virus <- exp(lkel_virus + cov_trt_ns5a_inhibitor_kel_virus * TRT_NS5A_INHIBITOR + etalkel_virus)
    kdeath_infected <- exp(lkdeath_infected + cov_trt_ns5a_inhibitor_kdeath_infected * TRT_NS5A_INHIBITOR + etalkdeath_infected)
    # logit(efficacy) carries Monolix's default log-normal distribution
    # (random-effect variable 'logitepsilon' in S1/S2 Figs).
    logitefficacy <- exp(llogitefficacy + cov_trt_peginterferon_alfa_logitefficacy * TRT_PEGINTERFERON_ALFA + etallogitefficacy)
    efficacy <- expit(logitefficacy)

    # S1 Supplementary Material: dI/dt = beta*V*T0 - delta*I,
    # dV/dt = (1 - eps)*p*I - c*V, with T = T0 constant. Production p is
    # normalised to 1 and the pre-treatment steady state gives beta*T0 = delta*c.
    d/dt(infected) <- kdeath_infected * kel_virus * virus - kdeath_infected * infected
    d/dt(virus) <- (1 - efficacy) * infected - kel_virus * virus
    infected(0) <- kel_virus * v0
    virus(0) <- v0

    log10_viral_load <- log10(virus)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
