Cento_2017_hcv_alt <- function() {
  description <- paste0(
    "Monophasic exponential model of serum alanine aminotransferase (ALT) decline ",
    "over the first 4 weeks of therapy in adults with genotype-1 HCV and cirrhosis ",
    "treated with all-oral direct-acting antiviral regimens or telaprevir + pegylated ",
    "interferon alfa + ribavirin (Cento 2017, n = 111): ALT(t) = (ALT0 - ALTss) * ",
    "exp(-lambda * t) + ALTss. An NS5A-inhibitor-containing regimen speeds the decline ",
    "rate lambda; a pegylated-interferon regimen raises the new set point ALTss. ",
    "Correlated log-normal variability on ALT0 and ALTss. Fitted separately from, and ",
    "not linked to, the companion viral-kinetic model Cento_2017_hcv_viral_kinetics. ",
    "No drug PK is modelled."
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
    "Model equation from S1 Supplementary Material; estimates from Table 2.",
    sep = " "
  )

  vignette <- "Cento_2017_hcv_alt_viral_kinetics"

  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; the regimen enters through covariates)",
    concentration = "ALT IU/L (the paper prints IU/mL)"
  )

  covariateData <- list(
    TRT_NS5A_INHIBITOR = list(
      description = "Regimen contains an HCV NS5A inhibitor (1 = ombitasvir or daclatasvir in the regimen, 0 = NS5A-free regimen)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NS5A-free: sofosbuvir + simeprevir, or telaprevir + pegylated interferon alfa + ribavirin)",
      notes = "Time-fixed regimen class (1: paritaprevir/ritonavir + ombitasvir + dasabuvir, daclatasvir + asunaprevir, daclatasvir + sofosbuvir; 0: sofosbuvir + simeprevir, telaprevir + pegylated interferon alfa + ribavirin). Raises the ALT decline rate lambda from 0.17 to 0.27 /day (Table 2, p = 0.00015).",
      source_name = "NS5A-inhibitor administration"
    ),
    TRT_PEGINTERFERON_ALFA = list(
      description = "Regimen contains pegylated interferon alfa (1 = telaprevir + pegylated interferon alfa + ribavirin, 0 = all-oral DAA regimen)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all-oral, interferon-free DAA regimen)",
      notes = "Time-fixed regimen class. Raises the ALT set point ALTss from 26.3 to 43.4 IU/L (Table 2, p = 2.4e-7).",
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
    disease_state = "Chronic HCV genotype 1 with cirrhosis and raised baseline ALT (> 55 IU/L in men, > 45 IU/L in women); group median baseline ALT 74-118 IU/L (Table 1)",
    dose_range = "Approved regimens: paritaprevir/ritonavir + ombitasvir + dasabuvir with ribavirin (n = 32), daclatasvir + asunaprevir (n = 9), daclatasvir + sofosbuvir (n = 5), sofosbuvir + simeprevir (n = 35), telaprevir + pegylated interferon alfa + ribavirin (n = 30)",
    regions = "Italy",
    notes = "Only ALT data from the first 4 weeks of treatment were modelled (MONOLIX 4.3.3). ALT sampled at baseline, 8 h (14 patients), 24 h (23), 48 h (41), week 1 (72), week 2 (111) and week 4 (111) (S1 Supplementary Material)."
  )

  ini({
    lrbase_alt <- log(103)
    label("Baseline ALT ALT0 (IU/L)") # Table 2 'ALT0' 103 (RSE 4%)
    lrmin_alt <- log(26.3)
    label("On-treatment ALT set point ALTss, all-oral DAA (IU/L)") # Table 2 'ALTss All-DAA' 26.3 (RSE 9%)
    cov_trt_peginterferon_alfa_rmin_alt <- log(43.4 / 26.3)
    label("Log ratio of ALTss, pegIFN regimen vs all-oral DAA (unitless)") # Table 2 'ALTss TVR+PR' 43.4 (RSE 6%), p = 2.4e-7
    lkout_alt <- log(0.17)
    label("ALT decline rate lambda, NS5A-free regimen (1/day)") # Table 2 'lambda NS5A-free' 0.17 (RSE 8%)
    cov_trt_ns5a_inhibitor_kout_alt <- log(0.27 / 0.17)
    label("Log ratio of lambda, NS5A-inhibitor regimen vs NS5A-free (unitless)") # Table 2 'lambda NS5A-containing' 0.27 (RSE 8%), p = 0.00015

    etalrbase_alt + etalrmin_alt ~ c(0.1764, 0.114912, 0.2304) # Table 2 SD ALT0 0.42 (RSE 8%), SD ALTss 0.48 (RSE 8%), correlation 0.57 (RSE 14%); 0.42^2, 0.57*0.42*0.48, 0.48^2
    etalkout_alt ~ 0.09 # Table 2 lambda SD 0.30 (RSE 25%); 0.30^2

    propSd_alt <- 0.21
    label("Proportional residual error on ALT (fraction)") # Table 2 'Proportional residual errors' 0.21 (RSE 5%)
  })

  model({
    rbase_alt <- exp(lrbase_alt + etalrbase_alt)
    rmin_alt <- exp(lrmin_alt + cov_trt_peginterferon_alfa_rmin_alt * TRT_PEGINTERFERON_ALFA + etalrmin_alt)
    kout_alt <- exp(lkout_alt + cov_trt_ns5a_inhibitor_kout_alt * TRT_NS5A_INHIBITOR + etalkout_alt)

    # S1 Supplementary Material: ALT(t) = (ALT0 - ALTss) * exp(-lambda * t) + ALTss
    alt <- (rbase_alt - rmin_alt) * exp(-kout_alt * t) + rmin_alt
    alt ~ prop(propSd_alt)
  })
}
