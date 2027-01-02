Goyal_2022_eCD4Ig_pkada <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). Mechanistic PK model of the HIV entry",
    "inhibitor eCD4Ig coupled to its anti-drug-antibody (ADA) response, fitted",
    "by Goyal et al. (2022) to serum eCD4Ig and ADA from 21 uninfected rhesus",
    "macaques given a single intravenous infusion (1, 10 or 30 mg/kg of four",
    "thermostabilised eCD4Ig variants). This is the best-supported model",
    "(model M9 of Supplementary Table S2). Three ODE states (amounts): eCD4Ig",
    "in blood 'central' (Ab, ug) distributes to and from a tissue compartment",
    "'peripheral1' (At, ug) at rates kbt and ktb and is cleared at rate cb;",
    "ADA 'ada' (Ad, in ELISA Ab-450nm units) has a basal production lambdad",
    "and clearance cd and, after a delay tau, is produced in response to",
    "eCD4Ig at maximum rate rd with a negative feedback saturating in the",
    "eCD4Ig concentration (half-saturation d50). ADA in turn mediates eCD4Ig",
    "clearance at maximum rate kbd, saturating in the eCD4Ig concentration",
    "(half-saturation b50). The eCD4Ig concentration is Cc = Ab / fb, where",
    "fb = 60 * WT (mL) is the blood volume (WT in kg). The ADA on/off switch",
    "is r(t) = 0 for t < tau and r(t) = rd for t >= tau, with t the time since",
    "infusion. The paper found no dose or variant covariate, so one population",
    "distribution covers all variants and doses. Log-normal IIV and its two",
    "estimated correlations (kbt-cb and kbd-lambdad) are carried from Table S5;",
    "the additive residual SDs on the log10 eCD4Ig and log10 ADA observations",
    "were not reported and are held at fixed(0).",
    sep = " "
  )

  reference <- paste(
    "Goyal A, Gardner M, Mayer BT, Jerome KR, Farzan M, Schiffer JT,",
    "Cardozo-Ojeda EF. Estimation of the in vivo neutralization potency of",
    "eCD4Ig and conditions for AAV-mediated production for SHIV long-term",
    "remission. Sci Adv. 2022;8(2):eabj5666. doi:10.1126/sciadv.abj5666.",
    "Structure: Methods 'PK model of eCD4Ig and ADA response' and",
    "Supplementary Table S2 (model M9). Parameter values: Supplementary",
    "Table S5 (population fixed effects, random-effect SDs and correlations).",
    sep = " "
  )

  vignette <- "Goyal_2022_eCD4Ig_shiv_remission"

  # Ad (ADA) is a non-canonical immunogenicity state; whitelist it as in
  # Liao_2020_adalimumab. central and peripheral1 are canonical.
  paper_specific_compartments <- c("ada")

  units <- list(
    time = "day",
    dosing = "ug (eCD4Ig infused into blood; 1, 10 or 30 mg/kg * WT)",
    concentration = paste(
      "ug/mL for eCD4Ig concentration Cc = central/fb (observed as log10);",
      "ELISA absorbance (Ab, 450 nm) for ADA (observed as log10)"
    )
  )

  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight, used only to set blood volume fb = 60 * WT (mL)",
      units = "kg",
      source_name = "W",
      type = "continuous",
      notes = paste(
        "Rhesus macaques; individual weights are not tabulated. The typical",
        "value 8 kg follows the weight the authors assumed for the AAV cohort",
        "(Supplementary Table S10). fb cancels at the infusion peak",
        "(Cc(0) = dose[mg/kg] * 1000 / 60), so WT only enters the two",
        "concentration-saturation terms."
      )
    )
  )

  compartmentData <- list(
    central = list(analyte = "eCD4Ig (blood)", units = "ug", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "eCD4Ig (tissue)", units = "ug", specimen = "tissue", verified = TRUE),
    ada = list(
      analyte = "anti-eCD4Ig drug antibody (ADA)",
      units = "ELISA absorbance (Ab, 450 nm)",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = 21L,
    disease_state = "uninfected (healthy)",
    dose_range = "single IV infusion of 1, 10 or 30 mg/kg eCD4Ig",
    notes = paste(
      "Four thermostabilised eCD4Ig variants (eCD4IgG1-v34, eCD4IgG1-v34-LS,",
      "eCD4IgG2-v26, eCD4IgG2-v26-LS; LS = M428L/N434S Fc). Serum eCD4Ig and",
      "ADA sampled on days 1, 3, 7, 10, 14, 17, 21, 24, 28, 31. No dose or",
      "variant covariate was supported (Figs S1, S2)."
    )
  )

  ini({
    lk12 <- log(0.63)
    label("Blood-to-tissue transfer rate kbt (1/day)") # Table S5: kbt = 0.63
    lk21 <- log(0.50)
    label("Tissue-to-blood transfer rate ktb (1/day)") # Table S5: ktb = 0.50
    lkel <- log(0.37)
    label("Natural clearance rate of eCD4Ig from blood cb (1/day)") # Table S5: cb = 0.37
    lkel_ada_mediated <- log(0.09)
    label("Maximum ADA-mediated eCD4Ig clearance rate kbd per ADA unit (1/day)") # Table S5: kbd = 0.09
    lkm_ada_elimination <- log(0.14)
    label("eCD4Ig concentration for half-maximal ADA-mediated clearance b50 (ug/mL)") # Table S5: b50 = 0.14
    lkprod_ada_max <- log(93.3)
    label("Maximum ADA production rate rd (not stated)") # Table S5: rd = 93.3
    lkprod_ada_baseline <- log(4.4)
    label("Basal ADA production rate lambdad (not stated)") # Table S5: lambda_d = 4.4
    ltlag_ada <- log(9.3)
    label("Delay before ADA expansion tau (day)") # Table S5: tau = 9.3
    lec50_ada_feedback <- log(0.08)
    label("eCD4Ig concentration for half-maximal ADA-production feedback d50 (ug/mL)") # Table S5: d50 = 0.08

    kel_ada <- fixed(0.0495)
    label("ADA clearance rate cd (1/day)") # Table S5: c_d fixed from ref. (15), 0.0495

    # Table S5 'standard deviation of the random effects' (log-normal IIV);
    # omega = SD, so the eta variance is SD^2.
    etalk12 + etalkel ~ c(
      0.67^2,
      0.65 * 0.67 * 0.60, 0.60^2
    ) # SD(kbt)=0.67, SD(cb)=0.60, corr(kbt,cb)=0.65
    etalkel_ada_mediated + etalkprod_ada_baseline ~ c(
      1.24^2,
      -0.94 * 1.24 * 1.61, 1.61^2
    ) # SD(kbd)=1.24, SD(lambdad)=1.61, corr(kbd,lambdad)=-0.94
    etalk21 ~ 0.34^2 # Table S5: SD(ktb) = 0.34
    etalkm_ada_elimination ~ 0.99^2 # Table S5: SD(b50) = 0.99
    etalkprod_ada_max ~ 0.58^2 # Table S5: SD(rd) = 0.58
    etaltlag_ada ~ 0.02^2 # Table S5: SD(tau) = 0.02
    etalec50_ada_feedback ~ 2.3^2 # Table S5: SD(d50) = 2.3

    # Additive residual SDs on the log10 eCD4Ig and log10 ADA observations
    # (Methods: epsilon_A, epsilon_B ~ N(0, sigma^2)); magnitudes not reported.
    addSd_log10_Cc <- fixed(0)
    label("Additive residual SD on log10 eCD4Ig concentration; not reported (log10 ug/mL)")
    addSd_log10_ada <- fixed(0)
    label("Additive residual SD on log10 ADA; not reported (not stated)")
  })

  model({
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel <- exp(lkel + etalkel)
    kel_ada_mediated <- exp(lkel_ada_mediated + etalkel_ada_mediated)
    km_ada_elimination <- exp(lkm_ada_elimination + etalkm_ada_elimination)
    kprod_ada_max <- exp(lkprod_ada_max + etalkprod_ada_max)
    kprod_ada_baseline <- exp(lkprod_ada_baseline + etalkprod_ada_baseline)
    tlag_ada <- exp(ltlag_ada + etaltlag_ada)
    d50 <- exp(lec50_ada_feedback + etalec50_ada_feedback)

    fb <- 60 * WT # blood volume (mL)

    # ADA on/off switch: r(t) = 0 for t < tau, else rd (Table S2 model M9).
    rt <- kprod_ada_max * (t >= tlag_ada)

    # Amounts: central = Ab, peripheral1 = At, ada = Ad.
    d/dt(central) <- -k12 * central + k21 * peripheral1 -
      kel_ada_mediated * central * ada / (1 + central / (km_ada_elimination * fb)) -
      kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(ada) <- kprod_ada_baseline + rt * central / (d50 * fb + central) - kel_ada * ada
    ada(0) <- kprod_ada_baseline / kel_ada # Ad(0) = lambda_d / c_d (Methods, step 1)

    Cc <- central / fb # eCD4Ig concentration (ug/mL)

    log10_Cc <- log10(Cc)
    log10_ada <- log10(ada)
    log10_Cc ~ add(addSd_log10_Cc)
    log10_ada ~ add(addSd_log10_ada)
  })
}
