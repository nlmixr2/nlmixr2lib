Held_2019_compoundA_rat <- function() {
  description <- paste(
    "Preclinical (rat). Mechanism-based PK/PD challenge model of lipopolysaccharide",
    "(LPS)-induced TNF-alpha turnover and inhibition by test-compound A (an oral",
    "PDE4 inhibitor from Grunenthal) in male Sprague-Dawley rats (Held 2019).",
    "Test-compound A PK is a one-compartment model with first-order oral absorption",
    "(ka 1.72 /h, F fixed to 1), central distribution volume Vp 3.30 L/kg, and",
    "Michaelis-Menten elimination (Vmax 32.2 umol/h/kg with 11.5% normal IIV,",
    "Km 18.2 umol/L). Intravenous LPS challenge enters a first-order biophase",
    "compartment (kLPS 8.36 /h, 30.4% log-normal IIV) that saturably stimulates",
    "(Km,LPS 0.0789 ug/kg) a three-compartment signal transduction chain (S1-S3,",
    "ks 3.28 /h). Signal S3 drives sigmoidal stimulation of TNF-alpha release",
    "(Smax 6e5 ng/L/h, SC50 0.469 with 9.0% IIV, Hill gamma 3.79), partially",
    "inhibited by test-compound A plasma concentration (Imax 0.675 with 25.1%",
    "logit-normal IIV, IC50 23.1 nmol/L with 24.5% IIV). TNF-alpha disposition",
    "is two-compartment (central R and peripheral Rt, kout 5.65 /h with 14.8%",
    "IIV, kt 0.419 /h) with zero baseline."
  )
  reference <- paste(
    "Held F, Hoppe E, Cvijovic M, Jirstrand M, Gabrielsson J.",
    "Challenge model of TNFalpha turnover at varying LPS and drug provocations.",
    "J Pharmacokinet Pharmacodyn. 2019;46(3):223-240.",
    "doi:10.1007/s10928-019-09622-x.",
    "PMID: 30778719; PMCID: PMC6529397."
  )
  vignette <- "Held_2019_compoundA_rat"
  dosing <- c("depot", "lps")
  paper_specific_compartments <- c(
    "lps",
    "signal1",
    "signal2",
    "signal3",
    "tnfa",
    "tnfa_periph"
  )
  paper_specific_parameters <- c("lk_distribution_tnfa")
  units <- list(
    time = "h",
    dosing = "umol/kg (test-compound A into depot); ug/kg (LPS into lps)",
    concentration = "umol/L (test-compound A Cc); ng/L (TNF-alpha TNFa)"
  )

  compartmentData <- list(
    depot = list(
      analyte = "test-compound A (PDE4 inhibitor)",
      units = "umol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "test-compound A (PDE4 inhibitor)",
      units = "umol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    lps = list(
      analyte = "lipopolysaccharide (LPS, E. coli 0111:B4)",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    signal1 = list(
      analyte = "LPS transduction signal 1 (S1)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    signal2 = list(
      analyte = "LPS transduction signal 2 (S2)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    signal3 = list(
      analyte = "LPS transduction signal 3 (S3)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    tnfa = list(
      analyte = "TNF-alpha (central response pool R)",
      units = "ng/L",
      specimen = "plasma",
      verified = TRUE
    ),
    tnfa_periph = list(
      analyte = "TNF-alpha (peripheral response pool Rt)",
      units = "ng/L",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 48L,
    n_studies = 2L,
    weight_range = "210-260 g",
    sex_female_pct = 0,
    disease_state = "healthy normal male Sprague-Dawley rats subjected to IV LPS challenge",
    dose_range = paste(
      "Study 1: IV LPS 0, 3, 30, 300 ug/kg (n = 6/group; 18 active rats modeled);",
      "Study 2: oral test-compound A 0, 0.3, 3, 30 mg/kg 2 h before IV LPS 30 ug/kg",
      "(n = 6/group; 17 rats modeled)."
    ),
    regions = "Germany / Sweden (Grunenthal GmbH, Aachen; Chalmers / SLU)",
    notes = paste(
      "Eight groups of n = 6 male Sprague-Dawley rats (Vital River Laboratory Animals);",
      "non-fasted with food withheld until 3 h post drug dosing (Methods: Animals,",
      "Design of in vivo studies, Table 2). Study 1 modeled 18 animals (3 active LPS",
      "groups; 0 ug/kg vehicle had TNF-alpha below LLOQ 12.5 ng/L). Study 2 modeled",
      "17 animals across the three test-compound A dose groups (LC-MS/MS LLOQ 1 nM,",
      "censored below 0.8 nM). Exact molecular weight of test-compound A is proprietary",
      "(Table 1: < 500 g/mol); PK parameters in Table 4 are on the molar scale (umol/kg",
      "dose -> umol/L plasma concentration). Sequential NLME estimation in Monolix."
    )
  )

  ini({
    # ---- Test-compound A PK (Table 4; Eqs. 1-2) ----------------------------
    lka <- log(1.72)
    label("First-order oral absorption rate constant of test-compound A, ka (1/h)") # Table 4: ka = 1.72 h^-1 (CV 12%)
    lvc <- log(3.30)
    label("Central plasma volume of distribution of test-compound A, Vp (L/kg)") # Table 4: Vp = 3.30 L/kg (CV 4.2%)
    lvmax <- log(32.2)
    label("Maximum Michaelis-Menten elimination rate of test-compound A, Vmax (umol/h/kg)") # Table 4: Vmax = 32.2 umol/h/kg (CV 14%)
    lkm <- log(18.2)
    label("Michaelis-Menten constant for test-compound A elimination, Km (umol/L)") # Table 4: Km = 18.2 umol/L (CV 16%)
    lfdepot <- fixed(log(1))
    label("Oral bioavailability of test-compound A, F (fraction)") # Methods after Eq. 2: bioavailability F set to unity

    # ---- LPS challenge & TNF-alpha turnover PD (Table 3; Eqs. 3-5, 7) ------
    lkel_lps <- log(8.36)
    label("First-order elimination rate constant of LPS from biophase, kLPS (1/h)") # Table 3: kLPS = 8.36 h^-1 (CV 29%, t1/2 5 min)
    lktr_signal <- log(3.28)
    label("First-order signal transduction rate constant across S1-S3, ks (1/h)") # Table 3: ks = 3.28 h^-1 (CV 8.1%, t1/2 13 min)
    lkm_lps <- log(0.0789)
    label("LPS biophase amount at half-maximal signal stimulation, Km,LPS (ug/kg)") # Table 3: Km,LPS = 0.0789 ug/kg (CV 19%)
    lsmax <- log(6e5)
    label("Maximum LPS-stimulated TNF-alpha production rate, Smax (ng/L/h)") # Table 3: Smax = 6e5 ng/L/h (CV 12%)
    lsc50 <- log(0.469)
    label("Transducer signal S3 at half-maximal TNF-alpha stimulation, SC50 (unitless)") # Table 3: SC50 = 0.469 (CV 14%)
    hill <- 3.79
    label("Hill exponent for S3 stimulation of TNF-alpha release, gamma (unitless)") # Table 3: gamma = 3.79 (CV 2.5%); Monolix natural-scale pop estimate
    lkout <- log(5.65)
    label("First-order elimination rate constant of central TNF-alpha, kout (1/h)") # Table 3: kout = 5.65 h^-1 (CV 30%, t1/2 7 min)
    lk_distribution_tnfa <- log(0.419)
    label("First-order inter-compartmental transfer rate constant of TNF-alpha, kt (1/h)") # Table 3: kt = 0.419 h^-1 (CV 37%, t1/2 100 min)

    # ---- Test-compound A inhibition PD (Table 5; Eq. 6) --------------------
    logitimax <- logit(0.675)
    label("Logit of maximum fractional inhibition of TNF-alpha release, Imax (unitless)") # Table 5: Imax = 0.675 (CV 5%); Appendix 1 logit-normal
    lic50 <- log(23.1)
    label("Plasma concentration of test-compound A for half-maximal inhibition, IC50 (nmol/L)") # Table 5: IC50 = 23.1 nmol/L (CV 26%)

    # ---- Inter-individual variability (Tables 3-5; Appendix 1, diagonal) ---
    # Appendix 1: Vmax normal; kLPS, SC50, kout, IC50 log-normal; Imax logit-normal; no correlations.
    etalvmax ~ 0.115^2 # Table 4: Vmax IIV = 11.5% CV (IIV CV 22%); normal distribution vmax = exp(lvmax) * (1 + etalvmax)
    etalkel_lps ~ log(0.304^2 + 1) # Table 3: kLPS IIV = 30.4% (IIV CV 19%); log-normal omega^2 = log(CV^2 + 1)
    etalsc50 ~ log(0.090^2 + 1) # Table 3: SC50 IIV = 9.0% (IIV CV 42%); log-normal omega^2 = log(CV^2 + 1)
    etalkout ~ log(0.148^2 + 1) # Table 3: kout IIV = 14.8% (IIV CV 34%); log-normal omega^2 = log(CV^2 + 1)
    etalogitimax ~ 0.251^2 # Table 5: Imax IIV = 25.1% (IIV CV 68%); logit-normal omega = 0.251 on logit scale (matches Fig 11 VPC)
    etalic50 ~ log(0.245^2 + 1) # Table 5: IC50 IIV = 24.5% (IIV CV 127%); log-normal omega^2 = log(CV^2 + 1)

    # ---- Residual error (Methods: Data analysis; values not published) -----
    # Methods state additive error on log-scale for compound A exposure and
    # proportional error for TNF-alpha response, but numeric SDs are omitted
    # from Tables 3-5 and Supplement 1. Encoded as fixed(0) rather than invented.
    expSd <- fixed(0)
    label("Log-additive residual error SD on test-compound A plasma concentration; not published (unitless)") # Methods: additive on log-scale; magnitude not reported
    propSd_TNFa <- fixed(0)
    label("Proportional residual error SD on plasma TNF-alpha concentration; not published (fraction)") # Methods: proportional error model; magnitude not reported
  })

  model({
    # Individual PK parameters (Eqs. 1-2, Table 4, Appendix 1)
    ka <- exp(lka)
    vc <- exp(lvc)
    vmax <- exp(lvmax) * (1 + etalvmax)
    km <- exp(lkm)

    # Individual LPS challenge and TNF-alpha turnover parameters (Eqs. 3-5, 7, Table 3, Appendix 1)
    kel_lps <- exp(lkel_lps + etalkel_lps)
    ktr_signal <- exp(lktr_signal)
    km_lps <- exp(lkm_lps)
    smax <- exp(lsmax)
    sc50 <- exp(lsc50 + etalsc50)
    kout <- exp(lkout + etalkout)
    k_distribution_tnfa <- exp(lk_distribution_tnfa)

    # Individual test-compound A PD inhibition parameters (Eq. 6, Table 5, Appendix 1)
    imax <- expit(logitimax + etalogitimax)
    ic50 <- exp(lic50 + etalic50)

    # Plasma concentration of test-compound A (umol/L and nmol/L)
    Cc <- central / vc
    Cc_nm <- Cc * 1000

    # Eqs. 1-2: Test-compound A oral PK with Michaelis-Menten elimination
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc)
    f(depot) <- exp(lfdepot)

    # Eq. 3: LPS biophase compartment (IV bolus dose in ug/kg)
    d/dt(lps) <- -kel_lps * lps

    # Eq. 4: Three-compartment LPS signal transduction chain (S1 -> S2 -> S3)
    d/dt(signal1) <- ktr_signal * (lps / (km_lps + lps) - signal1)
    d/dt(signal2) <- ktr_signal * (signal1 - signal2)
    d/dt(signal3) <- ktr_signal * (signal2 - signal3)

    # Eq. 5: Sigmoidal LPS stimulation of TNF-alpha release (ng/L/h)
    stim <- smax * (signal3^hill) / (sc50^hill + signal3^hill)

    # Eq. 6: Partial inhibitory effect of test-compound A on TNF-alpha release
    inhib <- 1 - imax * Cc_nm / (ic50 + Cc_nm)

    # Eq. 7: Two-compartment TNF-alpha turnover (central R and peripheral Rt, ng/L)
    d/dt(tnfa) <- stim * inhib - kout * tnfa + k_distribution_tnfa * (tnfa_periph - tnfa)
    d/dt(tnfa_periph) <- k_distribution_tnfa * (tnfa - tnfa_periph)

    # Observations and residual error models
    TNFa <- tnfa
    Cc ~ lnorm(expSd)
    TNFa ~ prop(propSd_TNFa)
  })
}
