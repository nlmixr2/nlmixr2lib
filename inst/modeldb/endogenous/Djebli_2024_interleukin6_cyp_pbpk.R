Djebli_2024_interleukin6_cyp_pbpk <- function() {
  description <- "PBPK (reduced from Simcyp Simulator V20). Interleukin-6 (IL-6) disposition driving concentration- and time-dependent suppression of four hepatic cytochrome P450 activities (CYP1A2, CYP2C9, CYP3A4, and CYP3A5), developed to evaluate the drug-drug interaction risk of transient IL-6 elevation after glofitamab (CD20xCD3 T-cell bispecific antibody) 2.5/10/30 mg step-up dosing in patients with relapsed/refractory non-Hodgkin lymphoma (study NP30179). Glofitamab itself is never modelled: IL-6 elevation is driven by weekly 12-h IV infusions of 0.0002 mg (low), 0.004 mg (medium), or 0.04 mg (high) on days 1, 8, and 15. IL-6 is described as a one-compartment IV model (arithmetic-mean CLiv 0.5 L/h and Vss 0.43 L/kg, each with 100 percent CV) reduced from the Simcyp minimal-PBPK topology. Each hepatic CYP pool follows the Machavaram enzyme-turnover equation d(ENZact)/dt = kdeg * ENZ0 * [1 + (Emin - 1) * [I]_t / (EC50 + [I]_t)] - kdeg * ENZact normalized to an untreated baseline of 1, using Dickmann 2011 in vitro hepatocyte suppression constants (Table 1) and hepatic degradation rate constants kdeg of 0.0183/h (CYP1A2), 0.0067/h (CYP2C9), and 0.0193/h (CYP3A4 and CYP3A5). The downstream victim-drug exposure predictions (simvastatin, midazolam, caffeine, theophylline, and S-warfarin; Figure 4 and Tables S2-S6) are NOT part of this model: those used unmodified proprietary Simcyp V20 library compound files whose dispositions cannot be reconstructed from the published inputs."
  reference <- paste(
    "Djebli N, Parrott N, Jaminion F, O'Jeanson A, Guerini E, Carlile D.",
    "Evaluation of the potential impact on pharmacokinetics of various cytochrome",
    "P450 substrates of increasing IL-6 levels following administration of the",
    "T-cell bispecific engager glofitamab. CPT Pharmacometrics Syst Pharmacol.",
    "2024;13(3):396-409. doi:10.1002/psp4.13091.",
    "IL-6 disposition and CYP suppression inputs from Table 1 and Methods;",
    "enzyme-turnover equation from Eq. 2 (Methods); virtual patient demographics",
    "from Supplement Table S1; IL-6 and CYP validation targets from Tables 2-3",
    "and Figures 2-3. In vitro CYP suppression parameters attributed to Dickmann",
    "LJ et al. Drug Metab Dispos. 2011;39:1415-1422; Vss to Machavaram KK et al.",
    "Clin Pharmacol Ther. 2013;94:260-268 and AAPS J. 2019;21:42; CLiv to Xu Y",
    "et al. CPT Pharmacometrics Syst Pharmacol. 2015;4:507-515.",
    sep = " "
  )
  vignette <- "Djebli_2024_interleukin6_cyp_pbpk"
  units <- list(time = "h", dosing = "mg", concentration = "pg/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Vss is reported in L/kg (Table 1), so central volume scales linearly with body weight (implied by the L/kg unit, not a fitted allometric exponent). CLiv is reported as an absolute 0.5 L/h and is NOT weight-scaled. Table S1 reports weight across the 163 NP30179 patients: mean 76.8 kg (CV 20.2%), median 74.2 kg, geometric mean 75.3 kg (CV 19.8%), range 46.4-133 kg.",
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "interleukin-6",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    enzyme_1a2 = list(
      analyte = "cytochrome P450 1A2",
      units = "fraction of baseline activity",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_2c9 = list(
      analyte = "cytochrome P450 2C9",
      units = "fraction of baseline activity",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_3a4 = list(
      analyte = "cytochrome P450 3A4",
      units = "fraction of baseline activity",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_3a5 = list(
      analyte = "cytochrome P450 3A5",
      units = "fraction of baseline activity",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 163,
    n_studies = 1,
    age_range = "21.0-90.0 years",
    age_median = "66.0 years",
    weight_range = "46.4-133 kg",
    weight_median = "74.2 kg",
    height_range = "144-193 cm (median 171 cm)",
    sex_female_pct = 36.8,
    disease_state = "relapsed/refractory non-Hodgkin lymphoma (NHL; study NP30179 cohorts D2-2, D2-4, D3, and D5); simulations used Simcyp v20 North European White physiology with demographics matched to NP30179",
    dose_range = "glofitamab 2.5/10/30 mg IV step-up dosing on days 1, 8, and 15 (after 1000 mg obinutuzumab pretreatment); IL-6 itself is dosed as 12-h IV infusions of 0.0002 (low), 0.004 (medium), or 0.04 mg (high) weekly on days 1, 8, and 15",
    notes = "Baseline demographics from Supplement Table S1 (n = 163 patients receiving the 2.5/10/30 mg step-up regimen in pivotal study NP30179: age mean 63.3 y [CV 22.1%], geometric mean 61.4 y [CV 27.0%], 5th-95th 33.1-81.9 y; weight mean 76.8 kg [CV 20.2%], geometric mean 75.3 kg [CV 19.8%], 5th-95th 55-104 kg; height mean 171 cm [CV 5.87%]; 103 male / 60 female). Observed IL-6 verification data (Table 2 and Figure 2) exclude patients who received tocilizumab (n = 124 remaining without tocilizumab)."
  )

  ini({
    # -----------------------------------------------------------------------
    # Layer A -- IL-6 disposition.
    #
    # Table 1 specifies a Simcyp minimal-PBPK distribution model with
    # Vss = 0.43 L/kg and CLiv = 0.5 L/h (CLR = 0, fu = 1, B/P = 1), and
    # Methods states that the %CV for both Vss and CLiv was increased from
    # 30% to 100%. No organ volumes, hepatic blood flow, or single-adjusting
    # compartment parameters are reported, so the faithful reduction is a
    # one-compartment IV model using Vss directly as the volume.
    #
    # Simcyp parameterises log-normal population variability by arithmetic
    # mean and %CV: log(X) ~ N(log(Mean) - 0.5 * omega^2, omega^2) with
    # omega^2 = log(1 + CV^2). At CV = 100%, omega^2 = log(2) = 0.693147 and
    # the log-normal median (geometric mean) is Mean / sqrt(2), so
    # E[CL] = 0.5 L/h and E[Vss] = 0.43 L/kg in stochastic population
    # simulations. All parameters are literature/sensitivity-set fixed inputs
    # (simulation-only PBPK paper, no parameter estimation).
    # -----------------------------------------------------------------------
    lcl <- fixed(log(0.5 / sqrt(2))); label("IL-6 log-normal median clearance; arithmetic mean 0.5 L/h at 100% CV (L/h)")  # Table 1: CLiv = 0.5 L/h (Xu et al. 2015), CV = 100% (Methods); log-normal median = 0.5 / sqrt(1 + 1.0^2) = 0.3536 L/h
    lvc <- fixed(log(0.43 / sqrt(2))); label("IL-6 log-normal median volume of distribution at steady state; arithmetic mean 0.43 L/kg at 100% CV (L/kg)")  # Table 1: Vss = 0.43 L/kg (Machavaram et al. 2013, 2019), CV = 100% (Methods); log-normal median = 0.43 / sqrt(1 + 1.0^2) = 0.3041 L/kg

    # -----------------------------------------------------------------------
    # Layer B -- IL-6 suppression of hepatic CYP synthesis (Eq. 2, Table 1).
    #
    # Eq. 2 writes the fractional synthesis multiplier as
    #   1 + (Emin - 1) * [I]_t / (EC50 + [I]_t)
    # Using canonical amplitude parameterisation emax = Emin - 1 (negative
    # for suppression). Table 1 reports IndC50 in uM with IL-6 MW = 21,000
    # g/mol; converting to pg/mL multiplies by 21,000 * 1000 = 2.1e7
    # (1 uM = 1e-6 mol/L * 21,000 g/mol = 21 mg/L = 2.1e7 pg/mL).
    # Hepatic kdeg values are printed directly in Methods ('Enzyme dynamics
    # and inhibition').
    # -----------------------------------------------------------------------
    emax_1a2 <- fixed(0.23 - 1); label("Maximal fractional change in CYP1A2 synthesis rate; suppression (unitless)")  # Table 1: CYP1A2 Emin = 0.23 (Dickmann et al. 2011), so emax = 0.23 - 1 = -0.77
    ec50_1a2 <- fixed(5.96e-5 * 21e6); label("IL-6 concentration producing half-maximal CYP1A2 suppression (pg/mL)")  # Table 1: CYP1A2 IndC50 = 5.96e-5 uM (Dickmann et al. 2011); at MW 21,000 g/mol = 1251.6 pg/mL
    kdeg_1a2 <- fixed(0.0183); label("Hepatic CYP1A2 degradation rate constant (1/h)")  # Methods ('Enzyme dynamics and inhibition'): hepatic CYP1A2 kdeg = 0.0183 /h

    emax_2c9 <- fixed(0.053 - 1); label("Maximal fractional change in CYP2C9 synthesis rate; suppression (unitless)")  # Table 1: CYP2C9 Emin = 0.053 (Dickmann et al. 2011), so emax = 0.053 - 1 = -0.947
    ec50_2c9 <- fixed(5.76e-6 * 21e6); label("IL-6 concentration producing half-maximal CYP2C9 suppression (pg/mL)")  # Table 1: CYP2C9 IndC50 = 5.76e-6 uM (Dickmann et al. 2011); at MW 21,000 g/mol = 120.96 pg/mL
    kdeg_2c9 <- fixed(0.0067); label("Hepatic CYP2C9 degradation rate constant (1/h)")  # Methods ('Enzyme dynamics and inhibition'): hepatic CYP2C9 kdeg = 0.0067 /h

    emax_3a4 <- fixed(0.24 - 1); label("Maximal fractional change in CYP3A4 synthesis rate; suppression (unitless)")  # Table 1: CYP3A4 Emin = 0.24 (Dickmann et al. 2011), so emax = 0.24 - 1 = -0.76
    ec50_3a4 <- fixed(3.48e-6 * 21e6); label("IL-6 concentration producing half-maximal CYP3A4 suppression (pg/mL)")  # Table 1: CYP3A4 IndC50 = 3.48e-6 uM (Dickmann et al. 2011); at MW 21,000 g/mol = 73.08 pg/mL
    kdeg_3a4 <- fixed(0.0193); label("Hepatic CYP3A4 degradation rate constant (1/h)")  # Methods ('Enzyme dynamics and inhibition'): hepatic CYP3A4 kdeg = 0.0193 /h

    # CYP3A5 is explicitly listed in Table 1 with the same Emin and IndC50 as
    # CYP3A4 ('Same values used as CYP3A4; Dickmann et al. 25'). Methods does
    # not print a separate kdeg for CYP3A5, so it is set equal to hepatic
    # CYP3A4 kdeg (0.0193 /h) and kept as a separate state so users can break
    # the assumption.
    emax_3a5 <- fixed(0.24 - 1); label("Maximal fractional change in CYP3A5 synthesis rate; suppression (unitless)")  # Table 1: CYP3A5 Emin = 0.24 ('Same values used as CYP3A4; Dickmann et al. 25'), so emax = -0.76
    ec50_3a5 <- fixed(3.48e-6 * 21e6); label("IL-6 concentration producing half-maximal CYP3A5 suppression (pg/mL)")  # Table 1: CYP3A5 IndC50 = 3.48e-6 uM ('Same values used as CYP3A4; Dickmann et al. 25'); at MW 21,000 g/mol = 73.08 pg/mL
    kdeg_3a5 <- fixed(0.0193); label("Hepatic CYP3A5 degradation rate constant; assumed equal to CYP3A4 (1/h)")  # Assumed equal to hepatic CYP3A4 kdeg = 0.0193 /h (Methods prints kdeg for CYP3A4, 1A2, and 2C9 only)

    # -----------------------------------------------------------------------
    # Between-subject variability on IL-6 disposition.
    #
    # Methods ('Physicochemical data, plasma protein binding, distribution,
    # and clearance'): %CV for both Vss and CLiv increased from 30% to 100%,
    # giving omega^2 = log(1 + 1.00^2) = log(2) = 0.693147.
    # -----------------------------------------------------------------------
    etalcl ~ fixed(0.693147)  # Methods: CLiv CV = 100%, omega^2 = log(1 + 1.00^2) = 0.693147
    etalvc ~ fixed(0.693147)  # Methods: Vss CV = 100%, omega^2 = log(1 + 1.00^2) = 0.693147

    # -----------------------------------------------------------------------
    # Residual error. Simulation-only PBPK analysis with no residual error
    # model reported; held at zero rather than invented.
    # -----------------------------------------------------------------------
    propSd <- fixed(0); label("Proportional residual error; ZERO - not reported in source (fraction)")  # not reported: simulation-only PBPK analysis
  })

  model({
    # Unit conversion: central is in mg and vc is in L, so central/vc is in
    # mg/L; 1 mg/L = 1e6 pg/mL, matching reported IL-6 concentrations and EC50.
    mgPerLToPgPerML <- 1e6

    # Individual IL-6 PK parameters (Vss in L/kg scales linearly with WT;
    # CLiv in L/h is not weight-scaled).
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) * WT

    # Layer A -- IL-6 disposition (dosed as 12-h IV infusions in mg into central).
    # Unbound liver IL-6 concentration is assumed in rapid equilibrium with
    # unbound plasma IL-6 (fu = 1, B/P = 1; Methods and Table 1).
    d/dt(central) <- -(cl / vc) * central

    Cc <- central / vc * mgPerLToPgPerML

    # Layer B -- hepatic CYP enzyme turnover with IL-6 suppression (Eq. 2),
    # normalized to untreated baseline ENZ0 = 1 so E(0) = 1:
    #   dE/dt = kdeg * (1 + emax * Cc / (ec50 + Cc) - E)
    # where emax = Emin - 1 < 0.
    d/dt(enzyme_1a2) <- kdeg_1a2 * (1 + emax_1a2 * Cc / (ec50_1a2 + Cc) - enzyme_1a2)
    d/dt(enzyme_2c9) <- kdeg_2c9 * (1 + emax_2c9 * Cc / (ec50_2c9 + Cc) - enzyme_2c9)
    d/dt(enzyme_3a4) <- kdeg_3a4 * (1 + emax_3a4 * Cc / (ec50_3a4 + Cc) - enzyme_3a4)
    d/dt(enzyme_3a5) <- kdeg_3a5 * (1 + emax_3a5 * Cc / (ec50_3a5 + Cc) - enzyme_3a5)

    enzyme_1a2(0) <- 1
    enzyme_2c9(0) <- 1
    enzyme_3a4(0) <- 1
    enzyme_3a5(0) <- 1

    Cc ~ prop(propSd)
  })
}
