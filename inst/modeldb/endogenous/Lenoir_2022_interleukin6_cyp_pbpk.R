Lenoir_2022_interleukin6_cyp_pbpk <- function() {
  description <- "PBPK (reduced from Simcyp Simulator V19). Interleukin-6 (IL-6) disposition driving concentration- and time-dependent suppression of hepatic CYP3A4, CYP3A5 and CYP2C19 activity after elective hip surgery, developed to predict the combined drug-disease (IL-6) and drug-drug (esomeprazole) interaction on the Geneva-cocktail probes midazolam (CYP3A) and omeprazole (CYP2C19). Because IL-6 is endogenous, the surgical IL-6 surge is represented by 30 consecutive one-hour intravenous IL-6 infusions of 9e-5 mg (a constant 9e-5 mg/h for 30 h) chosen by the authors to reproduce the observed mean postoperative IL-6 profile. IL-6 is a one-compartment IV model (CLiv 1.00 L/h, Vss 0.43 L/kg) reduced from the Simcyp minimal-PBPK topology. Each CYP activity follows the Machavaram enzyme-turnover equation d(E)/dt = kdeg * (1 + (Indmax - 1) * [IL-6] / (IndC50 + [IL-6]) - E) with activity relative to an untreated baseline of 1, using the paper's own Indmax / IndC50 for CYP3A4 (0.2406, 73.2 pg/mL), CYP3A5 (0.0343, 51.0 pg/mL) and CYP2C19 (0.214, 71.3 pg/mL). The paper prints no degradation rate constants: kdeg for CYP3A4 is the 0.0193/h printed by Machavaram 2013 (the source the paper cites for this equation), and kdeg for CYP3A5 and CYP2C19 were back-solved by the maintainers from the paper's Figure S2. The probe-drug and esomeprazole layers (midazolam, 1-OH-midazolam, omeprazole, 5-OH-omeprazole, esomeprazole) are NOT part of this model: they are Simcyp compound files whose clearances are printed only as recombinant CLint per pmol of isoform and cannot be turned into systemic clearances without the enzyme abundances, microsomal scaling factors, liver weight and hepatic blood flow, none of which is printed."
  reference <- "Lenoir C, Niederer A, Rollason V, Desmeules JA, Daali Y, Samer CF. Prediction of cytochromes P450 3A and 2C19 modulation by both inflammation and drug interactions using physiologically based pharmacokinetics. CPT Pharmacometrics Syst Pharmacol. 2022;11(1):30-43. doi:10.1002/psp4.12730. IL-6 disposition and interaction potencies from Table S2; IL-6 dosing regimen from Methods ('Modeling of IL-6 profiles' and the simulation-design paragraph); predicted IL-6 profile from Figure 1 and Table 3; CYP activity time courses from Figure S2. Enzyme-turnover equation and the hepatic CYP3A4 degradation rate constant from Machavaram KK et al. Clin Pharmacol Ther. 2013;94:260-268 (the paper's ref 30); in vitro potencies attributed by the paper to a reassessment of Dickmann LJ et al. Drug Metab Dispos. 2011;39:1415-1422."
  vignette <- "Lenoir_2022_interleukin6_cyp_pbpk"
  units <- list(time = "h", dosing = "mg", concentration = "pg/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Vss is reported in L/kg (Table S2), so the one-compartment volume is the per-kg value multiplied by body weight; this is the linear (exponent 1) scaling implied by the reported unit, not a fitted allometric exponent. CLiv is reported as an absolute 1.00 L/h and is NOT weight-scaled. The paper does not report the body weight of its virtual population; the vignette uses 70 kg, at which the reduction reproduces the Figure 1 predicted IL-6 peak within 1 percent.",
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
    enzyme_2c19 = list(
      analyte = "cytochrome P450 2C19",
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
    n_subjects = 30,
    n_studies = 1,
    age_range = "not reported in this paper (adult elective hip surgery patients; demographics in Lenoir 2021, Clin Pharmacol Ther 109:1668)",
    weight_range = "not reported (Simcyp virtual population)",
    disease_state = "acute postoperative inflammation after elective hip surgery; simulations were run in the Simcyp default healthy Caucasian population with IL-6 added as a perpetrator",
    dose_range = "IL-6 as 30 consecutive one-hour IV infusions of 9e-5 mg starting at 9 a.m. on day 1 (stated in the paper as 9e-5 ug; see vignette Errata). Probe drugs (not modelled here): midazolam 1 mg and omeprazole 10 mg orally at 7 a.m. on days 1, 2, 4, 6 and 7; esomeprazole 40 mg orally at 7 p.m. on days 1, 2 and 3",
    regions = "Switzerland (Geneva University Hospitals cohort)",
    notes = "Observed data: 30 elective hip surgery patients who received the Geneva phenotyping cocktail before surgery, on postoperative days 1 and 3 and at discharge (day 5-6), with systemic IL-6 measured before surgery, on the first 3 postoperative days and at discharge; three quarters of them received esomeprazole postoperatively. Simulations: 10 trials of 10 virtual subjects over 8 days in the Simcyp V19 healthy Caucasian population. The paper reports no variability for the IL-6 or interaction parameters, so this model is deterministic."
  )

  ini({
    # -----------------------------------------------------------------------
    # Layer A -- IL-6 disposition.
    #
    # Table S2 specifies a Simcyp minimal-PBPK distribution model but reports
    # only Vss and CLiv (B/P 1, fu,p 1, renal CL 0). The faithful reduction of
    # what is reported is a one-compartment IV model with Vss as the volume.
    # These are the same two values Machavaram 2013 fitted to postsurgical
    # IL-6 profiles, which the paper cites as the origin of its IL-6 model.
    # -----------------------------------------------------------------------
    lcl <- fixed(log(1.00)); label("IL-6 clearance (L/h)") # Table S2: 'Cl iv (L/h) 1.00'
    lvc <- fixed(log(0.43)); label("IL-6 volume of distribution at steady state per kg body weight (L/kg)") # Table S2: 'Vss (L/kg) 0.43'

    # -----------------------------------------------------------------------
    # Layer B -- IL-6 potency on hepatic CYP synthesis.
    #
    # Table S2 reports, per isoenzyme, Simcyp "Indmax" (maximal fold
    # induction/suppression over vehicle) and "IndC50" in uM. This file uses
    # the amplitude form fold = 1 + emax * C / (ec50 + C), so emax = Indmax - 1
    # (negative: suppression). IndC50 is converted from uM to pg/mL with the
    # Table S2 molecular weight of 21,000 g/mol:
    #   ec50 (pg/mL) = IndC50 (umol/L) * 21000 (ug/umol) * 1000 (pg/mL per ug/L)
    # The paper states these constants come from its own reassessment of the
    # Dickmann 2011 hepatocyte data rather than from the earlier IL-6 models.
    # -----------------------------------------------------------------------
    emax_3a4 <- fixed(-0.7594); label("Maximal fractional change in CYP3A4 synthesis rate (unitless)") # Table S2: 'Ind max, CYP3A4 0.2406', so emax = 0.2406 - 1
    ec50_3a4 <- fixed(73.1661); label("IL-6 concentration producing half-maximal CYP3A4 suppression (pg/mL)") # Table S2: 'IndC50 CYP3A4 (uM) 3.4841 x 10-6' x 21000 g/mol = 73.1661 pg/mL
    emax_3a5 <- fixed(-0.9657); label("Maximal fractional change in CYP3A5 synthesis rate (unitless)") # Table S2: 'Ind max, CYP3A5 0.0343', so emax = 0.0343 - 1
    ec50_3a5 <- fixed(51.0); label("IL-6 concentration producing half-maximal CYP3A5 suppression (pg/mL)") # Table S2: 'IndC50 CYP3A5 (uM) 2.42857 x 10-6' x 21000 g/mol = 50.99997 pg/mL
    emax_2c19 <- fixed(-0.786); label("Maximal fractional change in CYP2C19 synthesis rate (unitless)") # Table S2: 'Ind max, CYP2C19 0.214', so emax = 0.214 - 1
    ec50_2c19 <- fixed(71.3); label("IL-6 concentration producing half-maximal CYP2C19 suppression (pg/mL)") # Table S2: 'IndC50 CYP2C19 (uM) 3.39524 x 10-6' x 21000 g/mol = 71.30004 pg/mL

    # -----------------------------------------------------------------------
    # Layer B -- hepatic enzyme degradation rate constants.
    #
    # NOT printed by this paper. The paper states the enzyme-turnover equation
    # "was revised from the literature and described previously" (ref 30,
    # Machavaram 2013), which prints the hepatic CYP3A4 value. No printed value
    # exists for CYP3A5 or CYP2C19 in any source on disk, so those two were
    # back-solved by the maintainers from the paper's own Figure S2; see the
    # vignette for the digitisation and the fit.
    # -----------------------------------------------------------------------
    kdeg_3a4 <- fixed(0.0193); label("Hepatic CYP3A4 degradation rate constant (1/h)") # From Machavaram 2013 (ref 30), Methods 'Modeling of enzyme dynamics': 0.0193/h. Not printed by Lenoir; no single kdeg matches both the depth and the recovery of the Figure S2a CYP3A4 curve in the typical-value reduction (at 0.0193/h it stops about 4 percentage points short of the plotted 80 percent nadir), so the printed upstream value is kept
    kdeg_3a5 <- fixed(0.0174); label("Hepatic CYP3A5 degradation rate constant (1/h)") # Not printed by Lenoir; back-solved by the maintainers from 12 points digitised from the Figure S2a CYP3A5 curve (t = 40-300 h). The plotted active-enzyme multiplier moves only with turnover: esomeprazole's remaining CYP3A inhibition is reversible (Table 2)
    kdeg_2c19 <- fixed(0.0200); label("Hepatic CYP2C19 degradation rate constant (1/h)") # Not printed by Lenoir; back-solved by the maintainers from the Figure S2b omeprazole-only curve: first-order recovery between omeprazole doses (35-70, 85-119 and 160-220 h) gives about 0.020/h in each segment

    # -----------------------------------------------------------------------
    # Residual error. The source is a PBPK simulation and reports no residual
    # error model for IL-6; set to zero rather than invented.
    # -----------------------------------------------------------------------
    propSd <- fixed(0); label("Proportional residual error; not reported in source (fraction)") # not reported: the source performs simulation only
  })

  model({
    # Amounts are in mg and volumes in L, so central/vc is in mg/L;
    # 1 mg/L = 1e6 pg/mL, the unit of the observed IL-6 data and of ec50.
    mgPerLToPgPerML <- 1e6

    # Vss is reported in L/kg, so the volume scales linearly with body weight;
    # CLiv is an absolute 1.00 L/h and is not scaled.
    cl <- exp(lcl)
    vc <- exp(lvc) * WT

    # -----------------------------------------------------------------------
    # Layer A -- IL-6 disposition, dosed as zero-order IV infusions of IL-6
    # (mg) into `central`. The paper's surgical profile is 30 one-hour
    # infusions of 9e-5 mg, i.e. a constant 9e-5 mg/h held for 30 h, which
    # approaches Css = R / CL = 90 pg/mL and peaks near 57 pg/mL at 70 kg.
    # -----------------------------------------------------------------------
    d/dt(central) <- -cl / vc * central

    Cc <- central / vc * mgPerLToPgPerML

    # -----------------------------------------------------------------------
    # Layer B -- hepatic CYP turnover under IL-6 suppression (Machavaram
    # form), activity relative to the untreated baseline so E(0) = 1:
    #
    #   dE/dt = kdeg * (fold(C) - E),  fold(C) = 1 + emax * C / (ec50 + C)
    #
    # IL-6 acts on enzyme synthesis; degradation is unaffected. The paper
    # assumed intestinal suppression equals hepatic suppression and applied
    # it inside Simcyp without a separate gut turnover equation, so no gut
    # state is declared. The probe drugs' and esomeprazole's own
    # (mechanism-based) inhibition of CYP2C19 is not part of this model.
    # -----------------------------------------------------------------------
    d/dt(enzyme_2c19) <- kdeg_2c19 * (1 + emax_2c19 * Cc / (ec50_2c19 + Cc) - enzyme_2c19)
    d/dt(enzyme_3a4) <- kdeg_3a4 * (1 + emax_3a4 * Cc / (ec50_3a4 + Cc) - enzyme_3a4)
    d/dt(enzyme_3a5) <- kdeg_3a5 * (1 + emax_3a5 * Cc / (ec50_3a5 + Cc) - enzyme_3a5)

    enzyme_2c19(0) <- 1
    enzyme_3a4(0) <- 1
    enzyme_3a5(0) <- 1

    Cc ~ prop(propSd)
  })
}
