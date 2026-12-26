Ballard_2021_MK2075_human <- function() {
  description <- paste(
    "Translational two-compartment IV pharmacokinetic and biophase",
    "effect-compartment pharmacodynamic model for the selective NaV1.7 channel",
    "inhibitor MK-2075 in humans, projecting first-in-human efficacious dosing",
    "for postoperative pain (Ballard 2021, Table 4, Eqs. 1-2, 5-6, Figures 9",
    "and 10). Median allometrically scaled human PK parameters per kg body",
    "weight (CL 0.402 mL/min/kg, V1 0.063 L/kg, V2 0.130 L/kg, CLD 0.312",
    "mL/min/kg) are multiplied by WT (reference 70 kg); flat IV doses in mg",
    "are converted to umol via the back-solved molecular weight (470 g/mol,",
    "unreported in the source) so plasma concentration Cc is in uM. The rhesus",
    "olfaction biophase model (ke0 = 2.1 1/h, EC50 = 10.3 uM) is translated to",
    "humans by species plasma protein binding (fu,p 0.077 rhesus, 0.067 human)",
    "and in vitro NaV1.7 IC50 (0.257 uM rhesus, 0.149 uM human), yielding",
    "human EC50 = 6.86 uM for olfaction_inhibition (E0 = 0%, Emax = 100%).",
    "All parameters are projected/translated values; no clinical data were",
    "fitted and no IIV or residual error is included."
  )
  reference <- paste(
    "Ballard JE, Pall PS, Vardigan J, Zhao F, Holahan MA, Zhou X,",
    "Jochnowitz N, Kraus RL, Klein RM, Henze DA, Houghton AK, Burgey CS,",
    "Gibson C, Struyk A. Translational Pharmacokinetic-Pharmacodynamic",
    "Modeling of NaV1.7 Inhibitor MK-2075 to Inform Human Efficacious Dose.",
    "Front Pharmacol. 2021;12:786078. doi:10.3389/fphar.2021.786078.",
    "PMID: 35002718. PMCID: PMC8740778."
  )
  vignette <- "Ballard_2021_MK2075"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "uM (Cc); olfaction_inhibition is percent inhibition (%)"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales the per-kg predicted human PK parameters from Table 4 linearly",
        "(CL and CLD in mL/min/kg, V1 and V2 in L/kg) to whole-body values for",
        "flat mg IV dosing. Ballard 2021 does not print the adult reference",
        "weight; WT = 70 kg reproduces the 50 mg / 8-h infusion projections in",
        "Figure 9 and Results (5.3-5.5 uM at 7-8 h, AUC0-24h = 56 uM*h) with",
        "the back-solved MW = 470 g/mol."
      ),
      source_name = "body weight (implicit in per-kg Table 4 parameters)"
    )
  )

  compartmentData <- list(
    central = list(analyte = "MK-2075", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "MK-2075", units = "umol", specimen = "tissue", verified = TRUE),
    effect = list(analyte = "MK-2075", units = "uM", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 0L,
    weight_median = "70 kg (inferred reference adult body weight; not printed in source)",
    disease_state = "Projected first-in-human clinical population for postoperative pain (no clinical data fitted)",
    dose_range = "Projected single 8-h IV infusion of 20-80 mg; target efficacious regimen 50 mg over 8 h (6.25 mg/h)",
    notes = paste(
      "Human PK parameters in Table 4 were predicted by allometric scaling from",
      "rat, dog, and rhesus monkey (Tang coefficients for unbound metabolic CL;",
      "exponent 0.75 for non-metabolic CL and CLD; exponent 1.0 for unbound V1",
      "and V2). Human plasma fu,p = 0.067 and human in vitro NaV1.7 IC50 =",
      "0.149 uM (Results). The 90% CIs in Table 4 and Figures 9-10 reflect",
      "preclinical parameter estimation uncertainty propagated via 1,000",
      "Monte-Carlo simulations (Lindauer et al., 2014), not clinical IIV."
    )
  )

  ini({
    # Projected human PK per kg body weight (Table 4, median predicted values)
    lcl <- fixed(log(0.402))
    label("Predicted human clearance per kg body weight, CL (mL/min/kg)") # Table 4, CL = 0.402 mL/min/kg (90% CI 0.368-0.440)
    lvc <- fixed(log(0.063))
    label("Predicted human central volume of distribution per kg body weight, V1 (L/kg)") # Table 4, V1 = 0.063 L/kg (90% CI 0.055-0.071)
    lvp <- fixed(log(0.130))
    label("Predicted human peripheral volume of distribution per kg body weight, V2 (L/kg)") # Table 4, V2 = 0.130 L/kg (90% CI 0.114-0.148)
    lq <- fixed(log(0.312))
    label("Predicted human intercompartmental clearance per kg body weight, CLD (mL/min/kg)") # Table 4, CLD = 0.312 mL/min/kg (90% CI 0.256-0.382)

    # Molecular weight not published in Ballard 2021; back-solved by the
    # maintainers from Table 3 vs Figure 8 and Table 4 (70 kg) vs Figure 9.
    mw <- fixed(470)
    label("Molecular weight of MK-2075; back-solved from Tables 3-4 and Figures 8-9 (g/mol)") # not reported in paper; back-solved ~470 g/mol (see vignette Assumptions and deviations)

    # Translated human olfaction biophase PD model (Methods 'Pharmacodynamics',
    # Results, Table 2, Eqs. 5-6). ke0 assumed equal to rhesus monkey (2.1 1/h).
    # Human EC50 = 10.3 * (0.077 / 0.257) * (0.149 / 0.067) = 6.8629 uM.
    lke0 <- fixed(log(2.1))
    label("Effect-compartment equilibration rate constant carried from rhesus monkey, ke0 (1/h)") # Methods & Results, rhesus ke0 = 2.1 +/- 0.5 h-1 assumed equal in humans
    lec50 <- fixed(log(10.3 * (0.077 / 0.257) * (0.149 / 0.067)))
    label("Human-translated effect-site EC50 for olfaction inhibition, EC50 (uM)") # Results & Table 2: rhesus EC50 10.3 uM * (rhesus fu,p 0.077 / rhesus IC50 0.257 uM) * (human IC50 0.149 uM / human fu,p 0.067) = 6.86 uM
    e0 <- fixed(0)
    label("Baseline percent inhibition of olfaction at zero exposure, E0 (%)") # Eq. 6; pinned to 0% by definition of baseline-normalized % inhibition and Figure 10A
    lemax <- fixed(log(100))
    label("Maximal percent inhibition of olfaction, Emax (%)") # Eq. 6; pinned to 100% by definition of % inhibition and confirmed by 43% at 50 mg/8 h

    # Residual errors not applicable (projected translational model); held at zero.
    propSd <- fixed(0)
    label("Proportional residual error SD on plasma concentration; projected model (fraction)") # not reported in paper (projected model)
    addSd_olfaction_inhibition <- fixed(0)
    label("Additive residual error SD on olfaction inhibition; projected model (%)") # not reported in paper (projected model)
  })

  model({
    # Convert mL/min/kg -> L/h (x 60/1000 = 0.06) and L/kg -> L using WT (kg)
    cl <- exp(lcl) * 0.06 * WT
    q <- exp(lq) * 0.06 * WT
    vc <- exp(lvc) * WT
    vp <- exp(lvp) * WT

    ke0 <- exp(lke0)
    ec50 <- exp(lec50)
    emax <- exp(lemax)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Ballard 2021 Eqs. 1-2 (amounts in umol)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Convert flat IV dose from mg to umol (1000 ug/mg / mw [ug/umol])
    f(central) <- 1000 / mw

    Cc <- central / vc

    # Ballard 2021 Eqs. 5-6: biophase compartment (Ce in uM) and Emax inhibition (%)
    d/dt(effect) <- ke0 * Cc - ke0 * effect
    olfaction_inhibition <- e0 + emax * effect / (ec50 + effect)

    Cc ~ prop(propSd)
    olfaction_inhibition ~ add(addSd_olfaction_inhibition)
  })
}
