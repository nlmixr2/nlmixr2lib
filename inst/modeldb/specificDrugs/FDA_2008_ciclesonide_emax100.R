FDA_2008_ciclesonide_emax100 <- function() {
  description <- paste(
    "Direct Emax exposure-response model for suppression of endogenous",
    "serum/plasma cortisol by des-ciclesonide (RM1), the active metabolite of",
    "inhaled ciclesonide (Alvesco MDI), in healthy adults and children and",
    "adults with asthma (sponsor's population PK/PD analysis of 12 Phase I",
    "and 5 Phase III studies, 635 subjects; fixed-Emax fit as described in",
    "the FDA Clinical Pharmacology Review of NDA 21-658, Section 2.2.4.2).",
    "cortisol_suppression (%) = emax * C / (ec50 + C), with C the individual",
    "predicted systemic RM1 concentration (covariate CONC_DESCICLESONIDE_NGML)",
    "at the same time (no effect-compartment delay). Emax was fixed to 100%",
    "(complete suppression) and EC50 = 1.96 ng/mL was estimated. No",
    "inter-individual variability and no residual error are printed.",
    "Companion file FDA_2008_ciclesonide is the same model with Emax",
    "estimated (41%).",
    sep = " "
  )

  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Alvesco (ciclesonide) inhalation aerosol, NDA 21-658 (ORIG-1; Complete",
    "Response submitted 2007-07-10; Sanofi-Aventis, Inc.): Clinical",
    "Pharmacology Review, pediatric (PREA) review (reviewer S. Suarez-Sharp;",
    "acting team leader W. Qiu; signed 2007-12-14), Appendix 4.2 'Question",
    "based review for original submission', Section 2.2.4.2 'What are the",
    "characteristics of the dose-systemic exposure relationships for safety?'",
    "(review p. 33). Drugs@FDA decision date 2008-01-10.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/r_021658s000_Ciclesonide(Alvesco)_Clinpharm_PREA.pdf",
    sep = " "
  )

  vignette <- "FDA_2008_ciclesonide"

  units <- list(
    time = "h",
    dosing = "(none; direct exposure-response model driven by an external des-ciclesonide concentration covariate)",
    concentration = "(observation cortisol_suppression is percent suppression of endogenous cortisol from its drug-free value, %; driving covariate CONC_DESCICLESONIDE_NGML is the systemic des-ciclesonide (RM1) concentration in ng/mL)"
  )

  covariateData <- list(
    CONC_DESCICLESONIDE_NGML = list(
      description = "Systemic (serum/plasma) concentration of des-ciclesonide (desisobutyryl-ciclesonide, sponsor code RM1), the active metabolite of ciclesonide, at the time the cortisol effect is evaluated.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "In the source analysis these were the individual predicted RM1 concentrations from the sponsor's one-compartment population PK model of RM1 (review p. 33 and p. 41); the structural PK values needed to regenerate them (absorption rate constant, variability) are not printed, so the concentration is supplied as a covariate.",
        "Total (bound plus unbound) concentration; RM1 is 97.5-99% protein bound (review p. 41).",
        "Reference points printed in the review: mean RM1 Cmax 0.875 ng/mL after 1600 ug ciclesonide (study 56E/99), and the 90th percentile of RM1 concentrations at 1600 ug is similar to 1.96 ng/mL (p. 33)."
      ),
      source_name = "RM1 concentration"
    )
  )

  paper_specific_compartments <- c("cortisol_suppression")

  population <- list(
    species = "human",
    n_subjects = 635L,
    n_studies = 17L,
    age_range = "Children (aged 5-11 years in the review Figure 7), adults and elderly (8% pediatric, 84% adult, 3% elderly by count)",
    weight_range = NA_character_,
    sex_female_pct = 49,
    race_ethnicity = "74% White, 11% Japanese, 3% Black, 11% other (population PK data set, review p. 5 and p. 40)",
    disease_state = "Healthy volunteers and patients with mild to severe persistent asthma; the data set also included subjects with mild-moderate or severe hepatic impairment.",
    dose_range = "Inhaled ciclesonide single and repeated doses up to 3520 ug (review p. 33).",
    regions = NA_character_,
    notes = paste(
      "Sponsor's population PK/PD analysis of 12 Phase I, 3 adult Phase III and 2 pediatric Phase III studies; 2750 ciclesonide, 5238 RM1 and 4470 cortisol observation records (review p. 41).",
      "Phase I studies had intensive PK/PD sampling; Phase III studies had sparse samples (-1.5, 1, 2.5 and 6-10 h after dosing).",
      "Sex split printed as 47% male, 49% female (review p. 5)."
    )
  )

  ini({
    # Review p. 33 (Appendix 4.2, Section 2.2.4.2): 'The direct effect of
    # individual predicted systemic RM1 concentrations on cortisol
    # concentrations at a given time was assessed with an Emax model. When
    # Emax was fixed to 100%, EC50 (RM1 concentration to produce 50% of the
    # maximum suppression) for ciclesonide was 1.96 ng/mL.' No standard
    # errors, IIV or residual error are printed.
    lemax <- fixed(log(100))
    label("Log maximum suppression of cortisol by des-ciclesonide, set to complete suppression (%)") # p. 33 'When Emax was fixed to 100%'

    lec50 <- log(1.96)
    label("Log des-ciclesonide concentration giving half of the maximum cortisol suppression (ng/mL)") # p. 33 'EC50 ... for ciclesonide was 1.96 ng/mL'

    addSd <- fixed(0)
    label("Additive residual error on cortisol suppression; zero; not printed in the review (%)")
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    cortisol_suppression <- emax *
      CONC_DESCICLESONIDE_NGML /
      (ec50 + CONC_DESCICLESONIDE_NGML)

    cortisol_suppression ~ add(addSd)
  })
}
