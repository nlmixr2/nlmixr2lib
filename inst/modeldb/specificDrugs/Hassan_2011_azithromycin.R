Hassan_2011_azithromycin <- function() {
  description <- "Two-compartment population PK model for a single intravenous dose of azithromycin in extremely preterm neonates (24-28 weeks gestation) at risk for Ureaplasma colonization and bronchopulmonary dysplasia (Hassan 2011). Clearance and peripheral volume are allometrically scaled on body weight (fixed exponents 0.75 and 1, reference weight 1 kg); central volume and inter-compartmental clearance are not weight-scaled. IIV on CL and V2; proportional residual error."
  reference <- "Hassan HE, Othman AA, Eddington ND, Duffy L, Xiao L, Waites KB, Kaufman DA, Fairchild KD, Terrin ML, Viscardi RM. Pharmacokinetics, safety, and biologic effects of azithromycin in extremely preterm infants at risk for ureaplasma colonization and bronchopulmonary dysplasia. J Clin Pharmacol. 2011;51(9):1264-1275. doi:10.1177/0091270010382021"
  vignette <- "Hassan_2011_azithromycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "azithromycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "azithromycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the model raw in kilograms (reference weight 1 kg): Hassan 2011 Methods 'Pharmacokinetic data analysis' writes TVCLi = TVCL * WTi^0.75 and TVVpi = TVVp * WTi, Table 3 footnote 'WT: body weight in kilograms', and Results quotes the typical half-life 'for a neonate weighing 1 kg'. Only CL and V2 are weight-scaled; V1 and Q are not (Table 3 and the Methods equations agree).",
      source_name = "WT"
    )
  )

  population <- list(
    species = "human (preterm neonates)",
    n_subjects = 12,
    n_studies = 1,
    age_range = "gestational age at birth 24 wk 0 d to 28 wk 6 d (mean 26 +/- 1 wk); postnatal age at dosing 47 +/- 28 h (mean +/- SD)",
    weight_range = "birth weight 855 +/- 276 g (mean +/- SD, n = 14 enrolled)",
    sex_female_pct = 50,
    race_ethnicity = c(Black = 64, White = 14, Hispanic = 7, Asian = 7, Mixed = 7),
    disease_state = "Mechanically ventilated extremely preterm infants at risk for Ureaplasma respiratory tract colonization and bronchopulmonary dysplasia; 8 of 14 enrolled were Ureaplasma culture- and PCR-positive pre-dose.",
    dose_range = "Single 10 mg/kg intravenous dose (2 mg/mL) infused over 1 h.",
    n_observations = "Six sparse plasma samples per infant (windows 0-1, 1-4, 6-8, 24-48, 48-96 and 96-144 h post-dose); 12 infants in the PK analysis.",
    regions = "United States (University of Maryland and University of Virginia neonatal intensive care units), February-December 2008.",
    notes = "Demographics (Table 1) describe all 14 enrolled infants; one was withdrawn before dosing and one was excluded from the PK analysis after receiving additional doses in violation of the protocol, leaving 12 in the PK dataset. Sex, race and other covariates could not be examined robustly (Results 'Pharmacokinetics of azithromycin in preterm neonates')."
  )

  ini({
    lcl <- log(0.18); label("Clearance CL at 1 kg body weight (L/h)") # Hassan 2011 Table 3: CL (L/h) = 0.18 x WT^0.75 (8.2% RSE)
    lvc <- log(0.93); label("Central volume of distribution V1 (L)") # Hassan 2011 Table 3: V1 (L) = 0.93 (12.1% RSE), not weight-scaled
    lq <- log(1.0); label("Inter-compartmental clearance Q (L/h)") # Hassan 2011 Table 3: Q (L/h) = 1.0 (13.2% RSE), not weight-scaled
    lvp <- log(14.2); label("Peripheral volume of distribution V2 at 1 kg body weight (L)") # Hassan 2011 Table 3: V2 (L) = 14.2 x WT (9.2% RSE)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # Hassan 2011 Methods 'Pharmacokinetic data analysis' and Results: exponent 0.75 for CL
    cov_wt_vp <- fixed(1); label("Allometric exponent of body weight on V2 (unitless)") # Hassan 2011 Methods 'Pharmacokinetic data analysis' and Results: exponent 1 for V2

    # Table 3 footnote: ISV = sqrt(omega^2) x 100, so omega^2 = (ISV/100)^2.
    etalcl ~ 0.055225 # Hassan 2011 Table 3: ISV CL 23.5% (44.6% RSE) -> 0.235^2
    etalvp ~ 0.068644 # Hassan 2011 Table 3: ISV V2 26.2% (50.6% RSE) -> 0.262^2

    propSd <- 0.287; label("Proportional residual error (fraction)") # Hassan 2011 Table 3: residual error 28.7% (15.0% RSE); Methods Yobs = Ypred*(1+eps)
  })

  model({
    cl <- exp(lcl + etalcl) * WT^cov_wt_cl
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp) * WT^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
