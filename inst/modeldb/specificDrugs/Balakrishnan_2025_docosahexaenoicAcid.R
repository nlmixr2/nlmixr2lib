Balakrishnan_2025_docosahexaenoicAcid <- function() {
  description <- "Deterministic two-compartment PK model with first-order oral absorption and parallel linear and Michaelis-Menten elimination for orally supplemented docosahexaenoic acid (DHA), fitted to mean literature plasma profiles; the PK input of a liver-metabolism QSP model of omega-3 lipid effects (Balakrishnan 2025)"
  reference <- "Balakrishnan S, Saxena A, Mahapatra M, Damle A, Ramakrishnan S, Durairaj P, Kareenhalli V. Systems biology modelling based evaluation of omega-3 formulation in managing cardiovascular and cerebrovascular risk. Sci Rep. 2025;15:39926. doi:10.1038/s41598-025-23677-6"
  vignette <- "Balakrishnan_2025_omega3FattyAcids"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "docosahexaenoic acid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "docosahexaenoic acid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "docosahexaenoic acid", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1,
    disease_state = "Not reported in the source; the model was fitted to published mean plasma DHA profiles",
    dose_range = "Fitted to a single 362 mg oral DHA dose; simulated at 120 mg/day and 1 g/day",
    notes = "Deterministic fit (no IIV, no residual error) to the mean single-dose plasma DHA profile reported by Cuenoud et al. 2020 (Nutrients 12:1014; ref 22 of Balakrishnan 2025), 362 mg DHA. Subject count and demographics of that study are not restated in Balakrishnan 2025. The paper's liver QSP PD layer, which this PK drives through Supplementary Equations 7-12, is not packaged (its framework, Tomar 2019 plus an unpublished HDL/LDL extension, is not printed)."
  )

  ini({
    # Supplementary Table S1 with the EPA and DHA columns exchanged: the values
    # printed under 'EPA' reproduce the DHA curves of Figure 1b and Figure S2b;
    # the values printed under 'DHA' do not. All values are fixed: the source
    # is a deterministic fit to a mean profile with no reported uncertainty.
    lka <- fixed(log(0.1062)); label("First-order absorption rate constant (1/h)") # Table S1 'ka' EPA column = 0.1062 (columns exchanged)
    lcl <- fixed(log(0.1)); label("Linear clearance (L/h)") # Table S1 'CL' EPA column = 0.1 L/h (columns exchanged)
    lvc <- fixed(log(2)); label("Central volume of distribution (L)") # Table S1 'V_central' EPA column = 2 L (columns exchanged)
    lvp <- fixed(log(80)); label("Peripheral volume of distribution (L)") # Table S1 'V_peripheral' EPA column = 80 L (columns exchanged)
    lq <- fixed(log(0.7961)); label("Intercompartmental clearance (L/h)") # Table S1 'Q' EPA column = 0.7961 L/h (columns exchanged)
    lfdepot <- fixed(log(0.3)); label("Oral bioavailability (fraction)") # Table S1 'f' EPA column = 0.3 (columns exchanged)
    lvmax <- fixed(log(0.05)); label("Maximum saturable elimination rate (mg/h)") # Table S1 'Vm' EPA column = 0.05 mg/h (columns exchanged)
    lkm <- fixed(log(0.5008)); label("Michaelis-Menten constant (mg/L)") # Table S1 'km' EPA column = 0.5008 mg/L (columns exchanged)

    propSd <- fixed(0); label("Proportional residual error; ZERO - deterministic fit, none reported (fraction)") # not reported: deterministic fit to a mean profile
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    vmax <- exp(lvmax)
    km <- exp(lkm)

    # Supplementary Equations 1-3
    k12 <- q / vc
    k21 <- k12 * (vc / vp)
    kel <- cl / vc

    # Supplementary Equations 4-6 as printed: the absorbed amount enters
    # DrugC without division by V_central, and DrugC itself is reported as the
    # plasma concentration (ug/mL) and enters the Michaelis-Menten term
    # directly. This literal form reproduces Figure 1b and Figure S2b; dividing
    # by vc gives concentrations 2-3 fold below them.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- -kel * central - (vmax / vc) * (central / (km + central)) +
      k21 * peripheral1 - k12 * central + ka * depot
    d/dt(peripheral1) <- -k21 * peripheral1 + k12 * central

    # Equation 5 applies f to the absorption flux (f * ka * Drug_gut); with the
    # depot unobserved, scaling the dose by f is mass-equivalent.
    f(depot) <- exp(lfdepot)

    Cc <- central
    Cc ~ prop(propSd)
  })
}
