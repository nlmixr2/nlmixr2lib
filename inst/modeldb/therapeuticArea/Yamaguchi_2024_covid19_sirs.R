Yamaguchi_2024_covid19_sirs <- function() {
  description <- paste(
    "QSP (population-level transmission model). Age-structured",
    "susceptible-infectious-recovered-susceptible (SIRS) model of SARS-CoV-2",
    "spread in Japan, used by Yamaguchi et al. (2024) to translate the",
    "ensitrelvir viral-reduction effect into a reduction in secondary",
    "infections at the population level. 80 ODE states: 16 five-year age",
    "bands (0-5 ... 75-80 y) each carrying five epidemiological states -",
    "susceptible-primary (never infected), infected-primary, recovered",
    "(transiently immune), susceptible-non-primary (immunity lost), and",
    "infected-non-primary (reinfection). Susceptibles enter the infected",
    "state at an age-specific force of infection built from a symmetrized,",
    "mean-normalized Japanese social-contact matrix; infected individuals",
    "recover at rate gamma = 1/(5.64 d), recovered individuals lose immunity",
    "at rate omega = 1/(immune duration) and return to the non-primary",
    "susceptible pool, and the population ages between bands at rate alpha",
    "with births entering the youngest band. This model is NOT coupled to the",
    "ensitrelvir PK / viral-dynamics drug-effect model",
    "(modellib('Yamaguchi_2024_ensitrelvir_lowEC50') /",
    "modellib('Yamaguchi_2024_ensitrelvir_highEC50')); the drug enters only",
    "through two scenario scalars - the treatment rate 'trt' (fraction of",
    "infected individuals treated with ensitrelvir) and the per-treated-case",
    "secondary-infection reduction 'sir' (the transmission-mitigation rate,",
    "0.10-0.15 in the paper) - which lower the force of infection by the",
    "factor (1 - sir*trt). There are no dosing events and no residual error;",
    "treatment scenarios are produced by overriding trt and sir (and omega",
    "for the 6-month vs 1-year immunity-duration scenarios). The structural",
    "equations are adapted from Li et al. (2021), whose published code",
    "(symmetrized, mean-normalized contact matrix and Japanese demography)",
    "supplies the contact matrix and age-band proportions."
  )
  reference <- paste(
    "Yamaguchi D, Saito MM, Hata A, Shimizu R, Miyazawa S, Baba T, Kubota R,",
    "Kitanishi Y. Modeling the Impact of Ensitrelvir on SARS-CoV-2 Dynamics",
    "and Its Application for Assessment of Transmission Mitigation of Patients",
    "with COVID-19. Infect Dis Ther. 2024;13(11):2377-2393.",
    "doi:10.1007/s40121-024-01046-6.",
    "SIRS structure, Japanese contact matrix and demography adapted from",
    "Li R, Metcalf CJE, Stenseth NC, Bjornstad ON.",
    "A general model for the demographic signatures of the transition from",
    "pandemic emergence to endemicity. Sci Adv. 2021;7(33):eabf9040;",
    "doi:10.1126/sciadv.abf9040 (code: github.com/ruiyunli90/Corona-ages)."
  )
  vignette <- "Yamaguchi_2024_ensitrelvir"

  paper_specific_compartments <- c(
    "spr01",
    "spr02",
    "spr03",
    "spr04",
    "spr05",
    "spr06",
    "spr07",
    "spr08",
    "spr09",
    "spr10",
    "spr11",
    "spr12",
    "spr13",
    "spr14",
    "spr15",
    "spr16",
    "ipr01",
    "ipr02",
    "ipr03",
    "ipr04",
    "ipr05",
    "ipr06",
    "ipr07",
    "ipr08",
    "ipr09",
    "ipr10",
    "ipr11",
    "ipr12",
    "ipr13",
    "ipr14",
    "ipr15",
    "ipr16",
    "rec01",
    "rec02",
    "rec03",
    "rec04",
    "rec05",
    "rec06",
    "rec07",
    "rec08",
    "rec09",
    "rec10",
    "rec11",
    "rec12",
    "rec13",
    "rec14",
    "rec15",
    "rec16",
    "snp01",
    "snp02",
    "snp03",
    "snp04",
    "snp05",
    "snp06",
    "snp07",
    "snp08",
    "snp09",
    "snp10",
    "snp11",
    "snp12",
    "snp13",
    "snp14",
    "snp15",
    "snp16",
    "inp01",
    "inp02",
    "inp03",
    "inp04",
    "inp05",
    "inp06",
    "inp07",
    "inp08",
    "inp09",
    "inp10",
    "inp11",
    "inp12",
    "inp13",
    "inp14",
    "inp15",
    "inp16"
  )

  compartmentData <- list(
    spr01 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 0-5 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr02 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 5-10 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr03 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 10-15 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr04 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 15-20 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr05 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 20-25 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr06 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 25-30 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr07 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 30-35 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr08 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 35-40 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr09 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 40-45 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr10 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 45-50 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr11 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 50-55 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr12 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 55-60 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr13 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 60-65 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr14 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 65-70 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr15 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 70-75 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    spr16 = list(
      analyte = "susceptible, never infected (primary-susceptible), age 75-80 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr01 = list(
      analyte = "infected for the first time (primary infection), age 0-5 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr02 = list(
      analyte = "infected for the first time (primary infection), age 5-10 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr03 = list(
      analyte = "infected for the first time (primary infection), age 10-15 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr04 = list(
      analyte = "infected for the first time (primary infection), age 15-20 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr05 = list(
      analyte = "infected for the first time (primary infection), age 20-25 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr06 = list(
      analyte = "infected for the first time (primary infection), age 25-30 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr07 = list(
      analyte = "infected for the first time (primary infection), age 30-35 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr08 = list(
      analyte = "infected for the first time (primary infection), age 35-40 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr09 = list(
      analyte = "infected for the first time (primary infection), age 40-45 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr10 = list(
      analyte = "infected for the first time (primary infection), age 45-50 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr11 = list(
      analyte = "infected for the first time (primary infection), age 50-55 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr12 = list(
      analyte = "infected for the first time (primary infection), age 55-60 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr13 = list(
      analyte = "infected for the first time (primary infection), age 60-65 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr14 = list(
      analyte = "infected for the first time (primary infection), age 65-70 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr15 = list(
      analyte = "infected for the first time (primary infection), age 70-75 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    ipr16 = list(
      analyte = "infected for the first time (primary infection), age 75-80 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec01 = list(
      analyte = "recovered and transiently immune, age 0-5 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec02 = list(
      analyte = "recovered and transiently immune, age 5-10 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec03 = list(
      analyte = "recovered and transiently immune, age 10-15 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec04 = list(
      analyte = "recovered and transiently immune, age 15-20 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec05 = list(
      analyte = "recovered and transiently immune, age 20-25 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec06 = list(
      analyte = "recovered and transiently immune, age 25-30 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec07 = list(
      analyte = "recovered and transiently immune, age 30-35 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec08 = list(
      analyte = "recovered and transiently immune, age 35-40 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec09 = list(
      analyte = "recovered and transiently immune, age 40-45 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec10 = list(
      analyte = "recovered and transiently immune, age 45-50 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec11 = list(
      analyte = "recovered and transiently immune, age 50-55 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec12 = list(
      analyte = "recovered and transiently immune, age 55-60 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec13 = list(
      analyte = "recovered and transiently immune, age 60-65 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec14 = list(
      analyte = "recovered and transiently immune, age 65-70 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec15 = list(
      analyte = "recovered and transiently immune, age 70-75 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec16 = list(
      analyte = "recovered and transiently immune, age 75-80 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp01 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 0-5 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp02 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 5-10 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp03 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 10-15 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp04 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 15-20 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp05 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 20-25 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp06 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 25-30 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp07 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 30-35 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp08 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 35-40 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp09 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 40-45 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp10 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 45-50 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp11 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 50-55 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp12 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 55-60 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp13 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 60-65 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp14 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 65-70 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp15 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 70-75 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    snp16 = list(
      analyte = "susceptible after immunity loss (non-primary-susceptible), age 75-80 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp01 = list(
      analyte = "infected a second or later time (non-primary infection), age 0-5 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp02 = list(
      analyte = "infected a second or later time (non-primary infection), age 5-10 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp03 = list(
      analyte = "infected a second or later time (non-primary infection), age 10-15 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp04 = list(
      analyte = "infected a second or later time (non-primary infection), age 15-20 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp05 = list(
      analyte = "infected a second or later time (non-primary infection), age 20-25 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp06 = list(
      analyte = "infected a second or later time (non-primary infection), age 25-30 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp07 = list(
      analyte = "infected a second or later time (non-primary infection), age 30-35 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp08 = list(
      analyte = "infected a second or later time (non-primary infection), age 35-40 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp09 = list(
      analyte = "infected a second or later time (non-primary infection), age 40-45 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp10 = list(
      analyte = "infected a second or later time (non-primary infection), age 45-50 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp11 = list(
      analyte = "infected a second or later time (non-primary infection), age 50-55 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp12 = list(
      analyte = "infected a second or later time (non-primary infection), age 55-60 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp13 = list(
      analyte = "infected a second or later time (non-primary infection), age 60-65 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp14 = list(
      analyte = "infected a second or later time (non-primary infection), age 65-70 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp15 = list(
      analyte = "infected a second or later time (non-primary infection), age 70-75 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    ),
    inp16 = list(
      analyte = "infected a second or later time (non-primary infection), age 75-80 y",
      units = "fraction of total population",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  paper_specific_parameters <- c(
    "k_rec_snp",
    "f_transmission_reduction_treated",
    "f_infected_treated",
    "birth_rate",
    "k_recovery_infection",
    "k_aging"
  )
  units <- list(
    time = "year",
    dosing = "no dosing events (population-level transmission model)",
    concentration = "fractions of the total Japanese population (states sum to the 0-80 y coverage)"
  )

  population <- list(
    species = "human (population model)",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Japanese general population (total 1.26e8), stratified into 16",
      "five-year age bands 0-80 y. Not a patient-level fit: an age-structured",
      "compartmental transmission model parameterized from the literature",
      "(Table S3) and Japanese demography / contact data (Li 2021)."
    ),
    regions = "Japan.",
    notes = paste(
      "Scenario model for SARS-CoV-2 endemic dynamics over 20 years. The",
      "age-band population proportions (sum to 0.91, i.e. the 0-80 y coverage",
      "of the Japanese 2020 population; the >80 y group is outside the 16",
      "bands) and the 16x16 social-contact matrix are from Li 2021",
      "(Pop_age_prop_JAPAN.csv and Extract_JAPAN_ALL_Contacts.csv). The",
      "contact matrix is symmetrized ((C + t(C))/2) and divided by its mean,",
      "as in the Li 2021 code. States are initialized at 98.9% / 1% / 0.1%",
      "susceptible-primary / infected-primary / recovered within each band."
    )
  )

  ini({
    # All values are published scenario inputs (Table S3), so all are fixed().
    reproduction_basic <- fixed(5.5)
    label("Baseline reproduction number R0 (unitless)") # Table S3: R0 = 5.5 [22]
    k_recovery_infection <- fixed(64.7163)
    label("Recovery rate gamma = 1 / (5.64 d) (1/year)") # Table S3: average duration of infection 1/gamma = 5.64 d -> 365/5.64 /year
    k_rec_snp <- fixed(2.027778)
    label("Immunity-loss rate omega, 6-month-immunity scenario (1/year)") # Table S3: immune duration 1/omega = 180 d (6 mo) -> 365/180 /year; override to 365/360 = 1.013889 for the 1-year scenario [24,25]
    birth_rate <- fixed(0.0125)
    label("Birth rate into the youngest band mu = 1/80 (1/year)") # Table S3: natural birth rate mu = 1/80 /year (i = 1), 80-year life expectancy
    k_aging <- fixed(0.2)
    label("Aging rate between 5-year bands alpha = 1 / (5 y) (1/year)") # Table S3: average rate of aging alpha = reverse of the 5-year age interval = 1/5 /year
    f_infected_treated <- fixed(0)
    label("Ensitrelvir treatment rate, fraction of infected individuals treated; scenario input (fraction)") # Table S3: treatment rate of ensitrelvir 0.2-0.7 (assumed); 0 = no treatment
    f_transmission_reduction_treated <- fixed(0)
    label("Secondary-infection reduction per treated case, transmission-mitigation rate; scenario input (fraction)") # Results: transmission-mitigation rate assumed 0.10-0.15; 0 = no mitigation
  })

  model({
    # Japanese age-band population proportions (Li 2021 Pop_age_prop_JAPAN.csv).
    prop01 <- 0.03778158
    prop02 <- 0.04270746
    prop03 <- 0.04399654
    prop04 <- 0.04508859
    prop05 <- 0.04741497
    prop06 <- 0.04862919
    prop07 <- 0.05368386
    prop08 <- 0.06060947
    prop09 <- 0.0669565
    prop10 <- 0.0791029
    prop11 <- 0.06846026
    prop12 <- 0.06232705
    prop13 <- 0.05926891
    prop14 <- 0.06625038
    prop15 <- 0.07216614
    prop16 <- 0.0558053

    beta0 <- reproduction_basic * k_recovery_infection
    effmit <- 1 - f_transmission_reduction_treated * f_infected_treated    # (1-trt) + (1-sir)*trt = 1 - sir*trt

    # Age-specific force of infection: foi_i = sum_j W[i,j]*(Ip_j + Inp_j),
    # with W the symmetrized, mean-normalized Japanese contact matrix
    # (Li 2021 Extract_JAPAN_ALL_Contacts.csv).
    foi01 <- 3.380032*ipr01 + 0.9813052*ipr02 + 0.323412*ipr03 + 0.1937879*ipr04 + 0.2531729*ipr05 + 0.6039336*ipr06 + 0.949148*ipr07 + 0.9779977*ipr08 + 0.4142028*ipr09 + 0.3593832*ipr10 + 0.2691322*ipr11 + 0.4360461*ipr12 + 0.3992513*ipr13 + 0.2688479*ipr14 + 0.1379793*ipr15 + 0.2211422*ipr16 +
      3.380032*inp01 + 0.9813052*inp02 + 0.323412*inp03 + 0.1937879*inp04 + 0.2531729*inp05 + 0.6039336*inp06 + 0.949148*inp07 + 0.9779977*inp08 + 0.4142028*inp09 + 0.3593832*inp10 + 0.2691322*inp11 + 0.4360461*inp12 + 0.3992513*inp13 + 0.2688479*inp14 + 0.1379793*inp15 + 0.2211422*inp16
    foi02 <- 0.9813052*ipr01 + 5.313055*ipr02 + 1.359422*ipr03 + 0.2865015*ipr04 + 0.1454082*ipr05 + 0.3868916*ipr06 + 1.012307*ipr07 + 1.317013*ipr08 + 0.8419576*ipr09 + 0.428607*ipr10 + 0.441564*ipr11 + 0.5255247*ipr12 + 0.3796135*ipr13 + 0.3776027*ipr14 + 0.2825061*ipr15 + 0.2567367*ipr16 +
      0.9813052*inp01 + 5.313055*inp02 + 1.359422*inp03 + 0.2865015*inp04 + 0.1454082*inp05 + 0.3868916*inp06 + 1.012307*inp07 + 1.317013*inp08 + 0.8419576*inp09 + 0.428607*inp10 + 0.441564*inp11 + 0.5255247*inp12 + 0.3796135*inp13 + 0.3776027*inp14 + 0.2825061*inp15 + 0.2567367*inp16
    foi03 <- 0.323412*ipr01 + 1.359422*ipr02 + 8.282957*ipr03 + 1.764732*ipr04 + 0.2428481*ipr05 + 0.2111681*ipr06 + 0.6422523*ipr07 +  1.09605*ipr08 + 1.121556*ipr09 + 0.626084*ipr10 + 0.660449*ipr11 + 0.5165287*ipr12 + 0.2796653*ipr13 + 0.321322*ipr14 + 0.3118934*ipr15 + 0.3884419*ipr16 +
      0.323412*inp01 + 1.359422*inp02 + 8.282957*inp03 + 1.764732*inp04 + 0.2428481*inp05 + 0.2111681*inp06 + 0.6422523*inp07 +  1.09605*inp08 + 1.121556*inp09 + 0.626084*inp10 + 0.660449*inp11 + 0.5165287*inp12 + 0.2796653*inp13 + 0.321322*inp14 + 0.3118934*inp15 + 0.3884419*inp16
    foi04 <- 0.1937879*ipr01 + 0.2865015*ipr02 + 1.764732*ipr03 + 9.650124*ipr04 + 1.883065*ipr05 + 0.8457029*ipr06 + 0.6456454*ipr07 + 1.012692*ipr08 + 1.323923*ipr09 + 1.426977*ipr10 +  1.02362*ipr11 + 0.7413938*ipr12 + 0.4155587*ipr13 + 0.2203904*ipr14 + 0.3127015*ipr15 + 0.2794893*ipr16 +
      0.1937879*inp01 + 0.2865015*inp02 + 1.764732*inp03 + 9.650124*inp04 + 1.883065*inp05 + 0.8457029*inp06 + 0.6456454*inp07 + 1.012692*inp08 + 1.323923*inp09 + 1.426977*inp10 +  1.02362*inp11 + 0.7413938*inp12 + 0.4155587*inp13 + 0.2203904*inp14 + 0.3127015*inp15 + 0.2794893*inp16
    foi05 <- 0.2531729*ipr01 + 0.1454082*ipr02 + 0.2428481*ipr03 + 1.883065*ipr04 + 4.138242*ipr05 + 2.061096*ipr06 + 1.314275*ipr07 + 1.176282*ipr08 +  1.14923*ipr09 + 1.156967*ipr10 + 0.992106*ipr11 + 0.7187701*ipr12 + 0.3755203*ipr13 + 0.2428309*ipr14 + 0.1701381*ipr15 + 0.1573285*ipr16 +
      0.2531729*inp01 + 0.1454082*inp02 + 0.2428481*inp03 + 1.883065*inp04 + 4.138242*inp05 + 2.061096*inp06 + 1.314275*inp07 + 1.176282*inp08 +  1.14923*inp09 + 1.156967*inp10 + 0.992106*inp11 + 0.7187701*inp12 + 0.3755203*inp13 + 0.2428309*inp14 + 0.1701381*inp15 + 0.1573285*inp16
    foi06 <- 0.6039336*ipr01 + 0.3868916*ipr02 + 0.2111681*ipr03 + 0.8457029*ipr04 + 2.061096*ipr05 + 4.061246*ipr06 + 2.139594*ipr07 + 1.776034*ipr08 + 1.513178*ipr09 + 1.212531*ipr10 + 1.342618*ipr11 + 1.098521*ipr12 + 0.5838394*ipr13 + 0.3340059*ipr14 + 0.2403434*ipr15 + 0.1703511*ipr16 +
      0.6039336*inp01 + 0.3868916*inp02 + 0.2111681*inp03 + 0.8457029*inp04 + 2.061096*inp05 + 4.061246*inp06 + 2.139594*inp07 + 1.776034*inp08 + 1.513178*inp09 + 1.212531*inp10 + 1.342618*inp11 + 1.098521*inp12 + 0.5838394*inp13 + 0.3340059*inp14 + 0.2403434*inp15 + 0.1703511*inp16
    foi07 <- 0.949148*ipr01 + 1.012307*ipr02 + 0.6422523*ipr03 + 0.6456454*ipr04 + 1.314275*ipr05 + 2.139594*ipr06 + 3.858153*ipr07 + 2.394284*ipr08 + 1.935582*ipr09 + 1.480745*ipr10 + 1.308168*ipr11 + 1.245783*ipr12 + 0.7929301*ipr13 + 0.552525*ipr14 + 0.2952237*ipr15 + 0.3251693*ipr16 +
      0.949148*inp01 + 1.012307*inp02 + 0.6422523*inp03 + 0.6456454*inp04 + 1.314275*inp05 + 2.139594*inp06 + 3.858153*inp07 + 2.394284*inp08 + 1.935582*inp09 + 1.480745*inp10 + 1.308168*inp11 + 1.245783*inp12 + 0.7929301*inp13 + 0.552525*inp14 + 0.2952237*inp15 + 0.3251693*inp16
    foi08 <- 0.9779977*ipr01 + 1.317013*ipr02 +  1.09605*ipr03 + 1.012692*ipr04 + 1.176282*ipr05 + 1.776034*ipr06 + 2.394284*ipr07 + 4.544353*ipr08 + 2.609624*ipr09 + 1.791829*ipr10 + 1.451356*ipr11 + 1.120556*ipr12 + 0.9925602*ipr13 + 0.7078786*ipr14 + 0.5585825*ipr15 + 0.3666539*ipr16 +
      0.9779977*inp01 + 1.317013*inp02 +  1.09605*inp03 + 1.012692*inp04 + 1.176282*inp05 + 1.776034*inp06 + 2.394284*inp07 + 4.544353*inp08 + 2.609624*inp09 + 1.791829*inp10 + 1.451356*inp11 + 1.120556*inp12 + 0.9925602*inp13 + 0.7078786*inp14 + 0.5585825*inp15 + 0.3666539*inp16
    foi09 <- 0.4142028*ipr01 + 0.8419576*ipr02 + 1.121556*ipr03 + 1.323923*ipr04 +  1.14923*ipr05 + 1.513178*ipr06 + 1.935582*ipr07 + 2.609624*ipr08 + 3.724832*ipr09 + 2.021218*ipr10 + 1.818058*ipr11 + 1.106603*ipr12 + 0.7514797*ipr13 + 0.6393969*ipr14 + 0.6919127*ipr15 + 0.3876919*ipr16 +
      0.4142028*inp01 + 0.8419576*inp02 + 1.121556*inp03 + 1.323923*inp04 +  1.14923*inp05 + 1.513178*inp06 + 1.935582*inp07 + 2.609624*inp08 + 3.724832*inp09 + 2.021218*inp10 + 1.818058*inp11 + 1.106603*inp12 + 0.7514797*inp13 + 0.6393969*inp14 + 0.6919127*inp15 + 0.3876919*inp16
    foi10 <- 0.3593832*ipr01 + 0.428607*ipr02 + 0.626084*ipr03 + 1.426977*ipr04 + 1.156967*ipr05 + 1.212531*ipr06 + 1.480745*ipr07 + 1.791829*ipr08 + 2.021218*ipr09 + 2.699231*ipr10 + 1.839988*ipr11 + 1.026722*ipr12 + 0.5878169*ipr13 + 0.3657334*ipr14 + 0.4595596*ipr15 + 0.5079939*ipr16 +
      0.3593832*inp01 + 0.428607*inp02 + 0.626084*inp03 + 1.426977*inp04 + 1.156967*inp05 + 1.212531*inp06 + 1.480745*inp07 + 1.791829*inp08 + 2.021218*inp09 + 2.699231*inp10 + 1.839988*inp11 + 1.026722*inp12 + 0.5878169*inp13 + 0.3657334*inp14 + 0.4595596*inp15 + 0.5079939*inp16
    foi11 <- 0.2691322*ipr01 + 0.441564*ipr02 + 0.660449*ipr03 +  1.02362*ipr04 + 0.992106*ipr05 + 1.342618*ipr06 + 1.308168*ipr07 + 1.451356*ipr08 + 1.818058*ipr09 + 1.839988*ipr10 + 2.532967*ipr11 + 1.434782*ipr12 + 0.680067*ipr13 + 0.4148368*ipr14 + 0.3740728*ipr15 + 0.4704796*ipr16 +
      0.2691322*inp01 + 0.441564*inp02 + 0.660449*inp03 +  1.02362*inp04 + 0.992106*inp05 + 1.342618*inp06 + 1.308168*inp07 + 1.451356*inp08 + 1.818058*inp09 + 1.839988*inp10 + 2.532967*inp11 + 1.434782*inp12 + 0.680067*inp13 + 0.4148368*inp14 + 0.3740728*inp15 + 0.4704796*inp16
    foi12 <- 0.4360461*ipr01 + 0.5255247*ipr02 + 0.5165287*ipr03 + 0.7413938*ipr04 + 0.7187701*ipr05 + 1.098521*ipr06 + 1.245783*ipr07 + 1.120556*ipr08 + 1.106603*ipr09 + 1.026722*ipr10 + 1.434782*ipr11 + 2.468663*ipr12 + 1.161627*ipr13 + 0.6886892*ipr14 + 0.4445178*ipr15 + 0.3476523*ipr16 +
      0.4360461*inp01 + 0.5255247*inp02 + 0.5165287*inp03 + 0.7413938*inp04 + 0.7187701*inp05 + 1.098521*inp06 + 1.245783*inp07 + 1.120556*inp08 + 1.106603*inp09 + 1.026722*inp10 + 1.434782*inp11 + 2.468663*inp12 + 1.161627*inp13 + 0.6886892*inp14 + 0.4445178*inp15 + 0.3476523*inp16
    foi13 <- 0.3992513*ipr01 + 0.3796135*ipr02 + 0.2796653*ipr03 + 0.4155587*ipr04 + 0.3755203*ipr05 + 0.5838394*ipr06 + 0.7929301*ipr07 + 0.9925602*ipr08 + 0.7514797*ipr09 + 0.5878169*ipr10 + 0.680067*ipr11 + 1.161627*ipr12 + 2.478977*ipr13 + 1.149151*ipr14 + 1.071028*ipr15 + 0.4271587*ipr16 +
      0.3992513*inp01 + 0.3796135*inp02 + 0.2796653*inp03 + 0.4155587*inp04 + 0.3755203*inp05 + 0.5838394*inp06 + 0.7929301*inp07 + 0.9925602*inp08 + 0.7514797*inp09 + 0.5878169*inp10 + 0.680067*inp11 + 1.161627*inp12 + 2.478977*inp13 + 1.149151*inp14 + 1.071028*inp15 + 0.4271587*inp16
    foi14 <- 0.2688479*ipr01 + 0.3776027*ipr02 + 0.321322*ipr03 + 0.2203904*ipr04 + 0.2428309*ipr05 + 0.3340059*ipr06 + 0.552525*ipr07 + 0.7078786*ipr08 + 0.6393969*ipr09 + 0.3657334*ipr10 + 0.4148368*ipr11 + 0.6886892*ipr12 + 1.149151*ipr13 + 2.372282*ipr14 +  1.16476*ipr15 + 0.6078927*ipr16 +
      0.2688479*inp01 + 0.3776027*inp02 + 0.321322*inp03 + 0.2203904*inp04 + 0.2428309*inp05 + 0.3340059*inp06 + 0.552525*inp07 + 0.7078786*inp08 + 0.6393969*inp09 + 0.3657334*inp10 + 0.4148368*inp11 + 0.6886892*inp12 + 1.149151*inp13 + 2.372282*inp14 +  1.16476*inp15 + 0.6078927*inp16
    foi15 <- 0.1379793*ipr01 + 0.2825061*ipr02 + 0.3118934*ipr03 + 0.3127015*ipr04 + 0.1701381*ipr05 + 0.2403434*ipr06 + 0.2952237*ipr07 + 0.5585825*ipr08 + 0.6919127*ipr09 + 0.4595596*ipr10 + 0.3740728*ipr11 + 0.4445178*ipr12 + 1.071028*ipr13 +  1.16476*ipr14 +  2.25114*ipr15 + 0.8096263*ipr16 +
      0.1379793*inp01 + 0.2825061*inp02 + 0.3118934*inp03 + 0.3127015*inp04 + 0.1701381*inp05 + 0.2403434*inp06 + 0.2952237*inp07 + 0.5585825*inp08 + 0.6919127*inp09 + 0.4595596*inp10 + 0.3740728*inp11 + 0.4445178*inp12 + 1.071028*inp13 +  1.16476*inp14 +  2.25114*inp15 + 0.8096263*inp16
    foi16 <- 0.2211422*ipr01 + 0.2567367*ipr02 + 0.3884419*ipr03 + 0.2794893*ipr04 + 0.1573285*ipr05 + 0.1703511*ipr06 + 0.3251693*ipr07 + 0.3666539*ipr08 + 0.3876919*ipr09 + 0.5079939*ipr10 + 0.4704796*ipr11 + 0.3476523*ipr12 + 0.4271587*ipr13 + 0.6078927*ipr14 + 0.8096263*ipr15 + 1.343593*ipr16 +
      0.2211422*inp01 + 0.2567367*inp02 + 0.3884419*inp03 + 0.2794893*inp04 + 0.1573285*inp05 + 0.1703511*inp06 + 0.3251693*inp07 + 0.3666539*inp08 + 0.3876919*inp09 + 0.5079939*inp10 + 0.4704796*inp11 + 0.3476523*inp12 + 0.4271587*inp13 + 0.6078927*inp14 + 0.8096263*inp15 + 1.343593*inp16

    phi01 <- beta0 * effmit * foi01
    phi02 <- beta0 * effmit * foi02
    phi03 <- beta0 * effmit * foi03
    phi04 <- beta0 * effmit * foi04
    phi05 <- beta0 * effmit * foi05
    phi06 <- beta0 * effmit * foi06
    phi07 <- beta0 * effmit * foi07
    phi08 <- beta0 * effmit * foi08
    phi09 <- beta0 * effmit * foi09
    phi10 <- beta0 * effmit * foi10
    phi11 <- beta0 * effmit * foi11
    phi12 <- beta0 * effmit * foi12
    phi13 <- beta0 * effmit * foi13
    phi14 <- beta0 * effmit * foi14
    phi15 <- beta0 * effmit * foi15
    phi16 <- beta0 * effmit * foi16

    # SIRS ODEs (Eqs e-i). Birth (mu) enters susprim band 1 only; aging at
    # rate alpha moves each state up one band (oldest band ages out). The
    # printed Eq. (e) omits the -alpha*susprim_i aging-out term that the
    # other four equations and the Li 2021 code carry; it is restored here.
    d/dt(spr01) <- birth_rate * 1 + 0 - phi01*spr01 - k_aging*spr01
    d/dt(ipr01) <- 0 + phi01*spr01 - k_recovery_infection*ipr01 - k_aging*ipr01
    d/dt(rec01) <- 0 + k_recovery_infection*(ipr01 + inp01) - k_rec_snp*rec01 - k_aging*rec01
    d/dt(snp01) <- k_rec_snp*rec01 + 0 - phi01*snp01 - k_aging*snp01
    d/dt(inp01) <- 0 + phi01*snp01 - k_recovery_infection*inp01 - k_aging*inp01
    d/dt(spr02) <- 0 + k_aging*spr01 - phi02*spr02 - k_aging*spr02
    d/dt(ipr02) <- k_aging*ipr01 + phi02*spr02 - k_recovery_infection*ipr02 - k_aging*ipr02
    d/dt(rec02) <- k_aging*rec01 + k_recovery_infection*(ipr02 + inp02) - k_rec_snp*rec02 - k_aging*rec02
    d/dt(snp02) <- k_rec_snp*rec02 + k_aging*snp01 - phi02*snp02 - k_aging*snp02
    d/dt(inp02) <- k_aging*inp01 + phi02*snp02 - k_recovery_infection*inp02 - k_aging*inp02
    d/dt(spr03) <- 0 + k_aging*spr02 - phi03*spr03 - k_aging*spr03
    d/dt(ipr03) <- k_aging*ipr02 + phi03*spr03 - k_recovery_infection*ipr03 - k_aging*ipr03
    d/dt(rec03) <- k_aging*rec02 + k_recovery_infection*(ipr03 + inp03) - k_rec_snp*rec03 - k_aging*rec03
    d/dt(snp03) <- k_rec_snp*rec03 + k_aging*snp02 - phi03*snp03 - k_aging*snp03
    d/dt(inp03) <- k_aging*inp02 + phi03*snp03 - k_recovery_infection*inp03 - k_aging*inp03
    d/dt(spr04) <- 0 + k_aging*spr03 - phi04*spr04 - k_aging*spr04
    d/dt(ipr04) <- k_aging*ipr03 + phi04*spr04 - k_recovery_infection*ipr04 - k_aging*ipr04
    d/dt(rec04) <- k_aging*rec03 + k_recovery_infection*(ipr04 + inp04) - k_rec_snp*rec04 - k_aging*rec04
    d/dt(snp04) <- k_rec_snp*rec04 + k_aging*snp03 - phi04*snp04 - k_aging*snp04
    d/dt(inp04) <- k_aging*inp03 + phi04*snp04 - k_recovery_infection*inp04 - k_aging*inp04
    d/dt(spr05) <- 0 + k_aging*spr04 - phi05*spr05 - k_aging*spr05
    d/dt(ipr05) <- k_aging*ipr04 + phi05*spr05 - k_recovery_infection*ipr05 - k_aging*ipr05
    d/dt(rec05) <- k_aging*rec04 + k_recovery_infection*(ipr05 + inp05) - k_rec_snp*rec05 - k_aging*rec05
    d/dt(snp05) <- k_rec_snp*rec05 + k_aging*snp04 - phi05*snp05 - k_aging*snp05
    d/dt(inp05) <- k_aging*inp04 + phi05*snp05 - k_recovery_infection*inp05 - k_aging*inp05
    d/dt(spr06) <- 0 + k_aging*spr05 - phi06*spr06 - k_aging*spr06
    d/dt(ipr06) <- k_aging*ipr05 + phi06*spr06 - k_recovery_infection*ipr06 - k_aging*ipr06
    d/dt(rec06) <- k_aging*rec05 + k_recovery_infection*(ipr06 + inp06) - k_rec_snp*rec06 - k_aging*rec06
    d/dt(snp06) <- k_rec_snp*rec06 + k_aging*snp05 - phi06*snp06 - k_aging*snp06
    d/dt(inp06) <- k_aging*inp05 + phi06*snp06 - k_recovery_infection*inp06 - k_aging*inp06
    d/dt(spr07) <- 0 + k_aging*spr06 - phi07*spr07 - k_aging*spr07
    d/dt(ipr07) <- k_aging*ipr06 + phi07*spr07 - k_recovery_infection*ipr07 - k_aging*ipr07
    d/dt(rec07) <- k_aging*rec06 + k_recovery_infection*(ipr07 + inp07) - k_rec_snp*rec07 - k_aging*rec07
    d/dt(snp07) <- k_rec_snp*rec07 + k_aging*snp06 - phi07*snp07 - k_aging*snp07
    d/dt(inp07) <- k_aging*inp06 + phi07*snp07 - k_recovery_infection*inp07 - k_aging*inp07
    d/dt(spr08) <- 0 + k_aging*spr07 - phi08*spr08 - k_aging*spr08
    d/dt(ipr08) <- k_aging*ipr07 + phi08*spr08 - k_recovery_infection*ipr08 - k_aging*ipr08
    d/dt(rec08) <- k_aging*rec07 + k_recovery_infection*(ipr08 + inp08) - k_rec_snp*rec08 - k_aging*rec08
    d/dt(snp08) <- k_rec_snp*rec08 + k_aging*snp07 - phi08*snp08 - k_aging*snp08
    d/dt(inp08) <- k_aging*inp07 + phi08*snp08 - k_recovery_infection*inp08 - k_aging*inp08
    d/dt(spr09) <- 0 + k_aging*spr08 - phi09*spr09 - k_aging*spr09
    d/dt(ipr09) <- k_aging*ipr08 + phi09*spr09 - k_recovery_infection*ipr09 - k_aging*ipr09
    d/dt(rec09) <- k_aging*rec08 + k_recovery_infection*(ipr09 + inp09) - k_rec_snp*rec09 - k_aging*rec09
    d/dt(snp09) <- k_rec_snp*rec09 + k_aging*snp08 - phi09*snp09 - k_aging*snp09
    d/dt(inp09) <- k_aging*inp08 + phi09*snp09 - k_recovery_infection*inp09 - k_aging*inp09
    d/dt(spr10) <- 0 + k_aging*spr09 - phi10*spr10 - k_aging*spr10
    d/dt(ipr10) <- k_aging*ipr09 + phi10*spr10 - k_recovery_infection*ipr10 - k_aging*ipr10
    d/dt(rec10) <- k_aging*rec09 + k_recovery_infection*(ipr10 + inp10) - k_rec_snp*rec10 - k_aging*rec10
    d/dt(snp10) <- k_rec_snp*rec10 + k_aging*snp09 - phi10*snp10 - k_aging*snp10
    d/dt(inp10) <- k_aging*inp09 + phi10*snp10 - k_recovery_infection*inp10 - k_aging*inp10
    d/dt(spr11) <- 0 + k_aging*spr10 - phi11*spr11 - k_aging*spr11
    d/dt(ipr11) <- k_aging*ipr10 + phi11*spr11 - k_recovery_infection*ipr11 - k_aging*ipr11
    d/dt(rec11) <- k_aging*rec10 + k_recovery_infection*(ipr11 + inp11) - k_rec_snp*rec11 - k_aging*rec11
    d/dt(snp11) <- k_rec_snp*rec11 + k_aging*snp10 - phi11*snp11 - k_aging*snp11
    d/dt(inp11) <- k_aging*inp10 + phi11*snp11 - k_recovery_infection*inp11 - k_aging*inp11
    d/dt(spr12) <- 0 + k_aging*spr11 - phi12*spr12 - k_aging*spr12
    d/dt(ipr12) <- k_aging*ipr11 + phi12*spr12 - k_recovery_infection*ipr12 - k_aging*ipr12
    d/dt(rec12) <- k_aging*rec11 + k_recovery_infection*(ipr12 + inp12) - k_rec_snp*rec12 - k_aging*rec12
    d/dt(snp12) <- k_rec_snp*rec12 + k_aging*snp11 - phi12*snp12 - k_aging*snp12
    d/dt(inp12) <- k_aging*inp11 + phi12*snp12 - k_recovery_infection*inp12 - k_aging*inp12
    d/dt(spr13) <- 0 + k_aging*spr12 - phi13*spr13 - k_aging*spr13
    d/dt(ipr13) <- k_aging*ipr12 + phi13*spr13 - k_recovery_infection*ipr13 - k_aging*ipr13
    d/dt(rec13) <- k_aging*rec12 + k_recovery_infection*(ipr13 + inp13) - k_rec_snp*rec13 - k_aging*rec13
    d/dt(snp13) <- k_rec_snp*rec13 + k_aging*snp12 - phi13*snp13 - k_aging*snp13
    d/dt(inp13) <- k_aging*inp12 + phi13*snp13 - k_recovery_infection*inp13 - k_aging*inp13
    d/dt(spr14) <- 0 + k_aging*spr13 - phi14*spr14 - k_aging*spr14
    d/dt(ipr14) <- k_aging*ipr13 + phi14*spr14 - k_recovery_infection*ipr14 - k_aging*ipr14
    d/dt(rec14) <- k_aging*rec13 + k_recovery_infection*(ipr14 + inp14) - k_rec_snp*rec14 - k_aging*rec14
    d/dt(snp14) <- k_rec_snp*rec14 + k_aging*snp13 - phi14*snp14 - k_aging*snp14
    d/dt(inp14) <- k_aging*inp13 + phi14*snp14 - k_recovery_infection*inp14 - k_aging*inp14
    d/dt(spr15) <- 0 + k_aging*spr14 - phi15*spr15 - k_aging*spr15
    d/dt(ipr15) <- k_aging*ipr14 + phi15*spr15 - k_recovery_infection*ipr15 - k_aging*ipr15
    d/dt(rec15) <- k_aging*rec14 + k_recovery_infection*(ipr15 + inp15) - k_rec_snp*rec15 - k_aging*rec15
    d/dt(snp15) <- k_rec_snp*rec15 + k_aging*snp14 - phi15*snp15 - k_aging*snp15
    d/dt(inp15) <- k_aging*inp14 + phi15*snp15 - k_recovery_infection*inp15 - k_aging*inp15
    d/dt(spr16) <- 0 + k_aging*spr15 - phi16*spr16 - k_aging*spr16
    d/dt(ipr16) <- k_aging*ipr15 + phi16*spr16 - k_recovery_infection*ipr16 - k_aging*ipr16
    d/dt(rec16) <- k_aging*rec15 + k_recovery_infection*(ipr16 + inp16) - k_rec_snp*rec16 - k_aging*rec16
    d/dt(snp16) <- k_rec_snp*rec16 + k_aging*snp15 - phi16*snp16 - k_aging*snp16
    d/dt(inp16) <- k_aging*inp15 + phi16*snp16 - k_recovery_infection*inp16 - k_aging*inp16

    # Initial conditions: 98.9% susceptible-primary, 1% infected-primary,
    # 0.1% recovered, within each band (Methods); susnp and infnp start at 0.
    spr01(0) <- 0.989 * prop01
    ipr01(0) <- 0.01 * prop01
    rec01(0) <- 0.001 * prop01
    snp01(0) <- 0
    inp01(0) <- 0
    spr02(0) <- 0.989 * prop02
    ipr02(0) <- 0.01 * prop02
    rec02(0) <- 0.001 * prop02
    snp02(0) <- 0
    inp02(0) <- 0
    spr03(0) <- 0.989 * prop03
    ipr03(0) <- 0.01 * prop03
    rec03(0) <- 0.001 * prop03
    snp03(0) <- 0
    inp03(0) <- 0
    spr04(0) <- 0.989 * prop04
    ipr04(0) <- 0.01 * prop04
    rec04(0) <- 0.001 * prop04
    snp04(0) <- 0
    inp04(0) <- 0
    spr05(0) <- 0.989 * prop05
    ipr05(0) <- 0.01 * prop05
    rec05(0) <- 0.001 * prop05
    snp05(0) <- 0
    inp05(0) <- 0
    spr06(0) <- 0.989 * prop06
    ipr06(0) <- 0.01 * prop06
    rec06(0) <- 0.001 * prop06
    snp06(0) <- 0
    inp06(0) <- 0
    spr07(0) <- 0.989 * prop07
    ipr07(0) <- 0.01 * prop07
    rec07(0) <- 0.001 * prop07
    snp07(0) <- 0
    inp07(0) <- 0
    spr08(0) <- 0.989 * prop08
    ipr08(0) <- 0.01 * prop08
    rec08(0) <- 0.001 * prop08
    snp08(0) <- 0
    inp08(0) <- 0
    spr09(0) <- 0.989 * prop09
    ipr09(0) <- 0.01 * prop09
    rec09(0) <- 0.001 * prop09
    snp09(0) <- 0
    inp09(0) <- 0
    spr10(0) <- 0.989 * prop10
    ipr10(0) <- 0.01 * prop10
    rec10(0) <- 0.001 * prop10
    snp10(0) <- 0
    inp10(0) <- 0
    spr11(0) <- 0.989 * prop11
    ipr11(0) <- 0.01 * prop11
    rec11(0) <- 0.001 * prop11
    snp11(0) <- 0
    inp11(0) <- 0
    spr12(0) <- 0.989 * prop12
    ipr12(0) <- 0.01 * prop12
    rec12(0) <- 0.001 * prop12
    snp12(0) <- 0
    inp12(0) <- 0
    spr13(0) <- 0.989 * prop13
    ipr13(0) <- 0.01 * prop13
    rec13(0) <- 0.001 * prop13
    snp13(0) <- 0
    inp13(0) <- 0
    spr14(0) <- 0.989 * prop14
    ipr14(0) <- 0.01 * prop14
    rec14(0) <- 0.001 * prop14
    snp14(0) <- 0
    inp14(0) <- 0
    spr15(0) <- 0.989 * prop15
    ipr15(0) <- 0.01 * prop15
    rec15(0) <- 0.001 * prop15
    snp15(0) <- 0
    inp15(0) <- 0
    spr16(0) <- 0.989 * prop16
    ipr16(0) <- 0.01 * prop16
    rec16(0) <- 0.001 * prop16
    snp16(0) <- 0
    inp16(0) <- 0

    inf_prim <- ipr01 + ipr02 + ipr03 + ipr04 + ipr05 + ipr06 + ipr07 + ipr08 + ipr09 + ipr10 + ipr11 + ipr12 + ipr13 + ipr14 + ipr15 + ipr16
    inf_nonprim <- inp01 + inp02 + inp03 + inp04 + inp05 + inp06 + inp07 + inp08 + inp09 + inp10 + inp11 + inp12 + inp13 + inp14 + inp15 + inp16
    inf_fraction <- inf_prim + inf_nonprim
    pop_total <- spr01 + spr02 + spr03 + spr04 + spr05 + spr06 + spr07 + spr08 + spr09 + spr10 + spr11 + spr12 + spr13 + spr14 + spr15 + spr16 + ipr01 + ipr02 + ipr03 + ipr04 + ipr05 + ipr06 + ipr07 + ipr08 + ipr09 + ipr10 + ipr11 + ipr12 + ipr13 + ipr14 + ipr15 + ipr16 + rec01 + rec02 + rec03 + rec04 + rec05 + rec06 + rec07 + rec08 + rec09 + rec10 + rec11 + rec12 + rec13 + rec14 + rec15 + rec16 + snp01 + snp02 + snp03 + snp04 + snp05 + snp06 + snp07 + snp08 + snp09 + snp10 + snp11 + snp12 + snp13 + snp14 + snp15 + snp16 + inp01 + inp02 + inp03 + inp04 + inp05 + inp06 + inp07 + inp08 + inp09 + inp10 + inp11 + inp12 + inp13 + inp14 + inp15 + inp16
  })
}
