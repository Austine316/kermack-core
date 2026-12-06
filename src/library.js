// ---------------------------------------------------------------------------
// Model library: published and classic infectious disease models, grouped.
// Every entry records its source and whether parameter values come from the
// paper ("paper") or are illustrative choices for exploring the structure
// ("illustrative"). Verify against the source before reusing values.
// ---------------------------------------------------------------------------
const LIB_CATEGORIES = [
  { id: "foundations", title: "Foundational structures", blurb: "The classic compartmental forms every model builds on." },
  { id: "covid", title: "SARS-CoV-2 and COVID-19", blurb: "Models from the 2020 pandemic: undocumented infection, detection, severity." },
  { id: "sars", title: "SARS-CoV-1 and pandemic preparedness", blurb: "2003 SARS models with diagnosis, quarantine and isolation." },
  { id: "respiratory", title: "Influenza and respiratory infections", blurb: "Asymptomatic infection, seasonality and waning immunity." },
  { id: "vector", title: "Vector-borne diseases", blurb: "Malaria, dengue and Ross-Macdonald host-vector models." },
  { id: "childhood", title: "Childhood and vaccine-preventable", blurb: "Measles, maternal immunity and vaccination at birth." },
  { id: "sti", title: "Sexually transmitted and blood-borne", blurb: "Core groups, HIV progression and treatment, hepatitis B carriers." },
  { id: "haemorrhagic", title: "Haemorrhagic and zoonotic", blurb: "Ebola with hospital and funeral transmission." },
  { id: "bacterial", title: "Bacterial infections", blurb: "Tuberculosis with fast and slow progression." },
  { id: "structured", title: "Structured populations", blurb: "Age groups with contact matrices and connected patches." },
  { id: "control", title: "Interventions and control", blurb: "Quarantine, vaccination and time-varying transmission." },
];

const LIBRARY = [
  // ----------------------------------------------------------------- foundations
  { id: "sir-km", category: "foundations", title: "SIR (Kermack-McKendrick)", disease: "Generic", route: "direct", structure: "SIR",
    ref: { authors: "Kermack WO, McKendrick AG", year: 1927, title: "A contribution to the mathematical theory of epidemics", venue: "Proc. R. Soc. Lond. A 115:700-721", doi: "10.1098/rspa.1927.0118" },
    values: "illustrative", description: "Closed population, frequency-dependent transmission; the threshold R0 = β/γ and the final-size relation.",
    init: { S: 9990, I: 10 }, tmax: 200,
    text: `# SIR (Kermack and McKendrick 1927)
beta = 0.3      # transmission rate per day
gamma = 0.1     # recovery rate per day
N = S + I + R

dS/dt = -beta*S*I/N
dI/dt = beta*S*I/N - gamma*I
dR/dt = gamma*I` },
  { id: "sis", category: "foundations", title: "SIS (no lasting immunity)", disease: "Generic", route: "direct", structure: "SIS",
    ref: { authors: "Hethcote HW", year: 1976, title: "Qualitative analyses of communicable disease models", venue: "Math. Biosci. 28:335-356" },
    values: "illustrative", description: "Recovered individuals return to susceptibility; endemic level I* = N(1 - 1/R0).",
    init: { S: 9990, I: 10 }, tmax: 300,
    text: `# SIS
beta = 0.3
gamma = 0.1
N = S + I

dS/dt = -beta*S*I/N + gamma*I
dI/dt = beta*S*I/N - gamma*I` },
  { id: "sir-demography", category: "foundations", title: "SIR with births and deaths", disease: "Generic", route: "direct", structure: "SIR + demography",
    ref: { authors: "Hethcote HW", year: 2000, title: "The mathematics of infectious diseases", venue: "SIAM Review 42(4):599-653", doi: "10.1137/S0036144500371907" },
    values: "illustrative", description: "Births replenish susceptibles; damped oscillations towards an endemic equilibrium. Turnover is fast here so the dynamics are visible.",
    init: { S: 9990, I: 10 }, tmax: 2000, cap: 1.3,
    text: `# SIR with demography (fast turnover for illustration)
beta = 0.3
gamma = 0.1
mu = 0.001      # birth = death rate per day
N = S + I + R

dS/dt = mu*N - beta*S*I/N - mu*S
dI/dt = beta*S*I/N - gamma*I - mu*I
dR/dt = gamma*I - mu*R` },
  { id: "seir-am", category: "foundations", title: "SEIR (latent period)", disease: "Generic", route: "direct", structure: "SEIR",
    ref: { authors: "Anderson RM, May RM", year: 1991, title: "Infectious Diseases of Humans: Dynamics and Control", venue: "Oxford University Press" },
    values: "illustrative", description: "An exposed, not yet infectious stage delays the epidemic without changing R0.",
    init: { S: 9990, I: 10 }, tmax: 200,
    text: `# SEIR
beta = 0.5
sigma = 0.2     # 1 / latent period
gamma = 0.1429  # 1 / infectious period
N = S + E + I + R

dS/dt = -beta*S*I/N
dE/dt = beta*S*I/N - sigma*E
dI/dt = sigma*E - gamma*I
dR/dt = gamma*I` },
  { id: "seir-erlang", category: "foundations", title: "SEIR with gamma-distributed stages", disease: "Generic", route: "direct", structure: "SE²I²R",
    ref: { authors: "Wearing HJ, Rohani P, Keeling MJ", year: 2005, title: "Appropriate models for the management of infectious diseases", venue: "PLoS Medicine 2(7):e174", doi: "10.1371/journal.pmed.0020174" },
    values: "illustrative", description: "Two stages each for latency and infectiousness give gamma-distributed periods with the same means as the SEIR; compare the two with the baseline tool.",
    init: { S: 9990, I1: 10 }, tmax: 200,
    text: `# SEIR with two latent and two infectious stages (Erlang shape 2)
beta = 0.5
sigma = 0.2     # 1 / mean latent period
gamma = 0.1429  # 1 / mean infectious period
N = S + E1 + E2 + I1 + I2 + R

dS/dt = -beta*S*(I1 + I2)/N
dE1/dt = beta*S*(I1 + I2)/N - 2*sigma*E1
dE2/dt = 2*sigma*E1 - 2*sigma*E2
dI1/dt = 2*sigma*E2 - 2*gamma*I1
dI2/dt = 2*gamma*I1 - 2*gamma*I2
dR/dt = 2*gamma*I2` },
  { id: "seirs", category: "foundations", title: "SEIRS (waning immunity)", disease: "Generic", route: "direct", structure: "SEIRS",
    ref: { authors: "Hethcote HW", year: 2000, title: "The mathematics of infectious diseases", venue: "SIAM Review 42(4):599-653", doi: "10.1137/S0036144500371907" },
    values: "illustrative", description: "Immunity is lost at rate ω, producing recurrent waves and an endemic state.",
    init: { S: 9990, I: 10 }, tmax: 1500,
    text: `# SEIRS
beta = 0.4
sigma = 0.2
gamma = 0.1
omega = 0.0027  # 1 / mean duration of immunity (about a year)
N = S + E + I + R

dS/dt = -beta*S*I/N + omega*R
dE/dt = beta*S*I/N - sigma*E
dI/dt = sigma*E - gamma*I
dR/dt = gamma*I - omega*R` },
  { id: "sird", category: "foundations", title: "SIRD (disease deaths)", disease: "Generic", route: "direct", structure: "SIRD",
    ref: { authors: "Keeling MJ, Rohani P", year: 2008, title: "Modeling Infectious Diseases in Humans and Animals", venue: "Princeton University Press" },
    values: "illustrative", description: "A fraction of infections end in death; deaths leave the mixing population.",
    init: { S: 9990, I: 10 }, tmax: 250,
    text: `# SIRD
beta = 0.3
gamma = 0.1
f = 0.02        # case fatality ratio
N = S + I + R

dS/dt = -beta*S*I/N
dI/dt = beta*S*I/N - gamma*I
dR/dt = (1 - f)*gamma*I
dD/dt = f*gamma*I` },
  // ----------------------------------------------------------------- COVID
  { id: "li2020", category: "covid", title: "Undocumented infections in Wuhan (Li et al.)", disease: "COVID-19", route: "direct", structure: "SEIᵣIᵤR",
    ref: { authors: "Li R, Pei S, Chen B, Song Y, Zhang T, Yang W, Shaman J", year: 2020, title: "Substantial undocumented infection facilitates the rapid dissemination of novel coronavirus (SARS-CoV-2)", venue: "Science 368(6490):489-493", doi: "10.1126/science.abb3221" },
    values: "paper", valuesNote: "Point estimates reported for Wuhan before the travel restrictions (10-23 January 2020); the metapopulation mobility terms of the paper are omitted.",
    description: "A fraction α of infections is documented; undocumented infections transmit at relative rate μ. R0 = αβD + (1 - α)μβD ≈ 2.4.",
    init: { S: 99980, E: 20 }, tmax: 120,
    text: `# Li et al. (2020), single population version
beta = 1.12     # transmission rate of documented infections per day
mu = 0.55       # relative transmission rate of undocumented infections
Z = 3.69        # latent period (days)
D = 3.48        # infectious period (days)
alpha = 0.14    # fraction of infections that are documented
N = S + E + Ir + Iu + R

dS/dt = -beta*S*Ir/N - mu*beta*S*Iu/N
dE/dt = beta*S*Ir/N + mu*beta*S*Iu/N - E/Z
dIr/dt = alpha*E/Z - Ir/D
dIu/dt = (1 - alpha)*E/Z - Iu/D
dR/dt = Ir/D + Iu/D` },
  { id: "sidarthe", category: "covid", title: "SIDARTHE (Giordano et al.)", disease: "COVID-19", route: "direct", structure: "SIDARTHE",
    ref: { authors: "Giordano G, Blanchini F, Bruno R, Colaneri P, Di Filippo A, Di Matteo A, Colaneri M", year: 2020, title: "Modelling the COVID-19 epidemic and implementation of population-wide interventions in Italy", venue: "Nature Medicine 26:855-860", doi: "10.1038/s41591-020-0883-7" },
    values: "paper", valuesNote: "Initial-phase parameter values for Italy as reported in the paper (before interventions); the paper changes them at intervention dates. Variables are counts here with N in the denominator (the paper uses fractions).",
    description: "Infected (undetected, asymptomatic), Diagnosed, Ailing (undetected, symptomatic), Recognized, Threatened (life-threatening), Healed, Extinct.",
    init: { S: 99976, I: 20, D: 2, A: 1, R: 1 }, tmax: 350,
    text: `# SIDARTHE (Giordano et al. 2020)
alpha = 0.570   # transmission by undetected asymptomatic (I)
beta = 0.011    # by diagnosed (D)
gamma = 0.456   # by ailing undetected (A)
delta = 0.011   # by recognized (R)
epsilon = 0.171 # detection of asymptomatic
theta = 0.371   # detection of symptomatic
zeta = 0.125    # symptom onset of undetected
eta = 0.125     # symptom onset of detected
mu = 0.017      # worsening of undetected symptomatic
nu = 0.027      # worsening of detected symptomatic
tau = 0.01      # death of threatened
lambda = 0.034  # recovery of I
rho = 0.034     # recovery of D
kappa = 0.017   # recovery of A
xi = 0.017      # recovery of R
sigma = 0.017   # recovery of T
N = S + I + D + A + R + T + H

dS/dt = -S*(alpha*I + beta*D + gamma*A + delta*R)/N
dI/dt = S*(alpha*I + beta*D + gamma*A + delta*R)/N - (epsilon + zeta + lambda)*I
dD/dt = epsilon*I - (eta + rho)*D
dA/dt = zeta*I - (theta + mu + kappa)*A
dR/dt = eta*D + theta*A - (nu + xi)*R
dT/dt = mu*A + nu*R - (sigma + tau)*T
dH/dt = lambda*I + rho*D + kappa*A + xi*R + sigma*T
dE/dt = tau*T` },
  { id: "davies2020", category: "covid", title: "Clinical and subclinical infection (Davies et al.)", disease: "COVID-19", route: "direct", structure: "SEIₚI꜀IₛR",
    ref: { authors: "Davies NG, Klepac P, Liu Y, Prem K, Jit M, CMMID COVID-19 working group, Eggo RM", year: 2020, title: "Age-dependent effects in the transmission and control of COVID-19 epidemics", venue: "Nature Medicine 26:1205-1211", doi: "10.1038/s41591-020-0962-9" },
    values: "illustrative", valuesNote: "Single age group. Stage durations follow the paper's means (latent 3.0, preclinical 2.1, clinical 2.9, subclinical 5.0 days, f = 0.5); the clinical fraction and β are set for R0 = 2.5.",
    description: "Preclinical, clinical and subclinical infectiousness; subclinical cases transmit at relative rate f.",
    init: { S: 99980, E: 20 }, tmax: 200,
    text: `# Davies et al. (2020) structure, one age group
beta = 0.667    # per day, chosen for R0 = 2.5
sigma = 0.333   # 1 / latent period (3.0 d)
wp = 0.476      # 1 / preclinical period (2.1 d)
wc = 0.345      # 1 / clinical period (2.9 d)
ws = 0.2        # 1 / subclinical period (5.0 d)
y = 0.5         # clinical fraction
f = 0.5         # relative infectiousness of subclinical
N = S + E + Ip + Ic + Is + R

dS/dt = -beta*S*(Ip + Ic + f*Is)/N
dE/dt = beta*S*(Ip + Ic + f*Is)/N - sigma*E
dIp/dt = y*sigma*E - wp*Ip
dIc/dt = wp*Ip - wc*Ic
dIs/dt = (1 - y)*sigma*E - ws*Is
dR/dt = wc*Ic + ws*Is` },
  { id: "covid-hosp", category: "covid", title: "SEIR with hospital care and deaths", disease: "COVID-19", route: "direct", structure: "SEIHCRD",
    ref: { authors: "Keeling MJ, Rohani P", year: 2008, title: "Modeling Infectious Diseases in Humans and Animals", venue: "Princeton University Press" },
    values: "illustrative", valuesNote: "Generic severity pathway for exploring health-care demand; values are illustrative, not fitted.",
    description: "Infections branch into mild recovery or hospital admission; a share of admissions needs critical care, with deaths from critical care.",
    init: { S: 99980, E: 20 }, tmax: 250,
    text: `# SEIR with hospital (H), critical care (C) and deaths (D)
beta = 0.5
sigma = 0.2     # 1 / latent period
gamma = 0.2     # 1 / infectious period
h = 0.05        # fraction of infections hospitalised
kH = 0.1        # 1 / hospital stay
c = 0.25        # fraction of admissions needing critical care
kC = 0.1        # 1 / critical care stay
m = 0.4         # fraction of critical care patients who die
N = S + E + I + H + C + R

dS/dt = -beta*S*I/N
dE/dt = beta*S*I/N - sigma*E
dI/dt = sigma*E - gamma*I
dH/dt = h*gamma*I - kH*H
dC/dt = c*kH*H - kC*C
dR/dt = (1 - h)*gamma*I + (1 - c)*kH*H + (1 - m)*kC*C
dD/dt = m*kC*C` },
  // ----------------------------------------------------------------- SARS-CoV-1
  { id: "chowell2003", category: "sars", title: "SARS with diagnosis and isolation (Chowell et al.)", disease: "SARS (2003)", route: "direct", structure: "SEIJRD",
    ref: { authors: "Chowell G, Fenimore PW, Castillo-Garsow MA, Castillo-Chavez C", year: 2003, title: "SARS outbreaks in Ontario, Hong Kong and Singapore: the role of diagnosis and isolation as a control mechanism", venue: "J. Theor. Biol. 224:1-8", doi: "10.1016/S0022-5193(03)00228-5" },
    values: "illustrative", valuesNote: "Structure after the paper (exposed with reduced infectiousness q, diagnosed and isolated J with residual infectiousness l); values illustrative.",
    description: "Diagnosed cases are isolated but still transmit at relative rate l; exposed individuals transmit at relative rate q.",
    init: { S: 99990, E: 10 }, tmax: 300,
    text: `# SARS 2003, structure after Chowell et al. (2003)
beta = 0.45
q = 0.1         # relative infectiousness of exposed
l = 0.38        # relative infectiousness of diagnosed (isolated)
kappa = 0.1667  # 1 / incubation period
alpha = 0.333   # diagnosis rate
gamma1 = 0.125  # recovery of undiagnosed
gamma2 = 0.25   # recovery of diagnosed
delta = 0.006   # disease death rate
N = S + E + I + J + R

dS/dt = -beta*S*(I + q*E + l*J)/N
dE/dt = beta*S*(I + q*E + l*J)/N - kappa*E
dI/dt = kappa*E - (alpha + gamma1 + delta)*I
dJ/dt = alpha*I - (gamma2 + delta)*J
dR/dt = gamma1*I + gamma2*J
dD/dt = delta*I + delta*J` },
  { id: "lipsitch2003", category: "sars", title: "SARS with quarantine and isolation (Lipsitch et al.)", disease: "SARS (2003)", route: "direct", structure: "SEQIJR",
    ref: { authors: "Lipsitch M, Cohen T, Cooper B, Robins JM, Ma S, James L, et al.", year: 2003, title: "Transmission dynamics and control of severe acute respiratory syndrome", venue: "Science 300(5627):1966-1970", doi: "10.1126/science.1086616" },
    values: "illustrative", valuesNote: "Structure after the paper's quarantine (Q) and isolation (J) compartments; values illustrative.",
    description: "Exposed contacts are quarantined before symptoms; symptomatic cases are isolated with imperfect effectiveness.",
    init: { S: 99990, E: 10 }, tmax: 300,
    text: `# SARS 2003, structure after Lipsitch et al. (2003)
beta = 0.35
k = 0.2         # residual transmission from isolated cases
sigma = 0.2     # 1 / incubation period
q = 0.1         # quarantine rate of exposed
chi = 0.25      # isolation rate of infectious
gamma = 0.1     # 1 / infectious period
N = S + E + Q + I + J + R

dS/dt = -beta*S*(I + k*J)/N
dE/dt = beta*S*(I + k*J)/N - sigma*E - q*E
dQ/dt = q*E - sigma*Q
dI/dt = sigma*E - gamma*I - chi*I
dJ/dt = chi*I + sigma*Q - gamma*J
dR/dt = gamma*I + gamma*J` },
  // ----------------------------------------------------------------- respiratory
  { id: "arino2006", category: "respiratory", title: "Pandemic influenza with asymptomatic infection", disease: "Influenza", route: "direct", structure: "SLIAR",
    ref: { authors: "Arino J, Brauer F, van den Driessche P, Watmough J, Wu J", year: 2006, title: "Simple models for containment of a pandemic", venue: "J. R. Soc. Interface 3(8):453-457", doi: "10.1098/rsif.2006.0112" },
    values: "illustrative", valuesNote: "Structure after the paper's SLIAR model; values illustrative.",
    description: "Latent individuals become symptomatic (fraction p) or asymptomatic; asymptomatic cases transmit at relative rate δ; a fraction 1 - f of symptomatic cases die.",
    init: { S: 9990, L: 10 }, tmax: 200,
    text: `# SLIAR pandemic influenza, structure after Arino et al. (2006)
beta = 0.5
delta = 0.5     # relative infectiousness of asymptomatic
kappa = 0.526   # 1 / latent period
p = 0.67        # fraction symptomatic
alpha = 0.244   # 1 / symptomatic infectious period
eta = 0.244     # 1 / asymptomatic infectious period
f = 0.98        # fraction of symptomatic who recover
N = S + L + I + A + R

dS/dt = -beta*S*(I + delta*A)/N
dL/dt = beta*S*(I + delta*A)/N - kappa*L
dI/dt = p*kappa*L - alpha*I
dA/dt = (1 - p)*kappa*L - eta*A
dR/dt = f*alpha*I + eta*A
dD/dt = (1 - f)*alpha*I` },
  { id: "dushoff2004", category: "respiratory", title: "Seasonal influenza SIRS (Dushoff et al.)", disease: "Influenza", route: "direct", structure: "SIRS + forcing",
    ref: { authors: "Dushoff J, Plotkin JB, Levin SA, Earn DJD", year: 2004, title: "Dynamical resonance can account for seasonality of influenza epidemics", venue: "PNAS 101(48):16915-16916", doi: "10.1073/pnas.0407293101" },
    values: "illustrative", valuesNote: "SIRS with sinusoidal forcing of R0 and multi-year immunity, as in the paper; values illustrative.",
    description: "Small seasonal changes in transmission produce large annual epidemics through resonance with waning immunity.",
    init: { S: 55000, I: 300, R: 44700 }, tmax: 3650,
    text: `# Seasonally forced SIRS, after Dushoff et al. (2004)
R0bar = 1.8     # mean basic reproduction number
eps = 0.1       # amplitude of seasonal forcing
D = 4           # infectious period (days)
L = 1460        # mean duration of immunity (days)
beta = R0bar*(1 + eps*cos(2*pi*t/365))/D
N = S + I + R

dS/dt = R/L - beta*S*I/N
dI/dt = beta*S*I/N - I/D
dR/dt = I/D - R/L` },
  // ----------------------------------------------------------------- vector-borne
  { id: "ross-macdonald", category: "vector", title: "Ross-Macdonald malaria model", disease: "Malaria", route: "vector", structure: "SIS-SEI",
    ref: { authors: "Smith DL, Battle KE, Hay SI, Barker CM, Scott TW, McKenzie FE", year: 2012, title: "Ross, Macdonald, and a theory for the dynamics and control of mosquito-transmitted pathogens", venue: "PLoS Pathogens 8(4):e1002588", doi: "10.1371/journal.ppat.1002588" },
    values: "illustrative", valuesNote: "Classic Ross-Macdonald structure (Ross 1911; Macdonald 1957) as synthesised by Smith et al.; values illustrative.",
    description: "Humans SIS, mosquitoes SEI with births and deaths; bites per human scale with the mosquito density m = Nₘ/Nₕ.",
    init: { Sh: 990, Ih: 10, Sm: 5000 }, tmax: 730, cap: 1.2,
    text: `# Ross-Macdonald host-vector model
a = 0.3         # bites per mosquito per day
b = 0.5         # mosquito-to-human transmission probability per bite
c = 0.5         # human-to-mosquito transmission probability per bite
r = 0.01        # human recovery rate per day
g = 0.1         # mosquito death rate per day
n = 0.1         # 1 / extrinsic incubation period
Nh = Sh + Ih
Nm = Sm + Em + Im

dSh/dt = -a*b*Im*Sh/Nh + r*Ih
dIh/dt = a*b*Im*Sh/Nh - r*Ih
dSm/dt = g*Nm - a*c*Ih*Sm/Nh - g*Sm
dEm/dt = a*c*Ih*Sm/Nh - n*Em - g*Em
dIm/dt = n*Em - g*Im` },
  { id: "esteva1998", category: "vector", title: "Dengue host-vector model (Esteva and Vargas)", disease: "Dengue", route: "vector", structure: "SIR-SI",
    ref: { authors: "Esteva L, Vargas C", year: 1998, title: "Analysis of a dengue disease transmission model", venue: "Math. Biosci. 150(2):131-151", doi: "10.1016/S0025-5564(98)10003-2" },
    values: "illustrative", valuesNote: "Structure after the paper (constant vector recruitment A); values illustrative.",
    description: "Human SIR with demography and vector SI with constant recruitment; transmission scales with the biting rate b.",
    init: { Sh: 9990, Ih: 10, Sv: 20000 }, tmax: 365, cap: 1.25,
    text: `# Dengue, structure after Esteva and Vargas (1998)
b = 0.5         # biting rate per day
beta_h = 0.4    # transmission probability vector to human
beta_v = 0.4    # transmission probability human to vector
gamma_h = 0.1429 # human recovery rate
mu_h = 0.00004  # human birth = death rate
mu_v = 0.0714   # vector death rate
A = 1428        # vector recruitment per day (= mu_v times initial vectors)
Nh = Sh + Ih + Rh

dSh/dt = mu_h*Nh - b*beta_h*Sh*Iv/Nh - mu_h*Sh
dIh/dt = b*beta_h*Sh*Iv/Nh - (gamma_h + mu_h)*Ih
dRh/dt = gamma_h*Ih - mu_h*Rh
dSv/dt = A - b*beta_v*Sv*Ih/Nh - mu_v*Sv
dIv/dt = b*beta_v*Sv*Ih/Nh - mu_v*Iv` },
  // ----------------------------------------------------------------- childhood
  { id: "measles-seasonal", category: "childhood", title: "Measles with school-term forcing", disease: "Measles", route: "direct", structure: "SEIR + demography + forcing",
    ref: { authors: "Keeling MJ, Grenfell BT", year: 1997, title: "Disease extinction and community size: modeling the persistence of measles", venue: "Science 275(5296):65-67", doi: "10.1126/science.275.5296.65" },
    values: "illustrative", valuesNote: "Sinusoidal approximation of term-time forcing, R0 about 17, latent 8 and infectious 5 days; values illustrative.",
    description: "High R0 and births produce recurrent epidemics; in smaller populations the agent model shows stochastic fade-outs.",
    init: { S: 30000, E: 50, I: 50, R: 469900 }, tmax: 3650, cap: 1.1,
    text: `# Measles SEIR with births and seasonal forcing
R0 = 17
b1 = 0.25       # amplitude of seasonal forcing
sigma = 0.125   # 1 / latent period (8 d)
gamma = 0.2     # 1 / infectious period (5 d)
mu = 0.0000548  # birth = death rate (50-year life expectancy)
beta = R0*gamma*(1 + b1*cos(2*pi*t/365))
N = S + E + I + R

dS/dt = mu*N - beta*S*I/N - mu*S
dE/dt = beta*S*I/N - sigma*E - mu*E
dI/dt = sigma*E - gamma*I - mu*I
dR/dt = gamma*I - mu*R` },
  { id: "mseir", category: "childhood", title: "MSEIR (maternal immunity)", disease: "Childhood infections", route: "direct", structure: "MSEIR",
    ref: { authors: "Hethcote HW", year: 2000, title: "The mathematics of infectious diseases", venue: "SIAM Review 42(4):599-653", doi: "10.1137/S0036144500371907" },
    values: "illustrative", description: "Newborns of immune mothers start with passive immunity M, which wanes at rate δ.",
    init: { M: 500, S: 2900, E: 20, I: 20, R: 6560 }, tmax: 3000, cap: 1.3,
    text: `# MSEIR (Hethcote 2000), fast demography for illustration
beta = 0.5
sigma = 0.2
gamma = 0.1429
delta = 0.0055  # 1 / duration of maternal immunity (about 6 months)
mu = 0.0005     # birth = death rate
N = M + S + E + I + R

dM/dt = mu*(N - S) - delta*M - mu*M
dS/dt = mu*S + delta*M - beta*S*I/N - mu*S
dE/dt = beta*S*I/N - sigma*E - mu*E
dI/dt = sigma*E - gamma*I - mu*I
dR/dt = gamma*I - mu*R` },
  { id: "vacc-birth", category: "childhood", title: "Routine vaccination at birth", disease: "Vaccine-preventable", route: "direct", structure: "SIR + V",
    ref: { authors: "Anderson RM, May RM", year: 1991, title: "Infectious Diseases of Humans: Dynamics and Control", venue: "Oxford University Press" },
    values: "illustrative", description: "A fraction p of newborns is vaccinated; elimination when p exceeds the herd immunity threshold 1 - 1/R0.",
    init: { S: 2500, I: 20, R: 1480, V: 6000 }, tmax: 3000, cap: 1.3,
    text: `# SIR with vaccination of newborns
beta = 0.4
gamma = 0.1     # R0 = 4, threshold 1 - 1/R0 = 0.75
p = 0.6         # vaccination coverage at birth
mu = 0.0005     # birth = death rate (fast, for illustration)
N = S + I + R + V

dS/dt = (1 - p)*mu*N - beta*S*I/N - mu*S
dI/dt = beta*S*I/N - gamma*I - mu*I
dR/dt = gamma*I - mu*R
dV/dt = p*mu*N - mu*V` },
  // ----------------------------------------------------------------- STI and blood-borne
  { id: "gonorrhea-core", category: "sti", title: "Gonorrhea with a core group", disease: "Gonorrhea", route: "sexual", structure: "Two-group SIS",
    ref: { authors: "Lajmanovich A, Yorke JA", year: 1976, title: "A deterministic model for gonorrhea in a nonhomogeneous population", venue: "Math. Biosci. 28:221-236", doi: "10.1016/0025-5564(76)90125-5" },
    values: "illustrative", valuesNote: "Two-group SIS with a small, highly active core group (Hethcote and Yorke 1984); values illustrative.",
    description: "A small core group with high contact rates sustains endemic infection in the wider population.",
    init: { S1: 490, I1: 10, S2: 9500 }, tmax: 1000,
    text: `# Two-group SIS: core (1) and non-core (2)
b11 = 0.5       # within-core transmission
b12 = 0.05      # non-core to core
b21 = 0.05      # core to non-core
b22 = 0.02      # within non-core
g1 = 0.05       # recovery / treatment, core
g2 = 0.05       # recovery / treatment, non-core
N1 = S1 + I1
N2 = S2 + I2
lam1 = b11*I1/N1 + b12*I2/N2
lam2 = b21*I1/N1 + b22*I2/N2

dS1/dt = -lam1*S1 + g1*I1
dI1/dt = lam1*S1 - g1*I1
dS2/dt = -lam2*S2 + g2*I2
dI2/dt = lam2*S2 - g2*I2` },
  { id: "hiv-amm1986", category: "sti", title: "HIV/AIDS (Anderson, May, Medley and Johnson)", disease: "HIV", route: "sexual", structure: "XYAZ",
    ref: { authors: "Anderson RM, Medley GF, May RM, Johnson AM", year: 1986, title: "A preliminary study of the transmission dynamics of the human immunodeficiency virus (HIV), the causative agent of AIDS", venue: "IMA J Math Appl Med Biol 3(4):229-263" },
    values: "illustrative", valuesNote: "Structure of the paper; the paper explores ranges for these quantities. Time unit years.",
    description: "Infected people (Y) progress at rate v; a fraction p develops AIDS (A) and stops transmitting, the rest (Z) are infected but do not progress. Recruitment keeps the sexually active population going.",
    init: { X: 4950, Y: 50 }, tmax: 60, dt: 0.25, cap: 1.6,
    text: `# Anderson, Medley, May and Johnson (1986): HIV and AIDS (time unit: years)
betac = 0.8     # transmission probability x partner change rate, per year
v = 0.125       # 1 / incubation period (8 years)
p = 0.3         # fraction of infected who develop AIDS
alpha = 1       # AIDS death rate (mean survival 1 year)
mu = 0.03125    # rate of leaving the sexually active population (32 years)
N = X + Y + Z   # people with AIDS no longer form partnerships

dX/dt = mu*N - betac*X*Y/N - mu*X
dY/dt = betac*X*Y/N - (v + mu)*Y
dA/dt = p*v*Y - (alpha + mu)*A
dZ/dt = (1 - p)*v*Y - mu*Z` },
  { id: "hiv-granich2009", category: "sti", title: "HIV test and treat (Granich et al.)", disease: "HIV", route: "sexual", structure: "SI₁₋₄A",
    ref: { authors: "Granich RM, Gilks CF, Dye C, De Cock KM, Williams BG", year: 2009, title: "Universal voluntary HIV testing with immediate antiretroviral therapy as a strategy for elimination of HIV transmission: a mathematical model", venue: "Lancet 373(9657):48-57", doi: "10.1016/S0140-6736(08)61697-9" },
    values: "illustrative", valuesNote: "Structure after the paper (four untreated stages, treatment, transmission that falls as prevalence rises); values are illustrative, not the South African calibration. Time unit years.",
    description: "Untreated infection passes through four stages of 2.5 years each; universal annual testing with immediate treatment starts in year 30 and drives the epidemic towards elimination.",
    init: { S: 4900, I1: 100 }, tmax: 80, dt: 0.25, cap: 1.6,
    text: `# Granich et al. (2009): universal test and treat (time unit: years)
beta = 0.6      # transmission rate per year at low prevalence
a = 3           # how fast transmission falls with prevalence (behaviour change)
eps = 0.01      # relative infectiousness on treatment
rho = 0.4       # stage progression rate (4 stages, 10 years untreated survival)
mu = 0.02       # background mortality
dart = 0.02     # extra mortality on treatment
tau0 = 1        # testing and treatment rate per year once started
t0 = 30         # year the strategy starts
N = S + I1 + I2 + I3 + I4 + A
tau = tau0*step(t - t0)
births = mu*N + rho*I4 + dart*A   # recruitment replaces all deaths
lam = beta*exp(-a*(I1 + I2 + I3 + I4 + A)/N)*(I1 + I2 + I3 + I4 + eps*A)/N

dS/dt = births - lam*S - mu*S
dI1/dt = lam*S - (rho + tau + mu)*I1
dI2/dt = rho*I1 - (rho + tau + mu)*I2
dI3/dt = rho*I2 - (rho + tau + mu)*I3
dI4/dt = rho*I3 - (rho + tau + mu)*I4      # rho*I4: AIDS deaths
dA/dt = tau*(I1 + I2 + I3 + I4) - (mu + dart)*A` },
  { id: "hiv-art", category: "sti", title: "HIV with disease stages and treatment", disease: "HIV", route: "sexual", structure: "SI₁I₂I₃T",
    ref: { authors: "Hollingsworth TD, Anderson RM, Fraser C", year: 2008, title: "HIV-1 transmission, by stage of infection", venue: "J Infect Dis 198(5):687-693", doi: "10.1086/590501" },
    values: "illustrative", valuesNote: "Stage structure (acute, chronic, AIDS) with stage-specific infectiousness as in the paper, plus treatment; time unit years; values illustrative.",
    description: "Acute infection is highly infectious; treatment (rate τ) strongly reduces transmission. Time is in years.",
    init: { S: 9900, I2: 100 }, tmax: 60, dt: 0.25, cap: 1.6,
    text: `# HIV stages with antiretroviral therapy (time unit: years)
beta = 0.6      # transmission rate per year (chronic stage)
h1 = 10         # relative infectiousness of acute infection
h3 = 3          # relative infectiousness in AIDS stage
hT = 0.04       # relative infectiousness on treatment
k1 = 4          # 1 / acute duration (3 months)
k2 = 0.11       # chronic to AIDS (about 9 years)
dA = 0.5        # AIDS death rate
tau = 0.1       # treatment uptake per year
mu = 0.02       # background death rate
Lambda = 200    # recruitment per year
N = S + I1 + I2 + I3 + T
lam = beta*(h1*I1 + I2 + h3*I3 + hT*T)/N

dS/dt = Lambda - lam*S - mu*S
dI1/dt = lam*S - k1*I1 - mu*I1
dI2/dt = k1*I1 - k2*I2 - tau*I2 - mu*I2
dI3/dt = k2*I2 - dA*I3 - mu*I3
dT/dt = tau*I2 - mu*T` },
  { id: "hepb-carriers", category: "sti", title: "Hepatitis B with chronic carriers", disease: "Hepatitis B", route: "blood", structure: "SACR",
    ref: { authors: "Medley GF, Lindop NA, Edmunds WJ, Nokes DJ", year: 2001, title: "Hepatitis-B virus endemicity: heterogeneity, catastrophic dynamics and control", venue: "Nature Medicine 7(5):619-624" },
    values: "illustrative", valuesNote: "Acute infection, chronic carriage and recovery, after the paper's structure; time unit years; values illustrative.",
    description: "A fraction q of acute infections becomes chronic carriage; long-lived carriers maintain transmission. Time is in years.",
    init: { S: 9000, A: 20, C: 300, R: 680 }, tmax: 100, dt: 0.5, cap: 1.5,
    text: `# Hepatitis B: acute (A), chronic carriers (C) (time unit: years)
beta = 2        # transmission rate per year
k = 0.2         # relative infectiousness of carriers
gA = 2          # 1 / acute duration (6 months)
q = 0.1         # fraction of acute infections becoming chronic
gC = 0.025      # carrier clearance rate
mu = 0.02       # birth = death rate
N = S + A + C + R

dS/dt = mu*N - beta*S*(A + k*C)/N - mu*S
dA/dt = beta*S*(A + k*C)/N - gA*A - mu*A
dC/dt = q*gA*A - gC*C - mu*C
dR/dt = (1 - q)*gA*A + gC*C - mu*R` },
  // ----------------------------------------------------------------- haemorrhagic and zoonotic
  { id: "legrand2007", category: "haemorrhagic", title: "Ebola with hospital and funeral transmission (Legrand et al.)", disease: "Ebola", route: "direct", structure: "SEIHFR",
    ref: { authors: "Legrand J, Grais RF, Boelle PY, Valleron AJ, Flahault A", year: 2007, title: "Understanding the dynamics of Ebola epidemics", venue: "Epidemiol. Infect. 135(4):610-621", doi: "10.1017/S0950268806007217" },
    values: "illustrative", valuesNote: "Structure as in the paper (community I, hospital H, funeral F). Transmission rates are the paper's 1995 Congo estimates converted from per week to per day, giving R0 ≈ 2.7; other rates approximate. Check the paper before reuse.",
    description: "Transmission in the community, in hospitals and at traditional funerals; cases are hospitalised (θ₁), and die (δ₁, δ₂) or recover.",
    init: { S: 99990, E: 10 }, tmax: 300,
    text: `# Ebola, structure after Legrand et al. (2007)
betaI = 0.084   # community transmission per day (0.588 per week)
betaH = 0.1134  # hospital transmission per day (0.794 per week)
betaF = 1.093   # funeral transmission per day (7.653 per week)
alpha = 0.1429  # 1 / incubation period
gh = 0.2        # 1 / time to hospitalisation
gd = 0.104      # 1 / time from onset to death
gi = 0.1        # 1 / time from onset to recovery
gf = 0.5        # 1 / duration of funeral
gih = 0.2       # 1 / hospital stay of survivors
gdh = 0.217     # 1 / hospital stay of fatal cases
theta1 = 0.67   # fraction hospitalised
delta1 = 0.8    # case fatality, community
delta2 = 0.8    # case fatality, hospital
N = S + E + I + H + F + R

dS/dt = -(betaI*S*I + betaH*S*H + betaF*S*F)/N
dE/dt = (betaI*S*I + betaH*S*H + betaF*S*F)/N - alpha*E
dI/dt = alpha*E - gh*theta1*I - gi*(1 - theta1)*(1 - delta1)*I - gd*(1 - theta1)*delta1*I
dH/dt = gh*theta1*I - gdh*delta2*H - gih*(1 - delta2)*H
dF/dt = gd*(1 - theta1)*delta1*I + gdh*delta2*H - gf*F
dR/dt = gi*(1 - theta1)*(1 - delta1)*I + gih*(1 - delta2)*H + gf*F` },
  // ----------------------------------------------------------------- bacterial
  { id: "tb-blower", category: "bacterial", title: "Tuberculosis with fast and slow progression", disease: "Tuberculosis", route: "direct", structure: "SELTR",
    ref: { authors: "Blower SM, McLean AR, Porco TC, Small PM, Hopewell PC, Sanchez MA, Moss AR", year: 1995, title: "The intrinsic transmission dynamics of tuberculosis epidemics", venue: "Nature Medicine 1(8):815-821", doi: "10.1038/nm0895-815" },
    values: "illustrative", valuesNote: "Fast (fraction p) and slow (reactivation v) progression after the paper; time unit years; values illustrative.",
    description: "Most infections become latent and reactivate slowly; a minority progresses quickly. Epidemics unfold over decades. Time is in years.",
    init: { S: 9990, T: 10 }, tmax: 300, dt: 1, cap: 1.5,
    text: `# Tuberculosis, fast and slow progression (time unit: years)
beta = 10       # transmission rate per year
k = 1           # 1 / time in recent infection
p = 0.1         # fraction progressing fast
v = 0.0003      # reactivation rate of latent infection
r = 0.5         # cure / self-cure rate
muT = 0.3       # TB death rate
mu = 0.0143     # birth = death rate
N = S + E + L + T + R

dS/dt = mu*N - beta*S*T/N - mu*S
dE/dt = beta*S*T/N - p*k*E - (1 - p)*k*E - mu*E
dL/dt = (1 - p)*k*E - v*L - mu*L
dT/dt = p*k*E + v*L - r*T - muT*T - mu*T
dR/dt = r*T - mu*R` },
  // ----------------------------------------------------------------- structured
  { id: "age2", category: "structured", title: "Children and adults with a contact matrix", disease: "Generic", route: "direct", structure: "Two-group SIR",
    ref: { authors: "Keeling MJ, Rohani P", year: 2008, title: "Modeling Infectious Diseases in Humans and Animals", venue: "Princeton University Press" },
    values: "illustrative", description: "Assortative mixing: children contact children more often; the next-generation matrix gives R0 across groups.",
    init: { Sc: 2990, Ic: 10, Sa: 7000 }, tmax: 250,
    text: `# Two age groups with a contact matrix
q = 0.03        # transmission probability per contact
ccc = 18        # contacts per day: child with children
cca = 6         # child with adults
cac = 3         # adult with children
caa = 9         # adult with adults
gamma = 0.1429
Nc = Sc + Ic + Rc
Na = Sa + Ia + Ra
lamc = q*(ccc*Ic/Nc + cca*Ia/Na)
lama = q*(cac*Ic/Nc + caa*Ia/Na)

dSc/dt = -lamc*Sc
dIc/dt = lamc*Sc - gamma*Ic
dRc/dt = gamma*Ic
dSa/dt = -lama*Sa
dIa/dt = lama*Sa - gamma*Ia
dRa/dt = gamma*Ia` },
  { id: "patches2", category: "structured", title: "Two connected cities (metapopulation)", disease: "Generic", route: "direct", structure: "Two-patch SIR",
    ref: { authors: "Keeling MJ, Rohani P", year: 2008, title: "Modeling Infectious Diseases in Humans and Animals", venue: "Princeton University Press" },
    values: "illustrative", description: "Local transmission in each city and travel between them at rate m; the second city's epidemic is delayed.",
    init: { S1: 4990, I1: 10, S2: 5000 }, tmax: 300,
    text: `# Two patches connected by travel
beta = 0.3
gamma = 0.1
m = 0.001       # travel rate per day
N1 = S1 + I1 + R1
N2 = S2 + I2 + R2

dS1/dt = -beta*S1*I1/N1 - m*S1 + m*S2
dI1/dt = beta*S1*I1/N1 - gamma*I1 - m*I1 + m*I2
dR1/dt = gamma*I1 - m*R1 + m*R2
dS2/dt = -beta*S2*I2/N2 - m*S2 + m*S1
dI2/dt = beta*S2*I2/N2 - gamma*I2 - m*I2 + m*I1
dR2/dt = gamma*I2 - m*R2 + m*R1` },
  // ----------------------------------------------------------------- control
  { id: "siqr", category: "control", title: "SIQR (quarantine of infectives)", disease: "Generic", route: "direct", structure: "SIQR",
    ref: { authors: "Hethcote H, Zhien M, Shengbing L", year: 2002, title: "Effects of quarantine in six endemic models for infectious diseases", venue: "Math. Biosci. 180:141-160", doi: "10.1016/S0025-5564(02)00111-6" },
    values: "illustrative", valuesNote: "Epidemic (no demography) variant of the paper's SIQR with quarantine-adjusted incidence; values illustrative.",
    description: "Infectives are quarantined at rate δ and removed from mixing, so incidence uses the non-quarantined population N - Q.",
    init: { S: 9990, I: 10 }, tmax: 250,
    text: `# SIQR with quarantine-adjusted incidence
beta = 0.4
gamma = 0.1     # recovery of infectives
delta = 0.1     # quarantine rate
eps = 0.1       # release (recovery) rate from quarantine
N = S + I + Q + R

dS/dt = -beta*S*I/(N - Q)
dI/dt = beta*S*I/(N - Q) - gamma*I - delta*I
dQ/dt = delta*I - eps*Q
dR/dt = gamma*I + eps*Q` },
  { id: "sirv", category: "control", title: "SIR with a vaccination campaign", disease: "Generic", route: "direct", structure: "SIRV",
    ref: { authors: "Keeling MJ, Rohani P", year: 2008, title: "Modeling Infectious Diseases in Humans and Animals", venue: "Princeton University Press" },
    values: "illustrative", description: "Susceptibles are vaccinated at per-capita rate ν, written into the model itself (compare with the Vaccination intervention).",
    init: { S: 9990, I: 10 }, tmax: 250,
    text: `# SIR with vaccination of susceptibles
beta = 0.3
gamma = 0.1
nu = 0.005      # vaccination rate per day
N = S + I + R + V

dS/dt = -beta*S*I/N - nu*S
dI/dt = beta*S*I/N - gamma*I
dR/dt = gamma*I
dV/dt = nu*S` },
];

if (typeof module !== "undefined") module.exports = { LIBRARY, LIB_CATEGORIES };
