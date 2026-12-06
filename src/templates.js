// Teaching templates: small models with illustrative values (also offered on kermack.org).
const TEMPLATES = {
  SIR: { label: "SIR", tmax: 250, init: { S: 99980, I: 20 }, text:
`# SIR with frequency-dependent transmission
beta = 0.3      # transmission rate per day
gamma = 0.1     # recovery rate per day (1 / infectious period)
N = S + I + R

dS/dt = -beta*S*I/N
dI/dt = beta*S*I/N - gamma*I
dR/dt = gamma*I` },
  SEIR: { label: "SEIR", tmax: 250, init: { S: 99980, I: 20 }, text:
`# SEIR
beta = 0.3      # transmission rate per day
sigma = 0.2     # 1 / latent period
gamma = 0.1     # 1 / infectious period
N = S + E + I + R

dS/dt = -beta*S*I/N
dE/dt = beta*S*I/N - sigma*E
dI/dt = sigma*E - gamma*I
dR/dt = gamma*I` },
  SIS: { label: "SIS", tmax: 200, init: { S: 99980, I: 20 }, text:
`# SIS: no immunity, endemic equilibrium I* = N(1 - 1/R0)
beta = 0.3
gamma = 0.1
N = S + I

dS/dt = -beta*S*I/N + gamma*I
dI/dt = beta*S*I/N - gamma*I` },
  SEIRS: { label: "SEIRS (waning immunity)", tmax: 600, init: { S: 99980, I: 20 }, text:
`# SEIRS: immunity wanes after 1/omega days on average
beta = 0.3
sigma = 0.2
gamma = 0.1
omega = 0.005
N = S + E + I + R

dS/dt = -beta*S*I/N + omega*R
dE/dt = beta*S*I/N - sigma*E
dI/dt = sigma*E - gamma*I
dR/dt = gamma*I - omega*R` },
  SEIRD: { label: "SEIRD (infection fatality)", tmax: 250, init: { S: 99980, I: 20 }, text:
`# SEIRD: a fraction p of those leaving I die
beta = 0.3
sigma = 0.2
gamma = 0.1
p = 0.02        # infection fatality ratio
N = S + E + I + R      # D does not mix

dS/dt = -beta*S*I/N
dE/dt = beta*S*I/N - sigma*E
dI/dt = sigma*E - gamma*I
dR/dt = (1 - p)*gamma*I
dD/dt = p*gamma*I` },
  VITAL: { label: "SEIR with births and deaths", tmax: 400, init: { S: 99980, I: 20 }, cap: 1.25, text:
`# SEIR with vital dynamics (fast turnover so it is visible)
beta = 0.3
sigma = 0.2
gamma = 0.1
mu = 0.005      # birth = death rate per day
N = S + E + I + R

dS/dt = mu*N - beta*S*I/N - mu*S
dE/dt = beta*S*I/N - (sigma + mu)*E
dI/dt = sigma*E - (gamma + mu)*I
dR/dt = gamma*I - mu*R` },
  ASYMP: { label: "Asymptomatic and symptomatic", tmax: 250, init: { S: 99980, Is: 20 }, text:
`# Two infectious classes with different infectiousness
beta = 0.35
k = 0.5         # relative infectiousness of asymptomatics
q = 0.4         # fraction asymptomatic
sigma = 0.2
gamma = 0.12
N = S + E + Ia + Is + R
lambda = beta*(Is + k*Ia)/N    # force of infection

dS/dt = -lambda*S
dE/dt = lambda*S - sigma*E
dIa/dt = q*sigma*E - gamma*Ia
dIs/dt = (1 - q)*sigma*E - gamma*Is
dR/dt = gamma*(Ia + Is)` },
  SEASONAL: { label: "Seasonal SIRS", tmax: 1460, init: { S: 99950, I: 50 }, text:
`# SIRS with seasonal forcing and saturating incidence
b0 = 0.25
eps = 0.35      # amplitude of seasonality
a = 0.0001      # saturation of incidence
gamma = 0.1
omega = 0.004
N = S + I + R
beta = b0*(1 + eps*cos(2*pi*t/365))

dS/dt = -beta*S*I/(N*(1 + a*I)) + omega*R
dI/dt = beta*S*I/(N*(1 + a*I)) - gamma*I
dR/dt = gamma*I - omega*R` },
  INTERVENTION: { label: "SEIR with lockdown on day 40", tmax: 300, init: { S: 99980, I: 20 }, text:
`# Contact reduction c between day 40 and day 100
beta = 0.35
c = 0.6
sigma = 0.2
gamma = 0.1
N = S + E + I + R
contact = 1 - c*step(t - 40)*step(100 - t)

dS/dt = -contact*beta*S*I/N
dE/dt = contact*beta*S*I/N - sigma*E
dI/dt = sigma*E - gamma*I
dR/dt = gamma*I` },
  VECTOR: { label: "Vector-borne SEIR-SEI (malaria)", tmax: 365, init: { S_h: 9990, I_hS: 10, S_m: 40000 }, cap: 1.15, text:
`# SEIR-SEI vector-borne model: humans (h) and mosquitoes (m)
beta_mh = 0.30      # mosquito -> human transmission rate per day
beta_hm = 0.30      # human -> mosquito transmission rate per day
sigma_h = 0.20      # 1 / human latent period
sigma_m = 0.10      # 1 / mosquito extrinsic incubation period (EIP)
gamma_S = 0.143     # 1 / symptomatic infectious period
gamma_A = 0.143     # 1 / asymptomatic infectious period
rho     = 0.50      # fraction of new infections that become symptomatic
eta     = 0.50      # relative infectiousness of asymptomatic vs symptomatic
mu_h    = 0.0       # human mortality rate per day (0 for short horizons)
mu_m    = 0.067     # mosquito mortality rate per day (1 / lifespan)
omega   = 0.0       # waning-immunity rate (R_h -> S_h)

Nh = S_h + E_h + I_hS + I_hA + R_h
Nm = S_m + E_m + I_m

lam_h = beta_mh * I_m / Nm
lam_m = beta_hm * (I_hS + eta*I_hA) / Nh

dS_h/dt  = mu_h*Nh - lam_h*S_h - mu_h*S_h + omega*R_h
dE_h/dt  = lam_h*S_h - sigma_h*E_h - mu_h*E_h
dI_hS/dt = rho*sigma_h*E_h - gamma_S*I_hS - mu_h*I_hS
dI_hA/dt = (1-rho)*sigma_h*E_h - gamma_A*I_hA - mu_h*I_hA
dR_h/dt  = gamma_S*I_hS + gamma_A*I_hA - mu_h*R_h - omega*R_h

dS_m/dt  = mu_m*Nm - lam_m*S_m - mu_m*S_m
dE_m/dt  = lam_m*S_m - sigma_m*E_m - mu_m*E_m
dI_m/dt  = sigma_m*E_m - mu_m*I_m` },
  FLOWS: { label: "SIR written as flows", tmax: 250, init: { S: 99980, I: 20 }, text:
`# The same machinery, written as flows instead of equations
beta = 0.3
gamma = 0.1
N = S + I + R

S -> I : beta*S*I/N
I -> R : gamma*I` },
};
