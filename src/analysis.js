// ---------------------------------------------------------------------------
// Analysis: model fingerprint, related literature, baseline comparison,
// local parameter sensitivity and code export (LaTeX, Python, R).
// Pure functions over models built by model.js; used by the page.
// ---------------------------------------------------------------------------

// ---------- structure helpers ----------
function populationsOf(M) {
  // connected components of the flow graph (who can become whom); infectors do not join populations
  const C = M.compartments.length, parent = [...Array(C).keys()];
  const find = (a) => (parent[a] === a ? a : (parent[a] = find(parent[a])));
  for (const f of M.flows) if (f.from >= 0 && f.to >= 0) parent[find(f.from)] = find(f.to);
  const groups = new Map();
  for (let c = 0; c < C; c++) { const r = find(c); if (!groups.has(r)) groups.set(r, []); groups.get(r).push(c); }
  return [...groups.values()];
}

function evalFlow(M, f, x, t = 0) { return f.fn(x, M._p, M._evalDerived(x, t), t); }

// ---------- fingerprint ----------
function modelFeatures(M) {
  const F = [];
  if (!M || M.errors.length) return F;
  const C = M.compartments.length, name = (i) => M.compartments[i];
  const pops = populationsOf(M), popOf = new Map(); pops.forEach((g, k) => g.forEach((c) => popOf.set(c, k)));
  const inf = new Set(M.infectious), infected = new Set(M.infectedDefault);
  const infFlows = M.flows.filter((f) => f.kind === "infection");
  const sources = new Set(infFlows.map((f) => f.from));
  const add = (key, label, detail) => F.push({ key, label, detail });

  if (infFlows.some((f) => !inf.has(f.to))) add("latent", "Latent (exposed) stage", "Infected individuals pass through a non-infectious stage before becoming infectious.");
  const perPop = pops.map((g) => g.filter((c) => inf.has(c)));
  if (perPop.some((g) => g.length >= 2)) add("multi_infectious", "Several infectious classes", `Infectious compartments ${perPop.filter((g) => g.length >= 2).map((g) => g.map(name).join(", ")).join("; ")} with their own rates.`);
  for (let c = 0; c < C; c++) {
    const outs = M.flows.filter((f) => f.from === c && f.to >= 0 && f.kind !== "infection" && inf.has(f.to));
    if (new Set(outs.map((f) => f.to)).size >= 2) { add("branching", "Branching into infectious types", `${name(c)} splits into ${outs.map((f) => name(f.to)).join(" and ")} (e.g. symptomatic and asymptomatic).`); break; }
  }
  if (M.flows.some((f) => f.kind === "transition" && sources.has(f.to) && !infected.has(f.from) && !sources.has(f.from))) add("waning", "Waning immunity", "Immune individuals return to susceptibility.");
  if (M.flows.some((f) => f.kind === "transition" && sources.has(f.to) && infected.has(f.from))) add("sis", "No lasting immunity (SIS type)", "Infected individuals return directly to susceptibility.");
  if (M.flows.some((f) => f.from < 0)) add("vital", "Births and deaths", "Entries and exits change the population over time.");
  const absorbing = new Set([...Array(C).keys()].filter((c) => !M.flows.some((f) => f.from === c)));
  const branchOut = [...infected].find((c) => new Set(M.flows.filter((f) => f.from === c && absorbing.has(f.to)).map((f) => f.to)).size >= 2);
  if (branchOut !== undefined) add("death", "Disease-induced death", `Infected individuals in ${name(branchOut)} end in different outcomes: ${[...new Set(M.flows.filter((f) => f.from === branchOut && absorbing.has(f.to)).map((f) => name(f.to)))].join(", ")}.`);
  const cross = infFlows.filter((f) => f.infectors.length && f.infectors.every((c) => popOf.get(c) !== popOf.get(f.from)));
  if (pops.length >= 2 && cross.length) {
    const linked = new Set(cross.map((f) => popOf.get(f.from)));
    if (linked.size >= 2) add("vector", "Host-vector (two-population) transmission", "Transmission only crosses between populations, as in Ross-Macdonald models.");
    else add("multigroup", "Several interacting populations", "Infection crosses between separate populations.");
  } else if (pops.filter((g) => g.some((c) => sources.has(c))).length >= 2) add("multigroup", "Several populations", `${pops.filter((g) => g.some((c) => sources.has(c))).length} separate populations.`);
  const allText = M.flows.map((f) => f.text).concat((M.derived || []).map((d) => d.text)).join(" ");
  if (M.timeDependent && /\b(cos|sin)\s*\(/.test(allText)) add("seasonal", "Seasonal forcing", "Rates vary periodically in time.");
  if (M.timeDependent && /\b(step|ifelse)\s*\(/.test(allText)) add("intervention", "Time-limited intervention", "Rates switch at given times (e.g. lockdown).");
  else if (M.timeDependent && !F.some((x) => x.key === "seasonal")) add("timevarying", "Time-varying rates", "Some rates depend on t.");

  // incidence form: linear in infectors at fixed population size? frequency or density dependent?
  let nonlinear = false, scaling = null;
  const base = new Float64Array(C).fill(1000);
  for (const f of infFlows) {
    const x = base.slice(); for (const c of f.infectors) x[c] = 200;
    const r1 = evalFlow(M, f, x);
    const foi = (xx) => evalFlow(M, f, xx) / xx[f.from]; // per-susceptible force of infection
    // double the infectors, keep each population's size fixed by moving people from a non-infectious compartment
    const x2 = x.slice(); let ok = true;
    for (const c of f.infectors) {
      const comp = f.comp && f.comp[c] >= 0 ? f.comp[c] : pops[popOf.get(c)].find((k) => !inf.has(k) && k !== f.from && !f.infectors.includes(k));
      if (comp === undefined) { ok = false; break; }
      x2[c] += 200; x2[comp] -= 200;
    }
    if (ok && r1 > 0) { const ratio = foi(x2) / foi(x); if (Math.abs(ratio - 2) > 0.002) nonlinear = true; }
    const r2 = evalFlow(M, f, base.map((v, i) => 2 * x[i]));
    if (r1 > 0) { const q = r2 / r1; scaling = Math.abs(q - 2) < 0.05 ? "frequency" : Math.abs(q - 4) < 0.1 ? "density" : "other"; }
  }
  if (nonlinear) add("nonlinear", "Nonlinear incidence", "Incidence is not proportional to the number of infectious (e.g. saturation).");
  if (scaling === "frequency") add("frequency", "Frequency-dependent transmission", "Incidence scales with the infectious fraction (I/N).");
  if (scaling === "density") add("density", "Density-dependent transmission", "Incidence scales with the number infectious (mass action).");
  return F;
}

// ---------- curated literature ----------
// Starting points chosen by model structure, not a search result. Each links to a
// Google Scholar query for the title.
const LITERATURE = [
  { id: "km27", tags: ["core"], authors: "Kermack WO, McKendrick AG", year: 1927, title: "A contribution to the mathematical theory of epidemics", venue: "Proceedings of the Royal Society of London A 115:700–721", why: "The origin of the SIR model and the threshold theorem." },
  { id: "am91", tags: ["core", "vital"], authors: "Anderson RM, May RM", year: 1991, title: "Infectious Diseases of Humans: Dynamics and Control", venue: "Oxford University Press", why: "Standard reference for compartmental models, R0 and endemic dynamics with demography." },
  { id: "he00", tags: ["core"], authors: "Hethcote HW", year: 2000, title: "The mathematics of infectious diseases", venue: "SIAM Review 42(4):599–653", why: "Survey of SIR, SEIR, SIS and SIRS models, thresholds and equilibria." },
  { id: "kr08", tags: ["core", "seasonal", "multigroup"], authors: "Keeling MJ, Rohani P", year: 2008, title: "Modeling Infectious Diseases in Humans and Animals", venue: "Princeton University Press", why: "Textbook covering structure, forcing, heterogeneity and stochasticity, with code." },
  { id: "bcf19", tags: ["core"], authors: "Brauer F, Castillo-Chavez C, Feng Z", year: 2019, title: "Mathematical Models in Epidemiology", venue: "Springer, Texts in Applied Mathematics 69", why: "Modern textbook treatment of compartmental model analysis." },
  { id: "dhm90", tags: ["r0"], authors: "Diekmann O, Heesterbeek JAP, Metz JAJ", year: 1990, title: "On the definition and the computation of the basic reproduction ratio R0 in models for infectious diseases in heterogeneous populations", venue: "Journal of Mathematical Biology 28:365–382", why: "Defines R0 as the spectral radius of the next-generation operator." },
  { id: "vdw02", tags: ["r0"], authors: "van den Driessche P, Watmough J", year: 2002, title: "Reproduction numbers and sub-threshold endemic equilibria for compartmental models of disease transmission", venue: "Mathematical Biosciences 180:29–48", why: "The F V⁻¹ construction this tool uses to compute R0." },
  { id: "dhr10", tags: ["r0", "vector"], authors: "Diekmann O, Heesterbeek JAP, Roberts MG", year: 2010, title: "The construction of next-generation matrices for compartmental epidemic models", venue: "Journal of the Royal Society Interface 7:873–885", why: "Practical recipe for next-generation matrices, including host-vector examples." },
  { id: "gi77", tags: ["stochastic"], authors: "Gillespie DT", year: 1977, title: "Exact stochastic simulation of coupled chemical reactions", venue: "Journal of Physical Chemistry 81(25):2340–2361", why: "The direct method this tool uses for the agent simulation." },
  { id: "ku70", tags: ["stochastic"], authors: "Kurtz TG", year: 1970, title: "Solutions of ordinary differential equations as limits of pure jump Markov processes", venue: "Journal of Applied Probability 7(1):49–58", why: "Why the ODE is the large-population limit of the simulated process." },
  { id: "al08", tags: ["stochastic"], authors: "Allen LJS", year: 2008, title: "An introduction to stochastic epidemic models", venue: "Mathematical Epidemiology, Lecture Notes in Mathematics 1945, Springer", why: "Accessible introduction to stochastic counterparts of ODE models." },
  { id: "br10", tags: ["stochastic"], authors: "Britton T", year: 2010, title: "Stochastic epidemic models: a survey", venue: "Mathematical Biosciences 225(1):24–35", why: "Survey of stochastic epidemic theory, including major-outbreak probability." },
  { id: "wh55", tags: ["ensemble"], authors: "Whittle P", year: 1955, title: "The outcome of a stochastic epidemic: a note on Bailey's paper", venue: "Biometrika 42:116–122", why: "Probability of a minor versus major outbreak, as estimated by the ensemble." },
  { id: "wrk05", tags: ["structure", "latent"], authors: "Wearing HJ, Rohani P, Keeling MJ", year: 2005, title: "Appropriate models for the management of infectious diseases", venue: "PLoS Medicine 2(7):e174", why: "How the choice of latent and infectious period distributions changes predictions: structural robustness." },
  { id: "ll01", tags: ["structure"], authors: "Lloyd AL", year: 2001, title: "Destabilization of epidemic models with the inclusion of realistic distributions of infectious periods", venue: "Proceedings of the Royal Society B 268:985–993", why: "Adding stages to a compartment changes dynamics qualitatively." },
  { id: "mhrk08", tags: ["sensitivity"], authors: "Marino S, Hogue IB, Ray CJ, Kirschner DE", year: 2008, title: "A methodology for performing global uncertainty and sensitivity analysis in systems biology", venue: "Journal of Theoretical Biology 254(1):178–196", why: "Global sensitivity (LHS-PRCC, eFAST) beyond the local elasticities shown here." },
  { id: "chc08", tags: ["sensitivity", "vector"], authors: "Chitnis N, Hyman JM, Cushing JM", year: 2008, title: "Determining important parameters in the spread of malaria through the sensitivity analysis of a mathematical model", venue: "Bulletin of Mathematical Biology 70:1272–1296", why: "Normalised sensitivity indices of R0 and equilibria, the same elasticities as the sensitivity tab." },
  { id: "lm95", tags: ["latent"], authors: "Li MY, Muldowney JS", year: 1995, title: "Global stability for the SEIR model in epidemiology", venue: "Mathematical Biosciences 125(2):155–164", why: "Stability analysis of the SEIR model." },
  { id: "hk09", tags: ["waning"], authors: "Heffernan JM, Keeling MJ", year: 2009, title: "Implications of vaccination and waning immunity", venue: "Proceedings of the Royal Society B 276:2071–2080", why: "Dynamics when immunity wanes, including recurrent outbreaks." },
  { id: "he76", tags: ["waning", "sis", "vital"], authors: "Hethcote HW", year: 1976, title: "Qualitative analyses of communicable disease models", venue: "Mathematical Biosciences 28:335–356", why: "Thresholds and equilibria for SIS, SIR and SIRS models with and without demography." },
  { id: "na96", tags: ["sis"], authors: "Nåsell I", year: 1996, title: "The quasi-stationary distribution of the closed endemic SIS model", venue: "Advances in Applied Probability 28(3):895–932", why: "Persistence and extinction of the stochastic SIS model, as seen in long runs." },
  { id: "he89", tags: ["vital"], authors: "Hethcote HW", year: 1989, title: "Three basic epidemiological models", venue: "Applied Mathematical Ecology, Springer, 119–144", why: "SIR with births and deaths, endemic equilibrium and damped oscillations." },
  { id: "bv90", tags: ["death", "vital"], authors: "Busenberg S, van den Driessche P", year: 1990, title: "Analysis of a disease transmission model in a population with varying size", venue: "Journal of Mathematical Biology 28:257–270", why: "Disease-induced mortality in a population of changing size." },
  { id: "li20", tags: ["multi_infectious", "branching"], authors: "Li R, Pei S, Chen B, Song Y, Zhang T, Yang W, Shaman J", year: 2020, title: "Substantial undocumented infection facilitates the rapid dissemination of novel coronavirus (SARS-CoV-2)", venue: "Science 368(6490):489–493", why: "Documented and undocumented infectious classes with reduced relative transmissibility." },
  { id: "ab06", tags: ["multi_infectious", "branching", "intervention"], authors: "Arino J, Brauer F, van den Driessche P, Watmough J, Wu J", year: 2006, title: "Simple models for containment of a pandemic", venue: "Journal of the Royal Society Interface 3(8):453–457", why: "Asymptomatic and symptomatic classes and their effect on R0 and control." },
  { id: "ok12", tags: ["vector", "branching"], authors: "Okell LC, et al.", year: 2012, title: "Factors determining the occurrence of submicroscopic malaria infections and their relevance for control", venue: "Nature Communications 3:1237", why: "Low-density, often asymptomatic malaria infections and their contribution to transmission." },
  { id: "ro11", tags: ["vector"], authors: "Ross R", year: 1911, title: "The Prevention of Malaria (2nd edition)", venue: "John Murray, London", why: "The first mathematical model of mosquito-borne transmission." },
  { id: "ma57", tags: ["vector"], authors: "Macdonald G", year: 1957, title: "The Epidemiology and Control of Malaria", venue: "Oxford University Press", why: "Ross-Macdonald theory, vectorial capacity and the role of mosquito survival." },
  { id: "sm12", tags: ["vector"], authors: "Smith DL, Battle KE, Hay SI, Barker CM, Scott TW, McKenzie FE", year: 2012, title: "Ross, Macdonald, and a theory for the dynamics and control of mosquito-transmitted pathogens", venue: "PLoS Pathogens 8(4):e1002588", why: "Modern synthesis of Ross-Macdonald models and their parameterisation." },
  { id: "re13", tags: ["vector"], authors: "Reiner RC Jr, et al.", year: 2013, title: "A systematic review of mathematical models of mosquito-borne pathogen transmission: 1970–2010", venue: "Journal of the Royal Society Interface 10:20120921", why: "Systematic review of 388 mosquito-borne transmission models and their assumptions." },
  { id: "mss11", tags: ["vector"], authors: "Mandal S, Sarkar RR, Sinha S", year: 2011, title: "Mathematical models of malaria: a review", venue: "Malaria Journal 10:202", why: "Review of malaria model structures, including exposed classes and immunity." },
  { id: "ns00", tags: ["vector", "vital"], authors: "Ngwa GA, Shu WS", year: 2000, title: "A mathematical model for endemic malaria with variable human and mosquito populations", venue: "Mathematical and Computer Modelling 32:747–763", why: "SEIRS-SEI host-vector model with changing population sizes." },
  { id: "gf06", tags: ["seasonal"], authors: "Grassly NC, Fraser C", year: 2006, title: "Seasonal infectious disease epidemiology", venue: "Proceedings of the Royal Society B 273:2541–2550", why: "Mechanisms and consequences of seasonal forcing." },
  { id: "ad06", tags: ["seasonal"], authors: "Altizer S, Dobson A, Hosseini P, Hudson P, Pascual M, Rohani P", year: 2006, title: "Seasonality and the dynamics of infectious diseases", venue: "Ecology Letters 9:467–484", why: "Review of seasonal drivers and resonance in disease dynamics." },
  { id: "fl20", tags: ["intervention", "timevarying"], authors: "Flaxman S, et al.", year: 2020, title: "Estimating the effects of non-pharmaceutical interventions on COVID-19 in Europe", venue: "Nature 584:257–261", why: "Time-varying transmission under interventions, estimated from deaths." },
  { id: "fe20", tags: ["intervention"], authors: "Ferguson NM, et al.", year: 2020, title: "Report 9: Impact of non-pharmaceutical interventions (NPIs) to reduce COVID-19 mortality and healthcare demand", venue: "Imperial College London", why: "Scenario modelling of timed interventions and their release." },
  { id: "cs78", tags: ["nonlinear"], authors: "Capasso V, Serio G", year: 1978, title: "A generalization of the Kermack-McKendrick deterministic epidemic model", venue: "Mathematical Biosciences 42:43–61", why: "Saturating incidence g(I)S, the classic nonlinear incidence form." },
  { id: "lhl87", tags: ["nonlinear"], authors: "Liu WM, Hethcote HW, Levin SA", year: 1987, title: "Dynamical behavior of epidemiological models with nonlinear incidence rates", venue: "Journal of Mathematical Biology 25:359–380", why: "Nonlinear incidence can create bistability and periodic solutions." },
  { id: "mbh01", tags: ["frequency", "density"], authors: "McCallum H, Barlow N, Hone J", year: 2001, title: "How should pathogen transmission be modelled?", venue: "Trends in Ecology & Evolution 16(6):295–300", why: "Frequency- versus density-dependent transmission and when each applies." },
  { id: "ly76", tags: ["multigroup"], authors: "Lajmanovich A, Yorke JA", year: 1976, title: "A deterministic model for gonorrhea in a nonhomogeneous population", venue: "Mathematical Biosciences 28:221–236", why: "Classic multi-group model with transmission between groups." },
];
const LIT_GROUPS = [
  ["vector", "Host-vector models"], ["branching", "Symptomatic and asymptomatic classes"], ["multi_infectious", "Several infectious classes"],
  ["latent", "Latent stage"], ["waning", "Waning immunity"], ["sis", "SIS dynamics"], ["vital", "Demography"], ["death", "Disease-induced death"],
  ["seasonal", "Seasonal forcing"], ["intervention", "Interventions"], ["timevarying", "Time-varying transmission"], ["nonlinear", "Nonlinear incidence"],
  ["frequency", "Transmission function"], ["density", "Transmission function"], ["multigroup", "Multi-group models"],
  ["structure", "Structural robustness"], ["sensitivity", "Sensitivity analysis"], ["r0", "Reproduction numbers"],
  ["stochastic", "Stochastic simulation"], ["ensemble", "Outbreak probability"], ["core", "Foundations"],
];
function relatedLiterature(features) {
  const keys = new Set(features.map((f) => f.key));
  ["core", "r0", "stochastic", "structure", "sensitivity", "ensemble"].forEach((k) => keys.add(k));
  const seen = new Set(), groups = [];
  for (const [key, title] of LIT_GROUPS) {
    if (!keys.has(key)) continue;
    const items = LITERATURE.filter((p) => p.tags.includes(key) && !seen.has(p.id));
    if (!items.length) continue;
    items.forEach((p) => seen.add(p.id));
    const existing = groups.find((g) => g.title === title);
    if (existing) existing.items.push(...items); else groups.push({ key, title, items, matched: features.some((f) => f.key === key) });
  }
  return groups;
}
function scholarUrl(q) { return "https://scholar.google.com/scholar?q=" + encodeURIComponent(q); }
function modelSearchQuery(M, features) {
  const k = new Set(features.map((f) => f.key));
  const parts = [];
  parts.push(k.has("latent") ? (k.has("waning") ? "SEIRS" : "SEIR") : k.has("sis") ? "SIS" : k.has("waning") ? "SIRS" : "SIR");
  if (k.has("vector")) parts.push("host-vector", "mosquito");
  if (k.has("branching") || k.has("multi_infectious")) parts.push("asymptomatic");
  if (k.has("vital")) parts.push("demography");
  if (k.has("death")) parts.push("disease-induced mortality");
  if (k.has("seasonal")) parts.push("seasonal forcing");
  if (k.has("intervention")) parts.push("intervention");
  if (k.has("nonlinear")) parts.push("nonlinear incidence");
  parts.push("compartmental model");
  return parts.join(" ");
}

// ---------- ODE summary, comparison, sensitivity ----------
function stopIndices(sc, M) {
  return sc.stop_compartments && sc.stop_compartments.length ? sc.stop_compartments.map((n) => M.compartments.indexOf(n)).filter((i) => i >= 0) : M.infectedDefault;
}
function odeSummary(sc, M) {
  const o = solveODE(sc, M);
  const infIdx = M.infectious.length ? M.infectious : M.infectedDefault;
  const prev = o.x.map((r) => infIdx.reduce((s, c) => s + r[c], 0));
  let peak = 0, peakT = 0;
  prev.forEach((v, i) => { if (v > peak) { peak = v; peakT = o.t[i]; } });
  const cum = o.inc.reduce((a, b) => a + b, 0);
  const stop = stopIndices(sc, M);
  let dur = 0; o.x.forEach((r, i) => { if (stop.reduce((s, c) => s + r[c], 0) >= 1) dur = o.t[i]; });
  const x0 = Float64Array.from(M.compartments.map((c) => sc.initial[c] || 0));
  const R0 = computeR0(M, x0, stop);
  return { o, prev, peak, peakT, cum, dur, R0, N0: sc.population.initial_size, infNames: infIdx.map((c) => M.compartments[c]) };
}
function structuralDiff(A, B) {
  const out = { comps: { added: [], removed: [] }, params: { added: [], removed: [], changed: [] }, flows: { added: [], removed: [], changed: [] } };
  const ca = new Set(A.compartments), cb = new Set(B.compartments);
  out.comps.added = B.compartments.filter((c) => !ca.has(c)); out.comps.removed = A.compartments.filter((c) => !cb.has(c));
  const pa = new Map(A.params.map((p) => [p.name, p.value])), pb = new Map(B.params.map((p) => [p.name, p.value]));
  for (const [k, v] of pb) if (!pa.has(k)) out.params.added.push({ name: k, value: v }); else if (pa.get(k) !== v) out.params.changed.push({ name: k, from: pa.get(k), to: v });
  for (const [k, v] of pa) if (!pb.has(k)) out.params.removed.push({ name: k, value: v });
  const key = (M, f) => `${f.from >= 0 ? M.compartments[f.from] : "∅"} → ${f.to >= 0 ? M.compartments[f.to] : "∅"}`;
  const fa = new Map(), fb = new Map();
  A.flows.forEach((f) => fa.set(key(A, f), (fa.get(key(A, f)) || []).concat(f.text)));
  B.flows.forEach((f) => fb.set(key(B, f), (fb.get(key(B, f)) || []).concat(f.text)));
  for (const [k, v] of fb) if (!fa.has(k)) out.flows.added.push({ key: k, rate: v.join(" + ") }); else if (v.join(" + ") !== fa.get(k).join(" + ")) out.flows.changed.push({ key: k, from: fa.get(k).join(" + "), to: v.join(" + ") });
  for (const [k, v] of fa) if (!fb.has(k)) out.flows.removed.push({ key: k, rate: v.join(" + ") });
  return out;
}
// local elasticities d ln(metric) / d ln(p) by central differences on the ODE
function* sensitivitySteps(sc, M, rel = 0.05) {
  const base = odeSummary(sc, M);
  const rows = [];
  for (let j = 0; j < M.params.length; j++) {
    const v = M._p[j], name = M.params[j].name;
    if (v === 0) { rows.push({ name, value: 0, zero: true }); yield { done: j + 1, total: M.params.length }; continue; }
    let up, dn;
    try { M._p[j] = v * (1 + rel); up = odeSummary(sc, M); M._p[j] = v * (1 - rel); dn = odeSummary(sc, M); }
    finally { M._p[j] = v; }
    const el = (k) => (base[k] && up[k] != null && dn[k] != null ? (up[k] - dn[k]) / (2 * rel) / base[k] : null);
    rows.push({ name, value: v, R0: el("R0"), peak: el("peak"), peakT: el("peakT"), cum: el("cum") });
    yield { done: j + 1, total: M.params.length };
  }
  return { base, rows };
}

// ---------- code export ----------
const GREEK = ["alpha", "beta", "gamma", "delta", "epsilon", "varepsilon", "zeta", "eta", "theta", "vartheta", "iota", "kappa", "lambda", "mu", "nu", "xi", "pi", "rho", "sigma", "tau", "upsilon", "phi", "varphi", "chi", "psi", "omega", "Gamma", "Delta", "Theta", "Lambda", "Xi", "Pi", "Sigma", "Phi", "Psi", "Omega"];
const GREEK_ALIAS = { lam: "lambda", lmbda: "lambda", eps: "varepsilon", epsilon: "varepsilon", gam: "gamma", sig: "sigma", del: "delta", om: "omega" };
const GREEK_PREFIXES = GREEK.concat(Object.keys(GREEK_ALIAS)).sort((a, b) => b.length - a.length);
const greekTex = (w) => (GREEK_ALIAS[w] ? "\\" + GREEK_ALIAS[w] : GREEK.includes(w) ? "\\" + w : null);
// identifier -> LaTeX: beta_mh -> \beta_{mh}, I_hS -> I_{hS}, gamma1 -> \gamma_{1}, betaI -> \beta_{I},
// lamc -> \lambda_{c}, Nh -> N_{h}, R0bar -> \bar{R}_{0}, contact -> \mathrm{contact}
function texName(n) {
  if (n === "pi") return "\\pi";
  if (n === "t") return "t";
  const parts = n.split("_").filter((x) => x !== "");
  let head = parts[0] || n;
  const rest = parts.slice(1);
  let bar = false;
  if (/bar$/.test(head) && head.length > 3) { bar = true; head = head.slice(0, -3); }
  let base, sub = "";
  const g = greekTex(head);
  if (g) base = g;
  else {
    const gp = GREEK_PREFIXES.find((p) => head.startsWith(p) && head.length > p.length && (head.length - p.length <= 3 || /^[A-Z0-9]/.test(head.slice(p.length))));
    if (gp) { base = greekTex(gp); sub = head.slice(gp.length); }
    else if (head.length === 1) base = head;
    else if (head.length <= 4 && /^[A-Za-z][A-Za-z0-9]{1,3}$/.test(head)) { base = head[0]; sub = head.slice(1); }
    else base = `\\mathrm{${head}}`;
  }
  if (bar) base = `\\bar{${base}}`;
  const subs = [sub, ...rest].filter(Boolean).map((x) => greekTex(x) || x);
  return subs.length ? `${base}_{${subs.join(",")}}` : base;
}
function exprEmit(n, L, parentPrec = 0, right = false) {
  // L: language spec { id, num, call, pow, mul, neg }
  let s, prec;
  switch (n.k) {
    case "num": return L.num(n.v);
    case "id": return L.id(n.n);
    case "call": return L.call(n.f, n.args.map((a) => exprEmit(a, L)));
    case "neg": prec = 3; s = "-" + exprEmit(n.a, L, 3); break;
    case "bin":
      prec = PREC[n.op];
      if (L.frac && (n.op === "*" || n.op === "/")) { const [sg, core] = stripSign(n); if (sg < 0) { s = "-" + exprEmit(core, L, 3); prec = 3; break; } }
      if (n.op === "/" && L.frac) return L.frac(exprEmit(n.a, L), exprEmit(n.b, L));
      if (n.op === "^") { s = L.pow(exprEmit(n.a, L, 5), exprEmit(n.b, L, 4)); break; }
      s = exprEmit(n.a, L, prec, false) + (n.op === "*" ? L.mul : n.op === "/" ? "/" : ` ${n.op} `) + exprEmit(n.b, L, prec, true);
      break;
  }
  const need = prec < parentPrec || (right && prec === parentPrec && (n.op === "-" || n.op === "/") );
  return need ? L.paren(s) : s;
}
const PY_KEYWORDS = new Set("False None True and as assert async await break class continue def del elif else except finally for from global if import in is lambda nonlocal not or pass raise return try while with yield np".split(" "));
const R_RESERVED = new Set("if else repeat while function for next break TRUE FALSE NULL Inf NaN NA in c t T F".split(" "));
const LANGS = {
  tex: {
    id: texName, num: (v) => String(v), mul: "\\,", paren: (s) => `\\left(${s}\\right)`, pow: (a, b) => `{${a}}^{${b}}`, frac: (a, b) => `\\frac{${a}}{${b}}`,
    call: (f, a) => ({ exp: `e^{${a[0]}}`, sqrt: `\\sqrt{${a[0]}}`, abs: `\\left|${a[0]}\\right|`, step: `H\\!\\left(${a[0]}\\right)`, pow: `{${a[0]}}^{${a[1]}}`, ifelse: `\\begin{cases}${a[1]} & ${a[0]} > 0\\\\ ${a[2]} & \\text{otherwise}\\end{cases}` })[f] || `\\${f === "ln" ? "ln" : ["log", "sin", "cos", "tan", "min", "max"].includes(f) ? f : `operatorname{${f}}`}\\left(${a.join(", ")}\\right)`,
  },
  py: {
    id: (n) => (n === "pi" ? "np.pi" : n === "t" ? "t" : PY_KEYWORDS.has(n) ? n + "_" : n), num: (v) => String(v), mul: "*", paren: (s) => `(${s})`, pow: (a, b) => `${a}**${b}`,
    call: (f, a) => ({ step: `np.heaviside(${a[0]}, 1.0)`, ifelse: `np.where(${a[0]} > 0, ${a[1]}, ${a[2]})`, ln: `np.log(${a[0]})`, min: `min(${a.join(", ")})`, max: `max(${a.join(", ")})`, pow: `(${a[0]})**(${a[1]})` })[f] || `np.${f}(${a.join(", ")})`,
  },
  r: {
    id: (n) => (n === "t" ? "t" : n === "pi" ? "pi" : R_RESERVED.has(n) ? n + "_" : n), num: (v) => String(v), mul: "*", paren: (s) => `(${s})`, pow: (a, b) => `${a}^${b}`,
    call: (f, a) => ({ step: `as.numeric(${a[0]} >= 0)`, ifelse: `ifelse(${a[0]} > 0, ${a[1]}, ${a[2]})`, ln: `log(${a[0]})`, pow: `(${a[0]})^(${a[1]})` })[f] || `${f}(${a.join(", ")})`,
  },
};
// rendered model: parameter table, definitions, equations (or flows) in LaTeX
function modelLatex(M) {
  const ex = (t) => emitText(t, "tex") || "\\text{" + t + "}";
  const out = { params: M.params.map((p) => ({ name: p.name, tex: texName(p.name), value: p.value, comment: p.comment || "" })),
    derived: (M.derived || []).map((d) => ({ name: d.name, tex: texName(d.name), rhs: ex(d.text), comment: d.comment || "" })),
    equations: [], flows: [] };
  if (M.equations && M.equations.length) out.equations = M.equations.map((e) => ({ lhs: `\\frac{\\mathrm{d}${texName(e.comp)}}{\\mathrm{d}t}`, rhs: ex(e.text) }));
  else M.compartments.forEach((c, i) => {
    let rhs = "";
    M.flows.forEach((f) => { const r = ex(f.text); if (f.to === i) rhs += (rhs ? " + " : "") + r; if (f.from === i) rhs += " - " + (topLevelSum(r) ? `\\left(${r}\\right)` : r); });
    out.equations.push({ lhs: `\\frac{\\mathrm{d}${texName(c)}}{\\mathrm{d}t}`, rhs: rhs.replace(/^ - /, "-") || "0" });
  });
  out.flows = M.flows.map((f) => ({ from: f.from >= 0 ? texName(M.compartments[f.from]) : "\\varnothing", to: f.to >= 0 ? texName(M.compartments[f.to]) : "\\varnothing", rate: ex(f.text), kind: f.kind, infectors: f.infectors.map((c) => texName(M.compartments[c])) }));
  return out;
}
function emitText(text, lang) {
  try { return exprEmit(parseExpression(text), LANGS[lang]); } catch (e) { return null; }
}
function flowLabel(M, f) { return `${f.from >= 0 ? M.compartments[f.from] : "outside"} -> ${f.to >= 0 ? M.compartments[f.to] : "outside"}`; }

function topLevelSum(s) {
  let depth = 0;
  for (let i = 0; i < s.length; i++) {
    const ch = s[i];
    if (ch === "{" || ch === "(") depth++;
    else if (ch === "}" || ch === ")") depth--;
    else if (depth === 0 && (s.startsWith(" + ", i) || s.startsWith(" - ", i))) return true;
  }
  return false;
}
function toLatex(M, sc) {
  const C = M.compartments;
  const flowTex = M.flows.map((f) => emitText(f.text, "tex") || `\\text{${f.text.replace(/[_#%&]/g, (c) => "\\" + c)}}`);
  const asWritten = M.equations && M.equations.length === C.length;
  const lines = asWritten ? M.equations.map((e) => `  \\frac{d${texName(e.comp)}}{dt} &= ${emitText(e.text, "tex") || e.text}`) : C.map((c, i) => {
    let rhs = "";
    M.flows.forEach((f, j) => {
      if (f.to === i) rhs += (rhs ? " + " : "") + flowTex[j];
      if (f.from === i) rhs += " - " + (topLevelSum(flowTex[j]) ? `\\left(${flowTex[j]}\\right)` : flowTex[j]);
    });
    return `  \\frac{d${texName(c)}}{dt} &= ${rhs.replace(/^ - /, "-") || "0"}`;
  });
  const out = [];
  out.push("% Generated from the model text. Requires amsmath.");
  if (M.derived && M.derived.length) {
    out.push("\\begin{align*}");
    out.push(M.derived.map((d) => `  ${texName(d.name)} &= ${emitText(d.text, "tex") || d.text}`).join(" \\\\\n"));
    out.push("\\end{align*}");
  }
  out.push("\\begin{align}");
  out.push(lines.join(" \\\\\n"));
  out.push("\\end{align}");
  out.push("");
  out.push("\\begin{table}[!htbp]\n  \\centering\n  \\caption{Parameter values.}\n  \\begin{tabular}{ll}\n    \\hline\n    Parameter & Value \\\\\n    \\hline");
  for (const p of M.params) out.push(`    $${texName(p.name)}$ & ${p.value} \\\\`);
  out.push("    \\hline\n  \\end{tabular}\n\\end{table}");
  if (sc) {
    out.push("");
    out.push(`% Initial conditions: ${C.map((c) => `${c} = ${sc.initial[c] || 0}`).join(", ")}`);
  }
  out.push("% Derived individual-level flows (terms that are zero at the current values are not listed):");
  M.flows.forEach((f) => out.push(`%   ${flowLabel(M, f)} : ${f.text}  [${f.kind}]`));
  return out.join("\n") + "\n";
}

function toPython(M, sc) {
  const id = LANGS.py.id, C = M.compartments;
  const L = [];
  L.push("# Generated from the model text. Deterministic ODE of the model; flows are the individual-level events.");
  L.push("import numpy as np");
  L.push("from scipy.integrate import solve_ivp");
  L.push("import matplotlib.pyplot as plt");
  L.push("");
  L.push("# parameters");
  for (const p of M.params) L.push(`${id(p.name)} = ${p.value}`);
  L.push("");
  L.push("def rhs(t, y):");
  L.push(`    ${C.map(id).join(", ")}${C.length === 1 ? "," : ""} = y`);
  for (const d of M.derived || []) L.push(`    ${id(d.name)} = ${emitText(d.text, "py")}`);
  if (M.equations && M.equations.length === C.length) {
    L.push("    # equations as written; the derived individual-level flows are:");
    M.flows.forEach((f) => L.push(`    #   ${flowLabel(M, f)} : ${f.text} (${f.kind})`));
    for (const e of M.equations) L.push(`    d${id(e.comp)} = ${emitText(e.text, "py")}`);
  } else {
    M.flows.forEach((f, j) => L.push(`    f${j + 1} = ${emitText(f.text, "py") ?? "0  # could not translate: " + f.text}   # ${flowLabel(M, f)} (${f.kind})`));
    C.forEach((c, i) => {
      const terms = [];
      M.flows.forEach((f, j) => { if (f.to === i) terms.push(`+ f${j + 1}`); if (f.from === i) terms.push(`- f${j + 1}`); });
      L.push(`    d${id(c)} = ${terms.join(" ").replace(/^\+ /, "") || "0.0"}`);
    });
  }
  L.push(`    return [${C.map((c) => "d" + id(c)).join(", ")}]`);
  L.push("");
  const T = sc ? sc.stopping.t_max : 100, dt = sc ? sc.output_interval : 1;
  L.push(`y0 = [${C.map((c) => (sc ? sc.initial[c] || 0 : 0)).join(", ")}]  # ${C.join(", ")}`);
  L.push(`t_eval = np.arange(0, ${T} + ${dt} / 2, ${dt})`);
  L.push(`sol = solve_ivp(rhs, (0, ${T}), y0, t_eval=t_eval, method="LSODA", rtol=1e-8, atol=1e-8)`);
  L.push("");
  L.push(`for name, series in zip(${JSON.stringify(C)}, sol.y):`);
  L.push("    plt.plot(sol.t, series, label=name)");
  L.push('plt.xlabel("days"); plt.ylabel("individuals"); plt.legend(); plt.show()');
  return L.join("\n") + "\n";
}

function toR(M, sc) {
  const id = LANGS.r.id, C = M.compartments;
  const L = [];
  L.push("# Generated from the model text. Deterministic ODE of the model; flows are the individual-level events.");
  L.push("library(deSolve)");
  L.push("");
  L.push(`parms <- c(${M.params.map((p) => `${id(p.name)} = ${p.value}`).join(",\n           ")})`);
  L.push("");
  L.push("model <- function(t, y, parms) {");
  L.push("  with(as.list(c(y, parms)), {");
  for (const d of M.derived || []) L.push(`    ${id(d.name)} <- ${emitText(d.text, "r")}`);
  if (M.equations && M.equations.length === C.length) {
    L.push("    # equations as written; the derived individual-level flows are:");
    M.flows.forEach((f) => L.push(`    #   ${flowLabel(M, f)} : ${f.text} (${f.kind})`));
    for (const e of M.equations) L.push(`    d${id(e.comp)} <- ${emitText(e.text, "r")}`);
  } else {
    M.flows.forEach((f, j) => L.push(`    f${j + 1} <- ${emitText(f.text, "r") ?? "0  # could not translate: " + f.text}   # ${flowLabel(M, f)} (${f.kind})`));
    C.forEach((c, i) => {
      const terms = [];
      M.flows.forEach((f, j) => { if (f.to === i) terms.push(`+ f${j + 1}`); if (f.from === i) terms.push(`- f${j + 1}`); });
      L.push(`    d${id(c)} <- ${terms.join(" ").replace(/^\+ /, "") || "0"}`);
    });
  }
  L.push(`    list(c(${C.map((c) => "d" + id(c)).join(", ")}))`);
  L.push("  })");
  L.push("}");
  L.push("");
  const T = sc ? sc.stopping.t_max : 100, dt = sc ? sc.output_interval : 1;
  L.push(`y0 <- c(${C.map((c) => `${id(c)} = ${sc ? sc.initial[c] || 0 : 0}`).join(", ")})`);
  L.push(`out <- ode(y = y0, times = seq(0, ${T}, by = ${dt}), func = model, parms = parms, method = "lsoda")`);
  L.push("matplot(out[, 1], out[, -1], type = \"l\", lty = 1, xlab = \"days\", ylab = \"individuals\")");
  L.push(`legend("right", legend = colnames(out)[-1], col = seq_len(${C.length}), lty = 1)`);
  return L.join("\n") + "\n";
}

// ===========================================================================
// Fitting to data, observation model, global sensitivity (LHS-PRCC)
// ===========================================================================

// ---------- special functions ----------
function lgammaFn(x) {
  const g = 7, c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgammaFn(1 - x);
  x -= 1; let a = c[0]; const t = x + g + 0.5;
  for (let i = 1; i < g + 2; i++) a += c[i] / (x + i);
  return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
}
// regularized lower incomplete gamma P(a, x)
function gammaP(a, x) {
  if (x <= 0) return 0;
  if (x < a + 1) { let sum = 1 / a, del = sum, ap = a; for (let n = 0; n < 500; n++) { ap++; del *= x / ap; sum += del; if (Math.abs(del) < Math.abs(sum) * 1e-14) break; } return sum * Math.exp(-x + a * Math.log(x) - lgammaFn(a)); }
  let b = x + 1 - a, c = 1 / 1e-300, d = 1 / b, h = d;
  for (let i = 1; i < 500; i++) { const an = -i * (i - a); b += 2; d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300; c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300; d = 1 / d; const del = d * c; h *= del; if (Math.abs(del - 1) < 1e-14) break; }
  return 1 - Math.exp(-x + a * Math.log(x) - lgammaFn(a)) * h;
}
function normCdf(z) { const t = 1 / (1 + 0.2316419 * Math.abs(z)), d = 0.3989422804014327 * Math.exp(-z * z / 2); const p = d * t * (0.31938153 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429)))); return z > 0 ? 1 - p : p; }

// delay distribution on whole days: pmf[k] = P(k <= delay < k + 1); gamma(mean, sd), fixed if sd = 0
function delayPmf(mean, sd, D) {
  const pmf = new Float64Array(D);
  if (!(mean > 0)) { pmf[0] = 1; return pmf; }
  if (!(sd > 0)) { const f = Math.floor(mean), w = mean - f; if (f < D) pmf[f] += 1 - w; if (f + 1 < D) pmf[f + 1] += w; return pmf; }
  const k = (mean / sd) ** 2, th = (sd * sd) / mean;
  let prev = 0;
  for (let i = 0; i < D; i++) { const cdf = gammaP(k, (i + 1) / th); pmf[i] = cdf - prev; prev = cdf; }
  return pmf;
}

// ---------- data parsing ----------
function parseCSV(text) {
  const lines = String(text).replace(/\r/g, "").split("\n").filter((l) => l.trim());
  if (!lines.length) return { headers: [], rows: [] };
  const delim = [",", ";", "\t"].map((d) => [d, lines[0].split(d).length]).sort((a, b) => b[1] - a[1])[0][0];
  const split = (l) => l.split(delim).map((x) => x.trim().replace(/^"|"$/g, ""));
  const first = split(lines[0]);
  const hasHeader = first.some((x) => x !== "" && isNaN(+x) && isNaN(Date.parse(x)));
  const headers = hasHeader ? first : first.map((_, i) => `column ${i + 1}`);
  const rows = (hasHeader ? lines.slice(1) : lines).map(split);
  return { headers, rows };
}
// rows -> { t: day at the end of each reporting interval, y: counts }
function seriesFromRows(rows, tCol, yCol, firstDay) {
  const raw = rows.map((r) => [r[tCol], +r[yCol]]).filter((r) => r[0] !== undefined && r[0] !== "" && isFinite(r[1]));
  if (!raw.length) return { error: "No numeric values in the chosen columns." };
  const asNum = raw.every((r) => isFinite(+r[0]));
  let t;
  if (asNum) t = raw.map((r) => +r[0]);
  else {
    const d = raw.map((r) => Date.parse(r[0]));
    if (d.some((x) => !isFinite(x))) return { error: "The time column has values that are neither numbers nor dates." };
    const step = raw.length > 1 ? Math.round((d[1] - d[0]) / 864e5) : 1;
    t = d.map((x) => Math.round((x - d[0]) / 864e5) + (firstDay == null ? step : firstDay));
  }
  const y = raw.map((r) => Math.max(0, Math.round(r[1])));
  for (let i = 1; i < t.length; i++) if (!(t[i] > t[i - 1])) return { error: "Times must increase from row to row." };
  if (t[0] <= 0) { const sh = 1 - t[0] + (t.length > 1 ? t[1] - t[0] - 1 : 0); t = t.map((x) => x + sh); }
  return { t: t.map((x) => Math.round(x)), y };
}

// Column roles for a data file: "time", "incidence" (events per interval), "prev:<compartment>"
// (a count of people in that compartment at that time) or "ignore". The model decides what is
// relevant: incidence and the infected compartments are used by default; S and R are recognised
// but left out unless chosen, since they are rarely observed directly.
const COL_SYNONYMS = {
  S: ["s", "susceptible", "susceptibles"], E: ["e", "exposed", "latent"], I: ["i", "infected", "infectious", "active", "active_cases", "prevalence"],
  R: ["r", "recovered", "removed", "immune"], D: ["d", "dead", "deaths", "death", "cumulative_deaths"], H: ["h", "hospital", "hospitalised", "hospitalized", "hospitalisations"],
  V: ["v", "vaccinated"], A: ["a", "asymptomatic"], Q: ["q", "quarantined"],
};
const INCIDENCE_NAMES = ["cases", "new_cases", "newcases", "incidence", "new_infections", "reported", "count", "counts", "daily_cases", "weekly_cases", "notifications"];
const TIME_NAMES = ["t", "time", "day", "days", "date", "week", "interval_end_day"];
function autoMapColumns(headers, M) {
  const norm = (h) => String(h).trim().toLowerCase().replace(/[\s\-]+/g, "_");
  const comps = M && !M.errors.length ? M.compartments : [];
  const relevant = new Set(M ? M.infectious : []);
  if (M) M.compartments.forEach((c, i) => { if (/^(D|H)/i.test(c) && !M.flows.some((f) => f.from === i)) relevant.add(i); });
  let tSet = false, incSet = false;
  return headers.map((h, i) => {
    const n = norm(h);
    if (!tSet && (TIME_NAMES.includes(n) || i === 0 && !comps.includes(h))) { tSet = true; return { role: "time", use: true }; }
    const ci = comps.indexOf(String(h).trim());
    const exact = ci >= 0 ? ci : comps.findIndex((c) => c.toLowerCase() === n);
    let c = exact;
    if (c < 0) for (const [k, syn] of Object.entries(COL_SYNONYMS)) if (syn.includes(n)) { c = comps.indexOf(k); if (c < 0) c = comps.findIndex((x) => x.toUpperCase().startsWith(k)); break; }
    if (c >= 0 && !/^cum/.test(n)) return { role: "prev:" + comps[c], use: relevant.has(c) };
    if (!incSet && INCIDENCE_NAMES.includes(n)) { incSet = true; return { role: "incidence", use: true }; }
    return { role: "ignore", use: false };
  });
}
// rows + roles -> { t, y (incidence or null), prev: [{ comp, y }] }
function seriesFromColumns(rows, roles, firstDay) {
  const tCol = roles.findIndex((r) => r.role === "time");
  if (tCol < 0) return { error: "Choose a time column." };
  const iCol = roles.findIndex((r) => r.role === "incidence" && r.use);
  const pCols = roles.map((r, i) => [r, i]).filter(([r]) => r.role.startsWith("prev:") && r.use);
  if (iCol < 0 && !pCols.length) return { error: "Choose at least one column to fit (new cases or a compartment)." };
  const base = seriesFromRows(rows, tCol, iCol >= 0 ? iCol : pCols[0][1], firstDay);
  if (base.error) return base;
  const keep = rows.filter((r) => r[tCol] !== undefined && r[tCol] !== "" && isFinite(+r[iCol >= 0 ? iCol : pCols[0][1]]));
  const prev = pCols.map(([r, i]) => ({ comp: r.role.slice(5), y: keep.map((row) => Math.max(0, Math.round(+row[i] || 0))) }));
  return { t: base.t, y: iCol >= 0 ? base.y : null, prev };
}

// ---------- observation model ----------
// daily events (day d covers (d, d+1]) -> expected reports aggregated to the data's intervals
function expectedFromDaily(daily, spec, p, tData) {
  const D = daily.length, pmf = delayPmf(spec.delay_mean, spec.delay_sd, D);
  const rep = new Float64Array(D);
  for (let d = 0; d < D; d++) { let s = 0; for (let k = 0; k <= d; k++) s += daily[d - k] * pmf[k]; rep[d] = p * s; }
  const mu = new Float64Array(tData.length);
  for (let j = 0; j < tData.length; j++) {
    const hi = tData[j], lo = j ? tData[j - 1] : hi - (tData.length > 1 ? tData[1] - tData[0] : 1);
    let s = 0; for (let d = Math.max(0, lo); d < Math.min(D, hi); d++) s += rep[d];
    mu[j] = s;
  }
  return mu;
}
function dailyFromODE(o, spec, M) {
  const c = spec.event && spec.event.startsWith("enter:") ? M.compartments.indexOf(spec.event.slice(6)) : -1;
  const out = new Float64Array(o.t.length - 1);
  for (let d = 0; d < out.length; d++) out[d] = c >= 0 ? o.ent[d + 1][c] : o.inc[d + 1];
  return out;
}
// initial conditions with the infected compartments scaled by s (the first compartment of each population absorbs the change)
function scaledInitial(sc, M, s) {
  const init = Object.assign({}, sc.initial);
  if (s === 1) return init;
  const infd = new Set(M.infectedDefault);
  for (const g of populationsOf(M)) {
    const first = g.find((c) => !infd.has(c)); if (first === undefined) continue;
    let delta = 0;
    for (const c of g) if (infd.has(c)) { const v = (init[M.compartments[c]] || 0) * s; delta += v - (init[M.compartments[c]] || 0); init[M.compartments[c]] = v; }
    init[M.compartments[first]] = Math.max(0, (init[M.compartments[first]] || 0) - delta);
  }
  return init;
}

// ---------- fit specification ----------
// spec: { event, delay_mean, delay_sd, likelihood: "poisson"|"negbin", t: [...], y: [...],
//         unknowns: [{ name, kind: "param"|"p_report"|"seed"|"nb_k", lo, hi, init }], p_report (fixed if not fitted) }
function makeTransform(u) {
  const logScale = u.kind !== "p_report" && u.lo > 0;
  const sig = (z) => 1 / (1 + Math.exp(-z));
  return {
    toV: (z) => (logScale ? u.lo * Math.pow(u.hi / u.lo, sig(z)) : u.lo + (u.hi - u.lo) * sig(z)),
    toZ: (v) => { const q = logScale ? Math.log(v / u.lo) / Math.log(u.hi / u.lo) : (v - u.lo) / (u.hi - u.lo); const qq = Math.min(1 - 1e-6, Math.max(1e-6, q)); return Math.log(qq / (1 - qq)); },
  };
}
function fitObjective(sc, M, spec) {
  const T = Math.ceil(Math.max(...spec.t));
  const tf = spec.unknowns.map(makeTransform);
  const pIdx = spec.unknowns.map((u) => (u.kind === "param" ? M.params.findIndex((p) => p.name === u.name) : -1));
  const saved = Float64Array.from(M._p);
  const lg = spec.y ? spec.y.map((y) => lgammaFn(y + 1)) : [];
  const prev = (spec.prev || []).map((s) => ({ c: M.compartments.indexOf(s.comp), y: s.y, lg: s.y.map((y) => lgammaFn(y + 1)) })).filter((s) => s.c >= 0);
  function predict(z) {
    let p = spec.p_report == null ? 1 : spec.p_report, s = 1, k = null;
    spec.unknowns.forEach((u, i) => {
      const v = tf[i].toV(z[i]);
      if (u.kind === "param") M._p[pIdx[i]] = v; else if (u.kind === "p_report") p = v; else if (u.kind === "seed") s = v; else if (u.kind === "nb_k") k = v;
    });
    const sc2 = Object.assign({}, sc, { initial: scaledInitial(sc, M, s), stopping: Object.assign({}, sc.stopping, { t_max: T }), output_interval: 1 });
    let mu = null, prevMu = [];
    try {
      const o = solveODE(sc2, M);
      if (spec.y) mu = expectedFromDaily(dailyFromODE(o, spec, M), spec, p, spec.t);
      prevMu = prev.map((s) => spec.t.map((tt) => { const d = Math.min(o.x.length - 1, Math.max(0, Math.round(tt))); return o.x[d][s.c]; }));
    }
    finally { M._p.set(saved); }
    return { mu, k, prevMu };
  }
  const term = (y, m, lgy, k) => (spec.likelihood === "negbin" && k ? lgammaFn(y + k) - lgammaFn(k) - lgy + k * Math.log(k / (k + m)) + y * Math.log(m / (k + m)) : y * Math.log(m) - m - lgy);
  function nll(z) {
    const { mu, k, prevMu } = predict(z);
    let L = 0;
    if (mu) for (let j = 0; j < mu.length; j++) L += term(spec.y[j], Math.max(mu[j], 1e-9), lg[j], k);
    prev.forEach((s, q) => { for (let j = 0; j < s.y.length; j++) L += term(s.y[j], Math.max(prevMu[q][j], 1e-9), s.lg[j], k); });
    return isFinite(L) ? -L : 1e12;
  }
  return { nll, predict, tf };
}
function nelderMead(f, x0, opts = {}) {
  const n = x0.length, step = opts.step || 0.6, maxIter = opts.maxIter || 200 * n, tol = opts.tol || 1e-7;
  let simplex = [x0.slice()];
  for (let i = 0; i < n; i++) { const x = x0.slice(); x[i] += step; simplex.push(x); }
  let fv = simplex.map(f), it = 0;
  const onIter = opts.onIter || (() => {});
  while (it++ < maxIter) {
    const order = fv.map((v, i) => i).sort((a, b) => fv[a] - fv[b]);
    simplex = order.map((i) => simplex[i]); fv = order.map((i) => fv[i]);
    onIter(it, fv[0]);
    if (Math.abs(fv[n] - fv[0]) < tol * (1 + Math.abs(fv[0]))) break;
    const c = new Array(n).fill(0); for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) c[j] += simplex[i][j] / n;
    const xr = c.map((v, j) => v + (v - simplex[n][j])), fr = f(xr);
    if (fr < fv[0]) { const xe = c.map((v, j) => v + 2 * (v - simplex[n][j])), fe = f(xe); if (fe < fr) { simplex[n] = xe; fv[n] = fe; } else { simplex[n] = xr; fv[n] = fr; } }
    else if (fr < fv[n - 1]) { simplex[n] = xr; fv[n] = fr; }
    else {
      const xc = fr < fv[n] ? c.map((v, j) => v + 0.5 * (xr[j] - v)) : c.map((v, j) => v + 0.5 * (simplex[n][j] - v)), fc = f(xc);
      if (fc < Math.min(fr, fv[n])) { simplex[n] = xc; fv[n] = fc; }
      else { for (let i = 1; i <= n; i++) { simplex[i] = simplex[i].map((v, j) => simplex[0][j] + 0.5 * (v - simplex[0][j])); fv[i] = f(simplex[i]); } }
    }
  }
  return { x: simplex[0], f: fv[0], iter: it };
}
// maximum likelihood on the ODE; yields progress, returns estimates with Wald 95% intervals
function* fitMLE(sc, M, spec) {
  const obj = fitObjective(sc, M, spec);
  let evals = 0;
  const f = (z) => { evals++; return obj.nll(z); };
  let z0 = spec.unknowns.map((u, i) => obj.tf[i].toZ(u.init));
  let best = null;
  for (let r = 0; r < 3; r++) {
    const gen = [];
    const res = nelderMead(f, best ? best.x : z0, { step: r === 0 ? 0.8 : 0.3, maxIter: 150 * spec.unknowns.length });
    if (!best || res.f < best.f) best = res;
    yield { stage: `optimisation round ${r + 1} of 3`, evals, nll: best.f };
  }
  // numerical Hessian in z
  const n = best.x.length, h = 1e-3, H = [...Array(n)].map(() => new Array(n).fill(0)), f0 = obj.nll(best.x);
  for (let i = 0; i < n; i++) for (let j = i; j < n; j++) {
    const e = (a, b) => { const x = best.x.slice(); x[i] += a; x[j] += b; return obj.nll(x); };
    const v = i === j ? (e(h, 0) - 2 * f0 + e(-h, 0)) / (h * h) : (e(h, h) - e(h, -h) - e(-h, h) + e(-h, -h)) / (4 * h * h);
    H[i][j] = H[j][i] = v;
  }
  yield { stage: "uncertainty (Hessian)", evals, nll: best.f };
  const cov = invert(H);
  const est = spec.unknowns.map((u, i) => {
    const v = obj.tf[i].toV(best.x[i]);
    const sd = cov && cov[i][i] > 0 ? Math.sqrt(cov[i][i]) : null;
    return { name: u.name, kind: u.kind, value: v, lo95: sd ? obj.tf[i].toV(best.x[i] - 1.96 * sd) : null, hi95: sd ? obj.tf[i].toV(best.x[i] + 1.96 * sd) : null, atBound: Math.abs(best.x[i]) > 9 };
  });
  const { mu, k, prevMu } = obj.predict(best.x);
  const bandOf = (arr) => Array.from(arr).map((m) => { const v = spec.likelihood === "negbin" && k ? m + (m * m) / k : m; return [Math.max(0, m - 1.96 * Math.sqrt(v)), m + 1.96 * Math.sqrt(v)]; });
  return { method: "mle", estimates: est, nll: best.f, aic: 2 * n + 2 * best.f, mu: mu ? Array.from(mu) : null, band: mu ? bandOf(mu) : null,
    prev: (spec.prev || []).map((s, q) => ({ comp: s.comp, mu: prevMu[q], band: bandOf(prevMu[q]) })), evals, hessianOk: !!cov };
}
// ABC distance on the square-root scale (variance-stabilising for counts)
function abcDistance(mu, y) { let s = 0; for (let j = 0; j < y.length; j++) { const d = Math.sqrt(Math.max(0, mu[j])) - Math.sqrt(y[j]); s += d * d; } return Math.sqrt(s / y.length); }
// one ABC draw from the prior, simulated with the stochastic engine
function abcDraw(sc, M, spec, rng, seed) {
  const T = Math.ceil(Math.max(...spec.t));
  const vals = spec.unknowns.map((u) => (u.kind !== "p_report" && u.lo > 0 ? u.lo * Math.pow(u.hi / u.lo, rng()) : u.lo + (u.hi - u.lo) * rng()));
  const overrides = {}; let p = spec.p_report == null ? 1 : spec.p_report, s = 1;
  spec.unknowns.forEach((u, i) => { if (u.kind === "param") overrides[u.name] = vals[i]; else if (u.kind === "p_report") p = vals[i]; else if (u.kind === "seed") s = vals[i]; });
  const init = scaledInitial(sc, M, s), names = M.compartments;
  const ints = {}; names.forEach((c) => (ints[c] = Math.round(init[c] || 0)));
  const tot = names.reduce((a, c) => a + ints[c], 0), diff = sc.population.initial_size - tot;
  ints[names[0]] = Math.max(0, ints[names[0]] + diff);
  const sc2 = Object.assign({}, sc, { initial: ints, param_overrides: Object.assign({}, sc.param_overrides || {}, overrides), seed, stopping: Object.assign({}, sc.stopping, { t_max: T, stop_when_no_infected: true }), output_interval: 1 });
  const e = (typeof makeEngine === "function" ? makeEngine : createEngine)(sc2); e.advance(Infinity, 1e12);
  const mu = spec.y ? Array.from(expectedFromDaily(e.dailyEvents(spec.event || "infection", T), spec, p, spec.t)) : null;
  const S = e.series, prevMu = (spec.prev || []).map((s) => { const c = names.indexOf(s.comp); return spec.t.map((tt) => { const d = Math.min(S.counts.length - 1, Math.max(0, Math.round(tt))); return c >= 0 ? S.counts[d][c] : 0; }); });
  // combined distance: mean square on the square-root scale over every observed value
  let ss = 0, nObs = 0;
  if (mu) { const d = abcDistance(mu, spec.y); ss += d * d * spec.y.length; nObs += spec.y.length; }
  (spec.prev || []).forEach((s, q) => { const d = abcDistance(prevMu[q], s.y); ss += d * d * s.y.length; nObs += s.y.length; });
  return { vals, mu, prevMu, dist: Math.sqrt(ss / Math.max(1, nObs)) };
}
function abcSummarise(draws, spec, acceptFrac) {
  const sorted = draws.slice().sort((a, b) => a.dist - b.dist);
  const acc = sorted.slice(0, Math.max(5, Math.round(draws.length * acceptFrac)));
  const q = (arr, p) => { const s = arr.slice().sort((a, b) => a - b), i = (s.length - 1) * p, lo = Math.floor(i), hi = Math.ceil(i); return s[lo] + (s[hi] - s[lo]) * (i - lo); };
  const estimates = spec.unknowns.map((u, i) => { const v = acc.map((d) => d.vals[i]); return { name: u.name, kind: u.kind, value: q(v, 0.5), lo95: q(v, 0.025), hi95: q(v, 0.975), samples: v, prior: [u.lo, u.hi] }; });
  const mu = spec.y ? spec.y.map((_, j) => q(acc.map((d) => d.mu[j]), 0.5)) : null;
  const band = spec.y ? spec.y.map((_, j) => [q(acc.map((d) => d.mu[j]), 0.025), q(acc.map((d) => d.mu[j]), 0.975)]) : null;
  const prev = (spec.prev || []).map((s, k) => ({ comp: s.comp, mu: s.y.map((_, j) => q(acc.map((d) => d.prevMu[k][j]), 0.5)), band: s.y.map((_, j) => [q(acc.map((d) => d.prevMu[k][j]), 0.025), q(acc.map((d) => d.prevMu[k][j]), 0.975)]) }));
  return { method: "abc", estimates, mu, band, prev, accepted: acc.length, total: draws.length, tolerance: acc[acc.length - 1].dist };
}

// ---------- global sensitivity: Latin hypercube + partial rank correlation ----------
function ranks(v) {
  const idx = v.map((x, i) => [x, i]).sort((a, b) => a[0] - b[0]), r = new Array(v.length);
  for (let i = 0; i < idx.length;) { let j = i; while (j + 1 < idx.length && idx[j + 1][0] === idx[i][0]) j++; const avg = (i + j) / 2 + 1; for (let k = i; k <= j; k++) r[idx[k][1]] = avg; i = j + 1; }
  return r;
}
function residuals(y, X) {
  // OLS of y on [1, X] -> residuals
  const n = y.length, p = X.length + 1;
  const A = [...Array(p)].map(() => new Array(p).fill(0)), b = new Array(p).fill(0);
  for (let i = 0; i < n; i++) { const row = [1, ...X.map((c) => c[i])]; for (let a = 0; a < p; a++) { b[a] += row[a] * y[i]; for (let c = 0; c < p; c++) A[a][c] += row[a] * row[c]; } }
  const inv = invert(A); if (!inv) return null;
  const beta = inv.map((r) => r.reduce((s, v, k) => s + v * b[k], 0));
  return y.map((v, i) => v - beta[0] - X.reduce((s, c, k) => s + beta[k + 1] * c[i], 0));
}
function corr(a, b) { const n = a.length, ma = a.reduce((s, v) => s + v, 0) / n, mb = b.reduce((s, v) => s + v, 0) / n; let sab = 0, saa = 0, sbb = 0; for (let i = 0; i < n; i++) { sab += (a[i] - ma) * (b[i] - mb); saa += (a[i] - ma) ** 2; sbb += (b[i] - mb) ** 2; } return saa > 0 && sbb > 0 ? sab / Math.sqrt(saa * sbb) : 0; }
function* prccSteps(sc, M, opts = {}) {
  const n = opts.n || 200, range = opts.range == null ? 0.5 : opts.range, rng = makeRng(opts.seed || 2024);
  const params = M.params.map((p, j) => ({ name: p.name, j, v: M._p[j] })).filter((p) => p.v !== 0 && (!opts.only || opts.only.includes(p.name)));
  const k = params.length;
  if (k < 2) return { error: "Global sensitivity needs at least two non-zero parameters." };
  const X = params.map(() => new Array(n)), outs = ["R0", "peak", "peakT", "cum"], Y = Object.fromEntries(outs.map((o) => [o, new Array(n)]));
  params.forEach((p, a) => {
    const lo = p.v * (1 - range), hi = p.v * (1 + range), perm = [...Array(n).keys()];
    for (let i = n - 1; i > 0; i--) { const j = Math.floor(rng() * (i + 1)); [perm[i], perm[j]] = [perm[j], perm[i]]; }
    for (let i = 0; i < n; i++) X[a][i] = lo + ((perm[i] + rng()) / n) * (hi - lo);
  });
  const saved = Float64Array.from(M._p);
  for (let i = 0; i < n; i++) {
    try { params.forEach((p, a) => (M._p[p.j] = X[a][i])); const s = odeSummary(sc, M); outs.forEach((o) => (Y[o][i] = s[o] == null ? NaN : s[o])); }
    finally { M._p.set(saved); }
    if (i % 5 === 4 || i === n - 1) yield { done: i + 1, total: n };
  }
  const RX = X.map(ranks), result = {};
  for (const o of outs) {
    if (Y[o].some((v) => !isFinite(v))) { result[o] = null; continue; }
    const RY = ranks(Y[o]);
    result[o] = params.map((p, a) => {
      const others = RX.filter((_, b) => b !== a);
      const ex = residuals(RX[a], others), ey = residuals(RY, others);
      const r = ex && ey ? corr(ex, ey) : 0, df = n - 2 - (k - 1);
      const tstat = Math.abs(r) < 1 ? r * Math.sqrt(df / (1 - r * r)) : Infinity;
      return { name: p.name, prcc: r, p: 2 * (1 - normCdf(Math.abs(tstat))) };
    });
  }
  return { params: params.map((p) => ({ name: p.name, value: p.v, lo: p.v * (1 - range), hi: p.v * (1 + range) })), n, range, result };
}

// ===========================================================================
// How interventions change the ODE, in LaTeX (inline \( \) inside short HTML text)
// ===========================================================================
function adjustedODE(M, sc) {
  const escH = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);
  const names = M.compartments, C = names.length;
  const IV = normInterventions(sc.interventions, M);
  const stopIdx = sc.stop_compartments && sc.stop_compartments.length ? sc.stop_compartments.map((n) => names.indexOf(n)).filter((i) => i >= 0) : M.infectedDefault;
  const SYS = buildInterventionSystem(M, IV, stopIdx);
  const { states, expanded } = SYS;
  const N = (c) => texName(names[c]);
  const SUP = { u: "u", d: "d" }, LNK = { "0": "", L: ",\\ell", P: ",\\mathrm{tr}" };
  const sym = (c, st) => { if (!st || st.key === "*") return N(c); if (st.iso) return `${N(c)}^{\\mathrm{iso}}`; return `${N(c)}^{${SUP[st.det]}${LNK[st.link]}}`; };
  const tex = (text, map) => { try { return exprEmit(parseExpression(text), Object.assign({}, LANGS.tex, { id: (n) => (map && map[n] ? map[n] : texName(n)) })); } catch (e) { return `\\text{${text}}`; } };
  const m = (x) => `\\(${x}\\)`;
  const num = (v) => { const x = +(+v).toPrecision(4); return String(x); };
  const out = { lockdown: [], vaccination: [], isolation: [], tracing: [], system: [], definitions: [], notes: [], exact: true, nStates: states.length };
  const isoOn = IV.isolation.enabled, lock = IV.lockdown.enabled, V = IV.vaccination, T = IV.tracing;
  const infFlows = M.flows.filter((f) => f.kind === "infection");
  const linearIn = (f) => {
    if (f.from < 0) return false;
    const x = new Float64Array(C).fill(800); x[f.from] = 300;
    const r1 = f.fn(x, M._p, M._evalDerived(x, 13), 13); x[f.from] = 600; const r2 = f.fn(x, M._p, M._evalDerived(x, 13), 13);
    return r1 > 0 && Math.abs(r2 / r1 - 2) < 1e-9;
  };
  const eff = (t) => (isoOn || lock ? `\\left[${t}\\right]_{\\mathrm{eff}}` : t);
  const cDef = lock ? (IV.lockdown.mode === "time"
    ? `c(t) = \\begin{cases} ${num(1 - IV.lockdown.reduction)} & ${num(IV.lockdown.t_start)} \\le t < ${isFinite(IV.lockdown.t_end) ? num(IV.lockdown.t_end) : "\\infty"} \\\\ 1 & \\text{otherwise} \\end{cases}`
    : `c(t) = \\begin{cases} ${num(1 - IV.lockdown.reduction)} & \\text{from when infectious} > ${num(IV.lockdown.on_above)} \\text{ until} < ${num(IV.lockdown.off_below)} \\\\ 1 & \\text{otherwise} \\end{cases}`) : "";
  // lockdown
  if (lock) {
    out.lockdown.push(`Every infection rate is multiplied by the contact factor ${m("c(t)")}:`);
    out.lockdown.push(`\\[${cDef}\\]`);
    infFlows.forEach((f) => out.lockdown.push(`\\[${N(f.from)} \\to ${N(f.to)}:\\quad ${tex(f.text)} \\;\\longrightarrow\\; c(t)\\,${tex(f.text)}\\]`));
    out.lockdown.push("All other flows are unchanged; the ODE and the agent simulation use the same contact factor.");
  }
  // vaccination
  let vacRate = "";
  if (V.enabled) {
    const pop = populationsOf(M).find((g) => g.includes(V.from)) || [];
    vacRate = V.target_susceptible_only ? `v\\,e\\;\\mathbb{1}\\!\\left[${N(V.from)} > 0\\right]` : `\\frac{v\\,e\\,${N(V.from)}}{${pop.map(N).join(" + ")}}`;
    out.vaccination.push(`A new flow ${m(`${N(V.from)} \\to ${N(V.to)}`)} with ${m(`v = ${num(V.doses_per_day)}`)} doses per day and efficacy ${m(`e = ${num(V.efficacy)}`)}, active for ${m(`${num(V.t_start)} \\le t < ${isFinite(V.t_end) ? num(V.t_end) : "\\infty"}`)}:`);
    out.vaccination.push(`\\[\\frac{\\mathrm{d}${N(V.from)}}{\\mathrm{d}t} \\mathrel{-}= ${vacRate}, \\qquad \\frac{\\mathrm{d}${N(V.to)}}{\\mathrm{d}t} \\mathrel{+}= ${vacRate}\\]`);
    out.vaccination.push(V.target_susceptible_only ? "Doses reach only susceptibles (perfect targeting)." : `Doses are spread over the whole population, so only the share ${m(`${N(V.from)}/(${pop.map(N).join("+")})`)} protects someone; the rest go to people already infected or immune.`);
  }
  // testing and isolation
  const deltaTex = IV.isolation.detect_delay > 0 ? `\\delta = 1/${num(IV.isolation.detect_delay)}` : "\\delta = \\infty";
  if (isoOn) {
    out.isolation.push(`Tested: ${IV.isolation.tested.map((c) => m(N(c))).join(", ")}. Each person entering a tested compartment is selected for detection with probability ${m(`p = ${num(IV.isolation.detect_prob)}`)} and detected at rate ${m(deltaTex)}, unless they leave the infected states first.`);
    out.isolation.push(`Each infected compartment ${m("X")} of that population is split into ${m("X^{u}")} (not selected), ${m("X^{d}")} (awaiting detection) and ${m("X^{\\mathrm{iso}}")} (isolated), with ${m("X = X^{u} + X^{d} + X^{\\mathrm{iso}}")}.`);
    out.isolation.push(`Isolated people transmit with weight ${m(`1-\\varepsilon`)}, ${m(`\\varepsilon = ${num(IV.isolation.effectiveness)}`)}: in every infection rate`);
    out.isolation.push(`\\[X \\;\\longrightarrow\\; X_{\\mathrm{eff}} = X^{u} + X^{d} + (1-\\varepsilon)\\,X^{\\mathrm{iso}},\\]`);
    out.isolation.push(`also inside totals such as ${m("N")} (isolated people leave the mixing pool). Exits act on every sub-state at the original per-capita rates. This splitting is exact in the mean field.`);
  }
  // tracing
  if (T.enabled) {
    if (T.forward) {
      out.tracing.push(`Forward tracing with probability ${m(`q = ${num(T.prob)}`)} and delay ${m(`\\tau = ${num(T.delay)}`)} days. People infected by someone awaiting detection are linked (${m("X^{\\cdot,\\ell}")}). When the infector is detected (rate ${m("\\delta")}) the link fires: with probability ${m("q")} they are traced (${m("X^{\\cdot,\\mathrm{tr}}")}) and isolated at rate ${m("1/\\tau")}; otherwise the link is dropped. If the infector leaves the infected states first (rate ${m("\\omega(t)")}) the link is lost.`);
      out.tracing.push(`\\[\\varphi(t) = \\frac{\\text{infections caused by } X^{d}}{\\text{all infections}}, \\qquad \\omega(t) = \\frac{\\text{exits of } X^{d} \\text{ from the infected states}}{X^{d}}\\]`);
      out.tracing.push(`New infections enter ${m("X^{u,\\ell}")} with probability ${m("\\varphi(t)")}. This closure treats the infector's remaining time to detection as memoryless; against the agent simulation it agrees to about 1% on final size for the built-in models.`);
    }
    if (T.backward || T.recursive) {
      out.tracing.push(`${T.backward ? "Backward" : ""}${T.backward && T.recursive ? " and recursive" : T.recursive ? "Recursive" : ""} tracing depend on the whole transmission tree (who infected whom, and when each person was found). No closed set of ODEs describes this, so the system below omits it and the reference curve is the mean of stochastic runs.`);
      out.exact = false;
    }
  }
  if (!(lock || V.enabled || isoOn)) return out;
  // full system
  const stOf = (c) => states.map((s, i) => [s, i]).filter(([s]) => s.c === c);
  const terms = states.map(() => []);
  const add = (i, sign, t, src) => terms[i].push({ sign, t, src: src == null ? -1 : src });
  M.flows.forEach((f) => {
    const base = f.kind === "infection" ? eff(tex(f.text)) : tex(f.text);
    const lin = f.from >= 0 && expanded[f.from] && linearIn(f);
    let parts;
    if (f.from < 0) parts = [[null, base]];
    else if (!expanded[f.from]) { parts = [[null, base]]; add(SYS.idx[f.from]["*"], -1, base); }
    else parts = stOf(f.from).map(([st, i]) => {
      const t = lin ? (f.kind === "infection" ? eff(tex(f.text, { [names[f.from]]: sym(f.from, st) })) : tex(f.text, { [names[f.from]]: sym(f.from, st) })) : `${base}\\,\\frac{${sym(f.from, st)}}{${N(f.from)}}`;
      add(i, -1, t, i); return [st, t, i];
    });
    if (f.to < 0) return;
    if (!expanded[f.to]) { add(SYS.idx[f.to]["*"], +1, base); return; }
    const fromInf = f.from >= 0 && SYS.isInf[f.from];
    for (const [st, t, si] of parts) {
      if (st && st.iso) { add(SYS.idx[f.to].iso, +1, t, si); continue; }
      const det = st ? st.det : "u", link = st ? st.link : "0";
      const links = f.kind === "infection" && SYS.fwd && !(f.from >= 0 && expanded[f.from]) ? [["L", "\\varphi"], ["0", "(1-\\varphi)"]] : [[link, null]];
      let dets;
      if (det === "d") dets = [["d", null]];
      else if (SYS.tested[f.to] && !fromInf && SYS.isoOn) dets = SYS.delay > 0 ? [["d", "p"], ["u", "(1-p)"]] : [["iso", "p"], ["u", "(1-p)"]];
      else dets = [["u", null]];
      for (const [dd, pd] of dets) for (const [ll, pl] of links) {
        const target = dd === "iso" ? SYS.idx[f.to].iso : SYS.dest(f.to, dd, ll, false);
        add(target, +1, `${pd ? pd + "\\," : ""}${pl ? pl + "\\," : ""}${t}`, si);
      }
    }
  });
  if (SYS.isoOn) states.forEach((st, i) => {
    if (st.iso || !expanded[st.c]) return;
    if (st.det === "d" && SYS.delta > 0) { add(i, -1, `\\delta\\,${sym(st.c, st)}`, i); add(SYS.idx[st.c].iso, +1, `\\delta\\,${sym(st.c, st)}`, i); }
    if (st.link === "L") {
      add(i, -1, `(\\delta+\\omega)\\,${sym(st.c, st)}`, i);
      add(SYS.dest(st.c, st.det, "0", false), +1, `\\big((1-q)\\,\\delta+\\omega\\big)\\,${sym(st.c, st)}`, i);
      if (SYS.tau > 0) add(SYS.dest(st.c, st.det, "P", false), +1, `q\\,\\delta\\,${sym(st.c, st)}`, i); else add(SYS.idx[st.c].iso, +1, `q\\,\\delta\\,${sym(st.c, st)}`, i);
    }
    if (st.link === "P" && SYS.tau > 0) { add(i, -1, `\\frac{${sym(st.c, st)}}{\\tau}`, i); add(SYS.idx[st.c].iso, +1, `\\frac{${sym(st.c, st)}}{\\tau}`, i); }
  });
  if (V.enabled) {
    for (const [st, i] of stOf(V.from)) add(i, -1, expanded[V.from] ? `${vacRate}\\,\\frac{${sym(V.from, st)}}{${N(V.from)}}` : vacRate);
    add(expanded[V.to] ? SYS.dest(V.to, "u", "0", false) : SYS.idx[V.to]["*"], +1, vacRate);
  }
  // drop sub-states that can never be occupied (no inflow and empty at the start), and the terms that refer to them
  const init0 = (st) => !expanded[st.c] || st.key === "u0" || st.key === "*" || (SYS.tested[st.c] && (st.key === "d0" || st.iso));
  const dead = new Set();
  for (let changed = true; changed;) {
    changed = false;
    states.forEach((st, i) => {
      if (dead.has(i) || init0(st)) return;
      if (!terms[i].some((x) => x.sign > 0 && !dead.has(x.src))) { dead.add(i); changed = true; }
    });
  }
  states.forEach((st, i) => {
    if (dead.has(i)) return;
    let rhs = "";
    terms[i].filter((x) => !dead.has(x.src)).forEach(({ sign, t }, k) => {
      const neg = t.startsWith("-");
      const body = neg ? t.slice(1) : t;
      const sg = neg ? -sign : sign;
      rhs += k === 0 ? (sg < 0 ? "-" : "") + body : (sg < 0 ? " - " : " + ") + body;
    });
    out.system.push({ lhs: `\\frac{\\mathrm{d}${sym(st.c, st)}}{\\mathrm{d}t}`, rhs: rhs || "0", comp: names[st.c] });
  });
  if (isoOn || lock) {
    const parts = [];
    if (lock) parts.push("multiplied by \\(c(t)\\)");
    if (isoOn) parts.push("evaluated with \\(X \\to X_{\\mathrm{eff}} = X^{u} + X^{d} + (1-\\varepsilon)\\,X^{\\mathrm{iso}}\\) for each tested infectious \\(X\\), also inside totals such as \\(N\\)");
    out.definitions.push(`\\(\\left[\\,\\cdot\\,\\right]_{\\mathrm{eff}}\\): the infection rate ${parts.join(" and ")}.`);
  }
  if (lock) out.definitions.push(`\\[${cDef}\\]`);
  if (isoOn) out.definitions.push(`\\(p = ${num(IV.isolation.detect_prob)},\\; ${deltaTex},\\; \\varepsilon = ${num(IV.isolation.effectiveness)}\\)${SYS.fwd ? `, \\(q = ${num(T.prob)},\\; \\tau = ${num(T.delay)}\\); \\(\\varphi(t)\\) and \\(\\omega(t)\\) as under Contact tracing` : ""}.`);
  return out;
}

// ===========================================================================
// SBML import (e.g. models from the BioModels database) -> model text
// Supports species, parameters (global and local), compartments, reactions with
// kinetic laws, assignment and rate rules, initial assignments, function
// definitions and piecewise expressions. Events and algebraic rules are reported.
// ===========================================================================
function sbmlToModel(xml, opts = {}) {
  const Parser = opts.DOMParser || (typeof DOMParser !== "undefined" ? DOMParser : null);
  if (!Parser) throw new Error("No XML parser available.");
  const doc = new Parser().parseFromString(xml, "application/xml");
  if (doc.getElementsByTagName("parsererror").length) throw new Error("This file is not valid XML.");
  const all = (el, tag) => [...el.getElementsByTagNameNS("*", tag)];
  const kids = (el) => [...el.childNodes].filter((n) => n.nodeType === 1);
  const model = all(doc, "model")[0];
  if (!model) {
    // BioModels offers its catalogue entry (metadata) as XML too; recognise it and point to the SBML file
    const root = doc.documentElement, txt = (tag) => { const e = root.getElementsByTagName(tag)[0]; return e ? e.textContent.trim() : ""; };
    const id = txt("publicationId") || txt("submissionId");
    if (root && root.nodeName === "Model" && id) {
      const mainName = (() => { const m = root.getElementsByTagName("main"); for (const e of m) { const n = e.getElementsByTagName("name")[0]; if (n && /\.xml$/i.test(n.textContent)) return n.textContent.trim(); } return ""; })();
      throw new Error(`This is the BioModels catalogue entry for ${id} (title, authors, list of files), not the model itself. ` +
        `Download the SBML file${mainName ? ` "${mainName}"` : ""} instead: on https://www.ebi.ac.uk/biomodels/${id} open the Files tab and download the main file` +
        (mainName ? `, or go directly to https://www.ebi.ac.uk/biomodels/model/download/${id}?filename=${encodeURIComponent(mainName)}` : "") + ".");
    }
    throw new Error("No <model> element found: this does not look like an SBML file (it should start with <sbml ...> and contain <model>).");
  }
  const warnings = [];
  const reserved = new Set(["t", "dt", "pi", "compartments", ...Object.keys(EXPR_FUNCS)]);
  const used = new Map();
  const safe = (id) => {
    if (used.has(id)) return used.get(id);
    let s = String(id).replace(/[^A-Za-z0-9_]/g, "_");
    if (!/^[A-Za-z]/.test(s)) s = "x_" + s;
    if (reserved.has(s)) s = s + "_";
    while ([...used.values()].includes(s)) s = s + "_";
    used.set(id, s); return s;
  };
  const num = (v, d = 0) => { const x = parseFloat(v); return isFinite(x) ? x : d; };
  // function definitions
  const funcs = {};
  for (const fd of all(model, "functionDefinition")) {
    const lam = all(fd, "lambda")[0]; if (!lam) continue;
    const bv = kids(lam).filter((k) => k.localName === "bvar").map((b) => all(b, "ci")[0].textContent.trim());
    const body = kids(lam).filter((k) => k.localName !== "bvar")[0];
    funcs[fd.getAttribute("id")] = { args: bv, body };
  }
  // MathML -> expression text
  function mm(el, env = {}) {
    if (!el) return "0";
    const tag = el.localName;
    if (tag === "math") return mm(kids(el)[0], env);
    if (tag === "cn") {
      const type = el.getAttribute("type");
      const parts = el.textContent.split(/\s+/).filter(Boolean);
      const seps = all(el, "sep");
      if (type === "e-notation" && seps.length) { const [m, e] = [...el.childNodes].filter((n) => n.nodeType === 3).map((n) => n.textContent.trim()); return `(${m}*10^(${e}))`; }
      if (type === "rational" && seps.length) { const [a, b] = [...el.childNodes].filter((n) => n.nodeType === 3).map((n) => n.textContent.trim()); return `(${a}/${b})`; }
      return `(${parts.join("")})`;
    }
    if (tag === "ci") { const id = el.textContent.trim(); return env[id] != null ? `(${env[id]})` : safe(id); }
    if (tag === "csymbol") { const u = el.getAttribute("definitionURL") || ""; if (/time$/.test(u)) return "t"; warnings.push(`Unsupported symbol ${u}; replaced by 0.`); return "0"; }
    if (tag === "true") return "1"; if (tag === "false") return "0";
    if (tag === "pi") return "pi"; if (tag === "exponentiale") return "exp(1)";
    if (tag === "infinity") { warnings.push("Infinity replaced by 1e300."); return "1e300"; }
    if (tag === "piecewise") {
      const pieces = kids(el).filter((k) => k.localName === "piece"), other = kids(el).find((k) => k.localName === "otherwise");
      let acc = other ? mm(kids(other)[0], env) : "0";
      for (let i = pieces.length - 1; i >= 0; i--) { const [v, c] = kids(pieces[i]); acc = `ifelse(${cond(c, env)}, ${mm(v, env)}, ${acc})`; }
      return acc;
    }
    if (tag === "apply") {
      const [op, ...args] = kids(el);
      const a = (i) => mm(args[i], env), A = () => args.filter((x) => !["logbase", "degree"].includes(x.localName)).map((x) => mm(x, env));
      switch (op.localName) {
        case "plus": return `(${A().join(" + ")})`;
        case "minus": return args.length === 1 ? `(-${a(0)})` : `(${a(0)} - ${a(1)})`;
        case "times": return `(${A().join("*")})`;
        case "divide": return `(${a(0)}/${a(1)})`;
        case "power": return `(${a(0)}^${a(1)})`;
        case "exp": return `exp(${a(0)})`;
        case "ln": return `log(${a(0)})`;
        case "log": { const lb = args.find((x) => x.localName === "logbase"); const v = A()[0]; return lb ? `(log(${v})/log(${mm(kids(lb)[0], env)}))` : `(log(${v})/log(10))`; }
        case "root": { const dg = args.find((x) => x.localName === "degree"); const v = A()[0]; return dg ? `(${v})^(1/${mm(kids(dg)[0], env)})` : `sqrt(${v})`; }
        case "abs": case "floor": case "sin": case "cos": case "tan": return `${op.localName}(${a(0)})`;
        case "ceiling": return `ceil(${a(0)})`;
        case "min": case "max": return A().reduce((x, y) => `${op.localName}(${x}, ${y})`);
        case "ci": {
          const fid = op.textContent.trim(), f = funcs[fid];
          if (!f) { warnings.push(`Unknown function ${fid}; replaced by 0.`); return "0"; }
          const env2 = Object.assign({}, env); f.args.forEach((b, i) => (env2[b] = a(i)));
          return `(${mm(f.body, env2)})`;
        }
        default: if (["gt", "lt", "geq", "leq", "and", "or", "not", "eq", "neq"].includes(op.localName)) return `ifelse(${cond(el, env)}, 1, 0)`;
          warnings.push(`Unsupported MathML operator <${op.localName}>; replaced by 0.`); return "0";
      }
    }
    warnings.push(`Unsupported MathML element <${tag}>; replaced by 0.`); return "0";
  }
  // conditions as expressions that are > 0 when true
  function cond(el, env) {
    if (el.localName !== "apply") return mm(el, env);
    const [op, ...args] = kids(el), a = (i) => mm(args[i], env), eps = "1e-12";
    switch (op.localName) {
      case "gt": return `(${a(0)} - ${a(1)})`;
      case "geq": return `(${a(0)} - ${a(1)} + ${eps})`;
      case "lt": return `(${a(1)} - ${a(0)})`;
      case "leq": return `(${a(1)} - ${a(0)} + ${eps})`;
      case "and": return args.map((x) => cond(x, env)).reduce((x, y) => `min(${x}, ${y})`);
      case "or": return args.map((x) => cond(x, env)).reduce((x, y) => `max(${x}, ${y})`);
      case "not": return `(-${cond(args[0], env)})`;
      default: warnings.push(`Condition <${op.localName}> approximated.`); return mm(el, env);
    }
  }
  const evalConst = (text, vals) => { try { const f = compileExpr(parseExpression(text), (n) => (n in vals ? { kind: "c", v: vals[n] } : n === "t" ? { kind: "c", v: 0 } : n === "pi" ? { kind: "c", v: Math.PI } : { kind: "c", v: NaN })); return f(); } catch (e) { return NaN; } };
  // compartments, species, parameters
  const compSize = {};
  for (const c of all(model, "compartment")) { compSize[c.getAttribute("id")] = num(c.getAttribute("size") ?? c.getAttribute("volume"), 1); }
  if (Object.values(compSize).some((v) => v !== 1)) warnings.push("A compartment has size other than 1; species values are read as amounts.");
  const species = all(model, "species").map((sp) => ({ id: sp.getAttribute("id"), name: sp.getAttribute("name") || "", boundary: sp.getAttribute("boundaryCondition") === "true", constant: sp.getAttribute("constant") === "true",
    init: sp.hasAttribute("initialAmount") ? num(sp.getAttribute("initialAmount")) : num(sp.getAttribute("initialConcentration")) * (compSize[sp.getAttribute("compartment")] ?? 1) }));
  const params = [];
  const top = all(model, "listOfParameters").find((l) => l.parentNode === model);
  for (const p of top ? kids(top) : []) params.push({ id: p.getAttribute("id"), name: p.getAttribute("name") || "", value: num(p.getAttribute("value"), NaN), constant: p.getAttribute("constant") !== "false" });
  for (const c of all(model, "compartment")) params.push({ id: c.getAttribute("id"), name: "compartment size", value: compSize[c.getAttribute("id")], constant: true, isComp: true });
  // rules and initial assignments
  const assign = {}, rate = {};
  for (const r of all(model, "assignmentRule")) assign[r.getAttribute("variable")] = mm(all(r, "math")[0]);
  for (const r of all(model, "rateRule")) rate[r.getAttribute("variable")] = mm(all(r, "math")[0]);
  if (all(model, "algebraicRule").length) warnings.push(`${all(model, "algebraicRule").length} algebraic rule(s) ignored.`);
  if (all(model, "event").length) warnings.push(`${all(model, "event").length} event(s) ignored (discrete changes are not imported; add them as interventions).`);
  const initAssign = {};
  for (const ia of all(model, "initialAssignment")) initAssign[ia.getAttribute("symbol")] = mm(all(ia, "math")[0]);
  // parameter values incl. initial assignments
  const vals = {};
  for (const p of params) if (isFinite(p.value)) vals[safe(p.id)] = p.value;
  for (const sp of species) vals[safe(sp.id)] = sp.init;
  for (const [sym, text] of Object.entries(initAssign)) { const v = evalConst(text, vals); if (isFinite(v)) { vals[safe(sym)] = v; const p = params.find((x) => x.id === sym); if (p) p.value = v; const s2 = species.find((x) => x.id === sym); if (s2) s2.init = v; } else warnings.push(`Initial assignment for ${sym} could not be evaluated.`); }
  // reactions -> net stoichiometry x rate
  const reactions = all(model, "reaction").map((r) => {
    const rid = r.getAttribute("id");
    const kl = all(r, "kineticLaw")[0];
    const env = {};
    if (kl) for (const lp of [...all(kl, "localParameter"), ...all(kl, "parameter")]) { const nm = safe(`${rid}_${lp.getAttribute("id")}`); params.push({ id: `${rid}_${lp.getAttribute("id")}`, name: `local to ${rid}`, value: num(lp.getAttribute("value"), NaN), constant: true }); vals[nm] = num(lp.getAttribute("value"), NaN); env[lp.getAttribute("id")] = nm; }
    const rateText = kl ? mm(all(kl, "math")[0], env) : "0";
    const net = {};
    const refs = (listName, sign) => { const l = all(r, listName)[0]; if (!l) return; for (const sr of all(l, "speciesReference")) { const st = num(sr.getAttribute("stoichiometry"), 1); net[sr.getAttribute("species")] = (net[sr.getAttribute("species")] || 0) + sign * st; } };
    refs("listOfReactants", -1); refs("listOfProducts", +1);
    if (r.getAttribute("reversible") === "true") warnings.push(`Reaction ${rid} is marked reversible; its kinetic law is used as the net rate.`);
    return { id: rid, rate: rateText, net };
  });
  // state species: not boundary, not constant, changed by reactions or rate rules
  let state = species.filter((sp) => !sp.boundary && !sp.constant && (reactions.some((r) => r.net[sp.id]) || rate[sp.id]) && !assign[sp.id]);
  // drop pure counters (only ever produced, alongside a balanced transfer), e.g. cumulative cases
  const counters = state.filter((sp) => !rate[sp.id] && reactions.every((r) => !(r.net[sp.id] < 0)) && reactions.filter((r) => r.net[sp.id] > 0).every((r) => Object.entries(r.net).some(([k, v]) => k !== sp.id && v > 0) && Object.values(r.net).some((v) => v < 0)));
  if (counters.length) { warnings.push(`Counter variable(s) ${counters.map((c) => c.id).join(", ")} removed (they only accumulate events; the simulator reports incidence itself).`); state = state.filter((sp) => !counters.includes(sp)); }
  const stateIds = new Set(state.map((s2) => s2.id));
  // non-state species become constants or derived quantities
  for (const sp of species) if (!stateIds.has(sp.id) && !counters.includes(sp) && !assign[sp.id]) params.push({ id: sp.id, name: sp.name || "species held constant", value: sp.init, constant: true });
  for (const sp of counters) params.push({ id: sp.id, name: "removed counter", value: 0, constant: true, unused: true });
  // build text
  const L = [];
  const title = model.getAttribute("name") || model.getAttribute("id") || "SBML model";
  L.push(`# Imported from SBML: ${title}`);
  if (opts.source) L.push(`# Source: ${opts.source}`);
  L.push("# Check units and time scale against the original publication.");
  const declared = new Set();
  const bodyText = [...reactions.map((r) => r.rate), ...Object.values(assign), ...Object.values(rate)].join(" ");
  for (const p of params) {
    if (p.unused || assign[p.id] || rate[p.id] || declared.has(safe(p.id))) continue;
    if (p.isComp && !new RegExp(`\\b${safe(p.id)}\\b`).test(bodyText)) continue;
    if (!isFinite(p.value)) { warnings.push(`Parameter ${p.id} has no value; set to 0.`); p.value = 0; }
    declared.add(safe(p.id));
    L.push(`${safe(p.id)} = ${+p.value.toPrecision(10)}${p.name && p.name !== p.id ? "   # " + p.name : ""}`);
  }
  for (const p of params) if (rate[p.id] && !stateIds.has(p.id)) warnings.push(`Rate rule on parameter ${p.id} ignored (not a population compartment).`);
  // assignment rules in dependency order
  const derivedIds = Object.keys(assign).filter((v) => !stateIds.has(v));
  const ordered = [], seen = new Set();
  const deps = (v) => derivedIds.filter((d) => d !== v && new RegExp(`\\b${safe(d)}\\b`).test(assign[v]));
  const visit = (v, stack = new Set()) => { if (seen.has(v)) return; if (stack.has(v)) { warnings.push(`Circular assignment rules involving ${v}.`); return; } stack.add(v); deps(v).forEach((d) => visit(d, stack)); seen.add(v); ordered.push(v); };
  derivedIds.forEach((v) => visit(v));
  if (ordered.length) L.push("");
  for (const v of ordered) L.push(`${safe(v)} = ${assign[v]}`);
  L.push("");
  for (const sp of state) {
    const terms = [];
    for (const r of reactions) { const n = r.net[sp.id]; if (!n) continue; terms.push(`${n < 0 ? "-" : "+"} ${Math.abs(n) === 1 ? "" : Math.abs(n) + "*"}${r.rate}`); }
    if (rate[sp.id]) terms.push(`+ ${rate[sp.id]}`);
    L.push(`d${safe(sp.id)}/dt = ${terms.join(" ").replace(/^\+ /, "") || "0"}`);
  }
  // initial conditions in the model's own units (fractions or absolute numbers). Kermack simulates them at a
  // suggested population size and rescales every rate (system-size scaling), so the ODE limit is unchanged.
  const initial = {}; let sum = 0;
  for (const sp of state) { const v = Math.max(0, +sp.init || 0); initial[safe(sp.id)] = v; sum += v; }
  if (sum > 0 && Math.abs(sum - Math.round(sum)) > 1e-9 || sum <= 2) warnings.push(`Initial values add up to ${+sum.toPrecision(4)} in the model's units. The simulator runs the model with whole individuals at a suggested population size and rescales the rates (system-size scaling), so the simulation keeps the dynamics of the original equations.`);
  return { name: title, text: L.join("\n"), initial, refPop: sum, warnings };
}

// ---------------------------------------------------------------------------
// Default population size: large enough that one stochastic run follows the ODE closely.
// Relative fluctuations in a compartment scale like 1/sqrt(count), and early extinction
// and timing jitter depend on the number of initially infected. Using the ODE at the
// model's reference population we require
//   * every compartment that reaches at least 0.5% of the population to peak at >= 800
//     individuals (fluctuations about 3.5%),
//   * at least 40 initially infected individuals (extinction probability about R0^-40),
//   * at least 4,000 individuals per compartment,
// and round up to a convenient size between 10,000 and 100,000.
// ---------------------------------------------------------------------------
function suggestPopulation(M, init, opts = {}) {
  const names = M.compartments, C = names.length;
  const x0 = names.map((c) => +init[c] || 0), Nref = x0.reduce((a, b) => a + b, 0);
  const lo = opts.min || 10000, hi = opts.max || 500000;
  const nice = [10000, 15000, 20000, 25000, 30000, 40000, 50000, 60000, 75000, 100000, 150000, 200000, 300000, 400000, 500000];
  const roundUp = (v) => nice.find((n) => n >= v) || hi;
  if (!(Nref > 0)) return { N: lo, reasons: ["no initial population"] };
  const reasons = [];
  let need = Math.max(lo, 4000 * C), troughFrac = null;
  if (4000 * C > lo) reasons.push(`${C} compartments`);
  const infd = new Set(M.infectedDefault);
  const seed = x0.reduce((s, v, i) => s + (infd.has(i) ? v : 0), 0) / Nref;
  if (seed > 0) { const n2 = 40 / seed; if (n2 > need) { need = n2; reasons.push("few initially infected"); } }
  try {
    const tmax = opts.tmax || 200;
    const sc = { version: 2, model_text: "", population: { initial_size: Nref, capacity: Nref }, initial: Object.fromEntries(names.map((c, i) => [c, x0[i]])),
      stopping: { t_max: tmax, stop_when_no_infected: false }, output_interval: Math.max(tmax / 400, 1e-3), system_scale: 1 };
    const o = solveODE(sc, M);
    for (let c = 0; c < C; c++) {
      let pk = 0; for (const row of o.x) { const tot = row.reduce((a, b) => a + b, 0) || Nref; pk = Math.max(pk, row[c] / tot); }
      if (pk >= 0.005) { const n1 = 800 / pk; if (n1 > need) { need = n1; reasons.push(`${names[c]} peaks at ${(100 * pk).toFixed(1)}%`); } }
    }
    // endemic dynamics: the infected must not get so few in the troughs that the infection fades out by chance
    const infFrac = o.x.map((row) => { const tot = row.reduce((a, b) => a + b, 0) || Nref; let s = 0; for (const i of M.infectedDefault) s += row[i]; return s / tot; });
    let pkI = 0, kPk = 0; infFrac.forEach((v, k) => { if (v > pkI) { pkI = v; kPk = k; } });
    const tail = infFrac.slice(kPk), endFrac = infFrac[infFrac.length - 1];
    let kTr = 0; tail.forEach((v, k) => { if (v < tail[kTr]) kTr = k; });
    const resurges = tail.length > 5 && Math.max(...tail.slice(kTr)) > 10 * tail[kTr];
    if ((endFrac > 1e-4 || resurges) && tail.length > 5) {
      const trough = Math.min(...tail);
      // aim for 500 infected in the deepest trough; if even the largest size cannot avoid fade-out, do not inflate the population for it
      if (trough > 0) {
        const n3 = Math.min(500 / trough, 50 / trough <= hi ? hi : 0);
        if (n3 > need) { need = n3; reasons.push(`endemic: infected fall to ${(100 * trough).toPrecision(2)}% in the troughs`); }
      }
      troughFrac = trough;
    }
  } catch (e) { reasons.push("ODE check skipped"); }
  const N = Math.min(hi, Math.max(lo, roundUp(need)));
  // expected number infected in the deepest trough at this size: below ~50 the infection fades out by chance
  const troughCount = troughFrac != null ? troughFrac * N : null;
  return { N, Nref, reasons: [...new Set(reasons)], capped: need > hi, troughCount, fadeout: troughCount != null && troughCount < 50 };
}

// initially infected used when a model is loaded: enough that early extinction is negligible
// and the random delay of the take-off is small
function minSeeds(N) { return Math.max(40, Math.round(0.001 * N)); }
// The deterministic limit holds up to a random time shift of the take-off (the early phase is a
// branching process). Estimate the shift as the difference in the time at which cumulative
// infections (or, without infection flows, the total change) first reach 2% of the population.
function takeoffShift(ode, series, M, N) {
  const thr = 0.02 * N;
  const tOf = (ts, cum) => { for (let k = 1; k < cum.length; k++) if (cum[k] >= thr) { const a = cum[k - 1], b = cum[k]; return ts[k - 1] + (ts[k] - ts[k - 1]) * (b > a ? (thr - a) / (b - a) : 0); } return null; };
  const odeCum = []; let c = 0; for (let k = 0; k < ode.inc.length; k++) { c += ode.inc[k] || 0; odeCum.push(c); }
  const t1 = tOf(ode.t, odeCum), t2 = tOf(series.t, series.cum);
  return t1 != null && t2 != null ? t2 - t1 : 0;
}
// the ODE solution moved by s in time (values before the start held at the initial state)
function shiftSeries(ode, s) {
  if (!s) return ode;
  const t = ode.t, n = t.length, at = (tt, arr) => {
    if (tt <= t[0]) return arr[0]; if (tt >= t[n - 1]) return arr[n - 1];
    let lo = 0, hi = n - 1; while (hi - lo > 1) { const m = (lo + hi) >> 1; if (t[m] <= tt) lo = m; else hi = m; }
    const w = (tt - t[lo]) / (t[hi] - t[lo]), A = arr[lo], B = arr[hi];
    return Array.isArray(A) ? A.map((v, i) => v + w * (B[i] - v)) : A + w * (B - A);
  };
  const x = t.map((tt) => at(tt - s, ode.x));
  // incidence per output interval: shift the cumulative curve and difference it
  const cum = []; let c = 0; for (const v of ode.inc) { c += v || 0; cum.push(c); }
  const cs = t.map((tt) => at(tt - s, cum));
  const inc = cs.map((v, k) => (k ? v - cs[k - 1] : 0));
  return Object.assign({}, ode, { x, inc, shift: s });
}
