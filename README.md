# kermack-core

Write a compartmental epidemic model as ODEs (or flows) and simulate the corresponding
individual-based stochastic process exactly, under homogeneous mixing or on contact networks.
This is the computational core of [Kermack](https://www.kermack.org), an open platform for
epidemic modelling; the same source files run in the browser there and in Node.js here.

```text
beta = 0.3
gamma = 0.1
N = S + I + R
dS/dt = -beta*S*I/N
dI/dt =  beta*S*I/N - gamma*I
dR/dt =  gamma*I
```

From this text the library derives the individual-level transitions (S → I at rate βSI/N,
I → R at rate γI), the Markov jump process whose large-population limit is the ODE (Kurtz),
the basic reproduction number from the next-generation matrix, and a deterministic reference.

## What it does

- **Model language.** Parameters, derived quantities (may depend on time `t`), equations or flows
  (`S -> E : beta*S*I/N`, `-> S : mu*N`, `I -> : mu*I`). Terms are matched across equations to
  give individual-level flows. Expressions are parsed, never evaluated as code.
- **Exact stochastic simulation** (Gillespie direct method) with individual identities and a full
  event log (who infected whom, when). Interventions: detection and isolation, forward and backward
  contact tracing, vaccination capacity, threshold lockdowns. Observation model with reporting
  probability and delays.
- **System-size scaling.** Models written in fractions or absolute numbers are simulated with any
  number of individuals by the density-dependent rescaling r_f(x) = f·r(x/f), f = N/N_ref, so the
  simulation keeps the dynamics of the written ODE (`withScale`, `isScaleFree`).
- **Population sizing.** `suggestPopulation` chooses N from the ODE solution (peaks, initial
  infected, troughs of endemic dynamics) and flags expected fade-out.
- **Take-off alignment.** `takeoffShift` and `shiftSeries` remove the random delay of the early
  branching phase when a single run is compared with the ODE.
- **Contact networks.** Configuration model (Poisson, negative binomial, binomial, power law),
  lattices, small-world, spatial, preferential attachment and branching trees, with per-contact
  rates matched to the mean field. Deterministic references: edge-based compartmental model
  (Miller, Slim and Volz 2012) and a pairwise model with clustering closure.
- **Inference and analysis.** Maximum likelihood (Poisson or negative binomial) with Wald intervals,
  ABC rejection, LHS-PRCC global sensitivity, elasticities, structural comparison of models.
- **SBML import** (`sbmlToModel`) for models from BioModels and COPASI.
- **Generative model.** A score-based diffusion model of COVID-19 incidence curves (JHU CSSE data):
  sampler in `src/generative.js`, training and evaluation scripts in `generative/`.
- **Model collections.** 31 published models with sources (`LIBRARY`) and 11 teaching templates
  (`TEMPLATES`).

## Install and run

Requires Node.js 18 or later. There are no runtime dependencies; `npm install` only adds an XML
parser used by the SBML tests.

```bash
npm install
npm test              # 11 test files, about 4 minutes
npm run example       # examples/sir.js
npm run reproduce     # every number and table of the paper, written to reproduce/results/
```

## Use

```js
const K = require("kermack-core");      // or require("./index.js") from a clone

const M = K.buildModel(text);           // flows, parameters, compartments, errors
const sug = K.suggestPopulation(M, { S: 0.999, I: 0.001, R: 0 }, { tmax: 160 });

const scenario = {
  version: 2, model_text: text,
  population: { initial_size: sug.N, capacity: sug.N },
  initial: { S: sug.N - 40, I: 40, R: 0 },
  stopping: { t_max: 160, stop_when_no_infected: false },
  output_interval: 1, seed: 42,
  system_scale: K.isScaleFree(M, [0.999, 0.001, 0]) ? 1 : sug.N / sug.Nref,
};
const ode = K.solveODE(scenario, M);                  // deterministic reference
const run = K.makeEngine(scenario);                   // stochastic, individual-based
run.advance(Infinity, 1e13);                          // run to t_max
// run.series: { t, counts, inc, cum }; run.eventCSV(): event log (who infected whom, when)
```

A contact network is added with `scenario.contact`, for example
`{ type: "random", degree: { dist: "negbin", mean: 6, r: 1 } }`; `makeEngine` then simulates on the
network. See `tests/test_network.js` for all structures and the network ODE references.

## Reproducing the paper

`npm run reproduce` writes to `reproduce/results/`:

| File | Content |
|---|---|
| `validation.csv`, `table_validation.tex` | single-run deviation from the ODE for all 42 models (Table S1) |
| `summary.json` | the summary numbers quoted in the text |
| `network.txt`, `ode_interventions.txt`, `sbml.txt` | network, intervention and SBML checks |
| `table_generative.tex` | evaluation of the generative model on held-out regions (Table 1) |

Simulations use fixed seeds, so the results are identical on every machine with the same Node.js
major version. Retraining the generative model is described in `generative/README.md`.

## Layout

```text
index.js        Node entry point (loads src/ into one scope, exports the API)
src/            model language, engine, networks, analysis and SBML, library, generative sampler
tests/          automated tests (npm test)
reproduce/      scripts that regenerate the results of the paper
examples/       small runnable examples
generative/     training and evaluation of the generative model, and the trained model
```

## Development tools

kermack-core was designed and developed by Augustine Okolie. AI assistants were used only minimally, and only for limited parts of the implementation, testing and documentation of the AI embedded in the platform. That embedded AI is implemented as follows: it reads uploaded documents and extracts their core epidemic model, with every parameter marked as stated in the document or illustrative. Kermack AI also analyses scenario descriptions, interpreting a situation written in natural language and assembling the corresponding simulation from validated building blocks: people, places, contacts and disease parameters. It then hands the assembled simulation to the simulation engine. All methods were specified and checked by the author, and the behaviour of the code is verified by the automated tests and reproduction scripts in this repository.

## Citation

Please cite the paper (reference to be added on publication) and this software; see
`CITATION.cff`. When you use a model from the library, please also cite its original source,
listed with each model in `src/library.js`.

## Licence

MIT, see `LICENSE`. The generative model is trained on the COVID-19 Data Repository by the
Center for Systems Science and Engineering at Johns Hopkins University (CC BY 4.0).
