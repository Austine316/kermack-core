// kermack-core: entry point for Node.js.
//
// The sources in src/ are plain scripts that share one scope, so that the same files run
// unchanged in the browser (concatenated into the page) and here. This loader evaluates
// them in a single VM context and exports the public functions.
//
//   const K = require("kermack-core");
//   const M = K.buildModel("beta = 0.3\ngamma = 0.1\nN = S + I + R\ndS/dt = -beta*S*I/N\ndI/dt = beta*S*I/N - gamma*I\ndR/dt = gamma*I");
"use strict";
const fs = require("fs"), path = require("path"), vm = require("vm");

const FILES = ["model.js", "engine.js", "analysis.js", "library.js", "network.js", "generative.js", "templates.js"];
const EXPORTS = [
  // model language
  "buildModel", "populationsOf", "modelLatex", "texName", "toLatex", "toPython", "toR",
  // simulation
  "createEngine", "solveODE", "validateScenario", "makeRng", "withScale", "isScaleFree",
  "suggestPopulation", "minSeeds", "takeoffShift", "shiftSeries", "adjustedODE",
  // networks
  "buildNetwork", "networkStats", "makeEngine", "createNetEngine", "solvePairwise", "solveEBCM", "ebcmEligible", "NET_TYPES", "DEG_DISTS",
  // analysis and inference
  "computeR0", "fitMLE", "abcDraw", "abcSummarise", "prccSteps", "sensitivitySteps", "structuralDiff", "odeSummary", "modelFeatures",
  "parseCSV", "seriesFromRows", "seriesFromColumns", "autoMapColumns", "delayPmf", "gammaP", "expectedFromDaily",
  // SBML
  "sbmlToModel",
  // generative models
  "loadDiffusionModel", "denoise", "sampleDiffusion", "curveStats", "ksStat", "quantileOf",
  // model collections
  "LIBRARY", "LIB_CATEGORIES", "TEMPLATES", "relatedLiterature", "modelSearchQuery",
];

const code = FILES.map((f) => fs.readFileSync(path.join(__dirname, "src", f), "utf8")).join("\n")
  .replace(/if \(typeof module[^\n]*\n/g, "");
const ctx = { Buffer, atob: (s) => Buffer.from(s, "base64").toString("binary"), console };
vm.createContext(ctx);
vm.runInContext(`${code}\n;this.__api = { ${EXPORTS.join(", ")} };`, ctx, { filename: "kermack-core" });

module.exports = ctx.__api;
