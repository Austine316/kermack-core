// Robustness: every library model and template, at its suggested population and with
// system-size scaling, must follow its ODE closely in a single stochastic run
// (within 5% of N after aligning the take-off). Fade-out and importation cases are reported.
const { runValidation } = require("../reproduce/validation.js");
let fail = 0;
for (const r of runValidation(1)) {
  const ok = r.deviation < 0.05 || r.note;
  if (!ok) fail++;
  console.log(`${!ok ? "FAIL" : r.deviation < 0.05 ? "ok  " : "info"} ${r.id.padEnd(24)} N=${String(r.N).padStart(6)} scale ${r.scale.toPrecision(3).padEnd(5)} shift ${r.shift.toFixed(2).padStart(6)}  max deviation ${(100 * r.deviation).toFixed(2)}% of N (${r.where})${r.note ? " [" + r.note + "]" : ""}`);
}
if (fail) { console.log(fail + " models deviate by more than 5% of N"); process.exit(1); }
