// Runs every test file in this folder and reports which ones fail.
const { spawnSync } = require("child_process");
const fs = require("fs"), path = require("path");
const files = fs.readdirSync(__dirname).filter((f) => /^test_.*\.js$/.test(f)).sort();
let failed = [];
for (const f of files) {
  const t0 = Date.now();
  const r = spawnSync(process.execPath, [path.join(__dirname, f)], { encoding: "utf8" });
  const ok = r.status === 0;
  console.log(`${ok ? "pass" : "FAIL"}  ${f.padEnd(28)} ${((Date.now() - t0) / 1000).toFixed(1)} s`);
  if (!ok) { failed.push(f); console.log((r.stdout || "").split("\n").slice(-15).join("\n"), r.stderr); }
}
console.log(failed.length ? `\n${failed.length} of ${files.length} test files failed` : `\nall ${files.length} test files passed`);
process.exit(failed.length ? 1 : 0);
