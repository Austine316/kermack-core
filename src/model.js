// ---------------------------------------------------------------------------
// Model language.
//   Parameters:  beta = 0.3
//   Derived:     N = S + E + I + R          (any expression; may use t)
//   Equations:   dS/dt = -beta*S*I/N + omega*R
//   or flows:    S -> E : beta*S*I/N        (-> S : entry,  I -> : exit)
// Equations are turned into individual-level flows: a term that appears with
// a minus sign in dX/dt and (proportionally) with a plus sign in dY/dt is the
// flow X -> Y. Unmatched negative terms are exits, unmatched positive terms
// entries. The flows define a Markov jump process whose mean-field limit is
// exactly the ODE that was written (Kurtz).
// No eval: expressions are parsed and compiled to closures.
// ---------------------------------------------------------------------------

const EXPR_FUNCS = {
  exp: Math.exp, log: Math.log, ln: Math.log, sqrt: Math.sqrt, abs: Math.abs,
  sin: Math.sin, cos: Math.cos, tan: Math.tan, min: Math.min, max: Math.max,
  pow: Math.pow, floor: Math.floor, ceil: Math.ceil,
  step: (x) => (x >= 0 ? 1 : 0),            // Heaviside: step(t - 30) switches on at day 30
  ifelse: (c, a, b) => (c > 0 ? a : b),
};
const EXPR_CONSTS = { pi: Math.PI };
const RESERVED = new Set(["t", "dt", ...Object.keys(EXPR_FUNCS), ...Object.keys(EXPR_CONSTS)]);

class ModelError extends Error {}

function tokenize(src) {
  const toks = [];
  const re = /\s*(?:((?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)|([A-Za-z_][A-Za-z0-9_]*)|(\*\*|[-+*/^(),]))/y;
  let i = 0;
  while (i < src.length) {
    if (/^\s*$/.test(src.slice(i))) break;
    re.lastIndex = i;
    const m = re.exec(src);
    if (!m) throw new ModelError(`unexpected character "${src.slice(i).trim()[0]}"`);
    if (m[1] !== undefined) toks.push({ k: "num", v: parseFloat(m[1]) });
    else if (m[2] !== undefined) toks.push({ k: "id", v: m[2] });
    else toks.push({ k: "op", v: m[3] === "**" ? "^" : m[3] });
    i = re.lastIndex;
  }
  return toks;
}

function parseExpression(src) {
  const toks = tokenize(src);
  let p = 0;
  const peek = () => toks[p], isOp = (v) => toks[p] && toks[p].k === "op" && toks[p].v === v;
  function add() {
    let a = mul();
    while (isOp("+") || isOp("-")) { const op = toks[p++].v; a = { k: "bin", op, a, b: mul() }; }
    return a;
  }
  function mul() {
    let a = unary();
    while (isOp("*") || isOp("/")) { const op = toks[p++].v; a = { k: "bin", op, a, b: unary() }; }
    if (peek() && (peek().k === "id" || peek().k === "num" || isOp("("))) throw new ModelError("missing operator (write 2*S, not 2S)");
    return a;
  }
  function unary() {
    if (isOp("-")) { p++; return { k: "neg", a: unary() }; }
    if (isOp("+")) { p++; return unary(); }
    return pow();
  }
  function pow() {
    const base = primary();
    if (isOp("^")) { p++; return { k: "bin", op: "^", a: base, b: unary() }; }
    return base;
  }
  function primary() {
    const t = toks[p];
    if (!t) throw new ModelError("expression ends too early");
    if (t.k === "num") { p++; return { k: "num", v: t.v }; }
    if (t.k === "id") {
      p++;
      if (isOp("(")) {
        p++;
        if (!EXPR_FUNCS[t.v]) throw new ModelError(`unknown function "${t.v}"`);
        const args = [];
        if (!isOp(")")) { args.push(add()); while (isOp(",")) { p++; args.push(add()); } }
        if (!isOp(")")) throw new ModelError(`missing ")" after arguments of ${t.v}`);
        p++;
        return { k: "call", f: t.v, args };
      }
      return { k: "id", n: t.v };
    }
    if (isOp("(")) {
      p++; const e = add();
      if (!isOp(")")) throw new ModelError('missing ")"');
      p++; return e;
    }
    throw new ModelError(`unexpected "${t.v}"`);
  }
  const e = add();
  if (p < toks.length) throw new ModelError(`unexpected "${toks[p].v}"`);
  return e;
}

const PREC = { "+": 1, "-": 1, "*": 2, "/": 2, "^": 4 };
function exprToText(n, parentPrec = 0, right = false) {
  let s, prec;
  switch (n.k) {
    case "num": return String(n.v);
    case "id": return n.n;
    case "call": return `${n.f}(${n.args.map((a) => exprToText(a)).join(", ")})`;
    case "neg": prec = 3; s = "-" + exprToText(n.a, 3); break;
    case "bin":
      prec = PREC[n.op];
      s = exprToText(n.a, prec, false) + (n.op === "*" || n.op === "/" || n.op === "^" ? n.op : ` ${n.op} `) + exprToText(n.b, prec, true);
      break;
  }
  const need = prec < parentPrec || (right && prec === parentPrec && (n.op === "-" || n.op === "/" || n.op === "+" || n.op === "*") && parentPrec !== 4);
  return need ? `(${s})` : s;
}

function identifiers(n, out = new Set()) {
  if (n.k === "id") out.add(n.n);
  else if (n.k === "neg") identifiers(n.a, out);
  else if (n.k === "bin") { identifiers(n.a, out); identifiers(n.b, out); }
  else if (n.k === "call") n.args.forEach((a) => identifiers(a, out));
  return out;
}

// compile to a closure (x: compartment counts, p: parameters, d: derived values, t: time)
function compileExpr(n, resolve) {
  switch (n.k) {
    case "num": { const v = n.v; return () => v; }
    case "id": {
      const r = resolve(n.n);
      if (r.kind === "x") { const i = r.i; return (x) => x[i]; }
      if (r.kind === "p") { const i = r.i; return (x, p) => p[i]; }
      if (r.kind === "d") { const i = r.i; return (x, p, d) => d[i]; }
      if (r.kind === "t") return (x, p, d, t) => t;
      const v = r.v; return () => v;
    }
    case "neg": { const a = compileExpr(n.a, resolve); return (x, p, d, t) => -a(x, p, d, t); }
    case "call": {
      const f = EXPR_FUNCS[n.f], A = n.args.map((a) => compileExpr(a, resolve));
      if (A.length === 1) { const a0 = A[0]; return (x, p, d, t) => f(a0(x, p, d, t)); }
      if (A.length === 2) { const a0 = A[0], a1 = A[1]; return (x, p, d, t) => f(a0(x, p, d, t), a1(x, p, d, t)); }
      return (x, p, d, t) => f(...A.map((a) => a(x, p, d, t)));
    }
    case "bin": {
      const a = compileExpr(n.a, resolve), b = compileExpr(n.b, resolve);
      switch (n.op) {
        case "+": return (x, p, d, t) => a(x, p, d, t) + b(x, p, d, t);
        case "-": return (x, p, d, t) => a(x, p, d, t) - b(x, p, d, t);
        case "*": return (x, p, d, t) => a(x, p, d, t) * b(x, p, d, t);
        case "/": return (x, p, d, t) => a(x, p, d, t) / b(x, p, d, t);
        case "^": return (x, p, d, t) => Math.pow(a(x, p, d, t), b(x, p, d, t));
      }
    }
  }
  throw new ModelError("internal: cannot compile node");
}

// split an expression into signed top-level additive terms (no distribution:
// beta*S*I/(N*(1 + a*I)) stays one term; signs inside products are pulled out)
function splitTerms(n, sign = 1, out = []) {
  if (n.k === "bin" && (n.op === "+" || n.op === "-")) {
    splitTerms(n.a, sign, out); splitTerms(n.b, n.op === "-" ? -sign : sign, out);
  } else {
    const [s, m] = stripSign(n);
    out.push({ sign: sign * s, node: m });
  }
  return out;
}
function stripSign(n) {
  if (n.k === "neg") { const [s, m] = stripSign(n.a); return [-s, m]; }
  if (n.k === "bin" && (n.op === "*" || n.op === "/")) {
    const [sa, a] = stripSign(n.a), [sb, b] = stripSign(n.b);
    return [sa * sb, { k: "bin", op: n.op, a, b }];
  }
  return [1, n];
}

// Distribute the first sum factor of a product over its summands:
// gamma*(Ia + Is) -> [gamma*Ia, gamma*Is]. Returns null if there is none.
function distributeOnce(node) {
  let found = null;
  (function walk(n, path) {
    if (found) return;
    if (n.k === "bin" && (n.op === "*" || n.op === "/")) { walk(n.a, path.concat("a")); if (n.op === "*") walk(n.b, path.concat("b")); }
    else if (n.k === "bin" && (n.op === "+" || n.op === "-") && path.length) found = path;
  })(node, []);
  if (!found) return null;
  const getAt = (n, path) => path.reduce((x, k) => x[k], n);
  const replaceAt = (n, path, repl) => { if (!path.length) return repl; const c = { ...n }; c[path[0]] = replaceAt(n[path[0]], path.slice(1), repl); return c; };
  return splitTerms(getAt(node, found)).map((sm) => ({ sign: sm.sign, node: replaceAt(node, found, sm.node) }));
}

// Readable text for an exit that is what remains of an outflow after its matched
// flows, e.g. -(sigma + mu)*E minus sigma*E  ->  mu*E. Tries replacing a sum
// factor of the outflow by a subset of its summands; falls back to "a - b".
function remainderText(n, takenFns, remFn, vec) {
  const target = vec(remFn);
  const factors = [];
  (function collect(node, path) {
    if (node.k === "bin" && (node.op === "*" || node.op === "/")) { collect(node.a, path.concat("a")); if (node.op === "*") collect(node.b, path.concat("b")); }
    else if (node.k === "bin" && (node.op === "+" || node.op === "-")) factors.push(path);
  })(n.node, []);
  const replaceAt = (node, path, repl) => {
    if (!path.length) return repl;
    const c = { ...node }; c[path[0]] = replaceAt(node[path[0]], path.slice(1), repl); return c;
  };
  const getAt = (node, path) => path.reduce((x, k) => x[k], node);
  const neg = n.text.startsWith("-");
  for (const path of factors) {
    const summands = splitTerms(getAt(n.node, path));
    if (summands.length > 6) continue;
    for (let mask = 1; mask < (1 << summands.length) - 1; mask++) {
      const keep = summands.filter((_, i) => mask & (1 << i));
      let sumNode = null;
      for (const sm of keep) {
        const term = sm.sign < 0 ? { k: "neg", a: sm.node } : sm.node;
        sumNode = sumNode ? { k: "bin", op: "+", a: sumNode, b: term } : term;
      }
      const cand = replaceAt(n.node, path, sumNode);
      try {
        const fn = compileExpr(cand, n.resolve);
        const v = vec(fn).map((z) => (neg ? -z : z));
        if (v.every((z, k) => Math.abs(z - target[k]) <= 1e-9 * Math.max(1, Math.abs(z), Math.abs(target[k])))) return (neg ? "-" : "") + exprToText(cand);
      } catch (e) { /* try next */ }
    }
  }
  return `${n.text} - ${takenFns.length > 1 ? "(...)" : "(matched flow)"}`;
}

// ---------------------------------------------------------------------------
function parseModelText(text) {
  const errors = [], params = [], derived = [], equations = [], flows = [];
  let declared = null;
  const lines = String(text || "").split(/\r?\n/);
  lines.forEach((raw, li) => {
    const ln = li + 1;
    const line = raw.replace(/#.*$/, "").trim();
    const comment = (raw.match(/#(.*)$/) || [, ""])[1].trim();
    if (!line) return;
    let m;
    const at = (msg) => errors.push(`Line ${ln}: ${msg}`);
    try {
      if ((m = line.match(/^compartments\s*:\s*(.*)$/i))) {
        declared = m[1].split(/[\s,]+/).filter(Boolean);
      } else if ((m = line.match(/^d\s*([A-Za-z_]\w*)\s*\/\s*dt\s*=(.*)$/))) {
        equations.push({ comp: m[1], ast: parseExpression(m[2]), text: m[2].trim(), line: ln });
      } else if ((m = line.match(/^([A-Za-z_]\w*)?\s*->\s*([A-Za-z_]\w*)?\s*:(.*)$/))) {
        if (!m[1] && !m[2]) return at("a flow needs a source, a target or both");
        flows.push({ from: m[1] || null, to: m[2] || null, ast: parseExpression(m[3]), text: m[3].trim(), line: ln });
      } else if ((m = line.match(/^([A-Za-z_]\w*)\s*=(.*)$/))) {
        const name = m[1], rhs = m[2].trim();
        if (RESERVED.has(name)) return at(`"${name}" is reserved; choose another name`);
        const ast = parseExpression(rhs);
        const [s, core] = stripSign(ast);
        if (core.k === "num") params.push({ name, value: s * core.v, line: ln, comment });
        else derived.push({ name, ast, text: rhs, line: ln, comment });
      } else {
        at('not understood. Use "name = value", "dX/dt = ...", or "X -> Y : rate"');
      }
    } catch (e) {
      at(e instanceof ModelError ? e.message : String(e.message || e));
    }
  });
  return { errors, params, derived, equations, flows, declared };
}

function buildModel(text, opts = {}) {
  const P = parseModelText(text);
  const errors = P.errors.slice(), warnings = [];
  const mode = P.equations.length ? "equations" : "flows";
  if (P.equations.length && P.flows.length) errors.push("Use either equations (dX/dt = ...) or flows (X -> Y : ...), not both.");
  if (!P.equations.length && !P.flows.length) errors.push("Write at least one equation (dX/dt = ...) or flow (X -> Y : ...).");

  // compartments
  let comps = [];
  if (mode === "equations") comps = P.equations.map((e) => e.comp);
  else for (const f of P.flows) for (const c of [f.from, f.to]) if (c && !comps.includes(c)) comps.push(c);
  if (P.declared) {
    for (const c of P.declared) if (!comps.includes(c)) comps.push(c);
    comps.sort((a, b) => (P.declared.indexOf(a) + 1 || 1e9) - (P.declared.indexOf(b) + 1 || 1e9));
  }
  const dupe = comps.find((c, i) => comps.indexOf(c) !== i);
  if (dupe) errors.push(`dX/dt for "${dupe}" is written twice.`);
  if (comps.length > 12) errors.push("At most 12 compartments are supported.");

  const names = new Map();
  comps.forEach((c, i) => names.set(c, { kind: "x", i }));
  P.params.forEach((p, i) => { if (names.has(p.name)) errors.push(`Line ${p.line}: "${p.name}" is already defined.`); else names.set(p.name, { kind: "p", i }); });
  P.derived.forEach((d, i) => { if (names.has(d.name)) errors.push(`Line ${d.line}: "${d.name}" is already defined.`); });
  const resolveUpTo = (k) => (nm) => {
    if (nm === "t") return { kind: "t" };
    if (nm in EXPR_CONSTS) return { kind: "c", v: EXPR_CONSTS[nm] };
    if (names.has(nm)) return names.get(nm);
    const di = P.derived.findIndex((d) => d.name === nm);
    if (di >= 0 && di < k) return { kind: "d", i: di };
    if (di >= 0) throw new ModelError(`"${nm}" is used before its definition; move its line up`);
    throw new ModelError(`unknown name "${nm}"`);
  };
  const derivedFns = [];
  P.derived.forEach((d, k) => {
    try { derivedFns.push(compileExpr(d.ast, resolveUpTo(k))); }
    catch (e) { errors.push(`Line ${d.line}: ${e.message}`); derivedFns.push(() => NaN); }
  });
  const resolveAll = resolveUpTo(P.derived.length);
  const pvals = new Float64Array(P.params.map((p) => p.value));
  const C = comps.length;

  const model = {
    mode, compartments: comps, params: P.params.map((p) => ({ name: p.name, value: p.value, line: p.line, comment: p.comment })),
    derived: P.derived.map((d) => ({ name: d.name, text: d.text, comment: d.comment })),
    equations: P.equations.map((e) => ({ comp: e.comp, text: e.text })),
    errors, warnings, flows: [], infectious: [], infectedDefault: [], timeDependent: false, R0: null,
  };
  if (errors.length) return model;

  const dbuf = new Float64Array(P.derived.length);
  const evalDerived = (x, t) => { for (let k = 0; k < derivedFns.length; k++) dbuf[k] = derivedFns[k](x, pvals, dbuf, t); return dbuf; };
  const evalFn = (fn, x, t) => fn(x, pvals, evalDerived(x, t), t);
  model._evalDerived = evalDerived; model._p = pvals;

  // sample points for numeric analysis (deterministic)
  const rng = makeRng(424242);
  const K = 10, pts = [];
  for (let k = 0; k < K; k++) { const x = new Float64Array(C); for (let c = 0; c < C; c++) x[c] = 5 + Math.floor(rng() * 995); pts.push({ x, t: rng() * 400 }); }
  const vec = (fn) => pts.map((q) => evalFn(fn, q.x, q.t));
  const close = (a, b) => Math.abs(a - b) <= 1e-9 * Math.max(1, Math.abs(a), Math.abs(b));

  let flows = [];
  try {
    if (mode === "equations") {
      // gather signed terms
      const terms = [];
      for (const eq of P.equations) {
        const ci = comps.indexOf(eq.comp);
        for (const tm of splitTerms(eq.ast)) {
          let fn;
          try { fn = compileExpr(tm.node, resolveAll); } catch (e) { errors.push(`Line ${eq.line}: ${e.message}`); continue; }
          const v = vec(fn);
          if (v.some((z) => !isFinite(z))) { errors.push(`Line ${eq.line}: the term ${tm.sign < 0 ? "-" : "+"}${exprToText(tm.node)} is not finite for some states (division by zero?)`); continue; }
          const allZero = v.every((z) => z === 0);
          if (allZero) continue;
          const pos = v.every((z) => z >= 0), neg = v.every((z) => z <= 0);
          if (!pos && !neg) { errors.push(`Line ${eq.line}: the term ${exprToText(tm.node)} changes sign with the state; split it into terms that are each positive.`); continue; }
          const sign = tm.sign * (pos ? 1 : -1);
          terms.push({ comp: ci, sign, fn: pos ? fn : ((f) => (x, p, d, t) => -f(x, p, d, t))(fn), node: tm.node, mag: v.map(Math.abs), line: eq.line, resolve: resolveAll, text: (pos ? "" : "-") + exprToText(tm.node) });
        }
      }
      if (errors.length) return model;
      const negs = terms.filter((t) => t.sign < 0), poss = terms.filter((t) => t.sign > 0);
      for (const n of negs) { n.share = 0; n.taken = []; }
      const used = new Set();
      const ratioOf = (pm, n) => { const r0 = pm[0] / n.mag[0]; return r0 > 0 && pm.every((m, k) => close(m / n.mag[k], r0)) ? r0 : 0; };
      // pass 1: a positive term elsewhere that is a constant fraction of an outflow
      for (const n of negs) {
        const cands = [];
        for (const q of poss) {
          if (used.has(q) || q.comp === n.comp) continue;
          const r = ratioOf(q.mag, n);
          if (r) cands.push({ q, r });
        }
        cands.sort((a, b) => Math.abs(1 - a.r) - Math.abs(1 - b.r));
        for (const c of cands) {
          if (n.share + c.r <= 1 + 1e-9) { n.taken.push({ fn: c.q.fn, text: c.q.text, to: c.q.comp, line: c.q.line }); n.share += c.r; used.add(c.q); }
          if (n.share >= 1 - 1e-9) break;
        }
      }
      // pass 2: a positive term that collects several outflows, e.g. gamma*(Ia + Is):
      // split one sum factor into its summands and match each piece
      for (const q of poss) {
        if (used.has(q)) continue;
        const pieces = distributeOnce(q.node);
        if (!pieces || pieces.some((pc) => pc.sign < 0)) continue;
        const plan = [], tentative = new Map();
        let ok = true;
        for (const pc of pieces) {
          let fn; try { fn = compileExpr(pc.node, resolveAll); } catch (e) { ok = false; break; }
          const pm = vec(fn).map(Math.abs);
          const n = negs.find((n) => n.comp !== q.comp && (() => { const r = ratioOf(pm, n); return r && n.share + (tentative.get(n) || 0) + r <= 1 + 1e-9; })());
          if (!n) { ok = false; break; }
          tentative.set(n, (tentative.get(n) || 0) + ratioOf(pm, n));
          plan.push({ n, fn, text: exprToText(pc.node) });
        }
        if (!ok) continue;
        for (const pl of plan) { pl.n.taken.push({ fn: pl.fn, text: pl.text, to: q.comp, line: q.line }); }
        for (const [n, r] of tentative) n.share += r;
        used.add(q);
      }
      for (const n of negs) {
        for (const tk of n.taken) flows.push({ from: n.comp, to: tk.to, fn: tk.fn, text: tk.text, line: tk.line });
        if (n.share < 1 - 1e-9) {
          const others = n.taken.map((tk) => tk.fn), nf = n.fn;
          const rem = others.length ? (x, p, d, t) => { let s = nf(x, p, d, t); for (const f of others) s -= f(x, p, d, t); return s; } : nf;
          const remText = others.length ? remainderText(n, others, rem, vec) : n.text;
          flows.push({ from: n.comp, to: -1, fn: rem, text: remText, line: n.line });
        }
      }
      for (const q of poss) if (!used.has(q)) flows.push({ from: -1, to: q.comp, fn: q.fn, text: q.text, line: q.line });
    } else {
      for (const f of P.flows) {
        for (const c of [f.from, f.to]) if (c && !comps.includes(c)) errors.push(`Line ${f.line}: unknown compartment "${c}"`);
        let fn;
        try { fn = compileExpr(f.ast, resolveAll); } catch (e) { errors.push(`Line ${f.line}: ${e.message}`); continue; }
        flows.push({ from: f.from ? comps.indexOf(f.from) : -1, to: f.to ? comps.indexOf(f.to) : -1, fn, text: f.text, line: f.line });
      }
      if (errors.length) return model;
    }
  } catch (e) {
    errors.push(e.message || String(e));
    return model;
  }

  // ---------- validation of each flow ----------
  for (const f of flows) {
    const label = `${f.from >= 0 ? comps[f.from] : "outside"} → ${f.to >= 0 ? comps[f.to] : "outside"} (line ${f.line})`;
    const v = vec(f.fn);
    if (v.some((z) => !isFinite(z))) { errors.push(`Flow ${label}: rate is not finite for some states.`); continue; }
    if (v.some((z) => z < -1e-9 * Math.max(1, ...v.map(Math.abs)))) { errors.push(`Flow ${label}: rate ${f.text} is negative for some states.`); continue; }
    if (f.from >= 0) {
      // rate must vanish when the source compartment is empty, or counts go negative
      const bad = pts.some((q) => { const x = q.x.slice(); x[f.from] = 0; const r = evalFn(f.fn, x, q.t); return Math.abs(r) > 1e-9; });
      if (bad) errors.push(`Flow ${label}: rate ${f.text} is not zero when ${comps[f.from]} is empty, so ${comps[f.from]} could become negative. Make the rate proportional to ${comps[f.from]}.`);
    }
    // time dependence
    const q = pts[0];
    const r1 = evalFn(f.fn, q.x, 3.7), r2 = evalFn(f.fn, q.x, 151.3), r3 = evalFn(f.fn, q.x, 77.1);
    f.timeDependent = !(close(r1, r2) && close(r1, r3));
    // Infectors: compartments whose presence alone (in a population of susceptibles)
    // makes the flow positive. Tested one at a time from a disease-free state, so a
    // compartment's effect on totals such as N cannot mask it.
    f.infectors = [];
    if (f.from >= 0 && f.to >= 0) {
      for (let c = 0; c < C; c++) {
        if (c === f.from) continue;
        const pos = pts.slice(0, 4).some((q) => {
          const x = new Float64Array(C).fill(1); x[f.from] = 500 + q.x[f.from]; // small baseline avoids 0/0 in other groups' totals
          const r0 = evalFn(f.fn, x, q.t); x[c] += 5 + q.x[c] / 100; const r1 = evalFn(f.fn, x, q.t);
          return isFinite(r1) && r1 - (isFinite(r0) ? r0 : 0) > 1e-12 * Math.max(1, Math.abs(r1));
        });
        if (pos) f.infectors.push(c);
      }
    }
    f.kind = f.from < 0 ? "entry" : f.to < 0 ? "exit" : f.infectors.length ? "infection" : "transition";
  }
  if (errors.length) return model;

  // reconstruction check: flows reproduce the written ODE
  if (mode === "equations") {
    const eqFns = P.equations.map((eq) => compileExpr(eq.ast, resolveAll));
    for (const q of pts) {
      const dx = new Float64Array(C);
      for (const f of flows) { const r = evalFn(f.fn, q.x, q.t); if (f.from >= 0) dx[f.from] -= r; if (f.to >= 0) dx[f.to] += r; }
      P.equations.forEach((eq, i) => {
        const ci = comps.indexOf(eq.comp), target = evalFn(eqFns[i], q.x, q.t);
        if (Math.abs(dx[ci] - target) > 1e-7 * Math.max(1, Math.abs(target))) errors.push(`internal check failed for dX/dt of ${eq.comp}`);
      });
      if (errors.length) break;
    }
  }

  // populations: compartments connected by flows
  const par = [...Array(C).keys()], find = (a) => (par[a] === a ? a : (par[a] = find(par[a])));
  for (const f of flows) if (f.from >= 0 && f.to >= 0) par[find(f.from)] = find(f.to);
  // for infector weights: a compartment of the same population that is not an infector or the source,
  // so moving one person there keeps every total fixed
  const adjOut = [...Array(C)].map(() => []);
  for (const f of flows) if (f.from >= 0 && f.to >= 0) adjOut[f.from].push(f.to);
  for (const f of flows) {
    f.comp = {};
    for (const c of f.infectors) {
      // nearest compartment downstream of c (e.g. I2 -> R2) that is not an infector or the source
      const ok = (k) => k !== c && k !== f.from && !f.infectors.includes(k);
      let pick = -1; const seen = new Set([c]), q = [c];
      while (q.length && pick < 0) { const u = q.shift(); for (const v of adjOut[u]) if (!seen.has(v)) { if (ok(v)) { pick = v; break; } seen.add(v); q.push(v); } }
      if (pick < 0) { const cand = [...Array(C).keys()].filter((k) => find(k) === find(c) && ok(k)); pick = cand.length ? cand[cand.length - 1] : -1; }
      f.comp[c] = pick;
    }
  }
  model.flows = flows.map((f) => ({ from: f.from, to: f.to, fn: f.fn, text: f.text, kind: f.kind, infectors: f.infectors, comp: f.comp, timeDependent: f.timeDependent, line: f.line }));
  model.timeDependent = flows.some((f) => f.timeDependent);
  const infSet = new Set(), tgtSet = new Set();
  for (const f of flows) if (f.kind === "infection") { f.infectors.forEach((c) => infSet.add(c)); tgtSet.add(f.to); }
  model.infectious = [...infSet].sort((a, b) => a - b);
  // infected = infection targets, infectors, and every stage on a path between them (e.g. E2, Q)
  const fwdAdj = [...Array(C)].map(() => []), revAdj = [...Array(C)].map(() => []);
  for (const f of flows) if (f.from >= 0 && f.to >= 0 && f.kind !== "infection") { fwdAdj[f.from].push(f.to); revAdj[f.to].push(f.from); }
  const bfs = (starts, adj) => { const seen = new Set(starts), st = [...starts]; while (st.length) { const u = st.pop(); for (const v of adj[u]) if (!seen.has(v)) { seen.add(v); st.push(v); } } return seen; };
  const reach = bfs([...tgtSet], fwdAdj), coreach = bfs([...infSet], revAdj);
  const between = [...reach].filter((c) => coreach.has(c));
  model.infectedDefault = [...new Set([...tgtSet, ...infSet, ...between])].sort((a, b) => a - b);
  model.population = [...Array(C).keys()].map(find);
  if (!flows.some((f) => f.kind === "infection")) warnings.push("No flow depends on another compartment, so no flow is treated as an infection: incidence and infector tracking stay empty.");
  if (flows.some((f) => f.from < 0 || f.to < 0)) warnings.push("The model has entries or exits, so the population size changes over time.");
  if (model.timeDependent) warnings.push("Some rates depend on t. They are held constant over steps of 0.01 days in the stochastic simulation.");
  return model;
}

// R0 by the next-generation matrix at the disease-free state (van den Driessche & Watmough).
// atStart: true gives the reproduction number at the initial state (immunity included);
// otherwise each population is placed entirely in its susceptible compartment (R0).
function computeR0(model, x0, infectedIdx, atStart) {
  if (!model.flows.length || !infectedIdx.length) return null;
  const C = model.compartments.length, m = infectedIdx.length;
  const dfe = Float64Array.from(x0);
  const firstFree = [...Array(C).keys()].find((c) => !infectedIdx.includes(c));
  if (firstFree === undefined) return null;
  const pop = model.population || [...Array(C)].map(() => 0);
  const sources = new Set(model.flows.filter((f) => f.kind === "infection").map((f) => f.from));
  if (atStart) {
    for (const c of infectedIdx) { const tgt = [...Array(C).keys()].find((k) => pop[k] === pop[c] && !infectedIdx.includes(k)) ?? firstFree; dfe[tgt] += dfe[c]; dfe[c] = 0; }
  } else {
    // everyone returns to the nearest susceptible compartment upstream of where they are
    const rev = [...Array(C)].map(() => []);
    for (const f of model.flows) if (f.from >= 0 && f.to >= 0) rev[f.to].push(f.from);
    const nearestSource = (c) => { const seen = new Set([c]), q = [c]; while (q.length) { const u = q.shift(); if (sources.has(u)) return u; for (const v of rev[u]) if (!seen.has(v)) { seen.add(v); q.push(v); } } return -1; };
    const moved = Float64Array.from(dfe);
    for (let c = 0; c < C; c++) {
      if (sources.has(c)) continue;
      const s0 = nearestSource(c);
      if (s0 >= 0) { moved[s0] += dfe[c]; moved[c] = 0; }
      else if (infectedIdx.includes(c)) { moved[firstFree] += dfe[c]; moved[c] = 0; }
    }
    dfe.set(moved);
  }
  const ev = (f, x) => f.fn(x, model._p, model._evalDerived(x, 0), 0);
  const Fv = (x) => infectedIdx.map((i) => model.flows.filter((f) => f.kind === "infection" && f.to === i).reduce((s, f) => s + ev(f, x), 0));
  const Vv = (x) => infectedIdx.map((i) => {
    let v = 0;
    for (const f of model.flows) {
      if (f.kind === "infection") continue;
      if (f.from === i) v += ev(f, x);
      if (f.to === i) v -= ev(f, x);
    }
    return v;
  });
  const h = 1e-4;
  const F = [], V = [];
  const F0 = Fv(dfe), V0 = Vv(dfe);
  for (let j = 0; j < m; j++) {
    const x = dfe.slice(); x[infectedIdx[j]] += h;
    const Fj = Fv(x), Vj = Vv(x);
    for (let i = 0; i < m; i++) { (F[i] = F[i] || [])[j] = (Fj[i] - F0[i]) / h; (V[i] = V[i] || [])[j] = (Vj[i] - V0[i]) / h; }
  }
  // K = F V^{-1}
  const inv = invert(V);
  if (!inv) return null;
  const Km = F.map((row) => inv[0].map((_, j) => row.reduce((s, v, k) => s + v * inv[k][j], 0)));
  // Spectral radius of the non-negative K by power iteration on K + I.
  // K is often cyclic (host -> vector -> host: K = [[0, a], [b, 0]]), where power
  // iteration on K itself oscillates; K + I is primitive and rho(K + I) = rho(K) + 1.
  let v = new Array(m).fill(1), lam = 0;
  for (let it = 0; it < 5000; it++) {
    const w = Km.map((row, i) => row.reduce((s, a, k) => s + Math.abs(a) * v[k], 0) + v[i]);
    const nw = Math.max(...w);
    v = w.map((z) => z / nw);
    if (Math.abs(nw - lam) < 1e-13 * nw) { lam = nw; break; }
    lam = nw;
  }
  return isFinite(lam) ? Math.max(0, lam - 1) : null;
}
function invert(A) {
  const n = A.length, M = A.map((r, i) => [...r, ...A.map((_, j) => (i === j ? 1 : 0))]);
  for (let c = 0; c < n; c++) {
    let piv = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[piv][c])) piv = r;
    if (Math.abs(M[piv][c]) < 1e-14) return null;
    [M[c], M[piv]] = [M[piv], M[c]];
    const d = M[c][c]; for (let k = 0; k < 2 * n; k++) M[c][k] /= d;
    for (let r = 0; r < n; r++) if (r !== c) { const f = M[r][c]; if (f) for (let k = 0; k < 2 * n; k++) M[r][k] -= f * M[c][k]; }
  }
  return M.map((r) => r.slice(n));
}
