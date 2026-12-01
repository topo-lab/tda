/**
 * The npm and Python halves of each entry, side by side: which functions and types each package has, and,
 * per function, the parameters of both (the npm positional parameters and options, the Python positional
 * and keyword-only parameters) matched by name after case conversion, with the default each states.
 * `disagreements()` lists every difference; test/unit/reference.test.ts fails on any.
 */

/** `ripsPersistence` → `rips_persistence`, `decomposeCL4` → `decompose_cl4`. */
export const snake = (s) =>
  s
    .replace(/([a-z0-9])([A-Z])/g, "$1_$2")
    .replace(/([A-Z])([A-Z][a-z])/g, "$1_$2")
    .toLowerCase();

/**
 * The default an npm option's documentation states, as the Python value it means: "Default 2." → "2",
 * "Default `Infinity`" → "inf", "`'T'` (default)" → "'T'", "default off" → "None". `undefined` when the
 * comment states none.
 */
export function tsDefault(doc) {
  const flat = doc.replace(/\s+/g, " ");
  if (/\bRequired\b/.test(flat)) return undefined;
  let m = /(?:^|[.;:,]\s+)[Dd]efault (`[^`]+`|-?\d+(?:\.\d+)?(?:e-?\d+)?|off\b)/.exec(flat);
  let raw = m?.[1];
  if (!raw) {
    m = /(`[^`]+`) \(default\)/.exec(flat);
    raw = m?.[1];
  }
  if (!raw) return undefined;
  return jsToPyValue(raw.replace(/^`|`$/g, ""));
}

/** A JavaScript literal as the Python literal of the same value. */
export function jsToPyValue(v) {
  const table = {
    Infinity: "inf",
    "-Infinity": "-inf",
    true: "True",
    false: "False",
    null: "None",
    undefined: "None",
    off: "None",
  };
  if (v in table) return table[v];
  if (/^'.*'$/.test(v)) return `'${/[a-z][A-Z]/.test(v) ? snake(v.slice(1, -1)) : v.slice(1, -1)}'`;
  if (/^-?\d+(\.\d+)?(e-?\d+)?$/.test(v)) return String(Number(v));
  return v;
}

/** A Python default as the JavaScript literal of the same value (for display). */
export function pyToJsValue(v, camel) {
  const table = { inf: "Infinity", "-inf": "-Infinity", True: "true", False: "false", None: "undefined" };
  if (v in table) return table[v];
  if (/^'.*'$/.test(v)) return `'${camel(v.slice(1, -1))}'`;
  return v;
}

/** Python's number literals compared as numbers: `0` and `0.0` are one default. */
const sameValue = (a, b) =>
  a === b || (/^-?[\d.e-]+$/.test(a) && /^-?[\d.e-]+$/.test(b) && Number(a) === Number(b));

/**
 * The parameter rows of one function: the npm positional parameters with the Python positional ones in
 * order, then the npm options with the Python keyword-only parameters by name.
 */
export function pairParameters(js, py) {
  const rows = [];
  const pyPos = py ? py.params.filter((p) => p.kind === "positional") : [];
  const pyKw = py ? py.params.filter((p) => p.kind !== "positional") : [];
  const used = new Set();
  // An npm positional parameter that Python takes as a keyword-only argument (`meta=`).
  const jsPos = (js?.params ?? []).filter((p, i) => {
    const kw = i >= pyPos.length && pyKw.find((q) => q.name === snake(p.name));
    if (kw) {
      rows.push({ kind: "positional", js: p, py: kw, keyword: true });
      used.add(kw.name);
    }
    return !kw;
  });
  const n = Math.max(jsPos.length, pyPos.length);
  for (let i = 0; i < n; i++) rows.splice(i, 0, { kind: "positional", js: jsPos[i], py: pyPos[i] });
  const props = js?.options?.properties ?? [];
  for (const prop of props) {
    const match = pyKw.find((p) => p.name === snake(prop.name));
    if (match) used.add(match.name);
    rows.push({ kind: "option", js: prop, py: match });
  }
  for (const p of pyKw) if (!used.has(p.name)) rows.push({ kind: "option", js: undefined, py: p });
  return rows;
}

/**
 * Every difference between the two packages, as lines of text: a function or type one package has and the
 * other does not (except the ones `only` lists, with the reason), a parameter one side has and the other
 * does not, a name that differs after case conversion, a default that differs.
 */
export function disagreements(ts, python, only) {
  const out = [];
  ts.forEach((mod, i) => {
    const pyMod = python.modules.find((m) => m.module === mod.python);
    const pyByName = new Map(pyMod.entries.map((e) => [e.name, e]));
    const jsNames = new Set();
    for (const js of mod.exports) {
      const pyName = js.kind === "function" ? snake(js.name) : js.name;
      jsNames.add(pyName);
      const py = pyByName.get(pyName);
      const key = `${mod.specifier} ${js.name}`;
      if (!py) {
        if (!only.npm[key] && !(js.kind === "interface" && /Options$/.test(js.name)))
          out.push(`${key}: no ${mod.python}.${pyName}`);
        continue;
      }
      if (js.kind !== "function") continue;
      for (const row of pairParameters(js, py)) {
        const where = `${key}(${row.js?.name ?? "—"} / ${row.py?.name ?? "—"})`;
        if (!row.js) {
          out.push(`${where}: a Python parameter the npm function does not have`);
          continue;
        }
        if (!row.py) {
          out.push(
            `${where}: an npm ${row.kind === "option" ? "option" : "parameter"} the Python function does not have`,
          );
          continue;
        }
        if (
          row.kind === "positional" &&
          snake(row.js.name) !== row.py.name &&
          row.js.name !== row.py.name &&
          !only.names[`${key}(${row.js.name})`]
        )
          out.push(`${where}: the names differ after case conversion`);
        if (row.kind === "option") {
          const stated = tsDefault(row.js.doc);
          const pyDefault = row.py.default;
          if (only.defaults[`${key}.${row.js.name}`]) continue;
          if (stated !== undefined && pyDefault !== null && !sameValue(stated, pyDefault))
            out.push(`${where}: default ${stated} in npm, ${pyDefault} in Python`);
          if (stated !== undefined && pyDefault === null)
            out.push(`${where}: default ${stated} in npm, required in Python`);
          if (stated === undefined && pyDefault !== null && pyDefault !== "None")
            out.push(`${where}: no default stated in npm, ${pyDefault} in Python`);
          if (!row.js.optional && pyDefault !== null)
            out.push(`${where}: required in npm, default ${pyDefault} in Python`);
          if (row.js.optional && pyDefault === null)
            out.push(`${where}: optional in npm, required in Python`);
        }
      }
    }
    for (const py of pyMod.entries)
      if (!jsNames.has(py.name) && !only.python[`${mod.python}.${py.name}`])
        out.push(`${mod.python}.${py.name}: not in ${mod.specifier}`);
  });
  return out;
}
