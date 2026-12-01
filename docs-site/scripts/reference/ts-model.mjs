/**
 * The JavaScript half of the API reference: the exports of the npm package's three entry points, read from
 * its TypeScript sources with the compiler API (the vendored package, node_modules/@topolab/tda/src, the
 * one the site runs). Per function: its signatures, its parameters, the properties of its options object
 * and its documentation comment; per interface: its properties; per type alias: its definition.
 */
import path from "node:path";
import ts from "typescript";

export const ENTRY_POINTS = [
  { specifier: "@topolab/tda", file: "index.ts", python: "topolab_tda" },
  { specifier: "@topolab/tda/ladder", file: "ladder.ts", python: "topolab_tda.ladder" },
  { specifier: "@topolab/tda/experimental", file: "experimental.ts", python: "topolab_tda.experimental" },
];

const REFERENCE =
  /\s*\(\[reference\]\(https:\/\/topolab\.ai\/tda\/docs\/references\/#([\w-]+)\)(?:,\s*([^)]*))?\)/g;

/**
 * A documentation comment as Markdown. `{@link X}` becomes `[[X]]`, which the renderer turns into a link
 * to X's entry (or code, when X has none); a "([reference](…/references/#slug))" becomes the site's
 * citation `[@slug]`.
 */
export function docText(parts) {
  let out = "";
  let named = false;
  for (const p of parts ?? []) {
    if (p.kind === "link") {
      if (p.text.startsWith("{@link")) named = false;
      continue;
    }
    if (p.kind === "linkName") {
      out += `[[${p.text}]]`;
      named = true;
    } else if (p.kind === "linkText") {
      if (!named && p.text.trim()) out += `[[${p.text.trim()}]]`;
    } else out += p.text;
  }
  return out.trim().replace(REFERENCE, (_, slug, loc) => ` [@${slug}${loc ? `, ${loc.trim()}` : ""}]`);
}

const FORMAT = ts.TypeFormatFlags.NoTruncation | ts.TypeFormatFlags.UseAliasDefinedOutsideCurrentScope;

function kindOf(symbol) {
  if (symbol.flags & ts.SymbolFlags.Function) return "function";
  if (symbol.flags & ts.SymbolFlags.Interface) return "interface";
  if (symbol.flags & ts.SymbolFlags.TypeAlias) return "alias";
  if (symbol.flags & ts.SymbolFlags.Class) return "class";
  return "other";
}

/** `x?` or `x` and its type, as written in a signature. */
function paramOf(checker, p) {
  const d = p.valueDeclaration;
  const optional = Boolean(d && (d.questionToken || d.initializer));
  let type = checker.typeToString(checker.getTypeOfSymbolAtLocation(p, d), d, FORMAT);
  if (optional) type = type.replace(/ \| undefined$/, "");
  return { name: p.name, optional, type };
}

/** The properties of a type that the package declares (not those of `RangeError` a class extends). */
function propertiesOf(checker, type, packageSrc) {
  const own = (prop) =>
    (prop.getDeclarations() ?? []).some((d) =>
      path.resolve(d.getSourceFile().fileName).startsWith(packageSrc),
    );
  return checker
    .getPropertiesOfType(type)
    .filter(own)
    .map((prop) => {
      const d = prop.valueDeclaration;
      return {
        name: prop.name,
        optional: Boolean(prop.flags & ts.SymbolFlags.Optional),
        readonly: Boolean(d && ts.getCombinedModifierFlags(d) & ts.ModifierFlags.Readonly),
        type: checker
          .typeToString(checker.getTypeOfSymbolAtLocation(prop, d), d, FORMAT)
          .replace(/ \| undefined$/, ""),
        doc: docText(prop.getDocumentationComment(checker)),
        method: Boolean(d && (ts.isMethodSignature(d) || ts.isMethodDeclaration(d))),
      };
    });
}

function describeFunction(checker, name, symbol, packageSrc) {
  const decls = symbol.getDeclarations().filter(ts.isFunctionDeclaration);
  const overloads = decls.filter((d) => d.body === undefined);
  const shown = overloads.length ? overloads : decls;
  const lines = shown.map((d) => {
    const sig = checker.getSignatureFromDeclaration(d);
    const params = sig.getParameters().map((p) => {
      const q = paramOf(checker, p);
      return `${q.name}${q.optional ? "?" : ""}: ${q.type}`;
    });
    return `function ${name}(${params.join(", ")}): ${checker.typeToString(sig.getReturnType(), undefined, FORMAT)};`;
  });
  // The parameters of the implementation (or of the one declaration): the names every overload shares.
  const impl = decls.find((d) => d.body !== undefined) ?? decls[0];
  const sig = checker.getSignatureFromDeclaration(impl);
  const params = [];
  let options = null;
  for (const p of sig.getParameters()) {
    const q = paramOf(checker, p);
    if (p.name === "opts" || p.name === "options") {
      const type = checker.getNonNullableType(checker.getTypeOfSymbolAtLocation(p, p.valueDeclaration));
      options = {
        param: p.name,
        optional: q.optional,
        type: checker.typeToString(type),
        properties: propertiesOf(checker, type, packageSrc),
      };
    } else params.push(q);
  }
  const returns = checker.typeToString(sig.getReturnType(), undefined, FORMAT);
  return {
    kind: "function",
    name,
    signature: lines.join("\n"),
    params,
    options,
    returns,
    doc: docText(symbol.getDocumentationComment(checker)),
  };
}

function describeInterface(checker, name, symbol, packageSrc) {
  const type = checker.getDeclaredTypeOfSymbol(symbol);
  const decl = symbol.getDeclarations()[0];
  const heritage = (decl.heritageClauses ?? []).flatMap((h) => h.types.map((t) => t.expression.getText()));
  return {
    kind: "interface",
    name,
    extends: heritage,
    properties: propertiesOf(checker, type, packageSrc),
    doc: docText(symbol.getDocumentationComment(checker)),
  };
}

function describeAlias(checker, name, symbol) {
  const decl = symbol.getDeclarations().find(ts.isTypeAliasDeclaration);
  return {
    kind: "alias",
    name,
    definition: decl.type.getText().replace(/\s+/g, " "),
    doc: docText(symbol.getDocumentationComment(checker)),
  };
}

function describeClass(checker, name, symbol, packageSrc) {
  const type = checker.getDeclaredTypeOfSymbol(symbol);
  return {
    kind: "class",
    name,
    extends: [],
    properties: propertiesOf(checker, type, packageSrc).filter((p) => !p.name.startsWith("#")),
    doc: docText(symbol.getDocumentationComment(checker)),
  };
}

/** Every export of the three entry points: [{ specifier, python, exports: [entry] }]. */
export function tsModel(src) {
  const packageSrc = path.resolve(src);
  const files = ENTRY_POINTS.map((e) => path.join(packageSrc, e.file));
  const program = ts.createProgram(files, {
    target: ts.ScriptTarget.ES2022,
    module: ts.ModuleKind.ESNext,
    moduleResolution: ts.ModuleResolutionKind.Bundler,
    lib: ["lib.es2022.d.ts", "lib.dom.d.ts"],
    strict: true,
    skipLibCheck: true,
    noEmit: true,
  });
  const checker = program.getTypeChecker();
  return ENTRY_POINTS.map((entry, i) => {
    const sf = program.getSourceFile(files[i]);
    const exports = checker.getExportsOfModule(checker.getSymbolAtLocation(sf)).map((s) => {
      const target = s.flags & ts.SymbolFlags.Alias ? checker.getAliasedSymbol(s) : s;
      const kind = kindOf(target);
      if (kind === "function") return describeFunction(checker, s.name, target, packageSrc);
      if (kind === "interface") return describeInterface(checker, s.name, target, packageSrc);
      if (kind === "alias") return describeAlias(checker, s.name, target);
      if (kind === "class") return describeClass(checker, s.name, target, packageSrc);
      throw new Error(
        `${entry.specifier}: ${s.name} is neither a function, an interface, a class nor a type`,
      );
    });
    return { ...entry, exports };
  });
}
