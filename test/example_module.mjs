/**
 * A ```js example as a module: its import lines stay at the top, and the rest becomes the body of
 * `export default async function (console)`, so that a test runs the block with a console that records what it
 * prints. The same transformation as the documentation site's live examples (its repository has its own copy).
 */
export function moduleOf(code) {
  const lines = code.split('\n');
  const imports = lines.filter((l) => /^import .* from '[^']+';?\s*$/.test(l));
  const body = lines.filter((l) => !imports.includes(l));
  return `${imports.join('\n')}\nexport default async function (console) {\n${body.join('\n')}\n}\n`;
}
