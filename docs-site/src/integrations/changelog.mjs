/**
 * The Changelog page, made from the repository's CHANGELOG.md at the start of every build (and of `astro dev`
 * and `astro check`): src/content/docs/changelog.md, not committed. CHANGELOG.md is the one source; its
 * `# Changelog` title becomes the page's.
 */
import fs from "node:fs";
import path from "node:path";

export function changelogPage(changelog) {
  const text = fs.readFileSync(changelog, "utf8").replace(/\r\n/g, "\n");
  const body = text.replace(/^# Changelog\n+/, "");
  if (body === text) throw new Error(`${changelog} does not start with "# Changelog"`);
  return [
    "---",
    "title: Changelog",
    'description: "Every user-visible change to the npm package @topolab/tda, the Python package topolab-tda and the Rust crate topolab-tda."',
    "---",
    "",
    "<!-- Made from CHANGELOG.md by src/integrations/changelog.mjs at build time. Edit CHANGELOG.md. -->",
    "",
    body.trimEnd(),
    "",
  ].join("\n");
}

export function changelog(root) {
  return {
    name: "tda-docs-changelog",
    hooks: {
      "astro:config:setup": () => {
        const page = path.join(root, "src/content/docs/changelog.md");
        const text = changelogPage(path.join(root, "../CHANGELOG.md"));
        if (!fs.existsSync(page) || fs.readFileSync(page, "utf8") !== text) fs.writeFileSync(page, text);
      },
    },
  };
}
