/**
 * TypeDoc plugin: the module of the package root's entry point (src/index.ts) is named "core", as the
 * package's own API introduction calls it ("Core API"). Its file name, "index", would put its pages under
 * api/index/, and Starlight reads api/index/index.md as the page /api/, the slug of the reference's own
 * index page.
 */
import { Converter } from "typedoc";

/** @param {import("typedoc").Application} app */
export function load(app) {
  app.converter.on(Converter.EVENT_RESOLVE_BEGIN, (context) => {
    for (const child of context.project.children ?? []) if (child.name === "index") child.name = "core";
  });
}
