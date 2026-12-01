/// <reference types="cypress" />
/**
 * The reader's language (src/scripts/language.ts, src/styles/language.css): the switch in the header (TypeScript,
 * Python, Rust), the language tabs, `?lang=` and its other names, the choice kept from page to page, the notes of
 * blocks without the language, the API reference written in each language, and the earlier URLs.
 */

/** The visible panel labels of the first language block of the page, in order. */
function visiblePanels(block = 0) {
  return cy
    .get(".lang-block")
    .eq(block)
    .find('[role="tabpanel"]')
    .filter(":visible")
    .then(($p) => [...$p].map((p) => p.querySelector(".lang-label")!.getAttribute("data-lang")));
}

/** The header's language switch (the viewport is 1440 wide: the switch is in the header). */
const switchButton = () => cy.get("header .lang-switch__button");
/** Chooses a language with the header's switch. */
const choose = (label: string) => {
  switchButton().click();
  cy.get('header [role="menu"]').contains('[role="menuitemradio"]', label).click();
};
/** The language the switch shows: its button's text and its menu's checked item. */
const shows = (lang: string, label: string) => {
  switchButton().invoke("prop", "innerText").should("contain", label);
  cy.get(`header [data-lang-option="${lang}"]`).should("have.attr", "aria-checked", "true");
};

/** An element by its id, which may hold `::` (a Rust item's anchor). */
const byId = (id: string) => cy.get(`[id="${id}"]`);

/** The text of the API reference entry with the heading `id`, as shown. */
const entry = (id: string) =>
  byId(id)
    .closest(".ref-entry")
    .invoke("prop", "innerText")
    .then((t) => String(t));

describe("the language", () => {
  it("is TypeScript at first, with the switch named for assistive technology", () => {
    cy.visit("/getting-started/");
    cy.get("html").should("have.attr", "data-lang", "typescript");
    shows("typescript", "TypeScript");
    switchButton().should(($b) => {
      // The accessible name: the hidden prefix and the shown language's name; the icons are aria-hidden.
      const shown = [...$b[0]!.querySelectorAll(".sr-only, .lang-switch__current")].filter(
        (el) => getComputedStyle(el).display !== "none",
      );
      expect(shown.map((el) => el.textContent!.trim()).join(" ")).to.eq("Language: TypeScript");
      for (const svg of $b[0]!.querySelectorAll("svg")) expect(svg.getAttribute("aria-hidden")).to.eq("true");
    });
    visiblePanels().should("deep.equal", ["typescript"]);
    cy.get(".lang-label").filter(":visible").should("have.length", 0);
  });

  it("changes every block with the switch, and is kept on the next page and the next visit", () => {
    cy.visit("/getting-started/");
    choose("Python");
    cy.get("html").should("have.attr", "data-lang", "python");
    visiblePanels(0).should("deep.equal", ["python"]);
    visiblePanels(1).should("deep.equal", ["python"]);
    cy.get('.lang-block [role="tab"][aria-selected="true"]').each(($t) =>
      expect($t.text().trim()).to.eq("Python"),
    );
    cy.window().then((win) => expect(win.localStorage.getItem("topolab-docs:language")).to.eq("python"));

    cy.get("nav.sidebar").contains("a", "Vineyards").click();
    cy.location("pathname").should("eq", "/guides/vineyards/");
    cy.get("html").should("have.attr", "data-lang", "python");
    shows("python", "Python");
    visiblePanels().should("deep.equal", ["python"]);
    cy.reload();
    visiblePanels().should("deep.equal", ["python"]);
  });

  it("follows a language tab", () => {
    cy.visit("/guides/rips-complex/");
    cy.get(".lang-block").first().contains('[role="tab"]', "Python").click();
    cy.get("html").should("have.attr", "data-lang", "python");
    shows("python", "Python");
    visiblePanels(1).should("deep.equal", ["python"]);
    // The arrow keys move between the tabs, and the language with them.
    cy.get(".lang-block")
      .first()
      .contains('[role="tab"]', "Python")
      .focus()
      .trigger("keydown", { key: "ArrowLeft" });
    cy.get("html").should("have.attr", "data-lang", "typescript");
    cy.focused().should("have.text", "TypeScript");
    visiblePanels(1).should("deep.equal", ["typescript"]);
  });

  it("is set by ?lang=, which is remembered", () => {
    cy.visit("/guides/alpha-complex/?lang=py");
    cy.get("html").should("have.attr", "data-lang", "python");
    cy.location("search").should("eq", "?lang=python");
    cy.visit("/getting-started/");
    shows("python", "Python");
    cy.visit("/getting-started/?lang=typescript");
    visiblePanels().should("deep.equal", ["typescript"]);
  });

  for (const name of ["javascript", "js", "ts", "all"])
    it(`takes ?lang=${name} as TypeScript, and writes the URL with its name`, () => {
      cy.visit(`/getting-started/?lang=${name}`);
      cy.get("html").should("have.attr", "data-lang", "typescript");
      cy.location("search").should("eq", "?lang=typescript");
      cy.window().then((win) =>
        expect(win.localStorage.getItem("topolab-docs:language")).to.eq("typescript"),
      );
      visiblePanels().should("deep.equal", ["typescript"]);
    });

  for (const stored of ["javascript", "all"])
    it(`keeps a remembered "${stored}" (an earlier choice) as TypeScript`, () => {
      cy.visit("/getting-started/", {
        onBeforeLoad(win) {
          win.localStorage.setItem("topolab-docs:language", stored);
        },
      });
      cy.get("html").should("have.attr", "data-lang", "typescript");
      shows("typescript", "TypeScript");
      cy.window().then((win) =>
        expect(win.localStorage.getItem("topolab-docs:language")).to.eq("typescript"),
      );
    });

  it("has three choices", () => {
    cy.visit("/getting-started/");
    switchButton().click();
    cy.get('header [role="menu"] [role="menuitemradio"]').then(($o) =>
      expect([...$o].map((o) => o.getAttribute("data-lang-option"))).to.deep.eq([
        "typescript",
        "python",
        "rust",
      ]),
    );
  });

  it("shows the TypeScript panel and a note linking the Rust items where a block has no Rust panel", () => {
    cy.visit("/guides/vineyards/?lang=rust");
    visiblePanels().should("deep.equal", ["typescript"]);
    cy.get(".lang-block")
      .first()
      .find('.lang-note[data-lang="rust"]')
      .should("be.visible")
      .and("contain.text", "No Rust version of this example")
      .find("a")
      .should("have.attr", "href", "/api/persistence/?lang=rust#vineyard::simplicial_vineyard")
      .click();
    cy.location("pathname").should("eq", "/api/persistence/");
    cy.location("hash").should("eq", "#vineyard::simplicial_vineyard");
    byId("vineyard::simplicial_vineyard").should("be.visible");
    // A block with a Rust panel shows it, and no note.
    cy.visit("/getting-started/?lang=rust");
    visiblePanels().should("deep.equal", ["rust"]);
    cy.get(".lang-note:visible").should("not.exist");
  });

  it("lists the headings of the language shown in the table of contents", () => {
    cy.visit("/getting-started/?lang=typescript");
    cy.get('starlight-toc a[href="#loading-the-module"]').should("be.visible");
    cy.get('starlight-toc a[href="#names-and-options"]').should("not.be.visible");
    choose("Python");
    cy.get('starlight-toc a[href="#names-and-options"]').should("be.visible");
    cy.get('starlight-toc a[href="#loading-the-module"]').should("not.be.visible");
  });

  it("keeps the block in view where it is when the language changes", () => {
    cy.viewport(1440, 900);
    cy.visit("/getting-started/");
    cy.get("#conventions").then(($h) => $h[0]!.scrollIntoView({ behavior: "instant" }));
    cy.get("#conventions").should(($h) => expect($h[0]!.getBoundingClientRect().top).to.be.below(200));
    cy.get("#conventions").then(($h) => {
      const before = $h[0]!.getBoundingClientRect().top;
      // The switch is in the fixed header: choosing scrolls nothing into view.
      switchButton().click({ scrollBehavior: false });
      cy.get('header [data-lang-option="rust"]').click({ scrollBehavior: false });
      cy.get("#conventions").should(($g) =>
        expect($g[0]!.getBoundingClientRect().top, `top, ${before} before`).to.be.closeTo(before, 2),
      );
    });
  });
});

describe("the API reference in each language", () => {
  it("gives an entry's name, signature, parameters, errors and text in the language shown only", () => {
    cy.visit("/api/persistence/?lang=python");
    byId("rips_persistence")
      .should("be.visible")
      .invoke("prop", "innerText")
      .should("eq", "rips_persistence");
    byId("ripsPersistence").should("not.be.visible");
    entry("rips_persistence").should((t) => {
      expect(t).to.contain("def rips_persistence(").and.contain("max_edge_length");
      expect(t).not.to.contain("maxEdgeLength").and.not.contain("function ripsPersistence");
      expect(t).not.to.contain("(Python:").and.not.contain("rips::");
    });
    cy.get('starlight-toc a[href="#rips_persistence"]').should("be.visible");
    cy.get('starlight-toc a[href="#ripsPersistence"]').should("not.be.visible");
    entry("persistence").should("contain", "ValueError").and("not.contain", "RangeError");

    choose("TypeScript");
    byId("ripsPersistence").should("be.visible");
    entry("ripsPersistence").should((t) => {
      expect(t)
        .to.contain("function ripsPersistence(")
        .and.contain("opts.maxEdgeLength")
        .and.contain("Infinity");
      expect(t).not.to.contain("max_edge_length").and.not.contain("def rips_persistence");
    });
    entry("persistence").should("contain", "RangeError").and("not.contain", "ValueError");

    choose("Rust");
    byId("persistence::persistence_diagram_auto").should("be.visible");
    entry("persistence::persistence_diagram_auto")
      .should("contain", "In steps")
      .and("contain", "pub fn persistence_diagram_auto")
      .and("not.contain", "ValueError");
  });

  it("lands on the entry in the language shown from another language's anchor", () => {
    cy.visit("/api/persistence/?lang=python#ripsPersistence");
    byId("rips_persistence").should(($h) => {
      const top = $h[0]!.getBoundingClientRect().top;
      expect(top).to.be.within(0, 200);
    });
  });

  it("says once, with the reason, what a language does not have", () => {
    cy.visit("/api/loading/?lang=python");
    cy.get("main").should(
      "contain.text",
      "The Python package loads its compiled module on import, so it has no load, unload or isLoaded.",
    );
    byId("load").should("not.be.visible");
    cy.get("main").invoke("prop", "innerText").should("not.contain", "Not in the");
    choose("Rust");
    cy.get("main").should("contain.text", "so it has no load, unload, isLoaded or version.");
  });

  it("links the distances of topolab OT, the same code", () => {
    cy.visit("/api/diagrams/?lang=python");
    entry("diagram_wasserstein").should("contain", "topolab OT has the same function");
    byId("diagram_wasserstein")
      .closest(".ref-entry")
      .find('a[href="https://topolab.ai/ot/docs/api/?lang=python#diagram_wasserstein"]')
      .should("be.visible");
  });
});

describe("the earlier URLs", () => {
  for (const [from, path, search, hash] of [
    ["/python/getting-started/", "/getting-started/", "?lang=python", ""],
    ["/rust/getting-started/", "/getting-started/", "?lang=rust", ""],
    ["/python/api/", "/api/", "?lang=python", ""],
    ["/api/js/", "/api/", "", ""],
    ["/api/js/core/functions/ripspersistence/", "/api/persistence/", "", "#ripsPersistence"],
    ["/api/js/core/interfaces/zigzagpersistence/", "/api/types/", "", "#ZigzagPersistence"],
    ["/api/js/ladder/", "/api/ladder/", "", ""],
  ] as const) {
    it(`${from} leads to ${path}${search}${hash}`, () => {
      cy.visit(from);
      cy.location("pathname").should("eq", path);
      cy.location("search").should("eq", search);
      cy.location("hash").should("eq", hash);
      if (search === "?lang=python") cy.get("html").should("have.attr", "data-lang", "python");
      if (search === "?lang=rust") cy.get("html").should("have.attr", "data-lang", "rust");
    });
  }
});

describe("the Changelog", () => {
  it("renders CHANGELOG.md, with the Python package and the crate", () => {
    cy.visit("/changelog/");
    cy.get("main h1").should("have.text", "Changelog");
    cy.get("main h2")
      .should("contain.text", "0.4.0")
      .and("contain.text", "Python package")
      .and("contain.text", "Rust crate");
    cy.get("nav.sidebar").contains("a", "Changelog").should("have.attr", "aria-current", "page");
  });
});
