/// <reference types="cypress" />
/**
 * The reader's language (src/scripts/language.ts, src/styles/language.css): the picker, the language tabs, All,
 * `?lang=`, the choice kept from page to page, the notes of blocks without the language, the API reference in
 * each language, and the earlier URLs.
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

const picker = () => cy.get("select[data-lang-picker]");

/** The text of an API reference entry as shown: its siblings up to the next heading, visible ones only. */
const entry = (id: string) =>
  cy
    .get(`#${id}`)
    .parent()
    .nextUntil(".sl-heading-wrapper")
    .filter(":visible")
    .then(($els) => [...$els].map((el) => (el as HTMLElement).innerText).join("\n"));

describe("the language", () => {
  it("is JavaScript at first, with the picker labelled for assistive technology", () => {
    cy.visit("/getting-started/");
    cy.get("html").should("have.attr", "data-lang", "javascript");
    picker().should("have.value", "javascript");
    picker().closest("label").should("contain.text", "Language");
    visiblePanels().should("deep.equal", ["javascript"]);
    cy.get(".lang-label").filter(":visible").should("have.length", 0);
  });

  it("changes every block with the picker, and is kept on the next page and the next visit", () => {
    cy.visit("/getting-started/");
    picker().select("Python");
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
    picker().should("have.value", "python");
    visiblePanels().should("deep.equal", ["python"]);
    cy.reload();
    visiblePanels().should("deep.equal", ["python"]);
  });

  it("follows a language tab", () => {
    cy.visit("/guides/rips-complex/");
    cy.get(".lang-block").first().contains('[role="tab"]', "Python").click();
    cy.get("html").should("have.attr", "data-lang", "python");
    picker().should("have.value", "python");
    visiblePanels(1).should("deep.equal", ["python"]);
    // The arrow keys move between the tabs, and the language with them.
    cy.get(".lang-block")
      .first()
      .contains('[role="tab"]', "Python")
      .focus()
      .trigger("keydown", { key: "ArrowLeft" });
    cy.get("html").should("have.attr", "data-lang", "javascript");
    cy.focused().should("have.text", "JavaScript");
    visiblePanels(1).should("deep.equal", ["javascript"]);
  });

  it("is set by ?lang=, which is remembered", () => {
    cy.visit("/guides/alpha-complex/?lang=py");
    cy.get("html").should("have.attr", "data-lang", "python");
    cy.visit("/getting-started/");
    picker().should("have.value", "python");
    cy.visit("/getting-started/?lang=javascript");
    visiblePanels().should("deep.equal", ["javascript"]);
  });

  it("shows the JavaScript panel and a note linking the Rust items where a block has no Rust panel", () => {
    cy.visit("/guides/vineyards/?lang=rust");
    visiblePanels().should("deep.equal", ["javascript"]);
    cy.get(".lang-block")
      .first()
      .find('.lang-note[data-lang="rust"]')
      .should("be.visible")
      .and("contain.text", "No Rust version of this example")
      .find("a")
      .should("have.attr", "href", "/api/persistence/?lang=rust#vineyard")
      .click();
    cy.location("pathname").should("eq", "/api/persistence/");
    cy.location("hash").should("eq", "#vineyard");
    cy.get("#vineyard")
      .parent()
      .nextAll(".lang-panels")
      .first()
      .find('.lang-panel[data-lang="rust"]')
      .should("be.visible")
      .and("contain.text", "vineyard::simplicial_vineyard");
    // A block with a Rust panel shows it, and no note.
    cy.visit("/getting-started/?lang=rust");
    visiblePanels().should("deep.equal", ["rust"]);
    cy.get(".lang-note:visible").should("not.exist");
  });

  it("shows every panel under All, labelled, without the tabs", () => {
    cy.visit("/getting-started/?lang=all");
    visiblePanels().should("deep.equal", ["javascript", "python", "rust"]);
    cy.get(".lang-block").first().find(".tablist-wrapper").should("not.be.visible");
    cy.get(".lang-block")
      .first()
      .find(".lang-label")
      .filter(":visible")
      .should("have.length", 3)
      .first()
      .should("have.text", "JavaScript");
    // The table of contents lists the headings of every language.
    cy.get('starlight-toc a[href="#loading-the-module"]').should("be.visible");
    cy.get('starlight-toc a[href="#names-and-options"]').should("be.visible");
    picker().select("JavaScript");
    cy.get('starlight-toc a[href="#names-and-options"]').should("not.be.visible");
    cy.get('starlight-toc a[href="#loading-the-module"]').should("be.visible");
  });

  it("keeps the block in view where it is when the language changes", () => {
    cy.viewport(1440, 900);
    cy.visit("/getting-started/");
    cy.get("#conventions").then(($h) => $h[0]!.scrollIntoView({ behavior: "instant" }));
    cy.get("#conventions").should(($h) => expect($h[0]!.getBoundingClientRect().top).to.be.below(200));
    cy.get("#conventions").then(($h) => {
      const before = $h[0]!.getBoundingClientRect().top;
      // As a keyboard user would, without scrolling the picker into view first.
      picker().select("All", { force: true, scrollBehavior: false });
      cy.get("#conventions").should(($g) =>
        expect($g[0]!.getBoundingClientRect().top, `top, ${before} before`).to.be.closeTo(before, 2),
      );
    });
  });
});

describe("the API reference in each language", () => {
  it("names, signatures, parameters and errors follow the language", () => {
    cy.visit("/api/persistence/?lang=python");
    cy.get("#ripsPersistence").invoke("prop", "innerText").should("eq", "rips_persistence");
    cy.get("#ripsPersistence")
      .parent()
      .nextAll(".lang-panels")
      .first()
      .find(".lang-panel")
      .filter(":visible")
      .should("have.length", 1)
      .and("contain.text", "def rips_persistence(");
    cy.get('starlight-toc a[href="#ripsPersistence"]')
      .invoke("prop", "innerText")
      .should("eq", "rips_persistence");
    cy.get("#ripsPersistence")
      .parent()
      .nextAll("table")
      .first()
      .invoke("prop", "innerText")
      .should("contain", "max_edge_length")
      .and("not.contain", "maxEdgeLength");
    picker().select("JavaScript");
    cy.get("#ripsPersistence").invoke("prop", "innerText").should("eq", "ripsPersistence");
    cy.get("#ripsPersistence")
      .parent()
      .nextAll("table")
      .first()
      .invoke("prop", "innerText")
      .should("contain", "opts.maxEdgeLength")
      .and("contain", "Infinity");
    entry("persistence").should("contain", "RangeError").and("not.contain", "ValueError");
    picker().select("Python");
    entry("persistence").should("contain", "ValueError").and("not.contain", "RangeError");
    picker().select("Rust");
    cy.get("#persistence")
      .parent()
      .nextAll(".lang-panels")
      .first()
      .find(".lang-panel")
      .filter(":visible")
      .should("contain.text", "In steps")
      .and("contain.text", "persistence::persistence_diagram_auto");
  });

  it("marks what one package does not have", () => {
    cy.visit("/api/loading/?lang=python");
    entry("load").should("contain", "Not in the Python package.");
    cy.get("#load").parent().next(".ref-packages").should("have.text", "In npm only.");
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
