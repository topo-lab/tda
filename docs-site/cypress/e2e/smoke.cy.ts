/// <reference types="cypress" />
import nav from "../../src/tda-docs/nav.json";

type Entry = { label: string; slug: string } | { label: string; items: { label: string; slug: string }[] };
const SLUGS = (nav as Entry[]).flatMap((e) => ("items" in e ? e.items : [e])).map((e) => e.slug);
// nav.json's "api" entry stands for the generated reference, which lives per language: /api/js/ for now.
const href = (slug: string) => (slug === "api" ? "/api/js/" : slug === "index" ? "/" : `/${slug}/`);

describe("every page renders", () => {
  it("the entry page is the Overview, with the sidebar", () => {
    cy.visit("/");
    cy.get("main h1").should("have.text", "Overview");
    cy.get("nav.sidebar").contains("a", "Getting started").click();
    cy.location("pathname").should("eq", "/getting-started/");
  });

  for (const slug of SLUGS) {
    it(slug, () => {
      cy.visit(href(slug));
      cy.get("main h1").should("not.be.empty");
      cy.get("main .sl-markdown-content").children().should("have.length.greaterThan", 0);
      cy.get("nav.sidebar").should("exist");
    });
  }

  it("every URL of the sitemap answers with a page", () => {
    cy.request("/sitemap-0.xml").then(({ body }) => {
      const paths = [...(body as string).matchAll(/<loc>https:\/\/topolab\.ai(\/[^<]*)<\/loc>/g)].map(
        (m) => m[1]!,
      );
      expect(paths.length).to.be.greaterThan(160);
      for (const p of paths)
        cy.request(p)
          .its("body")
          .should("match", /<h1[^>]*>[^<]+<\/h1>/);
    });
  });

  it("an unknown path is the 404 page", () => {
    cy.visit("/no-such-page/", { failOnStatusCode: false });
    cy.get("h1").should("contain.text", "404");
  });
});

/** Types a query into the open search dialog and checks the first result's link. */
function firstResult(query: string, href: string) {
  cy.get(".pagefind-ui__search-input").clear().type(query);
  cy.get(".pagefind-ui__result-link").should(($links) => {
    expect($links.first().attr("href"), `first result for "${query}"`).to.eq(href);
  });
}

describe("search", () => {
  it("finds the alpha complex", () => {
    cy.visit("/");
    cy.get("site-search button[data-open-modal]").click();
    cy.get(".pagefind-ui__search-input").type("alpha");
    cy.get(".pagefind-ui__result-link").should("have.length.greaterThan", 2);
    cy.get(".pagefind-ui__results")
      .should("contain.text", "alphaPersistence")
      .and("contain.text", "alphaComplex");
    cy.get(".pagefind-ui__search-input").type(" complex");
    cy.get(".pagefind-ui__result-link").first().should("have.text", "Alpha complex");
    // The ranking fields are not listed under the results.
    cy.get(".pagefind-ui__result-tag").should("not.be.visible");
    cy.get(".pagefind-ui__result-link").first().click();
    cy.location("pathname").should("eq", "/guides/alpha-complex/");
    cy.get("main h1").should("have.text", "Alpha complex");
  });

  it("lists the guide first for a concept and the API page first for a symbol", () => {
    cy.visit("/");
    cy.get("site-search button[data-open-modal]").click();
    firstResult("rips complex", "/guides/rips-complex/");
    firstResult("zigzag persistence", "/guides/zigzag-persistence/");
    firstResult("cubical complex", "/guides/cubical-complexes/");
    firstResult("alphaPersistence", "/api/js/core/functions/alphapersistence/");
    firstResult("ripsPersistence", "/api/js/core/functions/ripspersistence/");
  });
});

/** Visit with the reader's live-examples choice already made (src/tda-docs/examples/live-setting.ts). */
const visitWith = (path: string, mode: "auto" | "manual") =>
  cy.visit(path, { onBeforeLoad: (win) => win.localStorage.setItem("topolab-docs:live-examples", mode) });

describe("the live example", () => {
  it("loads the WebAssembly module and draws the alpha barcode", () => {
    visitWith("/getting-started/", "manual");
    cy.get("[data-testid=alpha-example]").scrollIntoView();
    cy.contains("button", "Run example").should("be.enabled").click();
    cy.get("[data-testid=alpha-example-output]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=alpha-example-pairs]").should(
      "contain.text",
      "H1: [0.08786725000000002, 0.7883927373008658)",
    );
    cy.get("[data-testid=alpha-example]").should("contain.text", "@topolab/tda 0.3.0");
    cy.contains("bettiNumbers(diagram, 0.3)").parent().should("contain.text", "[1, 1, 0, 0]");
    // Identifiers keep their case under the uppercase kicker; the barcode's ticks are round values.
    cy.get("[data-testid=alpha-example] .tda-ex__id")
      .first()
      .should("have.text", "alphaPersistence")
      .and("have.css", "text-transform", "none");
    cy.get(".tda-ex__barcode text").then(($t) => {
      const ticks = [...$t].map((t) => t.textContent ?? "").filter((t) => /^[\d.]+$/.test(t));
      expect(ticks).to.deep.eq(["0", "0.2", "0.4", "0.6", "0.8"]);
    });
  });
});

describe("live examples", () => {
  it("run by themselves when they scroll into view, and print what the comments say", () => {
    visitWith("/getting-started/", "auto");
    cy.get("[data-testid=alpha-example]").scrollIntoView();
    cy.get("[data-testid=alpha-example-pairs]", { timeout: 30000 }).should(
      "contain.text",
      "0.7883927373008658",
    );
    visitWith("/guides/vineyards/", "auto");
    cy.get(".live-ex").should("have.length", 3).first().scrollIntoView();
    cy.get(".live-ex__out", { timeout: 30000 })
      .first()
      .should("contain.text", "[0, 0] [0, 3, 6]")
      .and("contain.text", "1 1 2");
    cy.get("[data-testid=vineyard-example]").scrollIntoView();
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li", { timeout: 30000 }).should("have.length", 3);
  });

  it("load no WebAssembly with the switch off until a Run button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/vineyards/", "manual");
    cy.get("[data-live-switch]").first().should("have.attr", "aria-pressed", "false");
    cy.get(".live-ex").first().scrollIntoView();
    cy.get("[data-testid=vineyard-example]").scrollIntoView();
    cy.wait(1000).then(() => expect(wasm).to.eq(0));
    cy.get(".live-ex__out").first().should("not.be.visible");
    cy.get(".live-ex__run").first().click();
    cy.get(".live-ex__out", { timeout: 30000 }).first().should("contain.text", "[0, 0.5, 1]");
  });
});

describe("the sidebar", () => {
  it("scrolls to the current page on a deep link into the API reference", () => {
    cy.viewport(1440, 600);
    cy.visit("/api/js/core/interfaces/zigzagpersistence/");
    cy.get("#starlight__sidebar").then(($pane) => {
      const box = $pane[0]!.getBoundingClientRect();
      const link = $pane[0]!.querySelector('[aria-current="page"]')!.getBoundingClientRect();
      expect(link.top, "link top").to.be.at.least(box.top);
      expect(link.bottom, "link bottom").to.be.at.most(box.bottom);
    });
  });

  it("keeps its scroll position when a sidebar link is followed", () => {
    cy.viewport(1440, 600);
    cy.visit("/api/js/core/functions/ripspersistence/");
    cy.get("#starlight__sidebar")
      .invoke("scrollTop")
      .then((before) => {
        // The link is in view below the current one. Cypress would otherwise scroll the pane itself before the
        // click, and the test would compare against a position the page never chose.
        cy.get('#starlight__sidebar a[href$="/api/js/core/functions/zigzagpersistence/"]').click({
          scrollBehavior: false,
        });
        cy.location("pathname").should("eq", "/api/js/core/functions/zigzagpersistence/");
        cy.get("#starlight__sidebar").invoke("scrollTop").should("eq", before);
      });
  });
});

/** Indices of the characters of `el`'s text that start a new line box. */
function lineStarts(el: HTMLElement): number[] {
  const starts: number[] = [];
  const range = document.createRange();
  const walker = document.createTreeWalker(el, NodeFilter.SHOW_TEXT);
  let index = 0;
  let lastTop: number | null = null;
  for (let node = walker.nextNode(); node; node = walker.nextNode()) {
    for (let i = 0; i < (node as Text).length; i++, index++) {
      range.setStart(node, i);
      range.setEnd(node, i + 1);
      const rect = range.getClientRects()[0];
      if (!rect) continue;
      if (lastTop !== null && rect.top > lastTop + 2) starts.push(index);
      lastTop = rect.top;
    }
  }
  return starts;
}

describe("the API reference", () => {
  for (const width of [1440, 320]) {
    it(`breaks long names in the sidebar only between their words at ${width}px`, () => {
      cy.viewport(width, 800);
      cy.visit("/api/js/core/interfaces/coupledalphacomplexoptions/");
      if (width < 800) cy.get("button.sl-menu-button").click();
      cy.get('#starlight__sidebar a[href$="/coupledalphacomplexoptions/"] > span').should(
        "have.html",
        "Coupled<wbr>Alpha<wbr>Complex<wbr>Options",
      );
      cy.get('#starlight__sidebar a[href*="/api/"] > span').each(($span) => {
        const span = $span[0]!;
        const text = span.textContent ?? "";
        for (const i of lineStarts(span))
          expect(/[a-z0-9]/.test(text[i - 1]!) && /[A-Z]/.test(text[i]!), `${text} wraps at ${i}`).to.eq(
            true,
          );
      });
    });
  }

  it("writes a union in a table cell without a bar before its first member", () => {
    cy.visit("/api/js/core/functions/ripscomplex/");
    cy.contains(".sl-markdown-content td", "PointCloud")
      .invoke("text")
      .should("match", /^PointCloud \| DistanceMatrix$/);
    cy.get(".sl-markdown-content td").each(($td) => expect($td.text().trim()).not.to.match(/^\|/));
  });
});

describe("phones (390 px)", () => {
  beforeEach(() => cy.viewport(390, 844));
  for (const slug of [
    "",
    ...SLUGS.filter((s) => s !== "api"),
    "api",
    "api/js/core/functions/alphapersistence",
    "api/js/ladder",
  ]) {
    it(`no horizontal overflow on /${slug}`, () => {
      cy.visit(slug === "" ? "/" : href(slug));
      cy.document().then((doc) => {
        expect(doc.documentElement.scrollWidth, "scrollWidth").to.be.at.most(doc.documentElement.clientWidth);
      });
    });
  }

  it("the table of which function to call fits the phone", () => {
    cy.visit("/getting-started/");
    cy.contains("table", "cechPersistence").then(($table) => {
      expect($table[0]!.scrollWidth, "table scrollWidth").to.be.at.most($table[0]!.clientWidth);
      expect($table.find("th")).to.have.length(2);
    });
    cy.contains("p", "For the Čech diagram, cechPersistence is the one call.").should("exist");
  });

  it("the menu opens on a phone", () => {
    cy.visit("/guides/rips-complex/");
    cy.get("button.sl-menu-button").click();
    cy.get("#starlight__sidebar").contains("a", "Box filtration").click();
    cy.location("pathname").should("eq", "/guides/box-filtration/");
  });
});

/** Sets a React-controlled `<input type="range">` value and dispatches input/change events. */
function setRangeValue(selector: string, value: number) {
  cy.get(selector).then(($el) => {
    const input = $el[0] as HTMLInputElement;
    const setter = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, "value")!.set!;
    setter.call(input, String(value));
    input.dispatchEvent(new Event("input", { bubbles: true }));
    input.dispatchEvent(new Event("change", { bubbles: true }));
  });
}

describe("Ellipsoid complexes figure", () => {
  it("computes in auto mode, responds to sliders, and hides on toggle", () => {
    visitWith("/guides/ellipsoid-complexes/", "auto");
    cy.get("[data-testid=ellipsoid-example]").scrollIntoView();
    cy.get("[data-testid=ellipsoid-summary]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=ellipsoid-rips-h1]").should("contain.text", "[0.619, 1.499)");
    cy.get("[data-testid=ellipsoid-aniso-h1]").should("contain.text", "[0.620, 2.800)");
    cy.get("[data-testid=ellipsoid-rips-betti]").should("contain.text", "β0 = 1, β1 = 0");
    cy.get("[data-testid=ellipsoid-aniso-betti]").should("contain.text", "β0 = 1, β1 = 1");

    setRangeValue("[data-testid=ellipsoid-axes-slider]", 3);
    cy.get("[data-testid=ellipsoid-aniso-h1]").should("contain.text", "[0.620, 3.947)");

    setRangeValue("[data-testid=ellipsoid-scale-slider]", 1);
    cy.get("[data-testid=ellipsoid-rips-betti]").should("contain.text", "β0 = 1, β1 = 1");

    cy.get("[data-testid=ellipsoid-example] .tda-el__toggle").click();
    cy.get("[data-testid=ellipsoid-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=ellipsoid-summary]").should("not.exist");
    cy.get("[data-testid=ellipsoid-example] .tda-el__toggle").should("contain.text", "Show").click();
    cy.get("[data-testid=ellipsoid-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=ellipsoid-summary]").should("be.visible");
  });
});

describe("Wing complex figure", () => {
  it("computes in auto mode, responds to sliders, and hides on toggle", () => {
    visitWith("/guides/wing-complex/", "auto");
    cy.get("[data-testid=wing-example]").scrollIntoView();
    cy.get("[data-testid=wing-summary]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=wing-h1]").should("contain.text", "[0.279, 1.190)");
    cy.get("[data-testid=wing-betti]").should("contain.text", "β0 = 1, β1 = 1");
    cy.get("[data-testid=wing-curvature]").should("contain.text", "24 osculating");

    setRangeValue("[data-testid=wing-theta-slider]", 45);
    cy.get("[data-testid=wing-h1]").should("contain.text", "[0.494, 1.267)");

    setRangeValue("[data-testid=wing-eps-slider]", 1.4);
    cy.get("[data-testid=wing-betti]").should("contain.text", "β0 = 1, β1 = 0");

    cy.get("[data-testid=wing-example] .tda-wg__toggle").click();
    cy.get("[data-testid=wing-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=wing-summary]").should("not.exist");
    cy.get("[data-testid=wing-example] .tda-wg__toggle").should("contain.text", "Show").click();
    cy.get("[data-testid=wing-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=wing-summary]").should("be.visible");
  });
});
