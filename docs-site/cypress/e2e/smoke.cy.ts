/// <reference types="cypress" />
import nav from "../../src/tda-docs/nav.json";
import provenance from "../../vendor/tda/PROVENANCE.json";

type Item = { label: string; slug: string } | { label: string; link: string };
type Entry = Item | { label: string; items: Item[] };
// Pages of this site: an entry with a `link` (the Rust reference on docs.rs) is not one.
const SLUGS = (nav as Entry[])
  .flatMap((e) => ("items" in e ? e.items : [e]))
  .flatMap((e) => ("slug" in e ? [e.slug] : []));
// nav.json's "api" entry stands for the generated JavaScript reference, at /api/js/.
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
    firstResult("two-parameter persistence", "/guides/two-parameter-persistence/");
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

    cy.get('[data-testid=alpha-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.contains("button", "Run example").should("be.enabled").click();
    cy.get("[data-testid=alpha-example-output]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=alpha-example-pairs]").should(
      "contain.text",
      "H1: [0.08786725000000002, 0.7883927373008658)",
    );
    cy.get("[data-testid=alpha-example]").should("contain.text", `@topolab/tda ${provenance.version}`);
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

    cy.get('[data-testid=alpha-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=alpha-example-pairs]", { timeout: 30000 }).should(
      "contain.text",
      "0.7883927373008658",
    );
    visitWith("/guides/vineyards/", "auto");
    cy.get(".live-ex").should("have.length", 4).first().scrollIntoView();
    cy.get(".live-ex__out", { timeout: 30000 })
      .first()
      .should("contain.text", "[0, 0] [0, 3, 6]")
      .and("contain.text", "1 1 2");
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li", { timeout: 30000 }).should("have.length", 3);
  });

  it("load no WebAssembly with the switch off until a Run button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/vineyards/", "manual");
    cy.get(".live-ex [data-auto-run]").first().should("have.attr", "aria-checked", "false");
    cy.get(".live-ex").first().scrollIntoView();
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=vineyard-example] [data-auto-run]").should("have.attr", "aria-checked", "false");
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

/** Sets a React-controlled range input as a user would, firing input and change. */
function setRange(selector: string, value: number | string) {
  cy.get(selector).then(($el) => {
    const input = $el[0] as HTMLInputElement;
    const setter = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, "value")!.set!;
    setter.call(input, String(value));
    input.dispatchEvent(new Event("input", { bubbles: true }));
    input.dispatchEvent(new Event("change", { bubbles: true }));
  });
}

describe("Rips complex guide", () => {
  it("computes the Rips complex, barcode, Betti numbers and H1 representative in auto mode", () => {
    visitWith("/guides/rips-complex/", "auto");
    cy.get("[data-testid=rips-example]").scrollIntoView();

    cy.get('[data-testid=rips-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=rips-example-stats]", { timeout: 30000 })
      .should("contain.text", "β₀ = 1")
      .and("contain.text", "β₁ = 1")
      .and("contain.text", "37 edges · 17 triangles");
    cy.get("[data-testid=rips-example-h1]")
      .should("contain.text", "H1 [0.576, 1.609)")
      .and("contain.text", "cycle: 20 edges");
    cy.get("[data-testid=rips-example]").should("contain.text", "1350 simplices");
  });

  it("updates Betti numbers, simplex counts, representative kind and samples interactively", () => {
    visitWith("/guides/rips-complex/", "auto");
    cy.get("[data-testid=rips-example]").scrollIntoView();

    cy.get('[data-testid=rips-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=rips-example-stats]", { timeout: 30000 }).should("contain.text", "β₁ = 1");

    // Moving the edge-length slider below H1 birth drops β₁ to 0 and increases β₀.
    cy.get("[data-testid=rips-example] input[type=range]").then(($input) => {
      const el = $input[0] as HTMLInputElement;
      const setter = Object.getOwnPropertyDescriptor(window.HTMLInputElement.prototype, "value")!.set!;
      setter.call(el, "0.35");
      el.dispatchEvent(new Event("input", { bubbles: true }));
    });
    cy.get("[data-testid=rips-example-stats]")
      .should("contain.text", "β₀ = 12")
      .and("contain.text", "β₁ = 0")
      .and("contain.text", "8 edges · 0 triangles");

    // Switching to cocycles recomputes representatives with kind: 'cocycles'.
    cy.get("[data-testid=rips-example]").contains("button", "Cocycle").click();
    cy.get("[data-testid=rips-example-h1]").should("contain.text", "cocycle: 12 edges");

    // Drawing a new sample changes the H1 pair, and Reset restores the initial cloud.
    cy.get("[data-testid=rips-example]").contains("button", "New sample").click();
    cy.get("[data-testid=rips-example-h1]").should("not.contain.text", "H1 [0.576, 1.609)");
    cy.get("[data-testid=rips-example]").contains("button", "Reset").click();
    cy.get("[data-testid=rips-example-h1]").should("contain.text", "H1 [0.576, 1.609)");
  });

  it("hides and restores the figure cleanly", () => {
    visitWith("/guides/rips-complex/", "auto");
    cy.get("[data-testid=rips-example]").scrollIntoView();

    cy.get('[data-testid=rips-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=rips-example-stats]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=rips-example] .tda-rp__toggle").should("have.attr", "aria-expanded", "true").click();
    cy.get("[data-testid=rips-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=rips-example-stats]").should("not.exist");
    cy.get("[data-testid=rips-example] .tda-rp__toggle")
      .should("have.attr", "aria-expanded", "false")
      .click();
    cy.get("[data-testid=rips-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=rips-example-stats]").should("be.visible");
  });
});

describe("Alpha complex guide figure", () => {
  it("computes in auto mode, updates when weight changes, and hides cleanly", () => {
    visitWith("/guides/alpha-complex/", "auto");
    cy.get("[data-testid=alpha-complex-example]").scrollIntoView();

    cy.get('[data-testid=alpha-complex-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=alpha-complex-main-h1]", { timeout: 30000 }).should(
      "contain.text",
      "(0.0825, 0.5209)",
    );
    cy.get("[data-testid=alpha-complex-stats]").should("contain.text", "β(t) = [1, 1]");

    setRange("[data-testid=alpha-complex-w]", 0.4);
    cy.get("[data-testid=alpha-complex-main-h1]").should("contain.text", "(0.0825, 0.3499)");
    cy.get("[data-testid=alpha-complex-stats]").should("contain.text", "1 hidden");

    cy.get("[data-testid=alpha-complex-example] button.tda-ac__toggle")
      .should("have.attr", "aria-label", "Hide figure")
      .click();
    cy.get("[data-testid=alpha-complex-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=alpha-complex-stats]").should("not.exist");
  });
});

describe("Čech and witness guide figure", () => {
  it("computes in auto mode, updates on relaxation and landmark changes, and hides cleanly", () => {
    visitWith("/guides/cech-and-witness/", "auto");
    cy.get("[data-testid=cech-witness-example]").scrollIntoView();

    cy.get('[data-testid=cech-witness-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=cech-h1-readout]", { timeout: 30000 })
      .should("contain.text", "(0.128, 0.901)")
      .and("contain.text", "(0.106, 0.495)");
    cy.get("[data-testid=witness-h1-readout]")
      .should("contain.text", "Witness H1 (2)")
      .and("contain.text", "(0.000, ∞)")
      .and("contain.text", "(0.000, 0.439)");

    setRange("[data-testid=witness-relaxation]", 2.0);
    cy.get("[data-testid=witness-h1-readout]")
      .should("contain.text", "(0.000, 1.732)")
      .and("not.contain.text", "∞");

    setRange("[data-testid=witness-landmarks]", 6);
    cy.get("[data-testid=witness-h1-readout]").should("contain.text", "Witness H1 (1)");

    cy.get("[data-testid=cech-witness-example] button.tda-cw__toggle")
      .should("have.attr", "aria-label", "Hide figure")
      .click();
    cy.get("[data-testid=cech-witness-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=witness-h1-readout]").should("not.exist");
  });
});

describe("cubical complexes and box filtration figures", () => {
  it("computes the cubical diagram in auto mode, switches T to V, paints, and hides", () => {
    visitWith("/guides/cubical-complexes/", "auto");
    cy.get("[data-testid=cubical-example]").scrollIntoView();

    cy.get('[data-testid=cubical-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=cubical-betti]", { timeout: 30000 }).should("contain.text", "[2, 2, 0]");
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "2 H0, 2 H1");

    // Switching from T- to V-construction separates the diagonal diamond corners.
    cy.get("[data-testid=cubical-mode-v]").click();
    cy.get("[data-testid=cubical-betti]").should("contain.text", "[9, 1, 0]");
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "9 H0, 1 H1");

    // Painting a background pixel in T-construction adds a new component at value 6.
    cy.get("[data-testid=cubical-mode-t]").click();
    cy.get("[data-testid=cubical-betti]").should("contain.text", "[2, 2, 0]");
    cy.get("[data-testid=cubical-grid]").click(10, 10);
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "3 H0, 2 H1");

    // Hide collapses the figure and Show restores it.
    cy.get("[data-testid=cubical-example]").find('button[aria-label="Hide figure"]').click();
    cy.get("[data-testid=cubical-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=cubical-grid]").should("not.exist");
    cy.get("[data-testid=cubical-example]").find('button[aria-label="Show figure"]').click();
    cy.get("[data-testid=cubical-grid]").should("be.visible");
  });

  it("computes the box filtration in auto mode, updates with step and growth, and hides", () => {
    visitWith("/guides/box-filtration/", "auto");
    cy.get("[data-testid=box-filtration-example]").scrollIntoView();

    cy.get('[data-testid=box-filtration-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=box-betti]", { timeout: 30000 }).should(
      "contain.text",
      "At scale 0.9: β0 = 1, β1 = 1",
    );
    cy.get("[data-testid=box-filtration-example] [role=status]").should("contain.text", "19 steps, 66 edges");

    // Changing step j to 14 destroys the H1 loop.
    setRange("[data-testid=box-step-slider]", 14);
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 1.4: β0 = 1, β1 = 0");

    // Changing growth α to 0 stops box growth (0 edges, 12 components).
    setRange("[data-testid=box-growth-slider]", 0);
    cy.get("[data-testid=box-filtration-example] [role=status]").should("contain.text", "0 edges");
    cy.get("[data-testid=box-betti]").should("contain.text", "β0 = 12, β1 = 0");

    // Hide collapses the figure and Show restores it.
    cy.get("[data-testid=box-filtration-example]").find('button[aria-label="Hide figure"]').click();
    cy.get("[data-testid=box-filtration-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=box-plane]").should("not.exist");
    cy.get("[data-testid=box-filtration-example]").find('button[aria-label="Show figure"]').click();
    cy.get("[data-testid=box-plane]").should("be.visible");
  });
});

describe("zigzag persistence figure", () => {
  it("computes the zigzag barcode in auto mode, updates on interaction, and hides", () => {
    visitWith("/guides/zigzag-persistence/", "auto");
    cy.get("[data-testid=zigzag-example]").scrollIntoView();

    cy.get('[data-testid=zigzag-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=zigzag-betti]", { timeout: 30000 }).should("contain.text", "β0 = 1, β1 = 1");
    cy.get("[data-testid=zigzag-op]").should("contain.text", "op 7: insert edge {3, 0}");
    cy.get("[data-testid=zigzag-table] summary").click();
    cy.get("[data-testid=zigzag-table]").should("contain.text", "remove / remove");

    // Step slider moves to operation 9 (removing edge {2, 3} splits off vertex 3).
    cy.get("[data-testid=zigzag-example] input[type=range]").then(($input) => {
      const el = $input[0] as HTMLInputElement;
      const win = el.ownerDocument.defaultView!;
      const set = Object.getOwnPropertyDescriptor(win.HTMLInputElement.prototype, "value")!.set!;
      set.call(el, "9");
      el.dispatchEvent(new win.Event("input", { bubbles: true }));
    });
    cy.get("[data-testid=zigzag-op]").should("contain.text", "op 9: remove edge {2, 3}");
    cy.get("[data-testid=zigzag-betti]").should("contain.text", "β0 = 2, β1 = 0");

    // Switching sequences recomputes zigzagPersistence live.
    cy.get("[data-testid=zigzag-example]").contains("button", "Cap & puncture").click();
    cy.get("[data-testid=zigzag-op]").should("contain.text", "op 7: remove triangle {0, 1, 2}");
    cy.get("[data-testid=zigzag-table]").should("contain.text", "remove / insert");

    // Hide collapses the figure; Show opens it again.
    cy.get("[data-testid=zigzag-example]").find('button[aria-label="Hide figure"]').click();
    cy.get("[data-testid=zigzag-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=zigzag-betti]").should("not.exist");
    cy.get("[data-testid=zigzag-example]").find('button[aria-label="Show figure"]').click();
    cy.get("[data-testid=zigzag-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=zigzag-betti]").should("be.visible");
  });
});

describe("commutative ladders figure", () => {
  it("computes the CL(4) decomposition in auto mode, updates on interaction, and hides", () => {
    visitWith("/guides/commutative-ladders/", "auto");
    cy.get("[data-testid=ladder-example]").scrollIntoView();

    cy.get('[data-testid=ladder-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=ladder-summands]", { timeout: 30000 }).should(
      "contain.text",
      "[1,2]_2 ⊔ [2,3]_1 × 1",
    );
    cy.get("[data-testid=ladder-meta]").should("contain.text", "isIntervalDecomposable: true · 92 simplices");

    // Adding the center point fills the upper loop at col 2, breaking the two-row coupling.
    cy.get("[data-testid=ladder-example]").contains("button", "With center point").click();
    cy.get("[data-testid=ladder-summands]", { timeout: 30000 })
      .should("contain.text", "[1,1]_2 × 1")
      .and("contain.text", "[2,3]_1 × 1");

    // Switching to H0 recomputes the decomposition in degree 0.
    cy.get("[data-testid=ladder-example]").contains("button", "H0").click();
    cy.get("[data-testid=ladder-summands]", { timeout: 30000 })
      .should("contain.text", "[1,4]_2 ⊔ [1,4]_1 × 1")
      .and("contain.text", "[1,1]_1 × 3");

    // Hide collapses the figure; Show opens it again.
    cy.get("[data-testid=ladder-example]").find('button[aria-label="Hide figure"]').click();
    cy.get("[data-testid=ladder-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=ladder-summands]").should("not.exist");
    cy.get("[data-testid=ladder-example]").find('button[aria-label="Show figure"]').click();
    cy.get("[data-testid=ladder-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=ladder-summands]").should("be.visible");
  });
});

describe("Diagram distances and Vectorizations figures", () => {
  it("computes bottleneck and Wasserstein distances, switches order, and collapses on Hide", () => {
    visitWith("/guides/diagram-distances/", "auto");
    cy.get("[data-testid=diagram-distances-example]").scrollIntoView();

    cy.get('[data-testid=diagram-distances-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=dd-bottleneck-distance]", { timeout: 30000 }).should("contain.text", "0.850");
    cy.get("[data-testid=dd-wasserstein-distance]").should("contain.text", "2.200");

    // Raising the Wasserstein order switches the matching and lowers the distance toward dB.
    cy.get("[data-testid=dd-order-2]").click();
    cy.get("[data-testid=dd-wasserstein-distance]").should("contain.text", "1.242");

    // Moving a point updates the computed bottleneck distance.
    setRange("[data-testid=diagram-distances-example] input[type=range]:first", "0.2");
    cy.get("[data-testid=dd-bottleneck-distance]").should("not.contain.text", "0.850");

    // Hide collapses the figure body; Show restores it.
    cy.get("[data-testid=diagram-distances-example] .tda-dd__toggle").click();
    cy.get("[data-testid=diagram-distances-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=dd-bottleneck-distance]").should("not.exist");
    cy.get("[data-testid=diagram-distances-example] .tda-dd__toggle")
      .should("have.attr", "aria-label", "Show figure")
      .click();
    cy.get("[data-testid=dd-bottleneck-distance]").should("be.visible");
  });

  it("computes landscape, image, and Betti curve, updates on sliders, and collapses on Hide", () => {
    visitWith("/guides/vectorizations/", "auto");
    cy.get("[data-testid=vectorizations-example]").scrollIntoView();

    cy.get('[data-testid=vectorizations-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=vz-landscape-peak]", { timeout: 30000 }).should("contain.text", "1.700");
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "3.317");
    cy.get("[data-testid=vz-betti-peak]").should("contain.text", "4");

    // Adjusting sigma and resolution recomputes the persistence image.
    setRange("[data-testid=vz-sigma]", "0.8");
    cy.get("[data-testid=vz-image-peak]").should("not.contain.text", "3.317");
    setRange("[data-testid=vz-resolution]", "10");
    cy.get("[data-testid=vectorizations-example]").should("contain.text", "10×10");

    // Hide collapses the figure body; Show restores it.
    cy.get("[data-testid=vectorizations-example] .tda-vz__toggle").click();
    cy.get("[data-testid=vectorizations-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=vz-landscape-peak]").should("not.exist");
    cy.get("[data-testid=vectorizations-example] .tda-vz__toggle")
      .should("have.attr", "aria-label", "Show figure")
      .click();
    cy.get("[data-testid=vz-landscape-peak]").should("be.visible");
  });
});

describe("Ellipsoid complexes figure", () => {
  it("computes in auto mode, responds to sliders, and hides on toggle", () => {
    visitWith("/guides/ellipsoid-complexes/", "auto");
    cy.get("[data-testid=ellipsoid-example]").scrollIntoView();

    cy.get('[data-testid=ellipsoid-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=ellipsoid-summary]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=ellipsoid-rips-h1]").should("contain.text", "[0.619, 1.499)");
    cy.get("[data-testid=ellipsoid-aniso-h1]").should("contain.text", "[0.620, 2.800)");
    cy.get("[data-testid=ellipsoid-rips-betti]").should("contain.text", "β0 = 1, β1 = 0");
    cy.get("[data-testid=ellipsoid-aniso-betti]").should("contain.text", "β0 = 1, β1 = 1");

    setRange("[data-testid=ellipsoid-axes-slider]", 3);
    cy.get("[data-testid=ellipsoid-aniso-h1]").should("contain.text", "[0.620, 3.947)");

    setRange("[data-testid=ellipsoid-scale-slider]", 1);
    cy.get("[data-testid=ellipsoid-rips-betti]").should("contain.text", "β0 = 1, β1 = 1");

    cy.get("[data-testid=ellipsoid-example] .tda-el__toggle").click();
    cy.get("[data-testid=ellipsoid-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=ellipsoid-summary]").should("not.exist");
    cy.get("[data-testid=ellipsoid-example] .tda-el__toggle")
      .should("have.attr", "aria-label", "Show figure")
      .click();
    cy.get("[data-testid=ellipsoid-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=ellipsoid-summary]").should("be.visible");
  });
});

describe("Wing complex figure", () => {
  it("computes in auto mode, responds to sliders, and hides on toggle", () => {
    visitWith("/guides/wing-complex/", "auto");
    cy.get("[data-testid=wing-example]").scrollIntoView();

    cy.get('[data-testid=wing-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=wing-summary]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=wing-h1]").should("contain.text", "[0.279, 1.190)");
    cy.get("[data-testid=wing-betti]").should("contain.text", "β0 = 1, β1 = 1");
    cy.get("[data-testid=wing-curvature]").should("contain.text", "24 osculating");

    setRange("[data-testid=wing-theta-slider]", 45);
    cy.get("[data-testid=wing-h1]").should("contain.text", "[0.494, 1.267)");

    setRange("[data-testid=wing-eps-slider]", 1.4);
    cy.get("[data-testid=wing-betti]").should("contain.text", "β0 = 1, β1 = 0");

    cy.get("[data-testid=wing-example] .tda-wg__toggle").click();
    cy.get("[data-testid=wing-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=wing-summary]").should("not.exist");
    cy.get("[data-testid=wing-example] .tda-wg__toggle")
      .should("have.attr", "aria-label", "Show figure")
      .click();
    cy.get("[data-testid=wing-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=wing-summary]").should("be.visible");
  });
});

describe("Two-parameter persistence figure", () => {
  it("computes in auto mode, follows the line and the degree, and hides on toggle", () => {
    visitWith("/guides/two-parameter-persistence/", "auto");
    cy.get("[data-testid=two-parameter-example]").scrollIntoView();

    cy.get('[data-testid=two-parameter-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=tp-summary]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=tp-presentation]").should("contain.text", "20 generators, 27 relations");
    cy.get("[data-testid=tp-bars]").should("have.text", "1 bar");
    cy.get("[data-testid=tp-dimension]").should("contain.text", "dimension 1: 1 bar contains t = 0");

    cy.get("[data-testid=tp-plane]").focus().trigger("keydown", { key: "ArrowRight" });
    cy.get("[data-testid=tp-complex]").should("have.text", "122 points, 2,485 edges");

    cy.get("[data-testid=tp-degree-0]").click();
    cy.get("[data-testid=tp-presentation]").should("contain.text", "130 generators, 187 relations");

    cy.get("[data-testid=two-parameter-example] .tda-tp__toggle").click();
    cy.get("[data-testid=two-parameter-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=tp-summary]").should("not.exist");
    cy.get("[data-testid=two-parameter-example] .tda-tp__toggle")
      .should("have.attr", "aria-label", "Show figure")
      .click();
    cy.get("[data-testid=two-parameter-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=tp-summary]").should("be.visible");
  });
});

describe("k-fold cover, coupled alpha and volume-optimal cycles figures", () => {
  it("k-fold cover computes in auto mode, updates when k changes, and hides", () => {
    visitWith("/guides/k-fold-cover/", "auto");
    cy.get("[data-testid=kfold-cover-example]").scrollIntoView();

    cy.get('[data-testid=kfold-cover-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=kfold-cover-lead-h1]", { timeout: 30000 }).should("contain.text", "(0.033, 0.319)");
    cy.get("[data-testid=kfold-cover-stats]").should("contain.text", "[1, 0, 0, 0]");
    cy.get("[data-testid=kfold-cover-example] .tda-kf__kbtn").contains("2").click();
    cy.get("[data-testid=kfold-cover-lead-h1]", { timeout: 30000 }).should("contain.text", "(0.129, 0.923)");
    cy.get("[data-testid=kfold-cover-stats]").should("contain.text", "[1, 1, 0, 0]");
    cy.get("[data-testid=kfold-cover-example] .tda-kf__toggle").click();
    cy.get("[data-testid=kfold-cover-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=kfold-cover-example] .tda-kf__panels").should("not.exist");
  });

  it("coupled alpha computes in auto mode, updates when a point colour is toggled, and hides", () => {
    visitWith("/guides/coupled-alpha/", "auto");
    cy.get("[data-testid=coupled-alpha-example]").scrollIntoView();

    cy.get('[data-testid=coupled-alpha-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=coupled-alpha-betti-lower]", { timeout: 30000 }).should("have.text", "[1, 2, 0]");
    cy.get("[data-testid=coupled-alpha-betti-upper]").should("have.text", "[1, 1, 0]");
    cy.get("[data-testid=coupled-alpha-pt-5]").click();
    cy.get("[data-testid=coupled-alpha-betti-lower]", { timeout: 30000 }).should("have.text", "[1, 1, 0]");
    cy.get("[data-testid=coupled-alpha-betti-upper]").should("have.text", "[1, 1, 0]");
    cy.get("[data-testid=coupled-alpha-example] .tda-ca__toggle").click();
    cy.get("[data-testid=coupled-alpha-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=coupled-alpha-example] .tda-ca__panels").should("not.exist");
  });

  it("volume-optimal cycles computes in auto mode, updates when another H1 pair is selected, and hides", () => {
    visitWith("/guides/volume-optimal-cycles/", "auto");
    cy.get("[data-testid=voc-example]").scrollIntoView();

    cy.get('[data-testid=voc-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=voc-selected-pair]", { timeout: 30000 }).should("contain.text", "(0.050, 0.459)");
    cy.get("[data-testid=voc-selected-volume]").should("have.text", "8 triangles");
    cy.get("[data-testid=voc-example] .tda-voc__vol-tri").should("have.length", 8);
    cy.get("[data-testid=voc-pair-1]").click();
    cy.get("[data-testid=voc-selected-pair]").should("contain.text", "(0.070, 0.231)");
    cy.get("[data-testid=voc-selected-volume]").should("have.text", "5 triangles");
    cy.get("[data-testid=voc-example] .tda-voc__vol-tri").should("have.length", 5);
    cy.get("[data-testid=voc-example] .tda-voc__toggle").click();
    cy.get("[data-testid=voc-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=voc-example] .tda-voc__panels").should("not.exist");
  });
});
