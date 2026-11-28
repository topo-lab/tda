/// <reference types="cypress" />

export {};

/** Visit with the reader's live-examples choice already made (src/tda-docs/examples/live-setting.ts). */
const visitWith = (path: string, mode: "auto" | "manual", opts: { collapsed?: boolean } = {}) =>
  cy.visit(path, {
    onBeforeLoad: (win) => {
      win.localStorage.setItem("topolab-docs:live-examples", mode);
      win.localStorage.setItem("topolab-docs:live-figures-collapsed", opts.collapsed ? "1" : "0");
    },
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

describe("Čech and witness guide figure", () => {
  it("computes in auto mode when scrolled into view and matches integration values", () => {
    visitWith("/guides/cech-and-witness/", "auto");
    cy.get("[data-testid=cech-witness-example]").scrollIntoView();

    cy.get('[data-testid=cech-witness-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=cech-h1-readout]", { timeout: 30000 }).should(
      "contain.text",
      "Delaunay–Čech H1: (0.128, 0.901), (0.106, 0.495)",
    );
    cy.get("[data-testid=witness-h1-readout]").should(
      "contain.text",
      "Witness H1 (2): (0.000, ∞), (0.000, 0.439)",
    );
    cy.get("[data-testid=cech-summary]").should("contain.text", "40 points, 191 simplices (r ≤ 0.30 solid)");
    cy.get("[data-testid=witness-summary]").should("contain.text", "12 landmarks, 104 simplices at a ≤ 1.00");
    cy.get("[data-testid=cech-witness-example] [role=status]").should(
      "contain.text",
      "Delaunay–Čech 191 simplices, witness 104 simplices.",
    );

    // Geometry SVGs show all 40 points, 95 Delaunay triangulation edges, and 12 highlighted landmarks.
    cy.get("[data-testid=cech-witness-example] .tda-cw__point").should("have.length", 40);
    cy.get("[data-testid=cech-witness-example] .tda-cw__tri-bg").should("have.length", 95);
    cy.get("[data-testid=cech-witness-example] .tda-cw__landmark").should("have.length", 12);

    // Collapsible data tables display both Delaunay–Čech and witness pairs.
    cy.get("[data-testid=cech-witness-table] summary").click();
    cy.get("[data-testid=cech-witness-table] table").should("have.length", 2);
    cy.get("[data-testid=cech-witness-table] table")
      .eq(0)
      .should("contain.text", "10 of 45")
      .and("contain.text", "0.1276")
      .and("contain.text", "0.9013")
      .and("contain.text", "0.1060")
      .and("contain.text", "0.4953");
    cy.get("[data-testid=cech-witness-table] table")
      .eq(1)
      .should("contain.text", "12 landmarks, a = 1.00")
      .and("contain.text", "0.4394")
      .and("contain.text", "∞");
  });

  it("loads no WebAssembly in manual mode until Compute both complexes is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/cech-and-witness/", "manual");
    cy.get("[data-testid=cech-witness-example]").scrollIntoView();

    cy.get('[data-testid=cech-witness-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("astro-island[component-export='CechWitnessExample']").should("not.have.attr", "ssr");
    cy.get("[data-testid=cech-h1-readout]").should("not.exist");
    cy.get("[data-testid=cech-witness-example]").should("contain.text", "Press Compute both complexes");

    // Adjusting both sliders before computing updates preview landmarks/readouts with zero WASM loaded.
    setRange("[data-testid=witness-landmarks]", 6);
    setRange("[data-testid=witness-relaxation]", 2.0);
    cy.get("[data-testid=cech-witness-example]")
      .should("contain.text", "6 / 40")
      .and("contain.text", "a = 2.00");
    cy.get("[data-testid=cech-witness-example] .tda-cw__landmark").should("have.length", 6);
    cy.wait(600).then(() => expect(wasm).to.eq(0));

    // Clicking Compute both complexes loads WASM and evaluates at L = 6, a = 2.0.
    cy.get("[data-testid=cech-witness-example]").contains("button", "Compute both complexes").click();
    cy.get("[data-testid=witness-h1-readout]", { timeout: 30000 }).should(
      "contain.text",
      "Witness H1 (1): (0.000, 1.591)",
    );
    cy.get("[data-testid=witness-summary]").should("contain.text", "6 landmarks, 32 simplices at a ≤ 2.00");
    cy.get("[data-testid=cech-summary]").should("contain.text", "40 points, 191 simplices");
    cy.then(() => expect(wasm).to.be.greaterThan(0));

    // Compute again button remains enabled and recomputes cleanly.
    cy.get("[data-testid=cech-witness-example]")
      .contains("button", "Compute again")
      .should("be.enabled")
      .click();
    cy.get("[data-testid=witness-h1-readout]").should("contain.text", "(0.000, 1.591)");
  });

  it("updates on relaxation and landmark sliders across extremes while keeping Delaunay–Čech fixed", () => {
    visitWith("/guides/cech-and-witness/", "auto");
    cy.get("[data-testid=cech-witness-example]").scrollIntoView();

    cy.get('[data-testid=cech-witness-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=witness-h1-readout]", { timeout: 30000 }).should(
      "contain.text",
      "Witness H1 (2): (0.000, ∞), (0.000, 0.439)",
    );

    // Minimum relaxation a = 0.05: both loops are essential (0, ∞) and stacked with ×2 badge.
    setRange("[data-testid=witness-relaxation]", 0.05);
    cy.get("[data-testid=witness-summary]").should("contain.text", "12 landmarks, 25 simplices at a ≤ 0.05");
    cy.get("[data-testid=witness-h1-readout]").should(
      "contain.text",
      "Witness H1 (2): (0.000, ∞), (0.000, ∞)",
    );
    cy.get("[data-testid=cech-witness-example]").should("contain.text", "×2");
    cy.get("[data-testid=cech-witness-example] .tda-cw__cutoff-label").should("contain.text", "a = 0.05");

    // Raising relaxation to 2.0 fills both loops (no ∞ left).
    setRange("[data-testid=witness-relaxation]", 2.0);
    cy.get("[data-testid=witness-summary]").should("contain.text", "12 landmarks, 201 simplices at a ≤ 2.00");
    cy.get("[data-testid=witness-h1-readout]")
      .should("contain.text", "Witness H1 (2): (0.000, 1.732), (0.000, 0.439)")
      .and("not.contain.text", "∞");

    // Maximum relaxation a = 2.2: simplex count rises to 241, same two finite loops.
    setRange("[data-testid=witness-relaxation]", 2.2);
    cy.get("[data-testid=witness-summary]").should("contain.text", "12 landmarks, 241 simplices at a ≤ 2.20");
    cy.get("[data-testid=witness-h1-readout]").should(
      "contain.text",
      "Witness H1 (2): (0.000, 1.732), (0.000, 0.439)",
    );

    // Minimum landmarks L = 4: neither loop is created.
    setRange("[data-testid=witness-relaxation]", 1.0);
    setRange("[data-testid=witness-landmarks]", 4);
    cy.get("[data-testid=witness-summary]").should("contain.text", "4 landmarks, 9 simplices at a ≤ 1.00");
    cy.get("[data-testid=witness-h1-readout]").should("contain.text", "Witness H1: none");
    cy.get("[data-testid=cech-witness-example] .tda-cw__landmark").should("have.length", 4);

    // L = 6: only the larger loop is created.
    setRange("[data-testid=witness-landmarks]", 6);
    cy.get("[data-testid=witness-summary]").should("contain.text", "6 landmarks, 16 simplices at a ≤ 1.00");
    cy.get("[data-testid=witness-h1-readout]").should("contain.text", "Witness H1 (1): (0.000, ∞)");

    // Maximum landmarks L = 24 at a = 2.0: 1628 simplices, both loops finite.
    setRange("[data-testid=witness-landmarks]", 24);
    setRange("[data-testid=witness-relaxation]", 2.0);
    cy.get("[data-testid=witness-summary]").should(
      "contain.text",
      "24 landmarks, 1628 simplices at a ≤ 2.00",
    );
    cy.get("[data-testid=witness-h1-readout]").should(
      "contain.text",
      "Witness H1 (2): (0.001, 1.797), (0.000, 0.526)",
    );
    cy.get("[data-testid=cech-witness-example] .tda-cw__landmark").should("have.length", 24);

    // Delaunay–Čech readout remained invariant throughout.
    cy.get("[data-testid=cech-summary]").should("contain.text", "40 points, 191 simplices");
    cy.get("[data-testid=cech-h1-readout]").should(
      "contain.text",
      "Delaunay–Čech H1: (0.128, 0.901), (0.106, 0.495)",
    );
  });

  it("computes nothing when hidden and restores cleanly on Show", () => {
    // Starting collapsed in auto mode: figure does not compute while hidden.
    visitWith("/guides/cech-and-witness/", "auto", { collapsed: true });
    cy.get("[data-testid=cech-witness-example]")
      .scrollIntoView()
      .should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=cech-h1-readout]").should("not.exist");

    // Switching to manual before clicking Show proves it stayed uncomputed while collapsed.
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "manual"));
    cy.get("[data-testid=cech-witness-example] button[aria-label='Show figure']").click();
    cy.get("[data-testid=cech-witness-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=cech-h1-readout]").should("not.exist");
    cy.get("[data-testid=cech-witness-example]").contains("button", "Compute both complexes").should("exist");

    // Starting collapsed in auto mode and clicking Show directly computes automatically.
    visitWith("/guides/cech-and-witness/", "auto", { collapsed: true });
    cy.get("[data-testid=cech-witness-example] button[aria-label='Show figure']").click();
    cy.get("[data-testid=cech-h1-readout]", { timeout: 30000 }).should(
      "contain.text",
      "(0.128, 0.901), (0.106, 0.495)",
    );

    // Hide and Show again restores the computed state.
    cy.get("[data-testid=cech-witness-example] button[aria-label='Hide figure']")
      .should("have.attr", "aria-expanded", "true")
      .click();
    cy.get("[data-testid=cech-witness-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=witness-h1-readout]").should("not.exist");

    cy.get("[data-testid=cech-witness-example] button[aria-label='Show figure']")
      .should("have.attr", "aria-expanded", "false")
      .click();
    cy.get("[data-testid=cech-witness-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=witness-h1-readout]").should(
      "contain.text",
      "Witness H1 (2): (0.000, ∞), (0.000, 0.439)",
    );
  });

  it("has no horizontal overflow at 390 px", () => {
    cy.viewport(390, 844);
    visitWith("/guides/cech-and-witness/", "auto");
    cy.get("[data-testid=cech-witness-example]").scrollIntoView();

    cy.get('[data-testid=cech-witness-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=cech-h1-readout]", { timeout: 30000 }).should("contain.text", "(0.128, 0.901)");
    cy.window().then((win) => {
      expect(win.document.documentElement.scrollWidth).to.be.at.most(win.innerWidth);
    });
  });
});
