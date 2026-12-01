/**
 * End-to-end tests of the Two-parameter persistence guide figure (TwoParameterExample.tsx).
 * Values asserted here are established independently by test/integration/two-parameter-figure.test.ts: the
 * Hilbert function against the Rips complexes of the sublevel sets, the barcode along a line against the
 * persistence of the bifiltration pushed onto it, the arrangement's bars against a reduction per line.
 */

const PATH = "/guides/two-parameter-persistence/";
const FIG = "[data-testid=two-parameter-example]";

const visitWith = (path: string, mode: "auto" | "manual", collapsed?: boolean) =>
  cy.visit(path, {
    onBeforeLoad: (win) => {
      win.localStorage.setItem("topolab-docs:live-examples", mode);
      if (collapsed !== undefined) {
        win.localStorage.setItem("topolab-docs:live-figures-collapsed", collapsed ? "1" : "0");
      }
      cy.spy(win.console, "error").as("consoleError");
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

/** Replaces the text of a React-controlled textarea at once, as a paste would. */
function setText(selector: string, value: string) {
  cy.get(selector).then(($el) => {
    const area = $el[0] as HTMLTextAreaElement;
    const setter = Object.getOwnPropertyDescriptor(HTMLTextAreaElement.prototype, "value")!.set!;
    setter.call(area, value);
    area.dispatchEvent(new Event("input", { bubbles: true }));
  });
}

/** A pointer stroke on the plane from the centre of `from` (an element of it) by (dx, dy) pixels. */
function dragOnPlane(from: string, dx: number, dy: number) {
  cy.get(from).then(($h) => {
    const r = $h[0]!.getBoundingClientRect();
    const x = r.left + r.width / 2;
    const y = r.top + r.height / 2;
    const opts = { scrollBehavior: false as const, button: 0, pointerType: "mouse", pointerId: 1 };
    cy.get("[data-testid=tp-plane]")
      .trigger("pointerdown", { ...opts, clientX: x, clientY: y })
      .trigger("pointermove", { ...opts, clientX: x + dx / 2, clientY: y + dy / 2 })
      .trigger("pointermove", { ...opts, clientX: x + dx, clientY: y + dy })
      .trigger("pointerup", { ...opts, clientX: x + dx, clientY: y + dy });
  });
}

const noConsoleErrors = () => cy.get("@consoleError").should("not.have.been.called");

function computedDefault() {
  cy.get(FIG).scrollIntoView();
  cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
  cy.get("[data-testid=tp-summary]", { timeout: 30000 }).should("be.visible");
}

describe("Two-parameter persistence figure", () => {
  it("computes in auto mode when scrolled into view and shows integration-verified results", () => {
    visitWith(PATH, "auto", false);
    computedDefault();

    cy.get(`${FIG} .tda-tp__head`).should("contain.text", "functionRipsPresentation");
    cy.get("[data-testid=tp-presentation]")
      .should("contain.text", "Presentation · 20 generators, 27 relations")
      .and("contain.text", "grades on a 21 × 26 grid, coarsened to 40 bins per axis");
    cy.get("[data-testid=tp-line]").should("contain.text", "{ point: [0.6, 1], angle: 70 }");
    cy.get("[data-testid=tp-dimension]")
      .should("contain.text", "At the square handle (0.600, 1.000)")
      .and("contain.text", "dimension 1: 1 bar contains t = 0");
    cy.get("[data-testid=tp-arrangement]").should("contain.text", "203 anchors, 6,798 cells, 72 templates");
    cy.get("[data-testid=tp-bars]").should("have.text", "1 bar");
    cy.get("[data-testid=tp-complex]").should("have.text", "120 points, 2,401 edges");
    cy.get(`${FIG} [role=status]`).should("contain.text", "(H1, 200 points)");
    cy.get(`${FIG} .tda-tp__run button`).should("have.text", "Compute again");

    // What is drawn: 200 points, the shaded Hilbert function, ξ₀ and ξ₁, the line, one bar beside it and one below.
    cy.get(`${FIG} [data-testid=tp-points] circle`).should("have.length", 200);
    cy.get(`${FIG} [data-testid=tp-points] circle.tda-tp__point--out`).should("have.length", 80);
    cy.get(`${FIG} [data-testid=tp-plane] path.tda-tp__heat`).should("have.length", 2);
    cy.get(`${FIG} [data-testid=tp-plane] circle.tda-tp__xi0`).should("have.length.greaterThan", 0);
    cy.get(`${FIG} [data-testid=tp-plane] rect.tda-tp__xi1`).should("have.length.greaterThan", 0);
    cy.get(`${FIG} [data-testid=tp-plane] line.tda-tp__line`).should("have.length", 1);
    cy.get(`${FIG} [data-testid=tp-plane] line.tda-tp__lane--h1`).should("have.length", 1);
    cy.get(`${FIG} [data-testid=tp-barcode] g.tda-tp__bar--h1`).should("have.length", 1);

    // The barcode table: the bar, and where on the line it is created and destroyed.
    cy.get(`${FIG} details.tda-tp__data`).eq(0).find("summary").click();
    cy.get(`${FIG} details.tda-tp__data`).eq(0).find("tbody tr").should("have.length", 1);
    cy.get(`${FIG} details.tda-tp__data`)
      .eq(0)
      .find("tbody tr")
      .first()
      .should("contain.text", "-0.239")
      .and("contain.text", "0.634")
      .and("contain.text", "(0.518, 0.776)")
      .and("contain.text", "(0.817, 1.596)");
    cy.get(`${FIG} details.tda-tp__data`).eq(1).find("summary").click();
    cy.get(`${FIG} details.tda-tp__data`)
      .eq(1)
      .find("tbody")
      .should("contain.text", "ξ₀")
      .and("contain.text", "ξ₁")
      .and("contain.text", "ξ₂");
    noConsoleErrors();
  });

  it("loads no WebAssembly in manual mode until the button is pressed; the points need none", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith(PATH, "manual", false);
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=tp-summary]").should("not.exist");
    cy.get(`${FIG} .tda-tp__run button`).should("have.text", "Compute the module").and("be.enabled");
    cy.get(FIG).should("contain.text", "The module appears after computation.");
    cy.get(FIG).should("contain.text", "The barcode appears after computation.");
    // The cloud and the complex at the square handle are drawn in JavaScript, before any module.
    cy.get("[data-testid=tp-complex]").should("have.text", "120 points, 2,401 edges");
    setRange("[data-testid=tp-angle-slider]", 45);
    cy.get(FIG).should("contain.text", "θ = 45°");
    cy.wait(500).then(() => expect(wasm).to.eq(0));

    cy.get(`${FIG} .tda-tp__run button`).click();
    cy.get("[data-testid=tp-summary]", { timeout: 30000 }).should("be.visible");
    cy.then(() => expect(wasm).to.be.greaterThan(0));
    cy.get("[data-testid=tp-line]").should("contain.text", "{ point: [0.6, 1], angle: 45 }");
    cy.get(`${FIG} details.tda-tp__data`).eq(0).find("summary").click();
    cy.get(`${FIG} details.tda-tp__data`)
      .eq(0)
      .find("tbody")
      .should("contain.text", "-0.188")
      .and("contain.text", "0.478")
      .and("contain.text", "(0.467, 0.867)")
      .and("contain.text", "(0.938, 1.338)");
    noConsoleErrors();
  });

  it("a known input: 50 points, no bins, a reduction per line, gives the bar the API gives", () => {
    visitWith(PATH, "auto", false);
    computedDefault();
    setRange("[data-testid=tp-n-slider]", 50);
    cy.get("[data-testid=tp-bins-0]").click().should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=tp-arrangement]").should(
      "contain.text",
      "not built without bins (a module this fine can have millions of cells); barcodes by a reduction per line",
    );
    cy.get("[data-testid=tp-source-reduction]").click().should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=tp-arrangement]").should(
      "contain.text",
      "not built; barcodes by a reduction per line",
    );
    cy.get("[data-testid=tp-presentation]")
      .should("contain.text", "9 generators, 10 relations")
      .and("contain.text", "grades on a 10 × 12 grid")
      .and("not.contain.text", "coarsened");
    cy.get("[data-testid=tp-bars]").should("have.text", "1 bar");
    cy.get("[data-testid=tp-dimension]").should("contain.text", "dimension 0: 0 bars contain t = 0");
    cy.get("[data-testid=tp-complex]").should("have.text", "30 points, 195 edges");
    cy.get(`${FIG} [data-testid=tp-points] circle`).should("have.length", 50);
    cy.get(`${FIG} details.tda-tp__data`).eq(0).find("summary").click();
    cy.get(`${FIG} details.tda-tp__data`)
      .eq(0)
      .find("tbody tr")
      .should("have.length", 1)
      .first()
      .should("contain.text", "0.468")
      .and("contain.text", "0.697")
      .and("contain.text", "(0.760, 1.440)")
      .and("contain.text", "(0.839, 1.655)");
    // The bar does not contain t = 0: drawn faint.
    cy.get(`${FIG} [data-testid=tp-barcode] g.tda-tp__bar--h1`).should("have.attr", "opacity", "0.4");
    noConsoleErrors();
  });

  it("moves the line by keys and by dragging, and every control changes the figure", () => {
    visitWith(PATH, "auto", false);
    computedDefault();

    // Arrow keys on the focused plane move the line's point by 0.01.
    cy.get("[data-testid=tp-plane]").focus().trigger("keydown", { key: "ArrowRight" });
    cy.get("[data-testid=tp-line]").should("contain.text", "{ point: [0.61, 1], angle: 70 }");
    cy.get("[data-testid=tp-complex]").should("have.text", "122 points, 2,485 edges");
    cy.get("[data-testid=tp-dimension]").should("contain.text", "(0.610, 1.000)");
    cy.get("[data-testid=tp-plane]").trigger("keydown", { key: "ArrowLeft" });
    cy.get("[data-testid=tp-line]").should("contain.text", "{ point: [0.6, 1], angle: 70 }");

    // The other controls, along the default line.
    cy.get("[data-testid=tp-anchors]").click().should("have.attr", "aria-pressed", "true");
    cy.get(`${FIG} [data-testid=tp-plane] path.tda-tp__anchor`).should("have.length", 203);
    cy.get(FIG).should("contain.text", "anchors");
    cy.get("[data-testid=tp-anchors]").click().should("have.attr", "aria-pressed", "false");
    cy.get(`${FIG} [data-testid=tp-plane] path.tda-tp__anchor`).should("not.exist");

    cy.get("[data-testid=tp-bins-20]").click();
    cy.get("[data-testid=tp-presentation]")
      .should("contain.text", "15 generators, 20 relations")
      .and("contain.text", "coarsened to 20 bins per axis");
    cy.get("[data-testid=tp-arrangement]").should("contain.text", "95 anchors, 1,454 cells, 38 templates");
    cy.get("[data-testid=tp-bins-40]").click();

    cy.get("[data-testid=tp-points-select]").select("eight");
    cy.get("[data-testid=tp-presentation]").should("contain.text", "25 generators, 38 relations");
    cy.get("[data-testid=tp-arrangement]").should("contain.text", "295 anchors, 17,731 cells, 166 templates");
    cy.get("[data-testid=tp-points-select]").select("circle");
    cy.get("[data-testid=tp-presentation]").should("contain.text", "20 generators, 27 relations");

    setRange("[data-testid=tp-k-slider]", 20);
    cy.get("[data-testid=tp-presentation]").should("contain.text", "19 generators, 26 relations");
    setRange("[data-testid=tp-k-slider]", 8);
    cy.get("[data-testid=tp-presentation]").should("contain.text", "20 generators, 27 relations");

    cy.get("[data-testid=tp-degree-0]").click().should("have.attr", "aria-pressed", "true");
    cy.get(FIG).should("contain.text", "Dimension of H0 over the plane");
    cy.get("[data-testid=tp-presentation]").should("contain.text", "130 generators, 187 relations");
    cy.get("[data-testid=tp-arrangement]").should(
      "contain.text",
      "686 anchors, 103,660 cells, 622 templates",
    );
    cy.get("[data-testid=tp-bars]").should("have.text", "25 bars, the 16 longest drawn");
    cy.get(`${FIG} [data-testid=tp-barcode] g.tda-tp__bar--h0`).should("have.length", 16);
    cy.get("[data-testid=tp-dimension]").should("contain.text", "dimension 1: 1 bar contains t = 0");
    cy.get("[data-testid=tp-degree-1]").click();
    cy.get("[data-testid=tp-bars]").should("have.text", "1 bar");

    // Dragging the plane moves the point; dragging the round handle turns the line.
    cy.get("[data-testid=tp-plane]").scrollIntoView({ offset: { top: -150, left: 0 } });
    dragOnPlane("[data-testid=tp-handle-move]", -40, 30);
    cy.get("[data-testid=tp-line]")
      .should("not.contain.text", "point: [0.6, 1]")
      .and("contain.text", "angle: 70 }");
    cy.get("[data-testid=tp-complex]").should("not.have.text", "120 points, 2,401 edges");
    dragOnPlane("[data-testid=tp-handle-turn]", 60, 40);
    cy.get("[data-testid=tp-line]").should("not.contain.text", "angle: 70 }");
    cy.get("[data-testid=tp-angle-slider]").invoke("val").should("not.eq", "70");

    // The pointer over the plane reads the dimension under it.
    cy.get("[data-testid=tp-plane]").then(($svg) => {
      const r = $svg[0]!.getBoundingClientRect();
      cy.wrap($svg).trigger("pointermove", {
        scrollBehavior: false,
        pointerType: "mouse",
        pointerId: 1,
        clientX: r.left + r.width * 0.6,
        clientY: r.top + r.height * 0.5,
      });
    });
    cy.get(`${FIG} .tda-tp__title-row .tda-tp__readout`).first().should("contain.text", " at (");

    noConsoleErrors();
  });

  it("reads a RIVET file, shows its module, and a refusal with the line it names", () => {
    visitWith(PATH, "auto", false);
    computedDefault();
    cy.get("[data-testid=tp-tab-rivet]").click().should("have.attr", "aria-selected", "true");
    cy.get(`${FIG} .tda-tp__head`).should("contain.text", "parseRivetInput, rivetPresentation");
    cy.get("[data-testid=tp-rivet-preset-points]").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=tp-rivet-degree-0]").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=tp-rivet-betti]").should("have.text", "ξ₀: 10 · ξ₁: 11 · ξ₂: 2");
    cy.get("[data-testid=tp-rivet-parsed]").should(
      "have.text",
      "parseRivetInput: datatype points · 10 points in 2 dimensions · --function balldensity[]",
    );
    cy.get(`${FIG} [role=status]`).should("contain.text", "the file's module in");

    cy.get("[data-testid=tp-rivet-preset-bifiltration]").click();
    cy.get("[data-testid=tp-rivet-degree-1]").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=tp-rivet-betti]").should("have.text", "ξ₀: 2 · ξ₁: 4 · ξ₂: 2");
    cy.get("[data-testid=tp-rivet-parsed]").should(
      "contain.text",
      "24 cells (6 vertices, 11 edges, 7 triangles) with 25 grades",
    );
    cy.get("[data-testid=tp-rivet-text]").invoke("val").should("contain", "--datatype bifiltration");
    cy.get("[data-testid=tp-rivet-degree-0]").click();
    cy.get("[data-testid=tp-rivet-betti]").should("have.text", "ξ₀: 1 · ξ₁: 0 · ξ₂: 0");

    cy.get("[data-testid=tp-rivet-preset-firep]").click();
    cy.get("[data-testid=tp-rivet-betti]").should("have.text", "ξ₀: 1 · ξ₁: 2 · ξ₂: 1");

    // A row index past the rank of C0, on line 8: refused, and the message names the line.
    cy.get("[data-testid=tp-rivet-text]").then(($t) => {
      setText("[data-testid=tp-rivet-text]", ($t.val() as string).replace("0 0 ; 0 2", "0 0 ; 0 7"));
    });
    cy.get("[data-testid=tp-rivet-refusal]").should(
      "have.text",
      "Refused (RangeError): line 8: row index must be below 3 (the rank of C0), got 7",
    );
    cy.get("[data-testid=tp-rivet-betti]").should("not.exist");
    cy.get(`${FIG} [role=status]`).should(
      "have.text",
      "The file was refused: its message is under the plane.",
    );
    cy.get(`${FIG} [data-testid^=tp-rivet-preset-][aria-pressed=true]`).should("not.exist");
    // Mended, it is read again.
    cy.get("[data-testid=tp-rivet-text]").then(($t) => {
      setText("[data-testid=tp-rivet-text]", ($t.val() as string).replace("0 0 ; 0 7", "0 0 ; 0 2"));
    });
    cy.get("[data-testid=tp-rivet-refusal]").should("not.exist");
    cy.get("[data-testid=tp-rivet-betti]").should("have.text", "ξ₀: 1 · ξ₁: 2 · ξ₂: 1");
    cy.get("[data-testid=tp-rivet-preset-firep]").should("have.attr", "aria-pressed", "true");

    // The tabs follow the arrow keys.
    cy.get("[data-testid=tp-tab-rivet]").focus().trigger("keydown", { key: "ArrowLeft" });
    cy.get("[data-testid=tp-tab-cloud]").should("have.attr", "aria-selected", "true").and("have.focus");
    cy.get("[data-testid=tp-summary]").should("be.visible");
    cy.get("[data-testid=tp-rivet-text]").should("not.be.visible");
    // The module computes refusals without console errors: the refusal is a message, not an exception.
    noConsoleErrors();
  });

  it("computes nothing while hidden and restores cleanly on Show", () => {
    visitWith(PATH, "auto", true);
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=tp-summary]").should("not.exist");
    cy.get(`${FIG} .tda-tp__panels`).should("not.exist");

    cy.wait(400);
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "manual"));
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=tp-summary]").should("not.exist");
    cy.get(FIG).should("contain.text", "The module appears after computation.");

    cy.get(`${FIG} button[aria-label="Hide figure"]`).click();
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "auto"));
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get("[data-testid=tp-summary]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=tp-bars]").should("have.text", "1 bar");

    cy.get(`${FIG} button[aria-label="Hide figure"]`).click();
    cy.get("[data-testid=tp-summary]").should("not.exist");
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get("[data-testid=tp-summary]").should("be.visible");
    cy.get("[data-testid=tp-arrangement]").should("contain.text", "203 anchors, 6,798 cells, 72 templates");
    noConsoleErrors();
  });

  it("has no horizontal overflow on a 390 px phone viewport", () => {
    cy.viewport(390, 844);
    visitWith(PATH, "auto", false);
    computedDefault();
    cy.window().then((win) => {
      expect(win.document.documentElement.scrollWidth).to.be.at.most(win.innerWidth);
    });
    cy.get(`${FIG} details.tda-tp__data`).eq(0).find("summary").click();
    cy.get(`${FIG} details.tda-tp__data`).eq(1).find("summary").click();
    cy.get("[data-testid=tp-tab-rivet]").click();
    cy.get("[data-testid=tp-rivet-betti]").should("be.visible");
    cy.window().then((win) => {
      expect(win.document.documentElement.scrollWidth).to.be.at.most(win.innerWidth);
    });
    noConsoleErrors();
  });
});
