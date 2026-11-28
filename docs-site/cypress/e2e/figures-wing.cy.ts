/**
 * End-to-end tests of the Wing complex guide figure (WingExample.tsx).
 * Values asserted here are established independently by test/integration/wing-figure.test.ts.
 */

const PATH = "/guides/wing-complex/";
const FIG = "[data-testid=wing-example]";

const visitWith = (path: string, mode: "auto" | "manual", collapsed?: boolean) =>
  cy.visit(path, {
    onBeforeLoad: (win) => {
      win.localStorage.setItem("topolab-docs:live-examples", mode);
      if (collapsed !== undefined) {
        win.localStorage.setItem("topolab-docs:live-figures-collapsed", collapsed ? "1" : "0");
      }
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

describe("Wing complex figure", () => {
  it("computes in auto mode when scrolled into view and shows integration-verified results", () => {
    visitWith(PATH, "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=wing-summary]", { timeout: 30000 }).should("be.visible");

    // Default state: θ = 60°, ε = 0.40
    cy.get("[data-testid=wing-betti]").should("have.text", "β0 = 1, β1 = 1");
    cy.get("[data-testid=wing-h1]")
      .should("contain.text", "Main H1 · 40 edges, 24 triangles")
      .and("contain.text", "[0.279, 1.190) · persistence 0.910");
    cy.get("[data-testid=wing-curvature]")
      .should("contain.text", "Normals (24 osculating)")
      .and("contain.text", "Curvature radius R ∈ [0.50, 4.32]");

    // Status text, button label, and SVG elements
    cy.get(`${FIG} [role=status]`).should("contain.text", "θ = 60°, 2324 simplices");
    cy.get(`${FIG} .tda-wg__run button`).should("have.text", "Compute again");
    cy.get(`${FIG} circle.tda-wg__point`).should("have.length", 24);
    cy.get(`${FIG} polygon.tda-wg__wing`).should("have.length", 24);
    cy.get(`${FIG} line.tda-wg__normal`).should("have.length", 24);
    cy.get(`${FIG} path.tda-wg__edge`).should("have.length", 1);
    cy.get(`${FIG} path.tda-wg__tri`).should("have.length", 1);

    // Data table 1: persistence pairs (24 H0 + 1 H1 = 25 rows)
    cy.get(`${FIG} details.tda-wg__data`).eq(0).find("summary").click();
    cy.get(`${FIG} details.tda-wg__data`).eq(0).find("tbody tr").should("have.length", 25);
    cy.get(`${FIG} details.tda-wg__data`)
      .eq(0)
      .find("tbody")
      .should("contain.text", "0.279")
      .and("contain.text", "1.190")
      .and("contain.text", "0.910");

    // Data table 2: 24 fitted wings
    cy.get(`${FIG} details.tda-wg__data`).eq(1).find("summary").click();
    cy.get(`${FIG} details.tda-wg__data`).eq(1).find("tbody tr").should("have.length", 24);
    cy.get(`${FIG} details.tda-wg__data`)
      .eq(1)
      .find("tbody")
      .should("contain.text", "osculating")
      .and("contain.text", "(1.700, 0.450)")
      .and("contain.text", "(0.000, 0.500)");
  });

  it("loads no WebAssembly in manual mode until the compute button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });

    visitWith(PATH, "manual", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=wing-summary]").should("not.exist");
    cy.get(`${FIG} .tda-wg__run button`).should("have.text", "Compute wings").and("be.enabled");
    cy.get(`${FIG}`).should("contain.text", "Diagram appears after computation.");

    // Adjusting θ slider before computing updates readout without loading WebAssembly
    setRange("[data-testid=wing-theta-slider]", 45);
    cy.get(`${FIG}`).should("contain.text", "θ = 45° (0.785 rad)");
    cy.wait(500).then(() => expect(wasm).to.eq(0));

    // Pressing Compute wings loads WebAssembly and computes at θ = 45°
    cy.get(`${FIG} .tda-wg__run button`).click();
    cy.get("[data-testid=wing-summary]", { timeout: 30000 }).should("be.visible");
    cy.then(() => expect(wasm).to.be.greaterThan(0));
    cy.get("[data-testid=wing-h1]")
      .should("contain.text", "40 edges, 28 triangles")
      .and("contain.text", "[0.494, 1.267) · persistence 0.772");
    cy.get("[data-testid=wing-betti]").should("have.text", "β0 = 2, β1 = 0");
    cy.get(`${FIG} .tda-wg__run button`).should("have.text", "Compute again");
  });

  it("updates displayed readouts, Betti numbers and SVG geometry for every slider control", () => {
    visitWith(PATH, "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=wing-summary]", { timeout: 30000 }).should("be.visible");

    // Scale slider ε = 0: 24 isolated points, no edges or triangles
    setRange("[data-testid=wing-eps-slider]", 0);
    cy.get(`${FIG}`).should("contain.text", "ε = 0.00");
    cy.get("[data-testid=wing-betti]").should("have.text", "β0 = 24, β1 = 0");
    cy.get("[data-testid=wing-h1]").should("contain.text", "0 edges, 0 triangles");
    cy.get(`${FIG} path.tda-wg__edge`).should("not.exist");
    cy.get(`${FIG} path.tda-wg__tri`).should("not.exist");

    // Scale slider ε = 1.4: wings cross interior and destroy the H1 loop
    setRange("[data-testid=wing-eps-slider]", 1.4);
    cy.get(`${FIG}`).should("contain.text", "ε = 1.40");
    cy.get("[data-testid=wing-betti]").should("have.text", "β0 = 1, β1 = 0");
    cy.get("[data-testid=wing-h1]").should("contain.text", "181 edges, 612 triangles");
    cy.get(`${FIG} path.tda-wg__edge`).should("have.length", 1);
    cy.get(`${FIG} path.tda-wg__tri`).should("have.length", 1);

    // Scale slider ε = 1.6 (max)
    setRange("[data-testid=wing-eps-slider]", 1.6);
    cy.get(`${FIG}`).should("contain.text", "ε = 1.60");
    cy.get("[data-testid=wing-betti]").should("have.text", "β0 = 1, β1 = 0");

    // Return to default ε = 0.4 and test θ slider extremes
    setRange("[data-testid=wing-eps-slider]", 0.4);

    // θ = 35° (min)
    setRange("[data-testid=wing-theta-slider]", 35);
    cy.get(`${FIG}`).should("contain.text", "θ = 35° (0.611 rad)");
    cy.get("[data-testid=wing-h1]")
      .should("contain.text", "38 edges, 28 triangles")
      .and("contain.text", "[0.717, 1.187) · persistence 0.470");
    cy.get("[data-testid=wing-betti]").should("have.text", "β0 = 4, β1 = 0");

    // θ = 45°
    setRange("[data-testid=wing-theta-slider]", 45);
    cy.get(`${FIG}`).should("contain.text", "θ = 45° (0.785 rad)");
    cy.get("[data-testid=wing-h1]")
      .should("contain.text", "40 edges, 28 triangles")
      .and("contain.text", "[0.494, 1.267) · persistence 0.772");
    cy.get("[data-testid=wing-betti]").should("have.text", "β0 = 2, β1 = 0");

    // θ = 90° (max)
    setRange("[data-testid=wing-theta-slider]", 90);
    cy.get(`${FIG}`).should("contain.text", "θ = 90° (1.571 rad)");
    cy.get("[data-testid=wing-h1]")
      .should("contain.text", "40 edges, 20 triangles")
      .and("contain.text", "[0.252, 1.312) · persistence 1.061");
    cy.get("[data-testid=wing-betti]").should("have.text", "β0 = 1, β1 = 1");

    // Compute again button works cleanly
    cy.get(`${FIG} .tda-wg__run button`).click();
    cy.get(`${FIG} [role=status]`).should("contain.text", "θ = 90°, 2324 simplices");
  });

  it("computes nothing while hidden and restores cleanly on Show", () => {
    // Starting collapsed in auto mode: figure renders collapsed and does not compute while hidden
    visitWith(PATH, "auto", true);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=wing-summary]").should("not.exist");
    cy.get(`${FIG} .tda-wg__panels`).should("not.exist");

    // Flip liveMode to manual before expanding: proves nothing computed while hidden
    cy.wait(400);
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "manual"));
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=wing-summary]").should("not.exist");
    cy.get(`${FIG}`).should("contain.text", "Diagram appears after computation.");

    // Collapse again, restore auto mode, and Show: now expanding triggers computation
    cy.get(`${FIG} button[aria-label="Hide figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "auto"));
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=wing-summary]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=wing-h1]").should("contain.text", "[0.279, 1.190)");

    // Hide collapses again
    cy.get(`${FIG} button[aria-label="Hide figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=wing-summary]").should("not.exist");

    // Show restores the computed figure without losing results
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=wing-summary]").should("be.visible");
    cy.get("[data-testid=wing-h1]").should("contain.text", "[0.279, 1.190)");
    cy.get("[data-testid=wing-curvature]").should("contain.text", "24 osculating");
  });

  it("has no horizontal overflow on a 390 px phone viewport", () => {
    cy.viewport(390, 844);
    visitWith(PATH, "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=wing-summary]", { timeout: 30000 }).should("be.visible");
    cy.window().then((win) => {
      expect(win.document.documentElement.scrollWidth).to.be.at.most(win.innerWidth);
    });

    // Open both data tables at 390 px: internal horizontal scroll keeps page overflow-free
    cy.get(`${FIG} details.tda-wg__data`).eq(0).find("summary").click();
    cy.get(`${FIG} details.tda-wg__data`).eq(1).find("summary").click();
    cy.get(`${FIG} details.tda-wg__data`).eq(1).find("table").should("be.visible");
    cy.window().then((win) => {
      expect(win.document.documentElement.scrollWidth).to.be.at.most(win.innerWidth);
    });
  });
});
