/**
 * End-to-end tests of the Ellipsoid complexes guide figure (EllipsoidExample.tsx).
 * Values asserted here are established independently by test/integration/ellipsoid-figure.test.ts.
 */

const PATH = "/guides/ellipsoid-complexes/";
const FIG = "[data-testid=ellipsoid-example]";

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

describe("Ellipsoid complexes figure", () => {
  it("computes in auto mode when scrolled into view and shows integration-verified results", () => {
    visitWith(PATH, "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=ellipsoid-summary]", { timeout: 30000 }).should("be.visible");

    // Default state: axes = 2.00, scale f = 1.60 (r = 0.80)
    cy.get("[data-testid=ellipsoid-rips-h1]").should("contain.text", "[0.619, 1.499) · persistence 0.880");
    cy.get("[data-testid=ellipsoid-aniso-h1]")
      .should("contain.text", "axes = 2.00")
      .and("contain.text", "[0.620, 2.800) · persistence 2.180");
    cy.get("[data-testid=ellipsoid-rips-betti]").should("have.text", "β0 = 1, β1 = 0");
    cy.get("[data-testid=ellipsoid-aniso-betti]").should("have.text", "β0 = 1, β1 = 1");

    // Status text, button label, and SVG geometry/diagram elements
    cy.get(`${FIG} [role=status]`).should("contain.text", "axes = 2.00, 1350 simplices");
    cy.get(`${FIG} .tda-el__run button`).should("have.text", "Compute again");
    cy.get(`${FIG} circle.tda-el__point`).should("have.length", 40); // 20 per geometry panel
    cy.get(`${FIG} ellipse.tda-el__shape`).should("have.length", 20);
    cy.get(`${FIG} circle.tda-el__shape`).should("have.length", 20);

    // Data table expands and lists all 45 rows (24 Rips + 21 Ellipsoid at axes = 2)
    cy.get(`${FIG} details.tda-el__data summary`).click();
    cy.get(`${FIG} details.tda-el__data tbody tr`).should("have.length", 45);
    cy.get(`${FIG} details.tda-el__data tbody`)
      .should("contain.text", "0.619")
      .and("contain.text", "1.499")
      .and("contain.text", "0.620")
      .and("contain.text", "2.800");
  });

  it("loads no WebAssembly in manual mode until the compute button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });

    visitWith(PATH, "manual", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist"); // Wait for the client:visible Astro island to finish hydrating before interacting
    cy.get("[data-testid=ellipsoid-summary]").should("not.exist");
    cy.get(`${FIG} .tda-el__run button`).should("have.text", "Compute complexes").and("be.enabled");
    cy.get(`${FIG}`).should("contain.text", "Diagrams appear after computation.");

    // Adjusting sliders before computing updates readouts without loading WebAssembly
    setRange("[data-testid=ellipsoid-axes-slider]", 3);
    cy.get(`${FIG}`).should("contain.text", "axes = 3.00 (1 : 0.33)");
    cy.wait(500).then(() => expect(wasm).to.eq(0));

    // Pressing the compute button loads WebAssembly and computes at the chosen axes = 3
    cy.get(`${FIG} .tda-el__run button`).click();
    cy.get("[data-testid=ellipsoid-summary]", { timeout: 30000 }).should("be.visible");
    cy.then(() => expect(wasm).to.be.greaterThan(0));
    cy.get("[data-testid=ellipsoid-aniso-h1]")
      .should("contain.text", "axes = 3.00")
      .and("contain.text", "[0.620, 3.947) · persistence 3.327");
    cy.get(`${FIG} .tda-el__run button`).should("have.text", "Compute again");
  });

  it("updates displayed readouts, Betti numbers and SVG geometry for every slider control", () => {
    visitWith(PATH, "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=ellipsoid-summary]", { timeout: 30000 }).should("be.visible");

    // Scale slider at 0: 20 isolated components, no edges or triangles
    setRange("[data-testid=ellipsoid-scale-slider]", 0);
    cy.get(`${FIG}`).should("contain.text", "f = 0.00 (r = 0.00)");
    cy.get("[data-testid=ellipsoid-rips-betti]").should("have.text", "β0 = 20, β1 = 0");
    cy.get("[data-testid=ellipsoid-aniso-betti]").should("have.text", "β0 = 20, β1 = 0");
    cy.get(`${FIG} path.tda-el__edge`).should("not.exist");
    cy.get(`${FIG} path.tda-el__tri`).should("not.exist");

    // Scale slider at 1.0: loop alive in both Rips and ellipsoid complexes
    setRange("[data-testid=ellipsoid-scale-slider]", 1);
    cy.get(`${FIG}`).should("contain.text", "f = 1.00 (r = 0.50)");
    cy.get("[data-testid=ellipsoid-rips-betti]").should("have.text", "β0 = 1, β1 = 1");
    cy.get("[data-testid=ellipsoid-aniso-betti]").should("have.text", "β0 = 1, β1 = 1");
    cy.get(`${FIG} path.tda-el__edge`).should("have.length", 2);

    // Scale slider at 4.2 (max): all loops filled
    setRange("[data-testid=ellipsoid-scale-slider]", 4.2);
    cy.get(`${FIG}`).should("contain.text", "f = 4.20 (r = 2.10)");
    cy.get("[data-testid=ellipsoid-rips-betti]").should("have.text", "β0 = 1, β1 = 0");
    cy.get("[data-testid=ellipsoid-aniso-betti]").should("have.text", "β0 = 1, β1 = 0");
    cy.get(`${FIG} path.tda-el__tri`).should("have.length", 2);

    // Return to default scale 1.6 and test axes slider extremes
    setRange("[data-testid=ellipsoid-scale-slider]", 1.6);

    // axes = 1 reproduces Rips
    setRange("[data-testid=ellipsoid-axes-slider]", 1);
    cy.get(`${FIG}`).should("contain.text", "axes = 1.00 (1 : 1.00)");
    cy.get("[data-testid=ellipsoid-aniso-h1]")
      .should("contain.text", "axes = 1.00")
      .and("contain.text", "[0.619, 1.499) · persistence 0.880");
    cy.get("[data-testid=ellipsoid-aniso-betti]").should("have.text", "β0 = 1, β1 = 0");

    // axes = 3 stretches the ellipsoid loop past 3.9
    setRange("[data-testid=ellipsoid-axes-slider]", 3);
    cy.get(`${FIG}`).should("contain.text", "axes = 3.00 (1 : 0.33)");
    cy.get("[data-testid=ellipsoid-aniso-h1]")
      .should("contain.text", "axes = 3.00")
      .and("contain.text", "[0.620, 3.947) · persistence 3.327");
    cy.get("[data-testid=ellipsoid-aniso-betti]").should("have.text", "β0 = 1, β1 = 1");

    // Compute again button works cleanly
    cy.get(`${FIG} .tda-el__run button`).click();
    cy.get(`${FIG} [role=status]`).should("contain.text", "axes = 3.00, 1350 simplices");
  });

  it("computes nothing while hidden and restores cleanly on Show", () => {
    // Starting collapsed in auto mode: figure renders collapsed and does not compute while hidden
    visitWith(PATH, "auto", true);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=ellipsoid-summary]").should("not.exist");
    cy.get(`${FIG} .tda-el__panels`).should("not.exist");

    // Flip liveMode to manual before expanding: if anything had computed while hidden, summary would exist
    cy.wait(400);
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "manual"));
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=ellipsoid-summary]").should("not.exist");
    cy.get(`${FIG}`).should("contain.text", "Diagrams appear after computation.");

    // Collapse again, restore auto mode, and Show: now expanding triggers computation
    cy.get(`${FIG} button[aria-label="Hide figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "auto"));
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=ellipsoid-summary]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=ellipsoid-aniso-h1]").should("contain.text", "[0.620, 2.800)");

    // Click Hide figure (found by aria-label): collapses again
    cy.get(`${FIG} button[aria-label="Hide figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=ellipsoid-summary]").should("not.exist");

    // Click Show figure again: restores computed figure without losing results
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=ellipsoid-summary]").should("be.visible");
    cy.get("[data-testid=ellipsoid-rips-h1]").should("contain.text", "[0.619, 1.499)");
    cy.get("[data-testid=ellipsoid-aniso-h1]").should("contain.text", "[0.620, 2.800)");
  });

  it("has no horizontal overflow on a 390 px phone viewport", () => {
    cy.viewport(390, 844);
    visitWith(PATH, "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=ellipsoid-summary]", { timeout: 30000 }).should("be.visible");
    cy.window().then((win) => {
      expect(win.document.documentElement.scrollWidth).to.be.at.most(win.innerWidth);
    });

    // Also open the data table at 390 px (table wrapper scrolls internally, page does not overflow)
    cy.get(`${FIG} details.tda-el__data summary`).click();
    cy.get(`${FIG} details.tda-el__data table`).should("be.visible");
    cy.window().then((win) => {
      expect(win.document.documentElement.scrollWidth).to.be.at.most(win.innerWidth);
    });
  });
});
