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

describe("Alpha complex guide figure", () => {
  it("computes in auto mode when scrolled into view and matches integration values", () => {
    visitWith("/guides/alpha-complex/", "auto");
    cy.get("[data-testid=alpha-complex-example]").scrollIntoView();

    cy.get('[data-testid=alpha-complex-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=alpha-complex-stats]", { timeout: 30000 })
      .should("contain.text", "At t: 14V, 22E, 8T")
      .and("contain.text", "β(t) = [1, 1]");
    cy.get("[data-testid=alpha-complex-main-h1]").should("contain.text", "Longest H1: (0.0825, 0.5209)");
    cy.get("[data-testid=alpha-complex-example] [role=status]")
      .should("contain.text", "57 simplices")
      .and("contain.text", "Scale: squaredRadius");

    // Geometry SVG reflects the exact active simplex counts at t = 0.25.
    cy.get("[data-testid=alpha-complex-example] .tda-ac__tri-bg").should("have.length", 28);
    cy.get("[data-testid=alpha-complex-example] .tda-ac__edge").should("have.length", 22);
    cy.get("[data-testid=alpha-complex-example] .tda-ac__triangle").should("have.length", 8);
    cy.get("[data-testid=alpha-complex-example] .tda-ac__vertex--hidden").should("have.length", 0);

    // Data table reports the main H1 pair and essential H0 pair with exact status.
    cy.get("[data-testid=alpha-complex-table] summary").click();
    cy.get("[data-testid=alpha-complex-table] tbody tr")
      .contains("0.5209")
      .closest("tr")
      .should("contain.text", "H1")
      .and("contain.text", "0.0825")
      .and("contain.text", "0.4384")
      .and("contain.text", "present");
    cy.get("[data-testid=alpha-complex-table] tbody tr")
      .first()
      .should("contain.text", "H0")
      .and("contain.text", "0.0000")
      .and("contain.text", "∞")
      .and("contain.text", "present");
  });

  it("loads no WebAssembly in manual mode until Compute complex is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/alpha-complex/", "manual");
    cy.get("[data-testid=alpha-complex-example]").scrollIntoView();

    cy.get('[data-testid=alpha-complex-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("astro-island[component-export='AlphaComplexExample']").should("not.have.attr", "ssr");
    cy.get("[data-testid=alpha-complex-stats]").should("not.exist");
    cy.get("[data-testid=alpha-complex-example]").should("contain.text", "Press Compute complex");

    // Moving sliders before computing updates readouts while loading no WebAssembly.
    setRange("[data-testid=alpha-complex-w]", 0.4);
    cy.get("[data-testid=alpha-complex-example]").should("contain.text", "w = 0.40");
    setRange("[data-testid=alpha-complex-t]", 0.25);
    cy.wait(600).then(() => expect(wasm).to.eq(0));

    // Pressing Compute complex loads WASM and evaluates at the current weight (w = 0.4).
    cy.get("[data-testid=alpha-complex-example]").contains("button", "Compute complex").click();
    cy.get("[data-testid=alpha-complex-stats]", { timeout: 30000 })
      .should("contain.text", "At t: 13V, 22E, 9T (1 hidden)")
      .and("contain.text", "β(t) = [1, 1]");
    cy.get("[data-testid=alpha-complex-main-h1]").should("contain.text", "Longest H1: (0.0825, 0.3499)");
    cy.then(() => expect(wasm).to.be.greaterThan(0));

    // Compute again button remains enabled and recomputes cleanly.
    cy.get("[data-testid=alpha-complex-example]")
      .contains("button", "Compute again")
      .should("be.enabled")
      .click();
    cy.get("[data-testid=alpha-complex-main-h1]").should("contain.text", "(0.0825, 0.3499)");
  });

  it("updates on squared-radius slider, weight slider, negative t clamping, and Play/Pause sweep", () => {
    visitWith("/guides/alpha-complex/", "auto");
    cy.get("[data-testid=alpha-complex-example]").scrollIntoView();

    cy.get('[data-testid=alpha-complex-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=alpha-complex-main-h1]", { timeout: 30000 }).should(
      "contain.text",
      "(0.0825, 0.5209)",
    );

    // Open the data table so we can verify status transitions as t changes.
    cy.get("[data-testid=alpha-complex-table] summary").click();

    // t = 0: only the 14 vertices are active; main H1 is not yet created.
    setRange("[data-testid=alpha-complex-t]", 0);
    cy.get("[data-testid=alpha-complex-stats]")
      .should("contain.text", "At t: 14V, 0E, 0T")
      .and("contain.text", "β(t) = [14, 0]");
    cy.get("[data-testid=alpha-complex-example] .tda-ac__edge").should("have.length", 0);
    cy.get("[data-testid=alpha-complex-example] .tda-ac__triangle").should("have.length", 0);
    cy.get("[data-testid=alpha-complex-table] tbody tr")
      .contains("0.5209")
      .closest("tr")
      .should("contain.text", "not yet created");

    // t = 0.6 (T_MAX): all 28 edges and 15 triangles are active; main H1 is destroyed.
    setRange("[data-testid=alpha-complex-t]", 0.6);
    cy.get("[data-testid=alpha-complex-stats]")
      .should("contain.text", "At t: 14V, 28E, 15T")
      .and("contain.text", "β(t) = [1, 0]");
    cy.get("[data-testid=alpha-complex-table] tbody tr")
      .contains("0.5209")
      .closest("tr")
      .should("contain.text", "destroyed");

    // Play from T_MAX resets t to tMin and sweeps forward; Pause stops the sweep.
    cy.get(
      "[data-testid=alpha-complex-example] button[aria-label='Play sweep over squared radius t']",
    ).click();
    cy.get(
      "[data-testid=alpha-complex-example] button[aria-label='Pause sweep over squared radius t']",
    ).should("exist");
    cy.get("[data-testid=alpha-complex-t]").should(($el) => {
      const val = Number(($el[0] as HTMLInputElement).value);
      expect(val).to.be.lessThan(0.5);
    });
    cy.get(
      "[data-testid=alpha-complex-example] button[aria-label='Pause sweep over squared radius t']",
    ).click();
    cy.get(
      "[data-testid=alpha-complex-example] button[aria-label='Play sweep over squared radius t']",
    ).should("exist");

    // Return to t = 0.25 and raise weight w to 0.4 (1 hidden) and 0.7 (2 hidden, loop already destroyed).
    setRange("[data-testid=alpha-complex-t]", 0.25);
    setRange("[data-testid=alpha-complex-w]", 0.4);
    cy.get("[data-testid=alpha-complex-main-h1]").should("contain.text", "(0.0825, 0.3499)");
    cy.get("[data-testid=alpha-complex-stats]")
      .should("contain.text", "At t: 13V, 22E, 9T (1 hidden)")
      .and("contain.text", "β(t) = [1, 1]");
    cy.get("[data-testid=alpha-complex-example] [role=status]").should(
      "contain.text",
      "51 simplices, 1 hidden",
    );
    cy.get("[data-testid=alpha-complex-example] .tda-ac__vertex--hidden").should("have.length", 1);

    setRange("[data-testid=alpha-complex-w]", 0.7);
    cy.get("[data-testid=alpha-complex-main-h1]").should("contain.text", "(0.0825, 0.2489)");
    cy.get("[data-testid=alpha-complex-stats]")
      .should("contain.text", "At t: 12V, 21E, 10T (2 hidden)")
      .and("contain.text", "β(t) = [1, 0]");
    cy.get("[data-testid=alpha-complex-example] [role=status]").should(
      "contain.text",
      "45 simplices, 2 hidden",
    );
    cy.get("[data-testid=alpha-complex-example] .tda-ac__vertex--hidden").should("have.length", 2);

    // Negative t at w = 0.7: only the weighted vertex exists; lowering w to 0 clamps t back to 0.
    setRange("[data-testid=alpha-complex-t]", -0.7);
    cy.get("[data-testid=alpha-complex-example]").should("contain.text", "t < 0, weighted point only");
    cy.get("[data-testid=alpha-complex-stats]")
      .should("contain.text", "At t: 1V, 0E, 0T (2 hidden)")
      .and("contain.text", "β(t) = [1, 0]");

    setRange("[data-testid=alpha-complex-w]", 0);
    cy.get("[data-testid=alpha-complex-t]").should("have.attr", "min", "0").and("have.value", "0");
    cy.get("[data-testid=alpha-complex-main-h1]").should("contain.text", "(0.0825, 0.5209)");
    cy.get("[data-testid=alpha-complex-stats]")
      .should("contain.text", "At t: 14V, 0E, 0T")
      .and("contain.text", "β(t) = [14, 0]");
  });

  it("computes nothing when hidden and restores cleanly on Show", () => {
    // Starting collapsed in auto mode: the figure does not compute while hidden.
    visitWith("/guides/alpha-complex/", "auto", { collapsed: true });
    cy.get("[data-testid=alpha-complex-example]")
      .scrollIntoView()
      .should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=alpha-complex-stats]").should("not.exist");

    // Switching to manual before clicking Show confirms the figure stayed uncomputed while hidden.
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "manual"));
    cy.get("[data-testid=alpha-complex-example] button[aria-label='Show figure']").click();
    cy.get("[data-testid=alpha-complex-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=alpha-complex-stats]").should("not.exist");
    cy.get("[data-testid=alpha-complex-example]").contains("button", "Compute complex").should("exist");

    // Starting collapsed in auto mode and clicking Show directly computes automatically.
    visitWith("/guides/alpha-complex/", "auto", { collapsed: true });
    cy.get("[data-testid=alpha-complex-example] button[aria-label='Show figure']").click();
    cy.get("[data-testid=alpha-complex-main-h1]", { timeout: 30000 }).should(
      "contain.text",
      "(0.0825, 0.5209)",
    );

    // Hide and Show again restores the computed state.
    cy.get("[data-testid=alpha-complex-example] button[aria-label='Hide figure']")
      .should("have.attr", "aria-expanded", "true")
      .click();
    cy.get("[data-testid=alpha-complex-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=alpha-complex-stats]").should("not.exist");

    cy.get("[data-testid=alpha-complex-example] button[aria-label='Show figure']")
      .should("have.attr", "aria-expanded", "false")
      .click();
    cy.get("[data-testid=alpha-complex-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=alpha-complex-main-h1]").should("contain.text", "(0.0825, 0.5209)");
    cy.get("[data-testid=alpha-complex-stats]").should("contain.text", "At t: 14V, 22E, 8T");
  });

  it("has no horizontal overflow at 390 px", () => {
    cy.viewport(390, 844);
    visitWith("/guides/alpha-complex/", "auto");
    cy.get("[data-testid=alpha-complex-example]").scrollIntoView();

    cy.get('[data-testid=alpha-complex-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=alpha-complex-main-h1]", { timeout: 30000 }).should(
      "contain.text",
      "(0.0825, 0.5209)",
    );
    cy.window().then((win) => {
      expect(win.document.documentElement.scrollWidth).to.be.at.most(win.innerWidth);
    });
  });
});
