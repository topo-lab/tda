/// <reference types="cypress" />

/** Visit with the reader's live-examples choice already made (src/tda-docs/examples/live-setting.ts). */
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

const FIG = "[data-testid=coupled-alpha-example]";

describe("Coupled alpha (2D) figure", () => {
  it("computes automatically when scrolled into view in auto mode", () => {
    visitWith("/guides/coupled-alpha/", "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=coupled-alpha-betti-lower]", { timeout: 30000 }).should("have.text", "[1, 2, 0]");
    cy.get("[data-testid=coupled-alpha-betti-upper]").should("have.text", "[1, 1, 0]");
    cy.get("[data-testid=coupled-alpha-stats]").should(
      "contain.text",
      "Simplices ≤ t (survivors / whole): 21 / 32",
    );
    cy.get(`${FIG} [role=status]`).should("contain.text", "29 colour-0 simplices of 52 total");
    cy.get("[data-testid=coupled-alpha-pt-5]").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=coupled-alpha-pt-0]").should("have.attr", "aria-pressed", "false");

    // Data table shows 4 Colour-0 H1 rows and 7 Whole coupled H1 rows (11 rows total).
    cy.get(`${FIG} details.tda-ca__data summary`).click();
    cy.get(`${FIG} details.tda-ca__data tbody tr`).should("have.length", 11);
    cy.get(`${FIG} details.tda-ca__data`)
      .should("contain.text", "0.292")
      .and("contain.text", "0.522")
      .and("contain.text", "0.218")
      .and("contain.text", "0.378");
  });

  it("loads no WebAssembly in manual mode until Compute complex is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/coupled-alpha/", "manual", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(FIG).should("contain.text", "Barcodes appear after computation.");
    cy.get("[data-testid=coupled-alpha-betti-lower]").should("have.text", "—");
    // Toggling point 5 before computing updates colour UI without fetching WASM.
    cy.get("[data-testid=coupled-alpha-pt-5]").click().should("have.attr", "aria-pressed", "false");
    cy.wait(800).then(() => expect(wasm, "wasm fetches before compute").to.eq(0));

    // Pressing Compute complex computes with point 5 now a survivor (all 9 survivors).
    cy.get(`${FIG} .tda-ca__run button`).should("have.text", "Compute complex").click();
    cy.get("[data-testid=coupled-alpha-betti-lower]", { timeout: 30000 }).should("have.text", "[1, 1, 0]");
    cy.get("[data-testid=coupled-alpha-betti-upper]").should("have.text", "[1, 1, 0]");
    cy.get("[data-testid=coupled-alpha-stats]").should(
      "contain.text",
      "Simplices ≤ t (survivors / whole): 32 / 32",
    );
    cy.get(`${FIG} [role=status]`).should("contain.text", "35 colour-0 simplices of 35 total");
  });

  it("updates on point buttons, SVG point clicks, Reset, slider positions and Compute again", () => {
    visitWith("/guides/coupled-alpha/", "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=coupled-alpha-betti-lower]", { timeout: 30000 }).should("have.text", "[1, 2, 0]");

    // Toggle point 5 via button: all points become survivors.
    cy.get("[data-testid=coupled-alpha-pt-5]").click().should("have.attr", "aria-pressed", "false");
    cy.get("[data-testid=coupled-alpha-betti-lower]", { timeout: 30000 }).should("have.text", "[1, 1, 0]");
    cy.get("[data-testid=coupled-alpha-betti-upper]").should("have.text", "[1, 1, 0]");
    cy.get("[data-testid=coupled-alpha-stats]").should("contain.text", "32 / 32");

    // Reset restores default colouring.
    cy.get(`${FIG} .tda-ca__reset`).click();
    cy.get("[data-testid=coupled-alpha-betti-lower]", { timeout: 30000 }).should("have.text", "[1, 2, 0]");
    cy.get("[data-testid=coupled-alpha-pt-5]").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=coupled-alpha-stats]").should("contain.text", "21 / 32");

    // Click point 0 directly in the complex SVG canvas: toggles point 0 to deleted, whole Betti stays fixed.
    cy.get(`${FIG} .tda-ca__pt-hit`).first().click({ force: true });
    cy.get("[data-testid=coupled-alpha-pt-0]").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=coupled-alpha-betti-lower]", { timeout: 30000 }).should("have.text", "[1, 1, 0]");
    cy.get("[data-testid=coupled-alpha-betti-upper]").should("have.text", "[1, 1, 0]");
    cy.get("[data-testid=coupled-alpha-stats]").should("contain.text", "14 / 32");
    cy.get(`${FIG} details.tda-ca__data summary`).click();
    cy.get(`${FIG} details.tda-ca__data`).should("contain.text", "0.294").and("contain.text", "0.721");

    // Reset and exercise slider extremes (0, 0.45, 0.6).
    cy.get(`${FIG} .tda-ca__reset`).click();
    cy.get("[data-testid=coupled-alpha-betti-lower]", { timeout: 30000 }).should("have.text", "[1, 2, 0]");

    setRange(`${FIG} input[type=range]`, 0);
    cy.get("[data-testid=coupled-alpha-betti-lower]").should("have.text", "[8, 0, 0]");
    cy.get("[data-testid=coupled-alpha-betti-upper]").should("have.text", "[9, 0, 0]");
    cy.get("[data-testid=coupled-alpha-stats]").should("contain.text", "8 / 9");

    setRange(`${FIG} input[type=range]`, 0.45);
    cy.get("[data-testid=coupled-alpha-betti-lower]").should("have.text", "[1, 1, 0]");
    cy.get("[data-testid=coupled-alpha-betti-upper]").should("have.text", "[1, 0, 0]");

    setRange(`${FIG} input[type=range]`, 0.6);
    cy.get("[data-testid=coupled-alpha-betti-lower]").should("have.text", "[1, 0, 0]");
    cy.get("[data-testid=coupled-alpha-betti-upper]").should("have.text", "[1, 0, 3]");
    cy.get("[data-testid=coupled-alpha-stats]").should("contain.text", "29 / 42");

    // Compute again button runs cleanly.
    cy.get(`${FIG} .tda-ca__run button`).should("have.text", "Compute again").click();
    cy.get(`${FIG} [role=status]`).should("contain.text", "29 colour-0 simplices of 52 total");
  });

  it("computes nothing while hidden and restores cleanly on Show", () => {
    visitWith("/guides/coupled-alpha/", "auto", true);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get(`${FIG} .tda-ca__panels`).should("not.exist");
    // Switch to manual with the figure's own switch before expanding: proves it did not compute while hidden.
    cy.get(`${FIG} [data-auto-run]`).click().should("have.attr", "aria-checked", "false");
    cy.get(`${FIG} button[aria-label="Show figure"]`).should("have.attr", "aria-expanded", "false").click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get(FIG).should("contain.text", "Barcodes appear after computation.");
    cy.get("[data-testid=coupled-alpha-betti-lower]").should("have.text", "—");

    // In auto mode, expanding a collapsed figure triggers computation, and Hide/Show preserves it.
    visitWith("/guides/coupled-alpha/", "auto", true);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get("[data-testid=coupled-alpha-betti-lower]", { timeout: 30000 }).should("have.text", "[1, 2, 0]");

    cy.get(`${FIG} button[aria-label="Hide figure"]`).should("have.attr", "aria-expanded", "true").click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get(`${FIG} .tda-ca__panels`).should("not.exist");

    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=coupled-alpha-betti-lower]").should("have.text", "[1, 2, 0]");
  });

  it("has no horizontal overflow at 390 px", () => {
    cy.viewport(390, 844);
    visitWith("/guides/coupled-alpha/", "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=coupled-alpha-betti-lower]", { timeout: 30000 }).should("have.text", "[1, 2, 0]");
    cy.get(`${FIG} details.tda-ca__data summary`).click();
    cy.document().then((doc) => {
      expect(doc.documentElement.scrollWidth, "document scrollWidth").to.be.at.most(
        doc.documentElement.clientWidth,
      );
    });
  });
});
