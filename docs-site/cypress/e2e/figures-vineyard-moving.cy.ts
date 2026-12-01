/// <reference types="cypress" />

export {};

/** Visit with the reader's live-examples choice already made (src/tda-docs/examples/live-setting.ts). */
const visitWith = (path: string, mode: "auto" | "manual") =>
  cy.visit(path, {
    onBeforeLoad: (win) => {
      win.localStorage.setItem("topolab-docs:live-examples", mode);
      win.localStorage.setItem("topolab-docs:live-figures-collapsed", "0");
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

const FIG = "[data-testid=vineyard-moving-example]";

describe("Moving-points vineyard figure", () => {
  it("computes the vines when scrolled into view and follows the controls", () => {
    visitWith("/guides/vineyards/", "auto");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=vineyard-moving-readout]", { timeout: 30000 }).should(
      "contain.text",
      "ripsVineyard: 8 H0 and 2 H1 vines; 1041 transpositions, 13 switches",
    );
    cy.get("[data-testid=vineyard-moving-h1]")
      .should("contain.text", "(0.884, 1.826) → (2.075, 2.482)")
      .and("contain.text", "(1.999, 1.999) → (2.008, 2.319)");
    cy.get(`${FIG} .tda-mv__vine[data-dim="1"]`).should("have.length", 2);

    cy.get("[data-testid=vineyard-moving-builder]")
      .contains("button", /^vineyard$/)
      .click();
    cy.get("[data-testid=vineyard-moving-readout]").should(
      "contain.text",
      "vineyard: 8 H0 and 2 H1 vines, 35 H2 vines not drawn; 1041 transpositions, 13 switches",
    );

    setRange("[data-testid=vineyard-moving-stretch]", 1.5);
    cy.get(`${FIG} .tda-mv__vine[data-dim="1"]`).should("have.length", 1);
    cy.get("[data-testid=vineyard-moving-h1]").should("contain.text", "(0.884, 1.826) → (1.273, 2.001)");
  });

  it("loads no WebAssembly in manual mode until its button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/vineyards/", "manual");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=vineyard-moving-readout]").should("not.exist");
    cy.then(() => expect(wasm).to.equal(0));
    cy.get(FIG).contains("button", "Compute the vineyard").click();
    cy.get("[data-testid=vineyard-moving-readout]", { timeout: 30000 }).should(
      "contain.text",
      "1041 transpositions",
    );
  });
});
