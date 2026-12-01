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

const FIG = "[data-testid=prepared-complex-example]";

describe("Prepared complex figure", () => {
  it("prepares the complex when scrolled into view and queries the handle on each control", () => {
    visitWith("/guides/prepared-complexes/", "auto");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=prepared-handle]", { timeout: 30000 }).should("have.text", "size 31, scale 'value'");
    cy.get("[data-testid=prepared-readout]")
      .should("contain.text", "H0 6, H1 10 (1 essential), H2 1")
      .and("contain.text", "same pairs as persistence(complex): yes");
    cy.get(`${FIG} .tda-lf__dot--h2`).should("have.length", 1);

    cy.get("[data-testid=prepared-coeff]").contains("button", "3").click();
    cy.get("[data-testid=prepared-readout]").should("contain.text", "H0 6, H1 10 (0 essential), H2 0");
    cy.get(`${FIG} .tda-lf__dot--h2`).should("have.length", 0);

    setRange("[data-testid=prepared-min-persistence]", 2);
    cy.get("[data-testid=prepared-readout]").should("contain.text", "H0 1, H1 6 (0 essential), H2 0");
    cy.get(`${FIG} [role=status]`).should("contain.text", "handle query");
  });

  it("loads no WebAssembly in manual mode until its button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/prepared-complexes/", "manual");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=prepared-readout]").should("not.exist");
    cy.then(() => expect(wasm).to.equal(0));
    cy.get(FIG).contains("button", "Prepare the complex").click();
    cy.get("[data-testid=prepared-readout]", { timeout: 30000 }).should("contain.text", "H2 1");
  });
});
