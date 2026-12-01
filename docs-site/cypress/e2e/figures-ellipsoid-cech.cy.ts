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

const FIG = "[data-testid=ellipsoid-cech-example]";

describe("Ellipsoidal Čech figure", () => {
  it("computes the nerve and the flag complex when scrolled into view and follows the controls", () => {
    visitWith("/guides/ellipsoid-complexes/", "auto");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=ellipsoid-cech-readout]", { timeout: 30000 })
      .should("contain.text", "ellipsoidCechComplex at r: 43 edges, 59 triangles, 1 open loop")
      .and("contain.text", "ellipsoidRipsComplex at 2r: 43 edges, 60 triangles, no open loop");
    cy.get(`${FIG} .tda-ec__mark`).should("have.length", 1);
    cy.get(`${FIG} .tda-ec__ellipse--mark`).should("have.length", 3);
    cy.get("[data-testid=ellipsoid-cech-h1]").should("contain.text", "50 pairs, longest (0.679, 2.112)");

    cy.get("[data-testid=ellipsoid-cech-min-persistence]").contains("button", "0.01").click();
    cy.get("[data-testid=ellipsoid-cech-h1]").should("contain.text", "1 pair, longest (0.679, 2.112)");

    setRange("[data-testid=ellipsoid-cech-radius]", 1.5);
    cy.get(`${FIG} .tda-ec__mark`).should("have.length", 0);
    cy.get("[data-testid=ellipsoid-cech-readout]").should(
      "contain.text",
      "33 edges, 33 triangles, 1 open loop",
    );
  });

  it("loads no WebAssembly in manual mode until its button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/ellipsoid-complexes/", "manual");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=ellipsoid-cech-readout]").should("not.exist");
    cy.then(() => expect(wasm).to.equal(0));
    cy.get(FIG).contains("button", "Compute the complexes").click();
    cy.get("[data-testid=ellipsoid-cech-readout]", { timeout: 30000 }).should("contain.text", "59 triangles");
  });
});
