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

const FIG = "[data-testid=wing-normals-example]";

describe("Wing complex figure on normals", () => {
  it("computes the complex when scrolled into view and follows the controls", () => {
    visitWith("/guides/wing-complex/", "auto");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=wing-normals-counts]", { timeout: 30000 }).should(
      "have.text",
      "57 edges, 55 triangles; 1 open loop",
    );
    cy.get("[data-testid=wing-normals-readout]").should("contain.text", "points 5, 6, 7");
    cy.get(`${FIG} .tda-wn__point--in`).should("have.length", 3);

    cy.get("[data-testid=wing-normals-choice]").contains("button", "outward").click();
    cy.get("[data-testid=wing-normals-readout]").should("contain.text", "normals into the curve: none");
    cy.get("[data-testid=wing-normals-readout]").should("contain.text", "normalSource: supplied");
    cy.get("[data-testid=wing-normals-counts]").should("have.text", "53 edges, 37 triangles; 3 open loops");

    setRange("[data-testid=wing-normals-eps]", 1);
    cy.get("[data-testid=wing-normals-counts]").should("contain.text", "0 open loops");
  });

  it("loads no WebAssembly in manual mode until its button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/wing-complex/", "manual");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=wing-normals-readout]").should("not.exist");
    cy.then(() => expect(wasm).to.equal(0));
    cy.get(FIG).contains("button", "Compute the complex").click();
    cy.get("[data-testid=wing-normals-readout]", { timeout: 30000 }).should("contain.text", "points 5, 6, 7");
  });
});
