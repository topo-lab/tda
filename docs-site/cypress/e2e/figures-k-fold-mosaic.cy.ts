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

const FIG = "[data-testid=k-fold-mosaic-example]";

describe("k-fold cover complex figure", () => {
  it("computes the complex when scrolled into view and follows the controls", () => {
    visitWith("/guides/k-fold-cover/", "auto");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=k-fold-mosaic-counts]", { timeout: 30000 }).should(
      "have.text",
      "38 vertices, 88 edges, 58 triangles, 8 tetrahedra",
    );
    cy.get("[data-testid=k-fold-mosaic-readout]").should("contain.text", "mosaicVertices.length: 67");
    cy.get("[data-testid=k-fold-mosaic-vertex]").should("contain.text", "= [17, 18]");
    cy.get(`${FIG} .tda-km__member`).should("have.length", 2);

    cy.get("[data-testid=k-fold-mosaic-k]").contains("button", "3").click();
    cy.get("[data-testid=k-fold-mosaic-counts]").should(
      "have.text",
      "42 vertices, 90 edges, 50 triangles, 2 tetrahedra",
    );
    cy.get(`${FIG} .tda-km__member`).should("have.length", 3);

    setRange("[data-testid=k-fold-mosaic-t]", 0.1);
    cy.get("[data-testid=k-fold-mosaic-vertex]").should("contain.text", "none (no vertex at this radius)");
  });

  it("loads no WebAssembly in manual mode until its button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/k-fold-cover/", "manual");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=k-fold-mosaic-readout]").should("not.exist");
    cy.then(() => expect(wasm).to.equal(0));
    cy.get(FIG).contains("button", "Compute the complex").click();
    cy.get("[data-testid=k-fold-mosaic-readout]", { timeout: 30000 }).should("contain.text", "67");
  });
});
