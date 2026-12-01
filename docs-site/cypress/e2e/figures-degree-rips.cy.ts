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

const PAGE = "/guides/two-parameter-persistence/";
const FIG = "[data-testid=degree-rips-example]";

describe("Degree-Rips figure", () => {
  it("computes the module when scrolled into view and reads it at the point the sliders pick", () => {
    visitWith(PAGE, "auto");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=degree-rips-dimension]", { timeout: 30000 }).should("have.text", "5 at (0, 0.50)");
    cy.get(`${FIG} [role=status]`).should("contain.text", "H0, 51 generators and 55 relations");
    cy.get("[data-testid=degree-rips-complex]").should("have.text", "20 of 20 points, 15 edges");

    setRange("[data-testid=degree-rips-k]", 1);
    cy.get("[data-testid=degree-rips-dimension]").should("have.text", "1 at (−1, 0.50)");
    setRange("[data-testid=degree-rips-r]", 0.75);
    cy.get("[data-testid=degree-rips-complex]").should("have.text", "18 of 20 points, 29 edges");

    cy.get("[data-testid=degree-rips-degree]").contains("button", "H1").click();
    cy.get("[data-testid=degree-rips-dimension]").should("have.text", "2 at (−1, 0.75)");
    cy.get(`${FIG} [role=status]`).should("contain.text", "H1, 10 generators and 10 relations");
  });

  it("loads no WebAssembly in manual mode until its button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith(PAGE, "manual");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=degree-rips-dimension]").should("have.text", "Computed when the figure runs.");
    cy.then(() => expect(wasm).to.equal(0));
    cy.get(FIG).contains("button", "Compute the module").click();
    cy.get("[data-testid=degree-rips-dimension]", { timeout: 30000 }).should("have.text", "5 at (0, 0.50)");
  });
});
