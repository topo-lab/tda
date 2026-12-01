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

const APPROX = "[data-testid=ladder-approximation-example]";
const CATALOGUE = "[data-testid=ladder-catalogue-example]";

describe("Interval approximation figure", () => {
  it("computes when scrolled into view and follows the course and the controls", () => {
    visitWith("/guides/commutative-ladders/", "auto");
    cy.get(APPROX).scrollIntoView();
    cy.get(`${APPROX} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=ladder-approximation-rank]", { timeout: 30000 }).should(
      "have.text",
      "courseRank([3, 1] → [4, 2]) = 1",
    );
    cy.get("[data-testid=ladder-approximation-readout]")
      .should("contain.text", "100 intervals of CL(5), δ non-zero on 1, hasNegative false")
      .and("contain.text", "1 upper, 1 lower, 1 coupling");

    // Pick a new course: [2, 1] alone, then [2, 1] → [5, 2].
    cy.get("[data-testid=ladder-vertex-2-1]").click();
    cy.get("[data-testid=ladder-approximation-rank]").should("have.text", "courseRank([2, 1]) = 0");
    cy.get("[data-testid=ladder-vertex-3-2]").click();
    cy.get("[data-testid=ladder-approximation-rank]").should("have.text", "courseRank([2, 1] → [3, 2]) = 0");

    setRange("[data-testid=ladder-approximation-n]", 8);
    cy.get("[data-testid=ladder-approximation-readout]").should("contain.text", "402 intervals of CL(8)");
    cy.get("[data-testid=ladder-approximation-dim]").contains("button", "H0").click();
    cy.get("[data-testid=ladder-vertex-1-1]").should("have.attr", "aria-label", "Vertex [1, 1], dimension 8");
  });

  it("loads no WebAssembly in manual mode until its button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/commutative-ladders/", "manual");
    cy.get(APPROX).scrollIntoView();
    cy.get(`${APPROX} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=ladder-approximation-readout]").should("not.exist");
    cy.then(() => expect(wasm).to.equal(0));
    cy.get(APPROX).contains("button", "Compute the approximation").click();
    cy.get("[data-testid=ladder-approximation-readout]", { timeout: 30000 }).should(
      "contain.text",
      "100 intervals",
    );
  });
});

describe("Catalogue figure", () => {
  it("lists the indecomposables of CL(n) and draws the one picked with its extension by zero", () => {
    visitWith("/guides/commutative-ladders/", "auto");
    cy.get(CATALOGUE).scrollIntoView();
    cy.get(`${CATALOGUE} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=ladder-catalogue-readout]", { timeout: 30000 })
      .should("contain.text", "clnCatalogue(3): 29 indecomposables, 27 intervals, 2 non-intervals")
      .and("contain.text", "cl4Catalogue(): 76 indecomposables, 76 courses");
    cy.get("[data-testid=ladder-catalogue-name]").should("have.text", "N[121/011] (dimension 6)");
    cy.get("[data-testid=ladder-catalogue-cl4]").should("have.text", "N1, cl4Catalogue index 55");

    cy.get("[data-testid=ladder-catalogue-n]").contains("button", "CL(2)").click();
    cy.get("[data-testid=ladder-catalogue-grid] li").should("have.length", 11);
    cy.get("[data-testid=ladder-catalogue-grid]").contains("button", "[1,1]_1").click();
    cy.get("[data-testid=ladder-catalogue-cl4]").should("have.text", "[3,3]_1, cl4Catalogue index 7");
  });
});
