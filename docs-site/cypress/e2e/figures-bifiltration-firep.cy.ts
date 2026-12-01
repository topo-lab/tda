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
const FIG = "[data-testid=bifiltration-firep-example]";

describe("Bifiltration and FIRep figure", () => {
  it("computes the module in both forms and follows the grades", () => {
    visitWith(PAGE, "auto");
    cy.get(FIG).scrollIntoView();
    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=bifiltration-firep-readout]", { timeout: 30000 })
      .should("contain.text", "ξ₀ generators: (0, 0)")
      .and("contain.text", "ξ₁ relations: (3, 1), (1, 2)")
      .and("contain.text", "ξ₂ relations among relations: (3, 2)");
    cy.get("[data-testid=bifiltration-firep-same]").should(
      "contain.text",
      "the same Betti numbers and Hilbert function",
    );
    cy.get("[data-testid=bifiltration-firep-input]").should(
      "contain.text",
      "gradeOffsets: [0, 1, 2, 3, 4, 5, 6, 8]",
    );

    cy.get("[data-testid=bifiltration-firep-form]").contains("button", "firepPresentation").click();
    cy.get("[data-testid=bifiltration-firep-input]").should("contain.text", "high.grades: [3,1, 1,2]");

    setRange("[data-testid=bifiltration-firep-x2]", 3);
    setRange("[data-testid=bifiltration-firep-y2]", 3);
    cy.get("[data-testid=bifiltration-firep-readout]")
      .should("contain.text", "ξ₁ relations: (3, 1)")
      .and("contain.text", "ξ₂ relations among relations: none");
  });
});
