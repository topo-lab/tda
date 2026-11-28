/// <reference types="cypress" />
export {};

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

describe("Cubical complexes figure", () => {
  it("computes automatically on scroll into view and renders exact T-construction pairs", () => {
    visitWith("/guides/cubical-complexes/", "auto");
    cy.get("[data-testid=cubical-example]").scrollIntoView();

    cy.get('[data-testid=cubical-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=cubical-betti]", { timeout: 30000 }).should(
      "contain.text",
      "bettiNumbers(diagram, 3) = [2, 2, 0]",
    );
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "Computed (T)");
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "2 H0, 2 H1");

    // Open data table and check exact pairs matching the integration test.
    cy.get("[data-testid=cubical-example] details summary").click();
    cy.get("[data-testid=cubical-table] tbody tr").should("have.length", 4);
    cy.get("[data-testid=cubical-table] tbody").should(($tbody) => {
      const rows = [...$tbody.find("tr")].map((tr) =>
        [...tr.querySelectorAll("th, td")].map((td) => td.textContent?.trim()),
      );
      expect(rows).to.deep.eq([
        ["1", "H0", "0", "∞", "∞"],
        ["2", "H0", "2", "9", "7"],
        ["3", "H1", "1", "9", "8"],
        ["4", "H1", "2", "8", "6"],
      ]);
    });
  });

  it("loads no WebAssembly in manual mode until Compute diagram is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/cubical-complexes/", "manual");
    cy.get("[data-testid=cubical-example]").scrollIntoView();

    cy.get('[data-testid=cubical-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=cubical-diagram]").should(
      "contain.text",
      "Press Compute diagram to compute H0 and H1.",
    );
    cy.get("[data-testid=cubical-betti]").should("not.exist");
    cy.wait(800).then(() => expect(wasm, "wasm fetches before click").to.eq(0));

    cy.get("[data-testid=cubical-example]")
      .contains("button", "Compute diagram")
      .should("be.enabled")
      .click();
    cy.get("[data-testid=cubical-betti]", { timeout: 30000 }).should("contain.text", "[2, 2, 0]");
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "2 H0, 2 H1");
  });

  it("updates on construction toggle, threshold slider, brush paint/drag, keyboard painting, and reset", () => {
    visitWith("/guides/cubical-complexes/", "auto");
    cy.get("[data-testid=cubical-example]").scrollIntoView();

    cy.get('[data-testid=cubical-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=cubical-betti]", { timeout: 30000 }).should("contain.text", "[2, 2, 0]");

    // 1. Construction toggle T -> V shows 9 H0, 1 H1 and the ×7 multiplicity badge.
    cy.get("[data-testid=cubical-mode-v]").click().should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=cubical-betti]").should("contain.text", "[9, 1, 0]");
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "9 H0, 1 H1");
    cy.get("[data-testid=cubical-diagram] .tda-cb__mult").should("contain.text", "×7");
    cy.get("[data-testid=cubical-mode-t]").click().should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=cubical-betti]").should("contain.text", "[2, 2, 0]");

    // 2. Threshold slider across full range [0, 9].
    setRange("[data-testid=cubical-example] input[type=range]", 0);
    cy.get("[data-testid=cubical-betti]").should("contain.text", "bettiNumbers(diagram, 0) = [1, 0, 0]");
    setRange("[data-testid=cubical-example] input[type=range]", 1);
    cy.get("[data-testid=cubical-betti]").should("contain.text", "bettiNumbers(diagram, 1) = [1, 1, 0]");
    setRange("[data-testid=cubical-example] input[type=range]", 8);
    cy.get("[data-testid=cubical-betti]").should("contain.text", "bettiNumbers(diagram, 8) = [2, 1, 0]");
    setRange("[data-testid=cubical-example] input[type=range]", 9);
    cy.get("[data-testid=cubical-betti]").should("contain.text", "bettiNumbers(diagram, 9) = [1, 0, 0]");
    setRange("[data-testid=cubical-example] input[type=range]", 3);
    cy.get("[data-testid=cubical-betti]").should("contain.text", "bettiNumbers(diagram, 3) = [2, 2, 0]");

    // 3. Pointer drag stroke in Lower mode across top-row background pixels (0, 0) -> (0, 2).
    //    Scroll the grid into view first and pass scrollBehavior: false so rect matches the events.
    cy.get("[data-testid=cubical-grid]").scrollIntoView({ offset: { top: -120, left: 0 } });
    cy.get("[data-testid=cubical-grid]").then(($svg) => {
      const rect = $svg[0]!.getBoundingClientRect();
      const cell = rect.width / 16;
      const y = rect.top + cell * 0.5;
      cy.wrap($svg)
        .trigger("pointerdown", {
          scrollBehavior: false,
          button: 0,
          pointerType: "touch",
          pointerId: 1,
          clientX: rect.left + cell * 0.5,
          clientY: y,
        })
        .trigger("pointermove", {
          scrollBehavior: false,
          button: 0,
          pointerType: "touch",
          pointerId: 1,
          clientX: rect.left + cell * 1.5,
          clientY: y,
        })
        .trigger("pointermove", {
          scrollBehavior: false,
          button: 0,
          pointerType: "touch",
          pointerId: 1,
          clientX: rect.left + cell * 2.5,
          clientY: y,
        })
        .trigger("pointerup", {
          scrollBehavior: false,
          button: 0,
          pointerType: "touch",
          pointerId: 1,
          clientX: rect.left + cell * 2.5,
          clientY: y,
        });
    });
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "3 H0, 2 H1");
    setRange("[data-testid=cubical-example] input[type=range]", 6);
    cy.get("[data-testid=cubical-betti]").should("contain.text", "bettiNumbers(diagram, 6) = [3, 2, 0]");

    // 4. Reset restores default image and default threshold t = 3.
    cy.get("[data-testid=cubical-example]").contains("button", "Reset image").click();
    cy.get("[data-testid=cubical-betti]").should("contain.text", "bettiNumbers(diagram, 3) = [2, 2, 0]");
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "2 H0, 2 H1");

    // 5. Raise brush on left ring pixel (3, 4) breaks the left loop at t = 3.
    cy.get("[data-testid=cubical-example]")
      .contains("button", "Raise")
      .click()
      .should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=cubical-grid]").then(($svg) => {
      const rect = $svg[0]!.getBoundingClientRect();
      const cell = rect.width / 16;
      cy.wrap($svg).click(cell * 4.5, cell * 3.5);
    });
    cy.get("[data-testid=cubical-betti]").should("contain.text", "bettiNumbers(diagram, 3) = [2, 1, 0]");
    cy.get("[data-testid=cubical-example]").contains("button", "Reset image").click();
    cy.get("[data-testid=cubical-betti]").should("contain.text", "bettiNumbers(diagram, 3) = [2, 2, 0]");

    // 6. Keyboard path: move cursor with arrows, paint with Enter, -, +, and Space.
    cy.get("[data-testid=cubical-example]").contains("button", "Lower").click();
    // Reset cursor position is at (3, 4) from click above; navigate explicitly or verify cursor moves.
    cy.get("[data-testid=cubical-grid]")
      .focus()
      .trigger("keydown", { key: "ArrowUp" })
      .trigger("keydown", { key: "ArrowUp" })
      .trigger("keydown", { key: "ArrowUp" })
      .trigger("keydown", { key: "ArrowLeft" })
      .trigger("keydown", { key: "ArrowLeft" })
      .trigger("keydown", { key: "ArrowLeft" })
      .trigger("keydown", { key: "ArrowLeft" });
    // Now cursor is at (0, 0): press Enter to lower (0, 0) from 9 to 6 -> 3 H0, 2 H1.
    cy.get("[data-testid=cubical-grid]").trigger("keydown", { key: "Enter" });
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "3 H0, 2 H1");
    // Press '+' to raise (0, 0) back to 9 -> 2 H0, 2 H1.
    cy.get("[data-testid=cubical-grid]").trigger("keydown", { key: "+" });
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "2 H0, 2 H1");
    // Press Space (keydown + keyup) to lower (0, 0) again -> 3 H0, 2 H1.
    cy.get("[data-testid=cubical-grid]").trigger("keydown", { key: " " }).trigger("keyup", { key: " " });
    cy.get("[data-testid=cubical-example] [role=status]").should("contain.text", "3 H0, 2 H1");
  });

  it("computes nothing when hidden and restores cleanly when shown", () => {
    // 1. In auto mode with the figure initially hidden, scrolling it into view computes nothing for the figure:
    //    switching to manual with its own switch before pressing Show proves it stayed idle while collapsed.
    visitWith("/guides/cubical-complexes/", "auto", true);
    cy.get("[data-testid=cubical-example]").scrollIntoView().should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=cubical-grid]").should("not.exist");
    cy.wait(500);
    cy.get("[data-testid=cubical-example] [data-auto-run]")
      .click()
      .should("have.attr", "aria-checked", "false");
    cy.get("[data-testid=cubical-example]").find('button[aria-label="Show figure"]').click();
    cy.get("[data-testid=cubical-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=cubical-diagram]").should(
      "contain.text",
      "Press Compute diagram to compute H0 and H1.",
    );
    cy.get("[data-testid=cubical-betti]").should("not.exist");

    // 2. In auto mode, pressing Show computes immediately, Hide collapses, and Show restores the state.
    visitWith("/guides/cubical-complexes/", "auto", true);
    cy.get("[data-testid=cubical-example]").scrollIntoView().should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=cubical-example]").find('button[aria-label="Show figure"]').click();
    cy.get("[data-testid=cubical-betti]", { timeout: 30000 }).should("contain.text", "[2, 2, 0]");

    cy.get("[data-testid=cubical-example]").find('button[aria-label="Hide figure"]').click();
    cy.get("[data-testid=cubical-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=cubical-grid]").should("not.exist");

    cy.get("[data-testid=cubical-example]").find('button[aria-label="Show figure"]').click();
    cy.get("[data-testid=cubical-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=cubical-grid]").should("be.visible");
    cy.get("[data-testid=cubical-betti]").should("contain.text", "[2, 2, 0]");
  });

  it("has no horizontal overflow at 390 px after computing", () => {
    cy.viewport(390, 844);
    visitWith("/guides/cubical-complexes/", "auto");
    cy.get("[data-testid=cubical-example]").scrollIntoView();

    cy.get('[data-testid=cubical-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=cubical-betti]", { timeout: 30000 }).should("contain.text", "[2, 2, 0]");
    cy.document().then((doc) => {
      expect(doc.documentElement.scrollWidth, "scrollWidth").to.be.at.most(doc.documentElement.clientWidth);
    });
  });
});
