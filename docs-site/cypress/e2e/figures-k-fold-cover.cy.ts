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

const FIG = "[data-testid=kfold-cover-example]";

describe("k-fold cover figure", () => {
  it("computes automatically when scrolled into view in auto mode", () => {
    visitWith("/guides/k-fold-cover/", "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=kfold-cover-lead-h1]", { timeout: 30000 }).should(
      "have.text",
      "(0.033, 0.319), persistence 0.286",
    );
    cy.get("[data-testid=kfold-cover-stats]")
      .should("contain.text", "bettiNumbers(diagram, 0.450) = [1, 0, 0, 0]")
      .and("contain.text", "Mosaic vertices: 19");
    cy.get(`${FIG} [role=status]`)
      .should("contain.text", "Computed k = 1")
      .and("contain.text", "0 interval anomalies");
    cy.get(`${FIG} .tda-kf__cover`)
      .should("have.attr", "d")
      .and("match", /^M.+Z$/);
    cy.get(`${FIG} .tda-kf__dot`).should("have.length", 30);

    // Data table disclosure lists all 30 persistence pairs for k = 1.
    cy.get(`${FIG} details.tda-kf__data summary`).click();
    cy.get(`${FIG} details.tda-kf__data tbody tr`).should("have.length", 30);
    cy.get(`${FIG} details.tda-kf__data caption`).should("contain.text", "k = 1 (30 pairs)");
  });

  it("loads no WebAssembly in manual mode until Compute diagram is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/k-fold-cover/", "manual", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(FIG).should("contain.text", "Diagram appears after computation.");
    cy.get("[data-testid=kfold-cover-lead-h1]").should("have.text", "—");
    // Changing k before computing updates the cover slice without loading WASM.
    cy.get(`${FIG} .tda-kf__kbtn`).contains("2").click();
    cy.get(`${FIG} .tda-kf__title`).first().should("have.text", "2-fold cover slice (z = 0)");
    cy.wait(800).then(() => expect(wasm, "wasm fetches before compute").to.eq(0));

    // Pressing Compute diagram triggers computation for the selected k = 2.
    cy.get(`${FIG} .tda-kf__run button`).should("have.text", "Compute diagram").click();
    cy.get("[data-testid=kfold-cover-lead-h1]", { timeout: 30000 }).should(
      "have.text",
      "(0.129, 0.923), persistence 0.794",
    );
    cy.get("[data-testid=kfold-cover-stats]")
      .should("contain.text", "bettiNumbers(diagram, 0.450) = [1, 1, 0, 0]")
      .and("contain.text", "Mosaic vertices: 67");
  });

  it("updates displayed results for every k selector button and slider position", () => {
    visitWith("/guides/k-fold-cover/", "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=kfold-cover-lead-h1]", { timeout: 30000 }).should("contain.text", "(0.033, 0.319)");

    // Slider at k = 1: t = 0 -> 19 isolated vertices and no contour; t = 0.200 -> H1 alive; t = 1.050 -> contractible.
    setRange(`${FIG} input[type=range]`, 0);
    cy.get("[data-testid=kfold-cover-stats]").should(
      "contain.text",
      "bettiNumbers(diagram, 0.000) = [19, 0, 0, 0]",
    );
    cy.get(`${FIG} .tda-kf__cover`).should("not.exist");

    setRange(`${FIG} input[type=range]`, 0.2);
    cy.get("[data-testid=kfold-cover-stats]").should(
      "contain.text",
      "bettiNumbers(diagram, 0.200) = [1, 1, 0, 0]",
    );
    cy.get(`${FIG} .tda-kf__cover`).should("exist");

    setRange(`${FIG} input[type=range]`, 1.05);
    cy.get("[data-testid=kfold-cover-stats]").should(
      "contain.text",
      "bettiNumbers(diagram, 1.050) = [1, 0, 0, 0]",
    );

    // Return slider to default t = 0.45 and exercise k = 2, 3, 4 and back to 1.
    setRange(`${FIG} input[type=range]`, 0.45);
    const cases = [
      { k: "2", lead: "(0.129, 0.923), persistence 0.794", betti: "[1, 1, 0, 0]", vertices: "67", rows: 48 },
      { k: "3", lead: "(0.278, 0.927), persistence 0.649", betti: "[1, 1, 0, 0]", vertices: "148", rows: 58 },
      { k: "4", lead: "(0.399, 0.931), persistence 0.532", betti: "[1, 5, 0, 0]", vertices: "218", rows: 64 },
      { k: "1", lead: "(0.033, 0.319), persistence 0.286", betti: "[1, 0, 0, 0]", vertices: "19", rows: 30 },
    ];
    cy.get(`${FIG} details.tda-kf__data summary`).click();
    for (const c of cases) {
      cy.get(`${FIG} .tda-kf__kbtn`).contains(c.k).click().should("have.attr", "aria-pressed", "true");
      cy.get(`${FIG} .tda-kf__title`).first().should("have.text", `${c.k}-fold cover slice (z = 0)`);
      cy.get("[data-testid=kfold-cover-lead-h1]", { timeout: 30000 }).should("have.text", c.lead);
      cy.get("[data-testid=kfold-cover-stats]")
        .should("contain.text", c.betti)
        .and("contain.text", `Mosaic vertices: ${c.vertices}`);
      cy.get(`${FIG} details.tda-kf__data tbody tr`).should("have.length", c.rows);
    }

    // At k = 2, t = 0 yields [0, 0, 0, 0] (no 2-fold overlap at radius 0).
    cy.get(`${FIG} .tda-kf__kbtn`).contains("2").click();
    cy.get("[data-testid=kfold-cover-lead-h1]", { timeout: 30000 }).should("contain.text", "(0.129, 0.923)");
    setRange(`${FIG} input[type=range]`, 0);
    cy.get("[data-testid=kfold-cover-stats]").should(
      "contain.text",
      "bettiNumbers(diagram, 0.000) = [0, 0, 0, 0]",
    );

    // Compute again button runs without error.
    cy.get(`${FIG} .tda-kf__run button`).should("have.text", "Compute again").click();
    cy.get(`${FIG} [role=status]`).should("contain.text", "Computed k = 2");
  });

  it("computes nothing while hidden and restores cleanly on Show", () => {
    // Visit in auto mode with figures collapsed: the figure itself must not compute while hidden.
    visitWith("/guides/k-fold-cover/", "auto", true);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get(`${FIG} .tda-kf__panels`).should("not.exist");
    // Switch to manual with the figure's own switch before expanding: if the figure had computed while hidden,
    // results would already be present.
    cy.get(`${FIG} [data-auto-run]`).click().should("have.attr", "aria-checked", "false");
    cy.get(`${FIG} button[aria-label="Show figure"]`).should("have.attr", "aria-expanded", "false").click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get(FIG).should("contain.text", "Diagram appears after computation.");
    cy.get("[data-testid=kfold-cover-lead-h1]").should("have.text", "—");

    // In auto mode, expanding a collapsed figure triggers computation, and Hide/Show preserves it.
    visitWith("/guides/k-fold-cover/", "auto", true);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get("[data-testid=kfold-cover-lead-h1]", { timeout: 30000 }).should("contain.text", "(0.033, 0.319)");

    cy.get(`${FIG} button[aria-label="Hide figure"]`).should("have.attr", "aria-expanded", "true").click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get(`${FIG} .tda-kf__panels`).should("not.exist");

    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=kfold-cover-lead-h1]").should("contain.text", "(0.033, 0.319)");
  });

  it("has no horizontal overflow at 390 px", () => {
    cy.viewport(390, 844);
    visitWith("/guides/k-fold-cover/", "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=kfold-cover-lead-h1]", { timeout: 30000 }).should("contain.text", "(0.033, 0.319)");
    cy.get(`${FIG} details.tda-kf__data summary`).click();
    cy.document().then((doc) => {
      expect(doc.documentElement.scrollWidth, "document scrollWidth").to.be.at.most(
        doc.documentElement.clientWidth,
      );
    });
  });
});
