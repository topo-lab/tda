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

const FIG = "[data-testid=voc-example]";

const EXPECTED_PAIRS = [
  {
    idx: 0,
    pair: "(0.050, 0.459), persistence 0.409",
    tris: 8,
    edges: 10,
    verts: "[0, 1, 2, 3, 4, 5, 6, 7, 8, 9]",
  },
  {
    idx: 1,
    pair: "(0.070, 0.231), persistence 0.161",
    tris: 5,
    edges: 7,
    verts: "[10, 11, 12, 13, 14, 15, 16]",
  },
  {
    idx: 2,
    pair: "(0.082, 0.147), persistence 0.065",
    tris: 3,
    edges: 5,
    verts: "[0, 9, 10, 16, 17]",
  },
  {
    idx: 3,
    pair: "(0.056, 0.103), persistence 0.047",
    tris: 3,
    edges: 5,
    verts: "[15, 16, 17, 18, 19]",
  },
  {
    idx: 4,
    pair: "(0.061, 0.095), persistence 0.034",
    tris: 2,
    edges: 4,
    verts: "[0, 1, 10, 20]",
  },
];

describe("Volume-optimal cycles figure", () => {
  it("computes automatically when scrolled into view in auto mode", () => {
    visitWith("/guides/volume-optimal-cycles/", "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=voc-selected-pair]", { timeout: 30000 }).should(
      "have.text",
      EXPECTED_PAIRS[0]!.pair,
    );
    cy.get("[data-testid=voc-selected-volume]").should("have.text", "8 triangles");
    cy.get("[data-testid=voc-stats]")
      .should("contain.text", "Cycle boundary: 10 edges")
      .and("contain.text", `Cycle vertices: ${EXPECTED_PAIRS[0]!.verts}`);
    cy.get(`${FIG} .tda-voc__vol-tri`).should("have.length", 8);
    cy.get(`${FIG} .tda-voc__cycle-edge`).should("have.length", 10);
    cy.get(`${FIG} .tda-voc__mesh-edge`).should("have.length", 49);
    cy.get(`${FIG} [role=status]`).should("contain.text", "5 H1 cycles from 99 alpha simplices");

    // Data table disclosure lists all 5 volume-optimal H1 cycles.
    cy.get(`${FIG} details.tda-voc__data summary`).click();
    cy.get(`${FIG} details.tda-voc__data tbody tr`).should("have.length", 5);
    cy.get(`${FIG} details.tda-voc__data caption`).should("contain.text", "5 finite H1 pairs");
  });

  it("loads no WebAssembly in manual mode until Compute cycles is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/volume-optimal-cycles/", "manual", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(FIG).should("contain.text", "H1 pairs appear after computation.");
    cy.get("[data-testid=voc-selected-pair]").should("have.text", "—");
    cy.get("[data-testid=voc-pair-0]").should("not.exist");
    cy.wait(800).then(() => expect(wasm, "wasm fetches before compute").to.eq(0));

    cy.get(`${FIG} .tda-voc__run button`).should("have.text", "Compute cycles").click();
    cy.get("[data-testid=voc-selected-pair]", { timeout: 30000 }).should(
      "have.text",
      EXPECTED_PAIRS[0]!.pair,
    );
    cy.get("[data-testid=voc-selected-volume]").should("have.text", "8 triangles");
  });

  it("updates on every pair button, persistence-diagram dot clicks, and Compute again", () => {
    visitWith("/guides/volume-optimal-cycles/", "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=voc-selected-pair]", { timeout: 30000 }).should(
      "have.text",
      EXPECTED_PAIRS[0]!.pair,
    );

    // Click each pair selector button (#2..#5 and back to #1) and verify exact stats and SVG geometry.
    for (const p of [...EXPECTED_PAIRS.slice(1), EXPECTED_PAIRS[0]!]) {
      cy.get(`[data-testid=voc-pair-${p.idx}]`).click().should("have.attr", "aria-pressed", "true");
      cy.get("[data-testid=voc-selected-pair]").should("have.text", p.pair);
      cy.get("[data-testid=voc-selected-volume]").should("have.text", `${p.tris} triangles`);
      cy.get("[data-testid=voc-stats]")
        .should("contain.text", `Cycle boundary: ${p.edges} edges`)
        .and("contain.text", `Cycle vertices: ${p.verts}`);
      cy.get(`${FIG} .tda-voc__vol-tri`).should("have.length", p.tris);
      cy.get(`${FIG} .tda-voc__cycle-edge`).should("have.length", p.edges);
    }

    // Clicking dots directly on the persistence diagram SVG selects the corresponding pair (#3 and #5).
    cy.get(`${FIG} .tda-voc__dot-hit`).eq(2).click({ force: true });
    cy.get("[data-testid=voc-pair-2]").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=voc-selected-pair]").should("have.text", EXPECTED_PAIRS[2]!.pair);
    cy.get(`${FIG} .tda-voc__vol-tri`).should("have.length", 3);

    cy.get(`${FIG} .tda-voc__dot-hit`).eq(4).click({ force: true });
    cy.get("[data-testid=voc-pair-4]").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=voc-selected-pair]").should("have.text", EXPECTED_PAIRS[4]!.pair);
    cy.get(`${FIG} .tda-voc__vol-tri`).should("have.length", 2);

    // Compute again runs cleanly and preserves the current selection (#5).
    cy.get(`${FIG} .tda-voc__run button`).should("have.text", "Compute again").click();
    cy.get(`${FIG} [role=status]`).should("contain.text", "5 H1 cycles from 99 alpha simplices");
    cy.get("[data-testid=voc-selected-pair]").should("have.text", EXPECTED_PAIRS[4]!.pair);
  });

  it("computes nothing while hidden and restores cleanly on Show", () => {
    visitWith("/guides/volume-optimal-cycles/", "auto", true);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get(`${FIG} .tda-voc__panels`).should("not.exist");
    // Switch to manual with the figure's own switch before expanding: proves it did not compute while hidden.
    cy.get(`${FIG} [data-auto-run]`).click().should("have.attr", "aria-checked", "false");
    cy.get(`${FIG} button[aria-label="Show figure"]`).should("have.attr", "aria-expanded", "false").click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get(FIG).should("contain.text", "H1 pairs appear after computation.");
    cy.get("[data-testid=voc-selected-pair]").should("have.text", "—");

    // In auto mode, expanding a collapsed figure triggers computation, and Hide/Show preserves it.
    visitWith("/guides/volume-optimal-cycles/", "auto", true);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get("[data-testid=voc-selected-pair]", { timeout: 30000 }).should(
      "have.text",
      EXPECTED_PAIRS[0]!.pair,
    );

    cy.get(`${FIG} button[aria-label="Hide figure"]`).should("have.attr", "aria-expanded", "true").click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get(`${FIG} .tda-voc__panels`).should("not.exist");

    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=voc-selected-pair]").should("have.text", EXPECTED_PAIRS[0]!.pair);
  });

  it("has no horizontal overflow at 390 px", () => {
    cy.viewport(390, 844);
    visitWith("/guides/volume-optimal-cycles/", "auto", false);
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=voc-selected-pair]", { timeout: 30000 }).should(
      "have.text",
      EXPECTED_PAIRS[0]!.pair,
    );
    cy.get(`${FIG} details.tda-voc__data summary`).click();
    cy.document().then((doc) => {
      expect(doc.documentElement.scrollWidth, "document scrollWidth").to.be.at.most(
        doc.documentElement.clientWidth,
      );
    });
  });
});
