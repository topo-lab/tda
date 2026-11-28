/**
 * End-to-end tests of the Commutative ladders guide figure (LadderExample.tsx).
 * Run against the built dist/ via `npm run test:e2e -- --spec "cypress/e2e/figures-ladder.cy.ts"`.
 */
export {};

const visitWith = (path: string, mode: "auto" | "manual") =>
  cy.visit(path, { onBeforeLoad: (win) => win.localStorage.setItem("topolab-docs:live-examples", mode) });

const FIG = "[data-testid=ladder-example]";

describe("Commutative ladders figure", () => {
  it("computes automatically on scroll into view and renders the exact square H1 decomposition", () => {
    visitWith("/guides/commutative-ladders/", "auto");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=ladder-summands]", { timeout: 30000 })
      .should("contain.text", "[1,2]_2 ⊔ [2,3]_1 × 1")
      .and("contain.text", "two-row coupled interval");
    cy.get("[data-testid=ladder-meta]").should(
      "contain.text",
      "isIntervalDecomposable: true · 92 simplices · GF(2)",
    );
    cy.get(`${FIG} [role=status]`).should("contain.text", "@topolab/tda/ladder, 92 simplices, 1 summand");

    // All 8 Betti badges in the CL(4) ladder grid match the integration test:
    // Row 2 (upper): 1, 1, 0, 0; Row 1 (lower): 0, 1, 1, 0.
    cy.get(`${FIG} .tda-cl__dim-badge`).then(($badges) => {
      const labels = [...$badges].map((el) => el.textContent?.trim());
      expect(labels).to.deep.eq(["β1=1", "β1=1", "β1=0", "β1=0", "β1=0", "β1=1", "β1=1", "β1=0"]);
    });

    // Data table matches the integration test's exact summand row.
    cy.get("[data-testid=ladder-table] summary").click();
    cy.get("[data-testid=ladder-table] tbody tr").should("have.length", 1);
    cy.get("[data-testid=ladder-table] tbody tr").then(($rows) => {
      const cells = [...$rows[0]!.querySelectorAll("td")].map((td) => td.textContent?.trim());
      expect(cells).to.deep.eq(["[1,2]_2 ⊔ [2,3]_1", "[1, 2]", "[2, 3]", "[1100/0110]", "1"]);
    });
  });

  it("loads no WebAssembly in manual mode until Compute is pressed, and Hide computes nothing", () => {
    let wasmRequests = 0;
    cy.intercept("**/*.wasm", () => {
      wasmRequests++;
    });

    visitWith("/guides/commutative-ladders/", "manual");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(FIG).should("contain.text", "Exact CL(4) decomposition appears after computation.");
    cy.get(FIG).should("contain.text", "Two-row Rips thinning ladder appears after computation.");
    cy.get("[data-testid=ladder-summands]").should("not.exist");
    cy.get("[data-testid=ladder-table]").should("not.exist");

    // Hide and Show in manual mode must not load WebAssembly.
    cy.get(`${FIG} button[aria-label="Hide figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.wait(400).then(() => expect(wasmRequests).to.eq(0));

    // Clicking Compute loads ladder.wasm and displays the decomposition.
    cy.get(FIG).contains("button", "Compute decomposition").click();
    cy.get("[data-testid=ladder-summands]", { timeout: 30000 }).should(
      "contain.text",
      "[1,2]_2 ⊔ [2,3]_1 × 1",
    );
    cy.then(() => expect(wasmRequests).to.be.greaterThan(0));
    cy.get(FIG).contains("button", "Compute again").should("be.visible");
  });

  it("updates on every preset, H0/H1 toggle, point click/keyboard toggle, hover focus, and Hide/Show", () => {
    visitWith("/guides/commutative-ladders/", "auto");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=ladder-summands]", { timeout: 30000 }).should(
      "contain.text",
      "[1,2]_2 ⊔ [2,3]_1 × 1",
    );

    // Preset: Triangle (3 kept).
    cy.get(FIG).contains("button", "Triangle (3 kept)").click();
    cy.get(FIG).contains("button", "Triangle (3 kept)").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=ladder-summands]")
      .should("contain.text", "[1,2]_2 × 1")
      .and("contain.text", "upper row only");
    cy.get("[data-testid=ladder-meta]").should("contain.text", "92 simplices");

    // Preset: With center point (9 points, 129 simplices, coupling broken).
    cy.get(FIG).contains("button", "With center point").click();
    cy.get(`${FIG} .tda-cl__pt-btn`).should("have.length", 9);
    cy.get("[data-testid=ladder-summands]")
      .should("contain.text", "[2,3]_1 × 1")
      .and("contain.text", "lower row only")
      .and("contain.text", "[1,1]_2 × 1")
      .and("contain.text", "upper row only");
    cy.get("[data-testid=ladder-meta]").should("contain.text", "129 simplices");

    // Hovering a summand highlights exactly its support cells in the CL(4) ladder grid.
    // React maps onPointerEnter/onPointerLeave onto bubbling pointerover/pointerout events.
    cy.get("[data-testid=ladder-summands] li").contains("[1,1]_2").closest("li").trigger("pointerover");
    cy.get("[data-testid=ladder-summands] li[data-focused=true]").should("have.length", 1);
    cy.get(`${FIG} .tda-cl__cell-box--hl`).should("have.length", 1);
    cy.get("[data-testid=ladder-summands] li[data-focused=true]").trigger("pointerout");
    cy.get(`${FIG} .tda-cl__cell-box--hl`).should("have.length", 0);

    // Preset: All 8 kept.
    cy.get(FIG).contains("button", "All 8 kept").click();
    cy.get(`${FIG} .tda-cl__pt-btn`).should("have.length", 8);
    cy.get("[data-testid=ladder-summands]").should("contain.text", "[1,2]_2 ⊔ [1,2]_1 × 1");

    // Dimension toggle: H0 on All 8 kept, then on Square (4 kept).
    cy.get(FIG).contains("button", "H0").click();
    cy.get(FIG).contains("button", "H0").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=ladder-summands]").should("contain.text", "[1,4]_2 ⊔ [1,4]_1 × 1");
    cy.get("[data-testid=ladder-summands] li").should("have.length", 1);

    cy.get(FIG).contains("button", "Square (4 kept)").click();
    cy.get("[data-testid=ladder-summands]")
      .should("contain.text", "[1,4]_2 ⊔ [1,4]_1 × 1")
      .and("contain.text", "[1,1]_1 × 3");
    cy.get(`${FIG} .tda-cl__dim-badge`).then(($badges) => {
      const labels = [...$badges].map((el) => el.textContent?.trim());
      expect(labels).to.deep.eq(["β0=1", "β0=1", "β0=1", "β0=1", "β0=4", "β0=1", "β0=1", "β0=1"]);
    });

    // Switch back to H1 for point toggling tests.
    cy.get(FIG).contains("button", "H1").click();
    cy.get("[data-testid=ladder-summands]").should("contain.text", "[1,2]_2 ⊔ [2,3]_1 × 1");

    // Pointer click on point 1 toggles it into the lower row: square+pt1 -> [1,2]_2 ⊔ [2,2]_1.
    cy.get(`${FIG} .tda-cl__pt-btn`).eq(1).click();
    cy.get(`${FIG} .tda-cl__pt-btn`).eq(1).should("have.attr", "aria-pressed", "true");
    cy.get(`${FIG} [aria-label="Point-cloud thinning presets"] button[aria-pressed="true"]`).should(
      "have.length",
      0,
    );
    cy.get("[data-testid=ladder-summands]").should("contain.text", "[1,2]_2 ⊔ [2,2]_1 × 1");

    // Keyboard Enter on point 1 toggles it back off, restoring Square (4 kept).
    cy.get(`${FIG} .tda-cl__pt-btn`).eq(1).focus().trigger("keydown", { key: "Enter" });
    cy.get(`${FIG} .tda-cl__pt-btn`).eq(1).should("have.attr", "aria-pressed", "false");
    cy.get(FIG).contains("button", "Square (4 kept)").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=ladder-summands]").should("contain.text", "[1,2]_2 ⊔ [2,3]_1 × 1");

    // Keyboard Space on point 4 toggles it off, matching Triangle (3 kept).
    cy.get(`${FIG} .tda-cl__pt-btn`).eq(4).focus().trigger("keydown", { key: " " });
    cy.get(FIG).contains("button", "Triangle (3 kept)").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=ladder-summands]").should("contain.text", "[1,2]_2 × 1");

    // Compute again button recomputes cleanly without error.
    cy.get(FIG).contains("button", "Compute again").click();
    cy.get(`${FIG} [role=status]`).should("contain.text", "@topolab/tda/ladder, 92 simplices, 1 summand");

    // Hide collapses; Show restores.
    cy.get(`${FIG} button[aria-label="Hide figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=ladder-summands]").should("not.exist");
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=ladder-summands]").should("be.visible").and("contain.text", "[1,2]_2 × 1");
  });

  it("has no horizontal overflow at 390 px", () => {
    cy.viewport(390, 844);
    visitWith("/guides/commutative-ladders/", "auto");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=ladder-summands]", { timeout: 30000 }).should(
      "contain.text",
      "[1,2]_2 ⊔ [2,3]_1 × 1",
    );
    cy.get("[data-testid=ladder-table] summary").click();
    cy.document().then((doc) => {
      expect(doc.documentElement.scrollWidth).to.be.at.most(doc.documentElement.clientWidth);
    });
  });
});
