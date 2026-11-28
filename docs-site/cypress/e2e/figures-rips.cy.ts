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
    const setter = Object.getOwnPropertyDescriptor(window.HTMLInputElement.prototype, "value")!.set!;
    setter.call(input, String(value));
    input.dispatchEvent(new Event("input", { bubbles: true }));
    input.dispatchEvent(new Event("change", { bubbles: true }));
  });
}

describe("Rips complex figure", () => {
  it("computes in auto mode when scrolled into view and matches the integration test values", () => {
    visitWith("/guides/rips-complex/", "auto");
    cy.get("[data-testid=rips-example]").scrollIntoView();

    cy.get('[data-testid=rips-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=rips-example-stats]", { timeout: 30000 })
      .should("contain.text", "β₀ = 1")
      .and("contain.text", "β₁ = 1")
      .and("contain.text", "37 edges · 17 triangles");
    cy.get("[data-testid=rips-example-h1]")
      .should("contain.text", "H1 [0.576, 1.609)")
      .and("contain.text", "cycle: 20 edges (present at s)");
    cy.get("[data-testid=rips-example] .tda-rp__scale-readout")
      .should("contain.text", "s = 0.750")
      .and("contain.text", "(radius 0.375)");
    cy.get("[data-testid=rips-example]").should("contain.text", "1350 simplices");
    cy.get("[data-testid=rips-example] button").contains("Reset").should("be.disabled");

    // Collapsible data tables show pairs, representative edges, and 20 points.
    cy.get("[data-testid=rips-example] .tda-rp__details summary").click();
    cy.get("[data-testid=rips-example] .tda-rp__details table").should("have.length", 3);
    cy.get("[data-testid=rips-example] .tda-rp__details")
      .should("contain.text", "0.5764")
      .and("contain.text", "1.6090")
      .and("contain.text", "20 edges");
  });

  it("loads no WebAssembly in manual mode until Compute is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/rips-complex/", "manual");
    cy.get("[data-testid=rips-example]").scrollIntoView();

    cy.get('[data-testid=rips-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=rips-example-stats]").should("not.exist");
    cy.get("[data-testid=rips-example]").should("contain.text", "Press Compute to draw the barcode.");
    cy.wait(500).then(() => expect(wasm, "wasm fetches before Compute").to.eq(0));

    cy.get("[data-testid=rips-example] .tda-rp__run button").should("be.enabled").contains("Compute").click();
    cy.get("[data-testid=rips-example-stats]", { timeout: 30000 })
      .should("contain.text", "β₀ = 1")
      .and("contain.text", "β₁ = 1");
    cy.then(() => expect(wasm, "wasm fetched on Compute").to.be.greaterThan(0));
  });

  it("updates on slider, Play/Pause, Cycle/Cocycle, New sample, Reset, and point drag", () => {
    visitWith("/guides/rips-complex/", "auto");
    cy.get("[data-testid=rips-example]").scrollIntoView();

    cy.get('[data-testid=rips-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=rips-example-stats]", { timeout: 30000 }).should("contain.text", "β₁ = 1");

    // Slider below H1 birth (s = 0.35): β₀ = 12, β₁ = 0, 8 edges, 0 triangles, not yet created.
    setRange("[data-testid=rips-example] input[type=range]", 0.35);
    cy.get("[data-testid=rips-example-stats]")
      .should("contain.text", "β₀ = 12")
      .and("contain.text", "β₁ = 0")
      .and("contain.text", "8 edges · 0 triangles");
    cy.get("[data-testid=rips-example-h1]").should("contain.text", "(not yet created)");
    cy.get("[data-testid=rips-example] .tda-rp__scale-readout")
      .should("contain.text", "s = 0.350")
      .and("contain.text", "(radius 0.175)");

    // Slider at 0: 20 isolated components, 0 edges, 0 triangles.
    setRange("[data-testid=rips-example] input[type=range]", 0);
    cy.get("[data-testid=rips-example-stats]")
      .should("contain.text", "β₀ = 20")
      .and("contain.text", "β₁ = 0")
      .and("contain.text", "0 edges · 0 triangles");

    // Slider past H1 death (s = 1.65): β₀ = 1, β₁ = 0, 107 edges, 240 triangles, destroyed.
    setRange("[data-testid=rips-example] input[type=range]", 1.65);
    cy.get("[data-testid=rips-example-stats]")
      .should("contain.text", "β₀ = 1")
      .and("contain.text", "β₁ = 0")
      .and("contain.text", "107 edges · 240 triangles");
    cy.get("[data-testid=rips-example-h1]").should("contain.text", "(destroyed)");

    // Reset restores INITIAL_SCALE = 0.75.
    cy.get("[data-testid=rips-example]").contains("button", "Reset").should("be.enabled").click();
    cy.get("[data-testid=rips-example-stats]")
      .should("contain.text", "β₀ = 1")
      .and("contain.text", "β₁ = 1")
      .and("contain.text", "37 edges · 17 triangles");
    cy.get("[data-testid=rips-example]").contains("button", "Reset").should("be.disabled");

    // Play sweeps the edge length forward; Pause stops it.
    cy.get('[data-testid=rips-example] button[aria-label="Play edge-length sweep"]').click();
    cy.get('[data-testid=rips-example] button[aria-label="Pause edge-length sweep"]').should("exist");
    cy.get("[data-testid=rips-example] input[type=range]")
      .invoke("val")
      .should((val) => {
        expect(Number(val)).to.be.greaterThan(0.75);
      });
    cy.get('[data-testid=rips-example] button[aria-label="Pause edge-length sweep"]').click();
    cy.get('[data-testid=rips-example] button[aria-label="Play edge-length sweep"]').should("exist");
    cy.get("[data-testid=rips-example]").contains("button", "Reset").click();

    // Switching to Cocycle and back to Cycle updates the representative readout.
    cy.get("[data-testid=rips-example]").contains("button", "Cocycle").click();
    cy.get("[data-testid=rips-example]")
      .contains("button", "Cocycle")
      .should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=rips-example-h1]").should(
      "contain.text",
      "H1 [0.576, 1.609) · cocycle: 12 edges (present at s)",
    );
    cy.get("[data-testid=rips-example]").contains("button", "Cycle").click();
    cy.get("[data-testid=rips-example-h1]").should(
      "contain.text",
      "H1 [0.576, 1.609) · cycle: 20 edges (present at s)",
    );

    // New sample draws seed 8, whose H1 bar and counts match the integration test.
    cy.get("[data-testid=rips-example]").contains("button", "New sample").click();
    cy.get("[data-testid=rips-example-h1]").should(
      "contain.text",
      "H1 [0.529, 1.509) · cycle: 20 edges (present at s)",
    );
    cy.get("[data-testid=rips-example-stats]").should("contain.text", "40 edges · 22 triangles");
    cy.get("[data-testid=rips-example]").contains("button", "Reset").click();
    cy.get("[data-testid=rips-example-h1]").should("contain.text", "H1 [0.576, 1.609)");

    // Dragging point 0 (at [1.147, -0.066]) toward the centre [0, 0] changes the H1 pair.
    cy.get("[data-testid=rips-example] svg.tda-rp__svg--cloud").then(($svg) => {
      const svg = $svg[0]!;
      const rect = svg.getBoundingClientRect();
      // Point 0 is mapped via linScale(-1.42, 1.42, 18, 302) inside the 320x320 viewBox.
      const toSvg = (v: number, invert = false) =>
        invert ? 302 - ((v + 1.42) / 2.84) * 284 : 18 + ((v + 1.42) / 2.84) * 284;
      const startX = rect.left + (toSvg(1.147, false) / 320) * rect.width;
      const startY = rect.top + (toSvg(-0.066, true) / 320) * rect.height;
      const endX = rect.left + 0.5 * rect.width;
      const endY = rect.top + 0.5 * rect.height;

      cy.wrap($svg)
        .trigger("pointerdown", { clientX: startX, clientY: startY, pointerId: 1, force: true })
        .trigger("pointermove", { clientX: endX, clientY: endY, pointerId: 1, force: true })
        .trigger("pointerup", { clientX: endX, clientY: endY, pointerId: 1, force: true });
    });
    cy.get("[data-testid=rips-example-h1]").should("not.contain.text", "H1 [0.576, 1.609)");
    cy.get("[data-testid=rips-example]").contains("button", "Reset").should("be.enabled").click();
    cy.get("[data-testid=rips-example-h1]").should("contain.text", "H1 [0.576, 1.609)");
  });

  it("computes nothing while hidden and restores cleanly on Show", () => {
    // Visit in auto mode with figures collapsed: the figure itself must not compute while hidden.
    visitWith("/guides/rips-complex/", "auto", true);
    cy.get("[data-testid=rips-example]").scrollIntoView();

    cy.get('[data-testid=rips-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=rips-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=rips-example-stats]").should("not.exist");
    cy.wait(500);

    // Switch liveMode to manual right before Show so Show itself does not trigger compute,
    // proving nothing was computed while the figure was hidden.
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "manual"));
    cy.get('[data-testid=rips-example] button[aria-label="Show figure"]').click();
    cy.get("[data-testid=rips-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=rips-example]").should("contain.text", "Press Compute to draw the barcode.");
    cy.get("[data-testid=rips-example-stats]").should("not.exist");

    // Hide again, re-enable auto mode, and Show: now the figure computes and displays its result.
    cy.get('[data-testid=rips-example] button[aria-label="Hide figure"]').click();
    cy.get("[data-testid=rips-example]").should("have.attr", "data-collapsed", "true");
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "auto"));
    cy.get('[data-testid=rips-example] button[aria-label="Show figure"]').click();
    cy.get("[data-testid=rips-example-stats]", { timeout: 30000 }).should("contain.text", "β₁ = 1");

    // Hide and Show after computation preserves the computed state.
    cy.get('[data-testid=rips-example] button[aria-label="Hide figure"]').click();
    cy.get("[data-testid=rips-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=rips-example-stats]").should("not.exist");

    cy.get('[data-testid=rips-example] button[aria-label="Show figure"]').click();
    cy.get("[data-testid=rips-example-stats]").should("be.visible").and("contain.text", "β₁ = 1");
  });

  it("has no horizontal overflow at 390 px", () => {
    cy.viewport(390, 844);
    visitWith("/guides/rips-complex/", "auto");
    cy.get("[data-testid=rips-example]").scrollIntoView();

    cy.get('[data-testid=rips-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=rips-example-stats]", { timeout: 30000 }).should("be.visible");
    cy.document().then((doc) => {
      expect(doc.documentElement.scrollWidth, "scrollWidth").to.be.at.most(doc.documentElement.clientWidth);
    });
  });
});
