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

describe("Vineyards figure", () => {
  it("computes in auto mode when scrolled into view and matches the integration test values", () => {
    visitWith("/guides/vineyards/", "auto");
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li", { timeout: 30000 }).should("have.length", 3);

    // Status matches the vineyard's exact transposition and switch counts.
    cy.get("[data-testid=vineyard-example] [role=status]").should(
      "contain.text",
      "1657 transpositions, 7 switches.",
    );
    cy.get("[data-testid=vineyard-example] .tda-vy__time").should("contain.text", "t = 0.00 / 24");

    // Legend pairs at t = 0 match vineAt(V, v, 0).
    cy.get("[data-testid=vineyard-example] .tda-vy__legend .tda-vy__pair").then(($els) => {
      const pairs = [...$els].map((el) => el.textContent?.trim());
      expect(pairs).to.deep.eq(["(0.647, 0.694)", "(0.472, 0.800)", "(0.081, ∞)"]);
    });

    // Three trails in the persistence diagram and two finite paths in the side view.
    cy.get("[data-testid=vineyard-example] .tda-vy__trail").should("have.length", 3);
    cy.get("[data-testid=vineyard-example] .tda-vy__side").should("have.length", 2);
  });

  it("loads no WebAssembly in manual mode until Compute the vines is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/vineyards/", "manual");
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li").should("have.length", 0);
    cy.get("[data-testid=vineyard-example]").should(
      "contain.text",
      "The vines appear once they are computed.",
    );
    cy.wait(500).then(() => expect(wasm, "wasm fetches before Compute the vines").to.eq(0));

    cy.get("[data-testid=vineyard-example] .tda-vy__run button")
      .should("be.enabled")
      .and("have.text", "Compute the vines")
      .click();
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li", { timeout: 30000 }).should("have.length", 3);
    cy.get("[data-testid=vineyard-example] [role=status]").should(
      "contain.text",
      "1657 transpositions, 7 switches.",
    );
    cy.get("[data-testid=vineyard-example] .tda-vy__run button").should("have.text", "Compute again");
    cy.then(() => expect(wasm, "wasm fetched on Compute the vines").to.be.greaterThan(0));
  });

  it("updates on time slider, Play/Pause, pointer focus, and Compute again", () => {
    visitWith("/guides/vineyards/", "auto");
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li", { timeout: 30000 }).should("have.length", 3);

    // Move slider to t = 14 (near the pairing switch).
    setRange("[data-testid=vineyard-example] input[type=range]", 14);
    cy.get("[data-testid=vineyard-example] .tda-vy__time").should("contain.text", "t = 14.00 / 24");
    cy.get('[data-testid=vineyard-example] svg[aria-label="The signal at time 14.00"]').should("exist");
    cy.get("[data-testid=vineyard-example] .tda-vy__legend .tda-vy__pair").then(($els) => {
      const pairs = [...$els].map((el) => el.textContent?.trim());
      expect(pairs).to.deep.eq(["(0.370, 0.659)", "(0.472, 0.767)", "(0.359, ∞)"]);
    });

    // Move slider to the end t = 24.
    setRange("[data-testid=vineyard-example] input[type=range]", 24);
    cy.get("[data-testid=vineyard-example] .tda-vy__time").should("contain.text", "t = 24.00 / 24");
    cy.get("[data-testid=vineyard-example] .tda-vy__legend .tda-vy__pair").then(($els) => {
      const pairs = [...$els].map((el) => el.textContent?.trim());
      expect(pairs).to.deep.eq(["(0.577, 0.679)", "(0.472, 0.750)", "(0.153, ∞)"]);
    });

    // Pressing Play at t = 24 wraps back to 0 and advances t; Pause stops it.
    cy.get('[data-testid=vineyard-example] button[aria-label="Play"]').click();
    cy.get('[data-testid=vineyard-example] button[aria-label="Pause"]').should("exist");
    cy.get("[data-testid=vineyard-example] input[type=range]")
      .invoke("val")
      .should((val) => {
        const n = Number(val);
        expect(n).to.be.greaterThan(0);
        expect(n).to.be.lessThan(24);
      });
    cy.get('[data-testid=vineyard-example] button[aria-label="Pause"]').click();
    cy.get('[data-testid=vineyard-example] button[aria-label="Play"]').should("exist");

    // Hovering a legend item dims the other vines' trails; pointerout restores them.
    // React delegates onPointerEnter/onPointerLeave via bubbling pointerover/pointerout.
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li").first().trigger("pointerover");
    cy.get("[data-testid=vineyard-example] .tda-vy__trail").eq(0).should("have.attr", "opacity", "0.45");
    cy.get("[data-testid=vineyard-example] .tda-vy__trail").eq(1).should("have.attr", "opacity", "0.15");
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li").first().trigger("pointerout");
    cy.get("[data-testid=vineyard-example] .tda-vy__trail").eq(1).should("have.attr", "opacity", "0.45");

    // Moving the slider back to 0 restores t = 0.00.
    setRange("[data-testid=vineyard-example] input[type=range]", 0);
    cy.get("[data-testid=vineyard-example] .tda-vy__time").should("contain.text", "t = 0.00 / 24");

    // Compute again succeeds without error.
    cy.get("[data-testid=vineyard-example] .tda-vy__run button").contains("Compute again").click();
    cy.get("[data-testid=vineyard-example] [role=status]").should(
      "contain.text",
      "1657 transpositions, 7 switches.",
    );
  });

  it("computes nothing while hidden and restores cleanly on Show", () => {
    visitWith("/guides/vineyards/", "auto", true);
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=vineyard-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=vineyard-example] .tda-vy__legend").should("not.exist");
    cy.wait(500);

    // Switch liveMode to manual right before Show so Show itself does not trigger compute,
    // proving nothing was computed while hidden.
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "manual"));
    cy.get('[data-testid=vineyard-example] button[aria-label="Show figure"]').click();
    cy.get("[data-testid=vineyard-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=vineyard-example]").should(
      "contain.text",
      "The vines appear once they are computed.",
    );
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li").should("have.length", 0);

    // Hide, restore auto mode, and Show: now the vines compute automatically.
    cy.get('[data-testid=vineyard-example] button[aria-label="Hide figure"]').click();
    cy.get("[data-testid=vineyard-example]").should("have.attr", "data-collapsed", "true");
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "auto"));
    cy.get('[data-testid=vineyard-example] button[aria-label="Show figure"]').click();
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li", { timeout: 30000 }).should("have.length", 3);

    // Hide and Show after computing preserves the computed vines.
    cy.get('[data-testid=vineyard-example] button[aria-label="Hide figure"]').click();
    cy.get("[data-testid=vineyard-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=vineyard-example] .tda-vy__legend").should("not.exist");
    cy.get('[data-testid=vineyard-example] button[aria-label="Show figure"]').click();
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li").should("have.length", 3);
  });

  it("has no horizontal overflow at 390 px", () => {
    cy.viewport(390, 844);
    visitWith("/guides/vineyards/", "auto");
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li", { timeout: 30000 }).should("have.length", 3);
    cy.document().then((doc) => {
      expect(doc.documentElement.scrollWidth, "scrollWidth").to.be.at.most(doc.documentElement.clientWidth);
    });
  });
});
