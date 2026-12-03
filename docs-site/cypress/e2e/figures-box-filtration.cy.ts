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

describe("Box filtration figure", () => {
  it("computes automatically on scroll into view and renders exact default pairs and nerve counts", () => {
    visitWith("/guides/box-filtration/", "auto");
    cy.get("[data-testid=box-filtration-example]").scrollIntoView();

    cy.get('[data-testid=box-filtration-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=box-betti]", { timeout: 30000 }).should(
      "contain.text",
      "At scale 0.9: β0 = 1, β1 = 1",
    );
    cy.get("[data-testid=box-step-readout]").should("contain.text", "j = 9 (t = 0.9)");
    cy.get("[data-testid=box-growth-readout]").should("contain.text", "α = 0.50");
    cy.get("[data-testid=box-filtration-example]").should("contain.text", "Nerve: 20 edges, 8 triangles");
    cy.get("[data-testid=box-filtration-example] [role=status]").should(
      "contain.text",
      "19 steps, 66 edges, 0 cap hits.",
    );
    cy.get("[data-testid=box-diagram] .tda-bx__mult").should("contain.text", "×11");

    // Open data table and verify exact rows match the integration test.
    cy.get("[data-testid=box-filtration-example] details summary").click();
    cy.get("[data-testid=box-table] tbody tr").should("have.length", 13);
    cy.get("[data-testid=box-table] tbody tr")
      .first()
      .should(($tr) => {
        const cells = [...$tr[0]!.querySelectorAll("th, td")].map((td) => td.textContent?.trim());
        expect(cells).to.deep.eq(["1", "H0", "0", "∞", "∞"]);
      });
    cy.get("[data-testid=box-table] tbody tr")
      .last()
      .should(($tr) => {
        const cells = [...$tr[0]!.querySelectorAll("th, td")].map((td) => td.textContent?.trim());
        expect(cells).to.deep.eq(["13", "H1", "0.9", "1.4", "0.5"]);
      });
  });

  it("loads no WebAssembly in manual mode until Compute filtration is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/guides/box-filtration/", "manual");
    cy.get("[data-testid=box-filtration-example]").scrollIntoView();

    cy.get('[data-testid=box-filtration-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=box-diagram] text.tda-bx__label tspan").should(($lines) => {
      expect([...$lines].map((l) => l.textContent)).to.deep.eq([
        "Press Compute filtration to compute",
        "the boxes, nerve, and diagram.",
      ]);
    });
    cy.get("[data-testid=box-betti]").should("not.exist");
    cy.wait(800).then(() => expect(wasm, "wasm fetches before click").to.eq(0));

    cy.get("[data-testid=box-filtration-example]")
      .contains("button", "Compute filtration")
      .should("be.enabled")
      .click();
    cy.get("[data-testid=box-betti]", { timeout: 30000 }).should(
      "contain.text",
      "At scale 0.9: β0 = 1, β1 = 1",
    );
  });

  it("updates on step slider, play/pause, growth slider, pointer drag, keyboard move, and reset", () => {
    visitWith("/guides/box-filtration/", "auto");
    cy.get("[data-testid=box-filtration-example]").scrollIntoView();

    cy.get('[data-testid=box-filtration-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=box-betti]", { timeout: 30000 }).should(
      "contain.text",
      "At scale 0.9: β0 = 1, β1 = 1",
    );

    // 1. Step slider across the filtration lifecycle.
    setRange("[data-testid=box-step-slider]", 0);
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 0: β0 = 12, β1 = 0");
    cy.get("[data-testid=box-filtration-example]").should("contain.text", "Nerve: 0 edges, 0 triangles");

    setRange("[data-testid=box-step-slider]", 14);
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 1.4: β0 = 1, β1 = 0");
    cy.get("[data-testid=box-filtration-example]").should("contain.text", "Nerve: 64 edges, 200 triangles");

    setRange("[data-testid=box-step-slider]", 19);
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 1.9: β0 = 1, β1 = 0");
    cy.get("[data-testid=box-filtration-example]").should("contain.text", "Nerve: 66 edges, 220 triangles");

    // 2. Play/Pause advances step j automatically and pauses cleanly.
    setRange("[data-testid=box-step-slider]", 9);
    cy.get("[data-testid=box-step-readout]").should("contain.text", "j = 9");
    cy.get('[data-testid=box-filtration-example] button[aria-label="Play step sweep"]').click();
    cy.get('[data-testid=box-filtration-example] button[aria-label="Pause step sweep"]').should("exist");
    cy.get("[data-testid=box-step-readout]").should("not.contain.text", "j = 9");
    cy.get('[data-testid=box-filtration-example] button[aria-label="Pause step sweep"]').click();
    cy.get('[data-testid=box-filtration-example] button[aria-label="Play step sweep"]').should("exist");

    // 3. Growth slider: α = 0 (discrete), α = 1 (ℓ∞ squares), and back to α = 0.5.
    setRange("[data-testid=box-step-slider]", 9);
    setRange("[data-testid=box-growth-slider]", 0);
    cy.get("[data-testid=box-growth-readout]").should("contain.text", "α = 0.00");
    cy.get("[data-testid=box-filtration-example] [role=status]").should("contain.text", "0 edges");
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 0.9: β0 = 12, β1 = 0");

    setRange("[data-testid=box-growth-slider]", 1);
    cy.get("[data-testid=box-growth-readout]").should("contain.text", "α = 1.00");
    cy.get("[data-testid=box-filtration-example] [role=status]").should("contain.text", "66 edges");
    // At α = 1, H1 is [0.3, 0.9): active at step 5 (t = 0.5), already destroyed at step 9 (t = 0.9).
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 0.9: β0 = 1, β1 = 0");
    setRange("[data-testid=box-step-slider]", 5);
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 0.5: β0 = 1, β1 = 1");
    cy.get("[data-testid=box-filtration-example]").should("contain.text", "Nerve: 28 edges, 20 triangles");

    // Reset restores α = 0.50, j = 9, β0 = 1, β1 = 1.
    cy.get("[data-testid=box-filtration-example]").contains("button", "Reset").click();
    cy.get("[data-testid=box-growth-readout]").should("contain.text", "α = 0.50");
    cy.get("[data-testid=box-step-readout]").should("contain.text", "j = 9 (t = 0.9)");
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 0.9: β0 = 1, β1 = 1");

    // 4. Pointer drag of point 0 from [1, 0] to the origin (0, 0) fills the loop.
    cy.get("[data-testid=box-plane]").scrollIntoView({ offset: { top: -120, left: 0 } });
    cy.get("[data-testid=box-plane]").then(($svg) => {
      const rect = $svg[0]!.getBoundingClientRect();
      const cx = rect.left + rect.width / 2;
      const cyPos = rect.top + rect.height / 2;
      cy.get("[data-testid=box-plane] .tda-bx__pt-handle")
        .first()
        .trigger("pointerdown", { scrollBehavior: false, button: 0, pointerType: "touch", pointerId: 1 });
      cy.wrap($svg)
        .trigger("pointermove", {
          scrollBehavior: false,
          button: 0,
          pointerType: "touch",
          pointerId: 1,
          clientX: cx,
          clientY: cyPos,
        })
        .trigger("pointerup", {
          scrollBehavior: false,
          button: 0,
          pointerType: "touch",
          pointerId: 1,
          clientX: cx,
          clientY: cyPos,
        });
    });
    cy.get("[data-testid=box-filtration-example] [role=status]").should(
      "contain.text",
      "11 steps, 66 edges, 0 cap hits.",
    );
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 0.9: β0 = 1, β1 = 0");

    // Reset restores default circle.
    cy.get("[data-testid=box-filtration-example]").contains("button", "Reset").click();
    cy.get("[data-testid=box-filtration-example] [role=status]").should(
      "contain.text",
      "19 steps, 66 edges, 0 cap hits.",
    );
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 0.9: β0 = 1, β1 = 1");

    // 5. Keyboard path: switch selected point with ] and [, then move point 0 left into the interior.
    cy.get("[data-testid=box-plane] .tda-bx__pt-sel")
      .invoke("attr", "cx")
      .then((cx0) => {
        cy.get("[data-testid=box-plane]").focus().trigger("keydown", { key: "]" });
        cy.get("[data-testid=box-plane] .tda-bx__pt-sel").invoke("attr", "cx").should("not.eq", cx0);
        cy.get("[data-testid=box-plane]").trigger("keydown", { key: "[" });
        cy.get("[data-testid=box-plane] .tda-bx__pt-sel").invoke("attr", "cx").should("eq", cx0);
      });
    // 17 ArrowLeft presses move point 0 from x = 1.0 to x = -0.02, destroying the H1 loop.
    cy.get("[data-testid=box-plane]").then(($svg) => {
      for (let i = 0; i < 17; i++) {
        cy.wrap($svg).trigger("keydown", { scrollBehavior: false, key: "ArrowLeft" });
      }
    });
    cy.get("[data-testid=box-filtration-example] [role=status]").should(
      "contain.text",
      "11 steps, 66 edges, 0 cap hits.",
    );
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 0.9: β0 = 1, β1 = 0");
  });

  it("computes nothing when hidden and restores cleanly when shown", () => {
    // 1. In auto mode with figure initially collapsed, switching to manual (the figure's own switch) before Show
    //    proves it never computed.
    visitWith("/guides/box-filtration/", "auto", true);
    cy.get("[data-testid=box-filtration-example]")
      .scrollIntoView()
      .should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=box-plane]").should("not.exist");
    cy.wait(500);
    cy.get("[data-testid=box-filtration-example] [data-auto-run]")
      .click()
      .should("have.attr", "aria-checked", "false");
    cy.get("[data-testid=box-filtration-example]").find('button[aria-label="Show figure"]').click();
    cy.get("[data-testid=box-filtration-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=box-diagram] text.tda-bx__label tspan").should(($lines) => {
      expect([...$lines].map((l) => l.textContent)).to.deep.eq([
        "Press Compute filtration to compute",
        "the boxes, nerve, and diagram.",
      ]);
    });
    cy.get("[data-testid=box-betti]").should("not.exist");

    // 2. In auto mode, Show computes immediately, Hide collapses, and Show restores.
    visitWith("/guides/box-filtration/", "auto", true);
    cy.get("[data-testid=box-filtration-example]")
      .scrollIntoView()
      .should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=box-filtration-example]").find('button[aria-label="Show figure"]').click();
    cy.get("[data-testid=box-betti]", { timeout: 30000 }).should(
      "contain.text",
      "At scale 0.9: β0 = 1, β1 = 1",
    );

    cy.get("[data-testid=box-filtration-example]").find('button[aria-label="Hide figure"]').click();
    cy.get("[data-testid=box-filtration-example]").should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=box-plane]").should("not.exist");

    cy.get("[data-testid=box-filtration-example]").find('button[aria-label="Show figure"]').click();
    cy.get("[data-testid=box-filtration-example]").should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=box-plane]").should("be.visible");
    cy.get("[data-testid=box-betti]").should("contain.text", "At scale 0.9: β0 = 1, β1 = 1");
  });

  it("has no horizontal overflow at 390 px after computing", () => {
    cy.viewport(390, 844);
    visitWith("/guides/box-filtration/", "auto");
    cy.get("[data-testid=box-filtration-example]").scrollIntoView();

    cy.get('[data-testid=box-filtration-example] [data-auto-run][data-ready="true"]', {
      timeout: 30000,
    }).should("exist");
    cy.get("[data-testid=box-betti]", { timeout: 30000 }).should(
      "contain.text",
      "At scale 0.9: β0 = 1, β1 = 1",
    );
    cy.document().then((doc) => {
      expect(doc.documentElement.scrollWidth, "scrollWidth").to.be.at.most(doc.documentElement.clientWidth);
    });
  });

  for (const [width, height] of [
    [390, 844],
    [1440, 900],
  ] as const) {
    it(`keeps the idle diagram label inside the diagram at ${width} px`, () => {
      cy.viewport(width, height);
      visitWith("/guides/box-filtration/", "manual");
      cy.get("[data-testid=box-diagram]").scrollIntoView();
      cy.get("[data-testid=box-diagram] text.tda-bx__label")
        .first()
        .should("contain.text", "Press Compute filtration to compute")
        .then(($label) => {
          const label = $label[0]!.getBoundingClientRect();
          const svg = $label[0]!.closest("svg")!.getBoundingClientRect();
          expect(label.left, "label left").to.be.at.least(svg.left);
          expect(label.right, "label right").to.be.at.most(svg.right);
          expect(label.top, "label top").to.be.at.least(svg.top);
          expect(label.bottom, "label bottom").to.be.at.most(svg.bottom);
        });
    });
  }
});
