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

const FIG = "[data-testid=vectorizations-example]";
const PATH = "/guides/vectorizations/";

describe("Vectorizations figure", () => {
  it("computes in auto mode when scrolled into view and displays exact peaks, curves, pixels, and data table", () => {
    visitWith(PATH, "auto");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=vz-landscape-peak]", { timeout: 30000 }).should("contain.text", "1.700");
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "3.317");
    cy.get("[data-testid=vz-betti-peak]").should("contain.text", "4");

    // Legend shows all three landscape layer peaks established by the integration test.
    cy.get(`${FIG} .tda-vz__legend li`).should("have.length", 3);
    cy.get(`${FIG} .tda-vz__legend li`).eq(0).should("contain.text", "1.700");
    cy.get(`${FIG} .tda-vz__legend li`).eq(1).should("contain.text", "1.100");
    cy.get(`${FIG} .tda-vz__legend li`).eq(2).should("contain.text", "0.600");

    // Three landscape curves, non-empty persistence image pixels, and Betti curve line/area are drawn.
    cy.get(`${FIG} .tda-vz__curve`).should("have.length", 3);
    cy.get(`${FIG} .tda-vz__pixel`).its("length").should("be.greaterThan", 0);
    cy.get(`${FIG} .tda-vz__betti-line`).should("have.length", 1);
    cy.get(`${FIG} .tda-vz__betti-fill`).should("have.length", 1);

    // Data table displays coordinates and computed peaks.
    cy.get(`${FIG} details.tda-vz__data summary`).click();
    cy.get(`${FIG} details.tda-vz__data table`)
      .should("contain.text", "(0.30, 3.70)")
      .and("contain.text", "max = 1.700")
      .and("contain.text", "max = 3.317")
      .and("contain.text", "max β = 4");
  });

  it("loads no WebAssembly in manual mode until the Compute vectorizations button is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith(PATH, "manual");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=vz-landscape-peak]").should("contain.text", "—");
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "—");
    cy.get("[data-testid=vz-betti-peak]").should("contain.text", "—");
    cy.get(FIG).should("contain.text", "Shown after computation.");
    cy.wait(800).then(() => expect(wasm, "wasm requests before click").to.eq(0));

    cy.get(FIG).contains("button", "Compute vectorizations").click();
    cy.get("[data-testid=vz-landscape-peak]", { timeout: 30000 }).should("contain.text", "1.700");
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "3.317");
    cy.get("[data-testid=vz-betti-peak]").should("contain.text", "4");
    cy.get(FIG).contains("button", "Compute again").should("be.visible");
  });

  it("updates persistence image on sigma and resolution sliders and restores defaults on Reset", () => {
    visitWith(PATH, "auto");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=vz-image-peak]", { timeout: 30000 }).should("contain.text", "3.317");

    // Sigma slider to 0.10 and 0.80 -> exact closed-form peaks from integration test.
    setRange("[data-testid=vz-sigma]", 0.1);
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "2.487");
    setRange("[data-testid=vz-sigma]", 0.8);
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "4.135");

    // Reset restores sigma = 0.35 and imagePeak = 3.317.
    cy.get(FIG).contains("button", "Reset").click();
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "3.317");

    // Resolution slider to 10 and 24 -> heading and exact closed-form peaks update.
    setRange("[data-testid=vz-resolution]", 10);
    cy.get(FIG).should("contain.text", "10×10");
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "3.265");

    setRange("[data-testid=vz-resolution]", 24);
    cy.get(FIG).should("contain.text", "24×24");
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "3.363");

    cy.get(FIG).contains("button", "Reset").click();
    cy.get(FIG).should("contain.text", "16×16");
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "3.317");
  });

  it("updates all three vectorizations via selected-point dropdown, birth/death sliders, and Reset", () => {
    visitWith(PATH, "auto");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=vz-landscape-peak]", { timeout: 30000 }).should("contain.text", "1.700");

    // Default selected point is P1 (index 0). Move P1 birth to 1.5 -> λ₁ = 1.100, imagePeak = 2.982, max β = 4.
    cy.get(`${FIG} select.tda-vz__select`).should("have.value", "0");
    setRange(`${FIG} .tda-vz__point-editor input[type=range]:first`, 1.5);
    cy.get("[data-testid=vz-landscape-peak]").should("contain.text", "1.100");
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "2.982");
    cy.get("[data-testid=vz-betti-peak]").should("contain.text", "4");

    // Reset, then lower P1 death to 2.0 -> P1 no longer overlaps P4, so max β drops to 3 and λ₁ = 1.100.
    cy.get(FIG).contains("button", "Reset").click();
    cy.get("[data-testid=vz-landscape-peak]").should("contain.text", "1.700");
    setRange(`${FIG} .tda-vz__point-editor input[type=range]:last`, 2.0);
    cy.get("[data-testid=vz-landscape-peak]").should("contain.text", "1.100");
    cy.get("[data-testid=vz-betti-peak]").should("contain.text", "3");

    // Reset, select P4 (value "3"), and move P4 birth to 3.6 (diagonal) -> max β drops to 3, λ₁ stays 1.700.
    cy.get(FIG).contains("button", "Reset").click();
    cy.get("[data-testid=vz-betti-peak]").should("contain.text", "4");
    cy.get(`${FIG} select.tda-vz__select`).select("3");
    setRange(`${FIG} .tda-vz__point-editor input[type=range]:first`, 3.6);
    cy.get("[data-testid=vz-betti-peak]").should("contain.text", "3");
    cy.get("[data-testid=vz-landscape-peak]").should("contain.text", "1.700");

    // Reset restores all defaults.
    cy.get(FIG).contains("button", "Reset").click();
    cy.get("[data-testid=vz-landscape-peak]").should("contain.text", "1.700");
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "3.317");
    cy.get("[data-testid=vz-betti-peak]").should("contain.text", "4");
  });

  it("drags a diagram point with pointer events and recomputes live", () => {
    visitWith(PATH, "auto");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=vz-landscape-peak]", { timeout: 30000 }).should("contain.text", "1.700");

    // Drag P1 from (0.3, 3.7) to (1.5, 3.7) on the diagram SVG panel.
    cy.get(`${FIG} svg.tda-vz__svg--drag`).then(($svg) => {
      const svg = $svg[0] as unknown as SVGSVGElement;
      const rect = svg.getBoundingClientRect();
      const captured = new Set<number>();
      svg.setPointerCapture = (id: number) => {
        captured.add(id);
      };
      svg.hasPointerCapture = (id: number) => captured.has(id);

      const toClient = (birth: number, death: number) => {
        const sx = 38 + (birth / 4) * (360 - 38 - 16);
        const sy = 260 - 36 - (death / 4) * (260 - 18 - 36);
        return {
          clientX: rect.left + (sx / 360) * rect.width,
          clientY: rect.top + (sy / 260) * rect.height,
        };
      };

      const start = toClient(0.3, 3.7);
      const end = toClient(1.5, 3.7);
      const win = svg.ownerDocument.defaultView!;
      svg.dispatchEvent(
        new win.PointerEvent("pointerdown", {
          bubbles: true,
          button: 0,
          pointerId: 1,
          clientX: start.clientX,
          clientY: start.clientY,
        }),
      );
      svg.dispatchEvent(
        new win.PointerEvent("pointermove", {
          bubbles: true,
          button: 0,
          pointerId: 1,
          clientX: end.clientX,
          clientY: end.clientY,
        }),
      );
      svg.dispatchEvent(
        new win.PointerEvent("pointerup", {
          bubbles: true,
          button: 0,
          pointerId: 1,
          clientX: end.clientX,
          clientY: end.clientY,
        }),
      );
    });

    cy.get("[data-testid=vz-landscape-peak]").should("contain.text", "1.100");
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "2.982");
  });

  it("hides without computing when collapsed and restores on Show", () => {
    // Visit in auto mode with figures collapsed: the figure must not compute while hidden.
    visitWith(PATH, "auto", true);
    cy.get(FIG).scrollIntoView().should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=vz-landscape-peak]").should("not.exist");
    cy.wait(500);
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "manual"));
    cy.get(FIG).find('button[aria-label="Show figure"]').click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=vz-landscape-peak]").should("contain.text", "—");

    // Hide again, switch to auto mode, and click Show: figure computes on reveal.
    cy.get(FIG).find('button[aria-label="Hide figure"]').click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.window().then((win) => win.localStorage.setItem("topolab-docs:live-examples", "auto"));
    cy.get(FIG).find('button[aria-label="Show figure"]').click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=vz-landscape-peak]", { timeout: 30000 }).should("contain.text", "1.700");
    cy.get("[data-testid=vz-image-peak]").should("contain.text", "3.317");
    cy.get("[data-testid=vz-betti-peak]").should("contain.text", "4");

    // Hide collapses the computed figure; Show restores it cleanly.
    cy.get(FIG).find('button[aria-label="Hide figure"]').click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=vz-landscape-peak]").should("not.exist");
    cy.get(FIG).find('button[aria-label="Show figure"]').click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=vz-landscape-peak]").should("be.visible").and("contain.text", "1.700");
  });

  it("has no horizontal overflow at 390 px after computing", () => {
    cy.viewport(390, 844);
    visitWith(PATH, "auto");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=vz-landscape-peak]", { timeout: 30000 }).should("contain.text", "1.700");
    cy.document().then((doc) => {
      expect(doc.documentElement.scrollWidth, "document scrollWidth").to.be.at.most(
        doc.documentElement.clientWidth,
      );
    });
    cy.get(FIG).then(($fig) => {
      expect($fig[0]!.scrollWidth, "figure scrollWidth").to.be.at.most($fig[0]!.clientWidth);
    });
  });
});
