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

describe("Getting started alpha figure", () => {
  it("computes in auto mode when scrolled into view and matches the integration test values", () => {
    visitWith("/getting-started/", "auto");
    cy.get("[data-testid=alpha-example]").scrollIntoView();

    cy.get('[data-testid=alpha-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=alpha-example-output]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=alpha-example-pairs]")
      .should("contain.text", "H0: 11 finite pairs created at 0, 1 essential")
      .and("contain.text", "H1: [0.08786725000000002, 0.7883927373008658)");
    cy.get("[data-testid=alpha-example] .tda-ex__status").should("contain.text", "Scale: squaredRadius.");
    cy.get("[data-testid=alpha-example] .tda-ex__betti")
      .should("contain.text", "bettiNumbers(diagram, 0.3)")
      .and("contain.text", "[1, 1, 0, 0]");
    cy.get("[data-testid=alpha-example] .tda-ex__slider")
      .should("contain.text", "squared radius t = 0.3")
      .and("contain.text", "balls of radius √t = 0.54772");

    // Twelve points and twelve balls drawn in the cloud SVG, and round ticks on the barcode.
    cy.get("[data-testid=alpha-example] .tda-ex__cloud circle.tda-ex__point").should("have.length", 12);
    cy.get("[data-testid=alpha-example] .tda-ex__cloud circle.tda-ex__ball").should("have.length", 12);
    cy.get("[data-testid=alpha-example] .tda-ex__barcode text").then(($t) => {
      const ticks = [...$t].map((t) => t.textContent ?? "").filter((t) => /^[\d.]+$/.test(t));
      expect(ticks).to.deep.eq(["0", "0.2", "0.4", "0.6", "0.8"]);
    });

    // Collapsible data tables expose the 12 points and 13 bars.
    cy.get("[data-testid=alpha-example] details.tda-ex__data").should("have.length", 2);
    cy.get("[data-testid=alpha-example] details.tda-ex__data").first().find("summary").click();
    cy.get("[data-testid=alpha-example] details.tda-ex__data")
      .first()
      .find("tbody tr")
      .should("have.length", 12);
    cy.get("[data-testid=alpha-example] details.tda-ex__data").last().find("summary").click();
    cy.get("[data-testid=alpha-example] details.tda-ex__data")
      .last()
      .find("tbody tr")
      .should("have.length", 13);
    cy.get("[data-testid=alpha-example] details.tda-ex__data")
      .last()
      .should("contain.text", "0.087867")
      .and("contain.text", "0.78839")
      .and("contain.text", "∞");
  });

  it("loads no WebAssembly in manual mode until Run example is pressed", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/getting-started/", "manual");
    cy.get("[data-testid=alpha-example]").scrollIntoView();

    cy.get('[data-testid=alpha-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=alpha-example-output]").should("not.exist");
    cy.wait(500).then(() => expect(wasm, "wasm fetches before Run example").to.eq(0));

    cy.get("[data-testid=alpha-example] button.tda-ex__run")
      .should("be.enabled")
      .and("have.text", "Run example")
      .click();
    cy.get("[data-testid=alpha-example-output]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=alpha-example-pairs]").should(
      "contain.text",
      "H1: [0.08786725000000002, 0.7883927373008658)",
    );
    cy.get("[data-testid=alpha-example] button.tda-ex__run").should("have.text", "Run again");
    cy.then(() => expect(wasm, "wasm fetched on Run example").to.be.greaterThan(0));
  });

  it("updates Betti numbers, radius readout, and ball radii across the slider range", () => {
    visitWith("/getting-started/", "auto");
    cy.get("[data-testid=alpha-example]").scrollIntoView();

    cy.get('[data-testid=alpha-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=alpha-example-output]", { timeout: 30000 }).should("be.visible");

    // Slider at 0: 12 isolated components, ball radius 0.
    setRange("[data-testid=alpha-example] input[type=range]", 0);
    cy.get("[data-testid=alpha-example] .tda-ex__betti")
      .should("contain.text", "bettiNumbers(diagram, 0)")
      .and("contain.text", "[12, 0, 0, 0]");
    cy.get("[data-testid=alpha-example] .tda-ex__cloud circle.tda-ex__ball")
      .first()
      .should("have.attr", "r", "0");

    // Slider near 0.08 (between H0 deaths 0.0764 and 0.0812): 6 components, no loop yet.
    setRange("[data-testid=alpha-example] input[type=range]", 0.08);
    cy.get("[data-testid=alpha-example] .tda-ex__betti").should("contain.text", "[6, 0, 0, 0]");

    // Slider near 0.3: single connected loop [1, 1, 0, 0].
    setRange("[data-testid=alpha-example] input[type=range]", 0.3);
    cy.get("[data-testid=alpha-example] .tda-ex__betti").should("contain.text", "[1, 1, 0, 0]");

    // Slider past H1 death (0.8 > 0.78839): loop filled, [1, 0, 0, 0], balls grow larger.
    setRange("[data-testid=alpha-example] input[type=range]", 0.8);
    cy.get("[data-testid=alpha-example] .tda-ex__betti").should("contain.text", "[1, 0, 0, 0]");
    cy.get("[data-testid=alpha-example] .tda-ex__cloud circle.tda-ex__ball")
      .first()
      .invoke("attr", "r")
      .should((r) => {
        expect(Number(r)).to.be.greaterThan(50);
      });

    // Run again keeps the output live.
    cy.get("[data-testid=alpha-example] button.tda-ex__run").click();
    cy.get("[data-testid=alpha-example-output]").should("be.visible");
    cy.get("[data-testid=alpha-example] .tda-ex__betti").should("contain.text", "[1, 0, 0, 0]");
  });

  it("computes nothing while hidden and restores cleanly on Show", () => {
    visitWith("/getting-started/", "auto", true);
    cy.get("[data-testid=alpha-example]").scrollIntoView();

    cy.get('[data-testid=alpha-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=alpha-example] .tda-ex__body").should("not.be.visible");
    cy.get("[data-testid=alpha-example-output]").should("not.exist");
    cy.wait(500);
    // Still idle while hidden in auto mode.
    cy.get("[data-testid=alpha-example-output]").should("not.exist");
    cy.get("[data-testid=alpha-example] .tda-ex__status").should(
      "contain.text",
      "Loads the module (about 0.8 MB gzipped) on the first run.",
    );

    // Show in auto mode triggers computation and displays the output.
    cy.get('[data-testid=alpha-example] button[aria-label="Show figure"]').click();
    cy.get("[data-testid=alpha-example-output]", { timeout: 30000 }).should("be.visible");
    cy.get("[data-testid=alpha-example] .tda-ex__betti").should("contain.text", "[1, 1, 0, 0]");

    // Hide collapses the body; Show restores it without losing the result.
    cy.get('[data-testid=alpha-example] button[aria-label="Hide figure"]').click();
    cy.get("[data-testid=alpha-example] .tda-ex__body").should("not.be.visible");
    cy.get('[data-testid=alpha-example] button[aria-label="Show figure"]').click();
    cy.get("[data-testid=alpha-example-output]").should("be.visible");
    cy.get("[data-testid=alpha-example] .tda-ex__betti").should("contain.text", "[1, 1, 0, 0]");
  });

  it("has no horizontal overflow at 390 px", () => {
    cy.viewport(390, 844);
    visitWith("/getting-started/", "auto");
    cy.get("[data-testid=alpha-example]").scrollIntoView();

    cy.get('[data-testid=alpha-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=alpha-example-output]", { timeout: 30000 }).should("be.visible");
    cy.document().then((doc) => {
      expect(doc.documentElement.scrollWidth, "scrollWidth").to.be.at.most(doc.documentElement.clientWidth);
    });
  });
});
