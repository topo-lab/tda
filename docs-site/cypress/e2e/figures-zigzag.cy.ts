/**
 * End-to-end tests of the Zigzag persistence guide figure (ZigzagExample.tsx).
 * Run against the built dist/ via `npm run test:e2e -- --spec "cypress/e2e/figures-zigzag.cy.ts"`.
 */
export {};

const visitWith = (path: string, mode: "auto" | "manual") =>
  cy.visit(path, { onBeforeLoad: (win) => win.localStorage.setItem("topolab-docs:live-examples", mode) });

function setRange(selector: string, value: number | string) {
  cy.get(selector).then(($el) => {
    const input = $el[0] as HTMLInputElement;
    const win = input.ownerDocument.defaultView!;
    const setter = Object.getOwnPropertyDescriptor(win.HTMLInputElement.prototype, "value")!.set!;
    setter.call(input, String(value));
    input.dispatchEvent(new win.Event("input", { bubbles: true }));
    input.dispatchEvent(new win.Event("change", { bubbles: true }));
  });
}

const FIG = "[data-testid=zigzag-example]";

describe("Zigzag persistence figure", () => {
  it("computes automatically on scroll into view and renders the exact break-rebuild bars", () => {
    visitWith("/guides/zigzag-persistence/", "auto");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=zigzag-betti]", { timeout: 30000 }).should("contain.text", "β0 = 1, β1 = 1");
    cy.get("[data-testid=zigzag-step]").should("contain.text", "op 7 / 13");
    cy.get("[data-testid=zigzag-op]").should("contain.text", "op 7: insert edge {3, 0}");
    cy.get(`${FIG} [role=status]`).should("contain.text", "14 operations, 8 bars, Z/2");

    // 6 H0 bars + 2 H1 bars in the barcode SVG; 2 bars active at op 7 (H0 [0, ∞) and H1 [7, 8)).
    cy.get(`${FIG} .tda-zz__bar-group--h0`).should("have.length", 6);
    cy.get(`${FIG} .tda-zz__bar-group--h1`).should("have.length", 2);
    cy.get(`${FIG} [class^="tda-zz__bar-group--"][opacity="1"]`).should("have.length", 2);

    // Data table matches the integration test's exact bars.
    cy.get("[data-testid=zigzag-table] summary").click();
    cy.get("[data-testid=zigzag-table] tbody tr").should("have.length", 8);
    cy.get("[data-testid=zigzag-table] tbody tr").then(($rows) => {
      const text = [...$rows].map((r) =>
        [...r.querySelectorAll("td")].map((td) => td.textContent?.trim()).join(" | "),
      );
      expect(text).to.deep.eq([
        "H0 | 0 | ∞ | insert / persists | ∞",
        "H0 | 1 | 4 | insert / insert | 3",
        "H0 | 2 | 5 | insert / insert | 3",
        "H0 | 3 | 6 | insert / insert | 3",
        "H0 | 9 | 10 | remove / remove | 1",
        "H0 | 11 | 12 | insert / insert | 1",
        "H1 | 7 | 8 | insert / remove | 1",
        "H1 | 13 | ∞ | insert / persists | ∞",
      ]);
    });
  });

  it("loads no WebAssembly in manual mode until Compute is pressed, and Hide computes nothing", () => {
    let wasmRequests = 0;
    cy.intercept("**/*.wasm", () => {
      wasmRequests++;
    });

    visitWith("/guides/zigzag-persistence/", "manual");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get(FIG).should("contain.text", "Zigzag barcode appears after computation.");
    cy.get("[data-testid=zigzag-betti]").should("not.exist");
    cy.get("[data-testid=zigzag-table]").should("not.exist");

    // Hide and Show in manual mode must not load WebAssembly.
    cy.get(`${FIG} button[aria-label="Hide figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.wait(400).then(() => expect(wasmRequests).to.eq(0));

    // Pressing the Compute button loads WASM and populates the barcode and Betti numbers.
    cy.get(FIG).contains("button", "Compute zigzag barcode").click();
    cy.get("[data-testid=zigzag-betti]", { timeout: 30000 }).should("contain.text", "β0 = 1, β1 = 1");
    cy.then(() => expect(wasmRequests).to.be.greaterThan(0));
    cy.get(FIG).contains("button", "Compute again").should("be.visible");
  });

  it("updates on slider, presets, play/pause, Compute again, and Hide/Show", () => {
    visitWith("/guides/zigzag-persistence/", "auto");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=zigzag-betti]", { timeout: 30000 }).should("contain.text", "β0 = 1, β1 = 1");

    // Slider extremes and intermediate operations on break-rebuild.
    setRange(`${FIG} input[type=range]`, 0);
    cy.get("[data-testid=zigzag-step]").should("contain.text", "op 0 / 13");
    cy.get("[data-testid=zigzag-op]").should("contain.text", "op 0: insert vertex 0");
    cy.get("[data-testid=zigzag-betti]").should("contain.text", "β0 = 1, β1 = 0");
    cy.get(`${FIG} .tda-zz__complex-svg circle.tda-zz__vertex--added`).should("have.length", 1);

    setRange(`${FIG} input[type=range]`, 9);
    cy.get("[data-testid=zigzag-op]").should("contain.text", "op 9: remove edge {2, 3}");
    cy.get("[data-testid=zigzag-betti]").should("contain.text", "β0 = 2, β1 = 0");

    setRange(`${FIG} input[type=range]`, 13);
    cy.get("[data-testid=zigzag-step]").should("contain.text", "op 13 / 13");
    cy.get("[data-testid=zigzag-op]").should("contain.text", "op 13: insert edge {3, 0}");
    cy.get("[data-testid=zigzag-betti]").should("contain.text", "β0 = 1, β1 = 1");

    // Play from the final step wraps to op 0, advances, and stops on Pause.
    cy.get(`${FIG} button[aria-label="Play operations"]`).click();
    cy.get("[data-testid=zigzag-step]").should("contain.text", "op 0 / 13");
    cy.get(`${FIG} button[aria-label="Pause operations"]`).should("be.visible");
    cy.get("[data-testid=zigzag-step]", { timeout: 3000 }).should("contain.text", "op 1 / 13");
    cy.get(`${FIG} button[aria-label="Pause operations"]`).click();
    cy.get(`${FIG} button[aria-label="Play operations"]`).should("be.visible");

    // Preset: Cap & puncture (all four H1 endpoint combinations).
    cy.get(FIG).contains("button", "Cap & puncture").click();
    cy.get(FIG).contains("button", "Cap & puncture").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=zigzag-step]").should("contain.text", "op 7 / 14");
    cy.get("[data-testid=zigzag-op]").should("contain.text", "op 7: remove triangle {0, 1, 2}");
    cy.get("[data-testid=zigzag-betti]").should("contain.text", "β0 = 1, β1 = 1");
    cy.get(`${FIG} [role=status]`).should("contain.text", "15 operations, 8 bars, Z/2");

    cy.get("[data-testid=zigzag-table] summary").click();
    cy.get("[data-testid=zigzag-table] tbody")
      .should("contain.text", "insert / insert")
      .and("contain.text", "remove / insert")
      .and("contain.text", "insert / remove")
      .and("contain.text", "remove / remove");

    setRange(`${FIG} input[type=range]`, 6);
    cy.get("[data-testid=zigzag-op]").should("contain.text", "op 6: insert triangle {0, 1, 2}");
    cy.get("[data-testid=zigzag-betti]").should("contain.text", "β0 = 1, β1 = 0");
    cy.get(`${FIG} .tda-zz__complex-svg polygon.tda-zz__tri--added`).should("have.length", 1);

    // Preset: Merge loops (two loops at op 8 merge into one at op 9).
    cy.get(FIG).contains("button", "Merge loops").click();
    cy.get(FIG).contains("button", "Merge loops").should("have.attr", "aria-pressed", "true");
    cy.get("[data-testid=zigzag-step]").should("contain.text", "op 9 / 11");
    cy.get("[data-testid=zigzag-op]").should("contain.text", "op 9: remove edge {2, 0}");
    cy.get("[data-testid=zigzag-betti]").should("contain.text", "β0 = 1, β1 = 1");
    cy.get(`${FIG} [role=status]`).should("contain.text", "12 operations, 7 bars, Z/2");

    setRange(`${FIG} input[type=range]`, 8);
    cy.get("[data-testid=zigzag-betti]").should("contain.text", "β0 = 1, β1 = 2");

    // Compute again button keeps working without errors.
    cy.get(FIG).contains("button", "Compute again").click();
    cy.get(`${FIG} [role=status]`).should("contain.text", "12 operations, 7 bars, Z/2");

    // Hide collapses; Show restores.
    cy.get(`${FIG} button[aria-label="Hide figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "true");
    cy.get("[data-testid=zigzag-betti]").should("not.exist");
    cy.get(`${FIG} button[aria-label="Show figure"]`).click();
    cy.get(FIG).should("have.attr", "data-collapsed", "false");
    cy.get("[data-testid=zigzag-betti]").should("be.visible").and("contain.text", "β0 = 1, β1 = 2");
  });

  it("has no horizontal overflow at 390 px", () => {
    cy.viewport(390, 844);
    visitWith("/guides/zigzag-persistence/", "auto");
    cy.get(FIG).scrollIntoView();

    cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist");
    cy.get("[data-testid=zigzag-betti]", { timeout: 30000 }).should("contain.text", "β0 = 1, β1 = 1");
    cy.get("[data-testid=zigzag-table] summary").click();
    cy.document().then((doc) => {
      expect(doc.documentElement.scrollWidth).to.be.at.most(doc.documentElement.clientWidth);
    });
  });
});
