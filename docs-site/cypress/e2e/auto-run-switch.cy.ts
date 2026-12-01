/// <reference types="cypress" />
/**
 * The auto-run switch left of every Hide/Show button (src/tda-docs/examples/auto-run-switch.ts): on each live
 * figure's header bar and on each code block's run bar. It is one choice for the whole site, so toggling any
 * switch moves every switch on the page, and the next page opens with it.
 */
export {};

const KEY = "topolab-docs:live-examples";
const LABEL = "Run examples automatically";

const visitWith = (path: string, mode: "auto" | "manual") =>
  cy.visit(path, { onBeforeLoad: (win) => win.localStorage.setItem(KEY, mode) });

/**
 * Every live figure: its page, its root, and what shows only once it has computed (an element, and the text
 * it then holds). The values are the ones each figure's own spec checks.
 */
const FIGURES: { page: string; fig: string; done: string; text?: string; variant?: "dark" }[] = [
  {
    page: "/getting-started/",
    fig: "alpha-example",
    done: "[data-testid=alpha-example-output]",
    variant: "dark",
  },
  {
    page: "/guides/alpha-complex/",
    fig: "alpha-complex-example",
    done: "[data-testid=alpha-complex-stats]",
    text: "β(t) = [1, 1]",
  },
  {
    page: "/guides/box-filtration/",
    fig: "box-filtration-example",
    done: "[data-testid=box-betti]",
    text: "β0 = 1, β1 = 1",
  },
  {
    page: "/guides/cech-and-witness/",
    fig: "cech-witness-example",
    done: "[data-testid=cech-h1-readout]",
    text: "(0.128, 0.901)",
  },
  {
    page: "/guides/coupled-alpha/",
    fig: "coupled-alpha-example",
    done: "[data-testid=coupled-alpha-betti-lower]",
    text: "[1, 2, 0]",
  },
  {
    page: "/guides/cubical-complexes/",
    fig: "cubical-example",
    done: "[data-testid=cubical-betti]",
    text: "[2, 2, 0]",
  },
  {
    page: "/guides/diagram-distances/",
    fig: "diagram-distances-example",
    done: "[data-testid=dd-bottleneck-distance]",
    text: "0.850",
  },
  { page: "/guides/ellipsoid-complexes/", fig: "ellipsoid-example", done: "[data-testid=ellipsoid-summary]" },
  {
    page: "/guides/k-fold-cover/",
    fig: "kfold-cover-example",
    done: "[data-testid=kfold-cover-lead-h1]",
    text: "(0.033, 0.319)",
  },
  {
    page: "/guides/commutative-ladders/",
    fig: "ladder-example",
    done: "[data-testid=ladder-summands]",
    text: "[1,2]_2 ⊔ [2,3]_1 × 1",
  },
  {
    page: "/guides/rips-complex/",
    fig: "rips-example",
    done: "[data-testid=rips-example-stats]",
    text: "37 edges · 17 triangles",
  },
  {
    page: "/guides/two-parameter-persistence/",
    fig: "two-parameter-example",
    done: "[data-testid=tp-bars]",
    text: "1 bar",
  },
  {
    page: "/guides/vectorizations/",
    fig: "vectorizations-example",
    done: "[data-testid=vz-landscape-peak]",
    text: "1.700",
  },
  {
    page: "/guides/vineyards/",
    fig: "vineyard-example",
    done: "[data-testid=vineyard-example] .tda-vy__legend li",
  },
  {
    page: "/guides/volume-optimal-cycles/",
    fig: "voc-example",
    done: "[data-testid=voc-selected-pair]",
    text: "(0.050, 0.459)",
  },
  { page: "/guides/wing-complex/", fig: "wing-example", done: "[data-testid=wing-summary]" },
  {
    page: "/guides/zigzag-persistence/",
    fig: "zigzag-example",
    done: "[data-testid=zigzag-betti]",
    text: "β0 = 1, β1 = 1",
  },
];

function computed(doc: Document, f: (typeof FIGURES)[number]): boolean {
  const els = [...doc.querySelectorAll(f.done)];
  return els.length > 0 && (f.text === undefined || els.some((e) => (e.textContent ?? "").includes(f.text!)));
}

/** WebAssembly the page has fetched, from the network or the browser's cache. */
const wasmLoads = (win: Window) =>
  win.performance.getEntriesByType("resource").filter((e) => /\.wasm(\?|$)/.test(e.name)).length;

/** Every switch on the page shows `on`: state, tooltip and the knob's icon (play when on, pause when off). */
function expectEverySwitch(count: number, on: boolean) {
  cy.get("[data-auto-run]")
    .should("have.length", count)
    .each(($s) => {
      cy.wrap($s)
        .should("have.attr", "aria-checked", String(on))
        .and("have.attr", "title", `${LABEL}: ${on ? "on" : "off"}`);
      cy.wrap($s)
        .find(".auto-run__icon path")
        .should("have.length", on ? 1 : 0);
      cy.wrap($s)
        .find(".auto-run__icon rect")
        .should("have.length", on ? 0 : 2);
    });
}

/**
 * The switch sits immediately before the Hide/Show button, inside its bar, at its full hit area, and centred
 * on the button's line.
 */
function expectPlacement($sw: JQuery<HTMLElement>, toggleLabel: RegExp, size: number) {
  const sw = $sw[0]!;
  const toggle = sw.nextElementSibling as HTMLElement | null;
  expect(toggle?.tagName, "the switch's next sibling").to.eq("BUTTON");
  expect(toggle!.getAttribute("aria-label")).to.match(toggleLabel);
  const s = sw.getBoundingClientRect();
  const t = toggle!.getBoundingClientRect();
  const box = ($sw.closest(".live-ex, [data-testid]")[0] as HTMLElement).getBoundingClientRect();
  expect(s.width, "hit area width").to.be.closeTo(size, 0.5);
  expect(s.height, "hit area height").to.be.closeTo(size, 0.5);
  expect(s.right, "ends before Hide/Show").to.be.at.most(t.left + 0.5);
  expect(Math.abs((s.top + s.bottom) / 2 - (t.top + t.bottom) / 2), "centred with Hide/Show").to.be.at.most(
    1,
  );
  expect(s.left, "inside its bar").to.be.at.least(box.left);
  expect(s.right, "inside its bar").to.be.at.most(box.right);
}

const noOverflow = () =>
  cy.document().then((doc) => {
    expect(doc.documentElement.scrollWidth, "scrollWidth").to.be.at.most(doc.documentElement.clientWidth);
  });

describe("the auto-run switch on every live figure", () => {
  for (const f of FIGURES) {
    it(`${f.fig}: sits before Hide/Show, and turned on computes the figure in view`, () => {
      const FIG = `[data-testid=${f.fig}]`;
      const SW = `${FIG} [data-auto-run]`;
      visitWith(f.page, "manual");
      cy.get(FIG).scrollIntoView();

      cy.get(`${FIG} [data-auto-run][data-ready="true"]`, { timeout: 30000 }).should("exist"); // The server renders the switch on; hydrated, it shows the reader's choice.
      cy.get(SW)
        .should("have.attr", "aria-checked", "false")
        .and("have.class", `auto-run--${f.variant ?? "light"}`);
      for (const width of [1440, 390]) {
        cy.viewport(width, 844);
        cy.get(SW).then(($sw) => expectPlacement($sw, /^Hide figure$/, f.variant === "dark" ? 40 : 44));
        noOverflow();
      }
      cy.wait(500);
      cy.document().should((doc) => expect(computed(doc, f), "computed while off").to.eq(false));
      // Turned on while the figure is in view and not computed, it computes, as the header switch made it.
      cy.get(SW).click().should("have.attr", "aria-checked", "true");
      cy.document({ timeout: 30000 }).should((doc) =>
        expect(computed(doc, f), "computed once on").to.eq(true),
      );
      cy.window().then((win) => expect(win.localStorage.getItem(KEY)).to.eq("auto"));
      noOverflow();
    });
  }
});

/**
 * The page's second figure (ripsVineyard and vineyard, under Moving points) hydrates when it scrolls into view;
 * until then its switch shows the server's default, on.
 */
function hydrateMovingFigure() {
  cy.get("[data-testid=vineyard-moving-example]").scrollIntoView();
  cy.get('[data-testid=vineyard-moving-example] [data-auto-run][data-ready="true"]', {
    timeout: 30000,
  }).should("exist");
  cy.get("[data-testid=vineyard-example]").scrollIntoView();
}

describe("one choice for the whole site", () => {
  it("toggling one switch moves every switch on the page, and the next page opens with the choice", () => {
    const FIG_SW = "[data-testid=vineyard-example] [data-auto-run]";
    visitWith("/guides/vineyards/", "manual");
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get(FIG_SW).should("have.attr", "aria-checked", "false");
    hydrateMovingFigure();
    cy.get(".live-ex").should("have.length", 4);
    // Two figures and four code blocks.
    expectEverySwitch(6, false);

    cy.get(FIG_SW).click();
    expectEverySwitch(6, true);
    cy.window().then((win) => expect(win.localStorage.getItem(KEY)).to.eq("auto"));
    cy.get(FIG_SW).click();
    expectEverySwitch(6, false);
    cy.window().then((win) => expect(win.localStorage.getItem(KEY)).to.eq("manual"));

    // A code block's switch moves the figure's too.
    cy.get(".live-ex [data-auto-run]").last().click();
    expectEverySwitch(6, true);
    cy.get(".live-ex [data-auto-run]").first().click();
    expectEverySwitch(6, false);

    // Off survives a link to another page: its code blocks and its figure open off, and nothing runs.
    cy.get("nav.sidebar").contains("a", "Getting started").click();
    cy.location("pathname").should("eq", "/getting-started/");
    cy.get(".live-ex [data-auto-run]").should("have.length.greaterThan", 0);
    cy.get(".live-ex [data-auto-run]").each(($s) => cy.wrap($s).should("have.attr", "aria-checked", "false"));
    cy.get("[data-testid=alpha-example]").scrollIntoView();

    cy.get('[data-testid=alpha-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=alpha-example] [data-auto-run]").should("have.attr", "aria-checked", "false");
    cy.wait(500);
    cy.get("[data-testid=alpha-example-output]").should("not.exist");
    cy.get(".live-ex__out").each(($o) => cy.wrap($o).should("not.be.visible"));

    // And on survives it too.
    cy.get("[data-testid=alpha-example] [data-auto-run]").click().should("have.attr", "aria-checked", "true");
    cy.visit("/guides/vineyards/");
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get(FIG_SW).should("have.attr", "aria-checked", "true");
    cy.get(".live-ex [data-auto-run]").each(($s) => cy.wrap($s).should("have.attr", "aria-checked", "true"));
  });

  it("follows a choice made in another tab", () => {
    visitWith("/guides/vineyards/", "auto");
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=vineyard-example] [data-auto-run]").should("have.attr", "aria-checked", "true");
    hydrateMovingFigure();
    // Another tab writes the choice; this tab hears it as a storage event.
    cy.window().then((win) => {
      win.localStorage.setItem(KEY, "manual");
      win.dispatchEvent(new win.StorageEvent("storage", { key: KEY, newValue: "manual" }));
    });
    expectEverySwitch(6, false);
  });
});

describe("off loads no WebAssembly", () => {
  it("nothing loads the module while off, even scrolled through every example; a Run button still runs", () => {
    let wasm = 0;
    cy.intercept("**/*.wasm", () => {
      wasm++;
    });
    visitWith("/getting-started/", "manual");
    cy.get(".live-ex").each(($bar) => {
      cy.wrap($bar).scrollIntoView();
      cy.wrap($bar).find("[data-auto-run]").should("have.attr", "aria-checked", "false");
    });
    cy.get("[data-testid=alpha-example]").scrollIntoView();

    cy.get('[data-testid=alpha-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=alpha-example] [data-auto-run]").should("have.attr", "aria-checked", "false");
    cy.wait(1000);
    cy.window().then((win) => {
      expect(wasm, "WebAssembly requests").to.eq(0);
      expect(wasmLoads(win), "WebAssembly resources, cached or not").to.eq(0);
    });
    cy.get("[data-testid=alpha-example-output]").should("not.exist");
    cy.get(".live-ex__out").each(($o) => cy.wrap($o).should("not.be.visible"));

    // Turned off on the page, a block further down never runs by itself either.
    cy.get(".live-ex__run").first().click();
    cy.get(".live-ex__out", { timeout: 30000 }).first().should("be.visible");
    cy.window().then((win) => expect(wasmLoads(win), "after a Run button").to.be.greaterThan(0));
  });

  it("turning the switch off stops the examples further down from running", () => {
    cy.viewport(1440, 750);
    visitWith("/guides/vineyards/", "auto");
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    ); // The server renders the switch on too: the figure's own run shows it has hydrated.
    cy.get("[data-testid=vineyard-example] .tda-vy__legend li", { timeout: 30000 }).should("have.length", 3);
    cy.get("[data-testid=vineyard-example] [data-auto-run]")
      .should("have.attr", "aria-checked", "true")
      .click()
      .should("have.attr", "aria-checked", "false");
    cy.get(".live-ex").last().scrollIntoView();
    cy.wait(1000);
    cy.get(".live-ex")
      .last()
      .within(() => {
        cy.get(".live-ex__out").should("not.be.visible");
        cy.get(".live-ex__status").should("have.text", "");
        cy.get("[data-auto-run]").should("have.attr", "aria-checked", "false");
      });
  });
});

describe("the switch's name, state and look", () => {
  it("is a button with the switch role, a name, aria-checked and a tooltip, light on figures, dark on night bars", () => {
    visitWith("/getting-started/", "manual");
    cy.get("[data-testid=alpha-example]").scrollIntoView();

    cy.get('[data-testid=alpha-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=alpha-example] [data-auto-run]").should("have.attr", "aria-checked", "false");
    cy.get("[data-auto-run]").each(($s) => {
      cy.wrap($s).should(($el) => {
        expect($el).to.match("button");
        expect($el).to.have.attr("type", "button");
        expect($el).to.have.attr("role", "switch");
        expect($el).to.have.attr("aria-label", LABEL);
        expect($el).to.have.attr("aria-checked", "false");
        expect($el).to.have.attr("title", `${LABEL}: off`);
        expect($el, "a switch states aria-checked, not aria-pressed").not.to.have.attr("aria-pressed");
        expect($el).to.have.class("auto-run--dark");
      });
      cy.wrap($s).find(".auto-run__track").should("have.attr", "aria-hidden", "true");
      cy.wrap($s).find("svg").should("have.attr", "aria-hidden", "true");
    });
    cy.get("[data-testid=alpha-example] [data-auto-run]").click();
    cy.get("[data-auto-run]").each(($s) => {
      cy.wrap($s).should("have.attr", "aria-checked", "true").and("have.attr", "title", `${LABEL}: on`);
    });

    visitWith("/guides/vineyards/", "auto");
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get("[data-testid=vineyard-example] [data-auto-run]")
      .should("have.attr", "aria-checked", "true")
      .and("have.attr", "title", `${LABEL}: on`)
      .and("have.class", "auto-run--light");
    cy.get(".live-ex [data-auto-run]").each(($s) => cy.wrap($s).should("have.class", "auto-run--dark"));
  });

  it("puts the knob right with play when on, left with pause when off", () => {
    visitWith("/guides/vineyards/", "manual");
    const SW = "[data-testid=vineyard-example] [data-auto-run]";
    cy.get("[data-testid=vineyard-example]").scrollIntoView();

    cy.get('[data-testid=vineyard-example] [data-auto-run][data-ready="true"]', { timeout: 30000 }).should(
      "exist",
    );
    cy.get(SW).should("have.attr", "aria-checked", "false");
    const knobSide = ($sw: JQuery<HTMLElement>) => {
      const track = $sw.find(".auto-run__track")[0]!.getBoundingClientRect();
      const knob = $sw.find(".auto-run__knob")[0]!.getBoundingClientRect();
      expect(track.width, "track width").to.be.closeTo(34, 0.5);
      expect(track.height, "track height").to.be.closeTo(14, 0.5);
      expect(knob.width, "knob width").to.be.closeTo(22, 0.5);
      return (knob.left + knob.right) / 2 > (track.left + track.right) / 2 ? "right" : "left";
    };
    // Each look is read past the 150 ms slide.
    cy.wait(300);
    cy.get(SW).should(($sw) => expect(knobSide($sw)).to.eq("left"));
    cy.get(SW).find(".auto-run__icon rect").should("have.length", 2);
    cy.get(SW).click().should("have.attr", "aria-checked", "true");
    cy.wait(300);
    cy.get(SW).should(($sw) => expect(knobSide($sw)).to.eq("right"));
    cy.get(SW).find(".auto-run__icon path").should("have.length", 1);
    cy.get(SW).click().should("have.attr", "aria-checked", "false");
    cy.wait(300);
    cy.get(SW).should(($sw) => expect(knobSide($sw)).to.eq("left"));
    cy.get(SW).find(".auto-run__icon rect").should("have.length", 2);
  });
});

describe("the code blocks' switch", () => {
  it("is always shown, immediately before the output toggle, and keeps its place when the toggle shows", () => {
    visitWith("/guides/vineyards/", "manual");
    cy.get(".live-ex")
      .first()
      .scrollIntoView()
      .within(() => {
        cy.get(".live-ex__toggle").should("not.be.visible");
        cy.get("[data-auto-run]")
          .should("be.visible")
          .then(($sw) => {
            expectPlacement($sw, /^Hide output$/, 44);
            const before = $sw[0]!.getBoundingClientRect().left;
            cy.get(".live-ex__run").click();
            cy.get(".live-ex__toggle", { timeout: 30000 }).should("be.visible");
            cy.get("[data-auto-run]").should(($after) => {
              expect($after[0]!.getBoundingClientRect().left, "left edge after the toggle shows").to.eq(
                before,
              );
            });
          });
      });
  });

  it("fits a 390 px phone with no overflow", () => {
    cy.viewport(390, 844);
    for (const page of ["/guides/vineyards/", "/getting-started/"]) {
      visitWith(page, "manual");
      cy.get(".live-ex__run").first().click();
      cy.get(".live-ex__out", { timeout: 30000 }).first().should("be.visible");
      cy.get(".live-ex [data-auto-run]").each(($sw) => expectPlacement($sw, /^(Hide|Show) output$/, 44));
      cy.get(".live-ex__run").each(($run) => {
        // The Run button keeps to one line beside the switch (two lines are about 45 px).
        expect($run[0]!.getBoundingClientRect().height, "Run button height").to.be.below(40);
      });
      noOverflow();
    }
  });
});
