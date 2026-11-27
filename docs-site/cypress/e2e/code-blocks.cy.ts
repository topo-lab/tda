/// <reference types="cypress" />
import nav from "../../src/tda-docs/nav.json";

type NavEntry = { label: string; slug: string } | { label: string; items: { label: string; slug: string }[] };

interface BlockSpec {
  id: string;
  line: number;
  expectedLines: (string | null)[];
}

interface PageSpec {
  path: string;
  file: string;
  blocks: BlockSpec[];
}

interface LiveExamplesInventory {
  uniqueModuleIds: string[];
  pages: PageSpec[];
}

const SLUGS = (nav as NavEntry[]).flatMap((e) => ("items" in e ? e.items : [e])).map((e) => e.slug);
const href = (slug: string) => (slug === "api" ? "/api/js/" : slug === "index" ? "/" : `/${slug}/`);

/** FNV-1a 32-bit hash as eight lowercase hex digits; matches live-examples.mjs and live-examples.ts. */
function blockId(code: string): string {
  let h = 0x811c9dc5;
  for (let i = 0; i < code.length; i++) {
    h ^= code.charCodeAt(i);
    h = Math.imul(h, 0x01000193) >>> 0;
  }
  return h.toString(16).padStart(8, "0");
}

const visitWith = (path: string, mode: "auto" | "manual") =>
  cy.visit(path, { onBeforeLoad: (win) => win.localStorage.setItem("topolab-docs:live-examples", mode) });

/** IEEE-754 distance in ULPs between two finite numbers of the same sign. */
function ulpDistance(a: number, b: number): number {
  if (Object.is(a, b)) return 0;
  const buf = new ArrayBuffer(16);
  const view = new DataView(buf);
  view.setFloat64(0, a, true);
  view.setFloat64(8, b, true);
  const diff = view.getBigInt64(0, true) - view.getBigInt64(8, true);
  return Number(diff < 0n ? -diff : diff);
}

/**
 * Three docs blocks build point clouds with JS Math.cos/Math.sin, whose last bit is not fixed across V8
 * releases (V8 13.6 in Node 24 vs V8 13.8 in Electron 37/Chromium 138 differ by 1 ULP on Math.sin(4π/3) and
 * on 6 of 40 angles of the regular 40-gon; WASM itself is bit-exact on identical input):
 * - 6286f701 (ellipsoid Čech, print 2) and 9312f86b (wing complex, print 1): 1 ULP shift in the printed pair.
 * - 0c4bd16c (witness complex on a regular 40-gon): 1 ULP breaks exact 16-way farthest-point-sampling ties
 *   differently for landmarks 9–10 (139 simplices and [0, 1.9999999999999996] in V8 13.8 vs 141 and
 *   [0, 1.9309029188303568] in V8 13.6).
 */
const ULP_DRIFT_LINES = new Set(["6286f701:1", "9312f86b:0"]);

function assertNumericArrayWithinUlps(actual: string, expected: string, maxUlps: number, label: string) {
  const got = JSON.parse(actual) as number[];
  const want = JSON.parse(expected) as number[];
  expect(got.length, `${label} length`).to.eq(want.length);
  got.forEach((v, i) => {
    expect(
      ulpDistance(v, want[i]!),
      `${label}[${i}]: got ${v}, expected ${want[i]} (within ${maxUlps} ULPs)`,
    ).to.be.at.most(maxUlps);
  });
}

function assertOutputMatches(bar: JQuery<HTMLElement>, block: BlockSpec, pagePath: string) {
  const out = bar.find(".live-ex__out");
  const status = bar.find(".live-ex__status");
  expect(out.hasClass("live-ex__out--error"), `${pagePath} block ${block.id}: ${out.text()}`).to.eq(false);
  expect(status.text(), `${pagePath} block ${block.id} status`).to.match(
    /^Ran in this browser in \d+\.\d+ ms$/,
  );
  const actualLines = out.text().split("\n");
  expect(actualLines.length, `${pagePath} block ${block.id} (line ${block.line}) printed line count`).to.eq(
    block.expectedLines.length,
  );
  block.expectedLines.forEach((expected, k) => {
    if (expected === null) return;
    const label = `${pagePath} block ${block.id} (line ${block.line}) print ${k + 1}`;
    const actual = actualLines[k]!;
    if (ULP_DRIFT_LINES.has(`${block.id}:${k}`)) {
      assertNumericArrayWithinUlps(actual, expected, 2, label);
      return;
    }
    if (block.id === "0c4bd16c") {
      if (k === 0) {
        expect(actual, label).to.match(/^\d+$/);
        expect(Number(actual), `${label} (40-gon witness simplex count)`).to.be.within(120, 160);
        return;
      }
      if (k === 1) {
        const pair = JSON.parse(actual) as number[];
        expect(pair.length, `${label} H1 pair length`).to.eq(2);
        expect(pair[0], `${label} H1 birth`).to.eq(0);
        expect(pair[1], `${label} H1 death`).to.be.within(1.9, 2.0);
        return;
      }
    }
    expect(actual, label).to.eq(expected);
  });
}

describe("runnable code blocks", () => {
  let inventory: LiveExamplesInventory;
  let byPath: Map<string, PageSpec>;
  let moduleIds: Set<string>;

  before(() => {
    cy.task<LiveExamplesInventory>("liveExamplePages").then((data) => {
      inventory = data;
      byPath = new Map(data.pages.map((p) => [p.path, p]));
      moduleIds = new Set(data.uniqueModuleIds);
    });
  });

  describe("manual mode on every page", () => {
    for (const slug of SLUGS) {
      it(slug, () => {
        const pagePath = href(slug);
        const page = byPath.get(pagePath);
        visitWith(pagePath, "manual");

        if (!page) {
          cy.get(".live-ex").should("have.length", 0);
          cy.document().then((doc) => {
            const buttons = doc.querySelectorAll<HTMLButtonElement>(
              ".expressive-code .copy button[data-code]",
            );
            for (const copy of buttons) {
              const code = copy.dataset.code!.replace(/\u007f/g, "\n");
              expect(
                moduleIds.has(blockId(code)),
                `unexpected runnable block ${blockId(code)} on ${pagePath}`,
              ).to.eq(false);
            }
          });
          return;
        }

        // Count: exact 1-to-1 match between build-time runnable blocks and rendered run bars.
        cy.get(".live-ex").should("have.length", page.blocks.length);
        cy.document().then((doc) => {
          const bars = [...doc.querySelectorAll<HTMLElement>(".live-ex")];
          const barIds = bars.map((bar) => {
            const fig = bar.previousElementSibling;
            expect(
              fig?.classList.contains("expressive-code"),
              `bar precedes an expressive-code figure`,
            ).to.eq(true);
            const copy = fig!.querySelector<HTMLButtonElement>(".copy button[data-code]");
            expect(copy, "expressive-code figure has a copy button").to.not.eq(null);
            return blockId(copy!.dataset.code!.replace(/\u007f/g, "\n"));
          });
          expect(barIds, `${pagePath} run bar ids`).to.deep.eq(page.blocks.map((b) => b.id));

          // Ensure no runnable code block on the page is missing a run bar.
          const figures = [...doc.querySelectorAll<HTMLElement>(".expressive-code")];
          const runnableFigures = figures.filter((fig) => {
            const copy = fig.querySelector<HTMLButtonElement>(".copy button[data-code]");
            if (!copy) return false;
            return moduleIds.has(blockId(copy.dataset.code!.replace(/\u007f/g, "\n")));
          });
          expect(runnableFigures.length, `${pagePath} runnable figures`).to.eq(page.blocks.length);
        });

        // In manual mode, no block has run yet.
        cy.get(".live-ex__out").each(($out) => {
          cy.wrap($out).should("not.be.visible");
        });

        // Click Run on every block and verify its printed lines match its comments.
        page.blocks.forEach((block, i) => {
          cy.get(".live-ex")
            .eq(i)
            .scrollIntoView()
            .within(() => {
              cy.get(".live-ex__run").should("be.enabled").click();
              cy.get(".live-ex__out", { timeout: 30000 }).should("be.visible");
              cy.get(".live-ex__status", { timeout: 30000 }).should("not.have.text", "Running…");
              cy.get(".live-ex__run").should("have.text", "Run again");
            });
          cy.get(".live-ex")
            .eq(i)
            .then(($bar) => assertOutputMatches($bar, block, pagePath));
        });
      });
    }

    it("covers every docs page that has build-time runnable blocks", () => {
      const covered = new Set(SLUGS.map(href));
      const missing = inventory.pages.map((p) => p.path).filter((p) => !covered.has(p));
      expect(missing, "pages with runnable blocks missing from nav.json").to.deep.eq([]);

      const seenIds = new Set(inventory.pages.flatMap((p) => p.blocks.map((b) => b.id)));
      expect([...seenIds].sort()).to.deep.eq(inventory.uniqueModuleIds);
    });
  });

  describe("auto mode on a long page", () => {
    it("runs every block once scrolled into view, and none runs twice", () => {
      const pagePath = "/guides/vineyards/";
      const page = byPath.get(pagePath);
      expect(page, `${pagePath} exists in inventory`).to.not.eq(undefined);
      expect(page!.blocks.length).to.be.greaterThan(2);

      const runs = new Map<Element, number>();
      cy.viewport(1440, 750);
      cy.visit(pagePath, {
        onBeforeLoad(win) {
          win.localStorage.setItem("topolab-docs:live-examples", "auto");
          const observer = new win.MutationObserver((records) => {
            for (const record of records) {
              if (
                record.target instanceof win.Element &&
                record.target.classList.contains("live-ex__status") &&
                [...record.addedNodes].some((n) => n.nodeValue === "Running…")
              ) {
                const bar = record.target.closest(".live-ex");
                if (bar) runs.set(bar, (runs.get(bar) ?? 0) + 1);
              }
            }
          });
          observer.observe(win.document, { subtree: true, childList: true });
        },
      });

      cy.get(".live-ex").should("have.length", page!.blocks.length);

      // The last block on this long page is below the fold + 200px rootMargin at y = 0.
      cy.get(".live-ex").last().find(".live-ex__out").should("not.be.visible");

      // Scroll each block into view; each runs automatically and matches its comments.
      page!.blocks.forEach((block, i) => {
        cy.get(".live-ex")
          .eq(i)
          .scrollIntoView()
          .within(() => {
            cy.get(".live-ex__out", { timeout: 30000 }).should("be.visible");
            cy.get(".live-ex__status", { timeout: 30000 }).should("not.have.text", "Running…");
          });
        cy.get(".live-ex")
          .eq(i)
          .then(($bar) => assertOutputMatches($bar, block, pagePath));
      });

      // Scroll away and back across every block again; none may re-run.
      cy.scrollTo("top");
      page!.blocks.forEach((_, i) => {
        cy.get(".live-ex").eq(i).scrollIntoView();
      });
      cy.scrollTo("bottom");
      cy.window().then(
        (win) =>
          new Cypress.Promise<void>((resolve) => {
            const idle = (win as Window & { requestIdleCallback?: (cb: () => void) => number })
              .requestIdleCallback;
            if (idle) idle(() => resolve());
            else win.setTimeout(resolve, 100);
          }),
      );

      cy.get(".live-ex").each(($bar, i) => {
        expect(runs.get($bar[0]!), `block ${i} (${page!.blocks[i]!.id}) run count`).to.eq(1);
      });
    });
  });

  describe("Hide output / Show output", () => {
    it("hides and restores a block's output via the toggle button", () => {
      const pagePath = "/guides/vineyards/";
      const page = byPath.get(pagePath)!;
      visitWith(pagePath, "manual");

      cy.get(".live-ex")
        .first()
        .scrollIntoView()
        .within(() => {
          // Before running, neither output nor toggle is visible.
          cy.get(".live-ex__out").should("not.be.visible");
          cy.get(".live-ex__toggle").should("not.be.visible");

          cy.get(".live-ex__run").click();
          cy.get(".live-ex__out", { timeout: 30000 }).should("be.visible");
          cy.get(".live-ex__status", { timeout: 30000 }).should("not.have.text", "Running…");

          cy.get(".live-ex__out").then(($out) => {
            const printed = $out.text();
            expect(printed).to.eq(page.blocks[0]!.expectedLines.join("\n"));

            // Hide output
            cy.get('button[aria-label="Hide output"]')
              .should("be.visible")
              .and("have.attr", "aria-expanded", "true")
              .click();
            cy.get(".live-ex__out").should("not.be.visible").and("have.attr", "hidden");
            cy.get('button[aria-label="Hide output"]').should("not.exist");

            // Show output
            cy.get('button[aria-label="Show output"]')
              .should("be.visible")
              .and("have.attr", "aria-expanded", "false")
              .click();
            cy.get(".live-ex__out")
              .should("be.visible")
              .and("have.text", printed)
              .and("not.have.attr", "hidden");
            cy.get('button[aria-label="Hide output"]')
              .should("be.visible")
              .and("have.attr", "aria-expanded", "true");
          });
        });
    });
  });
});
