/**
 * Unit tests of the pure helpers of src/tda-docs/examples/auto-run-switch.ts: the switch's name and tooltip,
 * the mode a click chooses, the knob's Lucide icons and the plain-DOM markup the code blocks' run bars use.
 * Run by `npm run test:unit` (Node's test runner; Node strips the TypeScript types).
 */
import { describe, test } from "node:test";
import assert from "node:assert/strict";
import {
  AUTO_RUN_LABEL,
  PAUSE_RECTS,
  PLAY_PATH,
  autoRunClass,
  autoRunSwitchMarkup,
  autoRunTitle,
  knobIconMarkup,
  toggledMode,
} from "../../src/tda-docs/examples/auto-run-switch.ts";

describe("name and tooltip", () => {
  test("keep the header switch's words", () => {
    assert.equal(AUTO_RUN_LABEL, "Run examples automatically");
    assert.equal(autoRunTitle(true), "Run examples automatically: on");
    assert.equal(autoRunTitle(false), "Run examples automatically: off");
  });
});

describe("toggledMode", () => {
  test("switches auto to manual and manual to auto", () => {
    assert.equal(toggledMode("auto"), "manual");
    assert.equal(toggledMode("manual"), "auto");
    assert.equal(toggledMode(toggledMode("auto")), "auto");
  });
});

describe("knobIconMarkup", () => {
  test("is Lucide play when on", () => {
    const svg = knobIconMarkup(true);
    assert.equal(
      PLAY_PATH,
      "M5 5a2 2 0 0 1 3.008-1.728l11.997 6.998a2 2 0 0 1 .003 3.458l-12 7A2 2 0 0 1 5 20z",
    );
    assert.ok(svg.includes(`<path d="${PLAY_PATH}"/>`), svg);
    assert.ok(!svg.includes("<rect"), svg);
  });

  test("is Lucide pause when off", () => {
    const svg = knobIconMarkup(false);
    assert.ok(
      svg.includes(
        '<rect x="14" y="3" width="5" height="18" rx="1"/><rect x="5" y="3" width="5" height="18" rx="1"/>',
      ),
      svg,
    );
    assert.ok(!svg.includes("<path"), svg);
    assert.equal(PAUSE_RECTS.length, 2);
  });

  test("is a 24-unit icon hidden from assistive technology", () => {
    for (const on of [true, false]) {
      const svg = knobIconMarkup(on);
      assert.match(
        svg,
        /^<svg class="auto-run__icon" viewBox="0 0 24 24" aria-hidden="true" focusable="false">/,
      );
      assert.match(svg, /<\/svg>$/);
    }
  });
});

describe("autoRunSwitchMarkup", () => {
  const parse = (html: string) => {
    const open = html.match(/^<button ([^>]*)>/);
    assert.ok(open, html);
    const attrs = new Map<string, string>();
    for (const m of open[1]!.matchAll(/([a-z-]+)(?:="([^"]*)")?/g)) attrs.set(m[1]!, m[2] ?? "");
    return attrs;
  };

  test("is a switch button with its name, state and tooltip", () => {
    for (const on of [true, false]) {
      const attrs = parse(autoRunSwitchMarkup(on, "dark"));
      assert.equal(attrs.get("type"), "button");
      assert.equal(attrs.get("role"), "switch");
      assert.equal(attrs.get("aria-checked"), String(on));
      assert.equal(attrs.get("aria-label"), "Run examples automatically");
      assert.equal(attrs.get("title"), `Run examples automatically: ${on ? "on" : "off"}`);
      assert.ok(attrs.has("data-auto-run"));
      assert.ok(!attrs.has("aria-pressed"), "a switch states aria-checked, not aria-pressed");
    }
  });

  test("names its variant in the class list", () => {
    assert.equal(autoRunClass("light"), "auto-run auto-run--light");
    assert.equal(autoRunClass("dark"), "auto-run auto-run--dark");
    assert.equal(parse(autoRunSwitchMarkup(true, "dark")).get("class"), "auto-run auto-run--dark");
    assert.equal(parse(autoRunSwitchMarkup(true, "light")).get("class"), "auto-run auto-run--light");
  });

  test("holds a hidden track with the knob and the state's icon", () => {
    const on = autoRunSwitchMarkup(true, "dark");
    const off = autoRunSwitchMarkup(false, "dark");
    for (const [html, state] of [
      [on, true],
      [off, false],
    ] as const) {
      assert.ok(
        html.endsWith(
          `<span class="auto-run__track" aria-hidden="true"><span class="auto-run__knob">${knobIconMarkup(state)}</span></span></button>`,
        ),
        html,
      );
    }
    assert.notEqual(on, off);
  });
});
