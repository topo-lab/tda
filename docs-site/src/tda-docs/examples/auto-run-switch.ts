/**
 * The auto-run switch that sits left of every Hide/Show button, on the live figures (AutoRunSwitch in
 * toggle-icon.tsx) and on the run bars of the code blocks (src/scripts/live-examples.ts). One reader's choice
 * for the whole site, kept by live-setting.ts: toggling any switch moves every switch on the page.
 * Pure: names, the knob's two Lucide icons and the plain-DOM markup, so both renderings stay the same.
 */
import type { LiveMode } from "./live-setting";

export type AutoRunVariant = "light" | "dark";

/** The switch's accessible name; the tooltip adds the state. */
export const AUTO_RUN_LABEL = "Run examples automatically";

/** The tooltip: the name and the state in words. */
export function autoRunTitle(on: boolean): string {
  return `${AUTO_RUN_LABEL}: ${on ? "on" : "off"}`;
}

/** The mode a click on the switch chooses. */
export function toggledMode(mode: LiveMode): LiveMode {
  return mode === "auto" ? "manual" : "auto";
}

/** Lucide `play`, shown in the knob while examples run by themselves. */
export const PLAY_PATH = "M5 5a2 2 0 0 1 3.008-1.728l11.997 6.998a2 2 0 0 1 .003 3.458l-12 7A2 2 0 0 1 5 20z";

/** Lucide `pause`, shown in the knob while examples wait for their Run button. */
export const PAUSE_RECTS = [
  { x: 14, y: 3, width: 5, height: 18, rx: 1 },
  { x: 5, y: 3, width: 5, height: 18, rx: 1 },
] as const;

/** The knob's icon as SVG markup: play when on, pause when off. */
export function knobIconMarkup(on: boolean): string {
  const shape = on
    ? `<path d="${PLAY_PATH}"/>`
    : PAUSE_RECTS.map((r) => `<rect x="${r.x}" y="${r.y}" width="${r.width}" height="${r.height}" rx="${r.rx}"/>`).join("");
  return `<svg class="auto-run__icon" viewBox="0 0 24 24" aria-hidden="true" focusable="false">${shape}</svg>`;
}

/** The class list of the switch button. */
export function autoRunClass(variant: AutoRunVariant): string {
  return `auto-run auto-run--${variant}`;
}

/**
 * The whole switch as HTML, for plain-DOM callers: a button with the switch role, its name, its state and
 * tooltip, a track and a knob holding the icon. `data-auto-run` marks every switch, whichever renders it.
 */
export function autoRunSwitchMarkup(on: boolean, variant: AutoRunVariant): string {
  return (
    `<button type="button" class="${autoRunClass(variant)}" role="switch" aria-checked="${on}" ` +
    `aria-label="${AUTO_RUN_LABEL}" title="${autoRunTitle(on)}" data-auto-run>` +
    `<span class="auto-run__track" aria-hidden="true"><span class="auto-run__knob">${knobIconMarkup(on)}</span></span>` +
    `</button>`
  );
}
