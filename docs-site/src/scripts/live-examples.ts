/**
 * Runs the code blocks of the page in this browser. A block is runnable when the build made a module of
 * it (src/integrations/live-examples.mjs); it is found by the id of its code, which Expressive Code's copy
 * button carries (newlines as U+007F). Under each runnable block: a Run button, then what the block
 * printed, one line per console.log, and the time it took. In "auto" mode a block runs when it scrolls into
 * view; the first run loads the WebAssembly module, which the browser then keeps for every page. The bar ends
 * with the auto-run switch, always shown, which moves with every other switch on the page, and the output's
 * Hide/Show button once the block has printed.
 */
import registry from "virtual:live-examples";
import { autoRunSwitchMarkup, autoRunTitle, knobIconMarkup } from "../tda-docs/examples/auto-run-switch";
import { liveMode, onLiveMode, setLiveMode, whenVisible } from "../tda-docs/examples/live-setting";
import { beforeLeaving, onEveryPage } from "./page-load.ts";

function blockId(code: string): string {
  let h = 0x811c9dc5;
  for (let i = 0; i < code.length; i++) {
    h ^= code.charCodeAt(i);
    h = Math.imul(h, 0x01000193) >>> 0;
  }
  return h.toString(16).padStart(8, "0");
}

/** A printed value as the console would show it: typed arrays as arrays, ∞ as Infinity. */
function show(v: unknown): string {
  if (ArrayBuffer.isView(v) && !(v instanceof DataView))
    return show(Array.from(v as unknown as ArrayLike<number>));
  if (Array.isArray(v)) return `[${v.map(show).join(", ")}]`;
  if (typeof v === "string") return v;
  if (typeof v === "number") return Object.is(v, -0) ? "-0" : String(v);
  if (v && typeof v === "object") {
    return `{ ${Object.entries(v)
      .map(([k, x]) => `${k}: ${typeof x === "string" ? `'${x}'` : show(x)}`)
      .join(", ")} }`;
  }
  return String(v);
}

function setUp(
  figure: HTMLElement,
  load: () => Promise<{ default: (c: Pick<Console, "log">) => Promise<void> }>,
) {
  const bar = document.createElement("div");
  bar.className = "live-ex not-content";
  bar.innerHTML = `<div class="live-ex__bar"><button type="button" class="live-ex__run">Run</button><span class="live-ex__status" role="status"></span>${autoRunSwitchMarkup(liveMode() === "auto", "dark")}<button type="button" class="live-ex__toggle" aria-expanded="true" aria-label="Hide output" title="Hide output" hidden></button></div><pre class="live-ex__out" hidden tabindex="0" aria-label="Output"></pre>`;
  figure.after(bar);
  const button = bar.querySelector("button")!;
  const status = bar.querySelector(".live-ex__status")!;
  const out = bar.querySelector("pre")!;
  const toggle = bar.querySelector<HTMLButtonElement>(".live-ex__toggle")!;
  const autoRun = bar.querySelector<HTMLButtonElement>("[data-auto-run]")!;
  /** The switch shows the reader's choice for the whole site; a click changes it for every switch. */
  const showAutoRun = (on: boolean) => {
    autoRun.setAttribute("aria-checked", String(on));
    autoRun.title = autoRunTitle(on);
    autoRun.querySelector(".auto-run__knob")!.innerHTML = knobIconMarkup(on);
  };
  autoRun.addEventListener("click", () =>
    setLiveMode(autoRun.getAttribute("aria-checked") === "true" ? "manual" : "auto"),
  );
  /** Square-minus while the output shows (the button hides it), square-plus while it is hidden. */
  const showToggle = (open: boolean) => {
    const label = open ? "Hide output" : "Show output";
    toggle.setAttribute("aria-expanded", String(open));
    toggle.setAttribute("aria-label", label);
    toggle.title = label;
    toggle.innerHTML = `<svg viewBox="0 0 24 24" aria-hidden="true" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><rect width="18" height="18" x="3" y="3" rx="2"/><path d="M8 12h8"/>${open ? "" : '<path d="M12 8v8"/>'}</svg>`;
  };
  showToggle(true);
  toggle.addEventListener("click", () => {
    const open = toggle.getAttribute("aria-expanded") !== "true";
    toggle.setAttribute("aria-expanded", String(open));
    showToggle(open);
    out.hidden = !open;
  });
  let running = false;

  async function run() {
    if (running) return;
    running = true;
    button.disabled = true;
    status.textContent = "Running…";
    const lines: string[] = [];
    try {
      const mod = await load();
      const start = performance.now();
      await mod.default({ log: (...args: unknown[]) => lines.push(args.map(show).join(" ")) });
      const ms = performance.now() - start;
      out.textContent = lines.join("\n") || "(nothing printed)";
      out.hidden = false;
      toggle.hidden = false;
      showToggle(true);
      out.classList.remove("live-ex__out--error");
      status.textContent = `Ran in this browser in ${ms < 1 ? ms.toFixed(2) : ms.toFixed(1)} ms`;
      button.textContent = "Run again";
    } catch (e) {
      out.textContent = String(e instanceof Error ? `${e.name}: ${e.message}` : e);
      out.hidden = false;
      out.classList.add("live-ex__out--error");
      status.textContent = "Threw an error";
    } finally {
      running = false;
      button.disabled = false;
    }
  }

  button.addEventListener("click", run);
  let cancel = liveMode() === "auto" ? whenVisible(figure, run) : () => {};
  const stop = onLiveMode((mode) => {
    showAutoRun(mode === "auto");
    cancel();
    cancel = mode === "auto" && out.hidden ? whenVisible(figure, run) : () => {};
  });
  // The page is replaced: its blocks no longer listen or wait to run.
  beforeLeaving(() => {
    stop();
    cancel();
  });
}

onEveryPage("live-examples", () => {
  for (const copy of document.querySelectorAll<HTMLButtonElement>(
    ".expressive-code .copy button[data-code]",
  )) {
    const code = copy.dataset.code!.replace(/\u007f/g, "\n");
    const load = (registry as Record<string, () => Promise<never>>)[blockId(code)];
    const figure = copy.closest<HTMLElement>(".expressive-code");
    if (load && figure && !figure.closest(".not-runnable")) setUp(figure, load);
  }
});
