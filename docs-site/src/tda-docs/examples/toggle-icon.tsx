/**
 * The two controls at the right of every live figure's header bar: the auto-run switch, then the Hide/Show
 * button with Lucide's square-minus (hide) and square-plus (show). The Hide/Show icon carries no direction,
 * so it cannot be read as a state the way a chevron can. Each control's name and tooltip say it in words.
 */
import { useEffect, useState } from "react";
import {
  AUTO_RUN_LABEL,
  PAUSE_RECTS,
  PLAY_PATH,
  autoRunClass,
  autoRunTitle,
  toggledMode,
  type AutoRunVariant,
} from "./auto-run-switch";
import { liveMode, onLiveMode, setLiveMode, type LiveMode } from "./live-setting";
import "./auto-run-switch.css";

export const TOGGLE_LABEL = { hide: "Hide figure", show: "Show figure" } as const;

/** Square-minus when the figure is open (the button hides it), square-plus when it is hidden. */
export function ToggleIcon({ collapsed }: { collapsed: boolean }) {
  return (
    <svg
      viewBox="0 0 24 24"
      aria-hidden="true"
      style={{ width: 18, height: 18, fill: "none", stroke: "currentColor", strokeWidth: 2, strokeLinecap: "round", strokeLinejoin: "round" }}
    >
      <rect width="18" height="18" x="3" y="3" rx="2" />
      <path d="M8 12h8" />
      {collapsed ? <path d="M12 8v8" /> : null}
    </svg>
  );
}

/**
 * The reader's auto-run choice for the whole site (live-setting.ts), placed immediately before the Hide/Show
 * button. On, every example runs when it scrolls into view; off, only on its Run button. A click changes the
 * choice everywhere: every switch on the page follows, the code blocks' too (src/scripts/live-examples.ts),
 * and so do other tabs. The server renders it on; after hydration it shows the stored choice. `variant` is
 * "dark" on a night bar.
 */
export function AutoRunSwitch({ variant = "light" }: { variant?: AutoRunVariant }) {
  const [mode, setMode] = useState<LiveMode>("auto");
  // True once this island has hydrated: React attaches its event listeners before effects run, so a test
  // (or anything else) waiting for data-ready="true" knows the figure's controls now respond.
  const [ready, setReady] = useState(false);
  useEffect(() => {
    setMode(liveMode());
    setReady(true);
    return onLiveMode(setMode);
  }, []);
  const on = mode === "auto";
  return (
    <button
      type="button"
      role="switch"
      aria-checked={on}
      aria-label={AUTO_RUN_LABEL}
      title={autoRunTitle(on)}
      className={autoRunClass(variant)}
      data-auto-run=""
      data-ready={ready ? "true" : undefined}
      onClick={() => setLiveMode(toggledMode(mode))}
    >
      <span className="auto-run__track" aria-hidden="true">
        <span className="auto-run__knob">
          <svg className="auto-run__icon" viewBox="0 0 24 24" aria-hidden="true" focusable="false">
            {on ? <path d={PLAY_PATH} /> : PAUSE_RECTS.map((r) => <rect key={r.x} {...r} />)}
          </svg>
        </span>
      </span>
    </button>
  );
}
