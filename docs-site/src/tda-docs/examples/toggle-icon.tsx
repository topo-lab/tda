/**
 * The Hide/Show control of every live figure: Lucide's square-minus (hide) and square-plus (show).
 * The icon carries no direction, so it cannot be read as a state the way a chevron can. The button's
 * name and tooltip say the action in words.
 */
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
