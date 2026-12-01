import { useEffect, useRef, useState, type ReactNode, type RefObject } from "react";
import { fmt, linear, type Pair } from "./live-figure";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./live-figure.css";
import { AutoRunSwitch, TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/**
 * The frame of the compact live figures: the header bar (the functions the figure calls, the auto-run switch,
 * Hide/Show), the body, the caption and the run bar, with the behaviour every live figure has. The module is
 * loaded when the figure scrolls into view if the reader runs examples automatically (live-setting.ts),
 * otherwise on the run button; a collapsed figure loads nothing. Once loaded, the figure computes from its
 * controls on every change (`useComputed`). Theme variables only.
 */

export const STATUS_IDLE =
  "The first run loads the WebAssembly module (about 0.8 MB gzipped). The browser keeps it across pages.";

export interface LiveModule<M> {
  figureRef: RefObject<HTMLElement | null>;
  /** The loaded module, or null before the first run. */
  mod: M | null;
  loading: boolean;
  /** A load failure, as its message. */
  loadError: string | null;
  collapsed: boolean;
  start: () => void;
  toggle: () => void;
}

/** Loads `load()` once, when the figure is in view in auto mode or on `start()`. */
export function useLiveModule<M>(load: () => Promise<M>): LiveModule<M> {
  const figureRef = useRef<HTMLElement | null>(null);
  const modRef = useRef<M | null>(null);
  const busy = useRef(false);
  const [mod, setMod] = useState<M | null>(null);
  const [loading, setLoading] = useState(false);
  const [loadError, setLoadError] = useState<string | null>(null);
  const [collapsed, setCollapsed] = useState(false);

  const start = () => {
    if (modRef.current || busy.current) return;
    busy.current = true;
    setLoading(true);
    load()
      .then((m) => {
        modRef.current = m;
        setMod(() => m);
        setLoadError(null);
      })
      .catch((e: unknown) => setLoadError(e instanceof Error ? e.message : String(e)))
      .finally(() => {
        busy.current = false;
        setLoading(false);
      });
  };

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel =
        mode === "auto" && figureRef.current && !figuresCollapsed()
          ? whenVisible(figureRef.current, start)
          : () => {};
    };
    arm(liveMode());
    const off = onLiveMode((mode) => {
      if (!modRef.current) arm(mode);
    });
    return () => {
      cancel();
      off();
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  const toggle = () => {
    const next = !collapsed;
    setCollapsed(next);
    setFiguresCollapsed(next);
    if (!next && !modRef.current && liveMode() === "auto") start();
  };

  return { figureRef, mod, loading, loadError, collapsed, start, toggle };
}

/** The result of one computation, its time, or the error it threw (as its message). */
export type Computed<T> = { ok: true; value: T; ms: number } | { ok: false; error: string };

/**
 * Runs `compute(mod)` whenever `mod` or a dependency changes (on the main thread: every figure's default input
 * computes in well under 50 ms), timing it and catching what it throws.
 */
export function useComputed<M, T>(
  mod: M | null,
  compute: (mod: M) => T,
  deps: readonly unknown[],
): Computed<T> | null {
  const [out, setOut] = useState<Computed<T> | null>(null);
  useEffect(() => {
    if (!mod) return;
    const t0 = performance.now();
    try {
      const value = compute(mod);
      setOut({ ok: true, value, ms: performance.now() - t0 });
    } catch (e) {
      setOut({ ok: false, error: e instanceof Error ? e.message : String(e) });
    }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [mod, ...deps]);
  return out;
}

export function FigureShell({
  live,
  testId,
  fns,
  caption,
  runLabel,
  status,
  error,
  idle = STATUS_IDLE,
  children,
}: {
  live: LiveModule<unknown>;
  testId: string;
  /** The package functions the figure calls, as the header names them. */
  fns: string;
  caption: ReactNode;
  /** The run button's label before the module is loaded. */
  runLabel: string;
  /** The status line once computed. */
  status: string | null;
  /** A computation's error message, shown as an alert. */
  error?: string | null;
  /** The status line before the module is loaded. */
  idle?: string;
  children: ReactNode;
}) {
  const { collapsed } = live;
  const err = live.loadError ?? error ?? null;
  return (
    <figure
      className="tda-lf not-content"
      data-testid={testId}
      data-collapsed={collapsed}
      ref={live.figureRef as RefObject<HTMLElement>}
    >
      <div className="tda-lf__head">
        <span>
          live: <span className="tda-lf__id">{fns}</span>
        </span>
        <AutoRunSwitch />
        <button
          type="button"
          className="tda-lf__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={live.toggle}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>
      {collapsed ? null : (
        <>
          {children}
          <figcaption className="tda-lf__caption">{caption}</figcaption>
          <div className="tda-lf__run">
            {live.mod ? null : (
              <button type="button" onClick={live.start} disabled={live.loading}>
                {live.loading ? "Loading…" : runLabel}
              </button>
            )}
            {err ? (
              <span role="alert" data-testid={`${testId}-error`}>
                {err}
              </span>
            ) : (
              <span role="status">{live.mod && status ? status : idle}</span>
            )}
          </div>
        </>
      )}
    </figure>
  );
}

/** A labelled range input whose value line shows `valueText`. */
export function Slider({
  label,
  valueText,
  testId,
  min,
  max,
  step,
  value,
  onChange,
}: {
  label: string;
  valueText: string;
  testId: string;
  min: number;
  max: number;
  step: number;
  value: number;
  onChange: (v: number) => void;
}) {
  return (
    <label className="tda-lf__slider">
      <span className="tda-lf__slider-head">
        <span>{label}</span>
        <span className="tda-lf__slider-val num">{valueText}</span>
      </span>
      <input
        type="range"
        data-testid={testId}
        min={min}
        max={max}
        step={step}
        value={value}
        onChange={(e) => onChange(Number(e.target.value))}
      />
    </label>
  );
}

/** A group of buttons of which one is pressed. */
export function Choice<T extends string | number>({
  label,
  options,
  value,
  onChange,
  testId,
}: {
  label: string;
  options: readonly { value: T; label: string }[];
  value: T;
  onChange: (v: T) => void;
  testId: string;
}) {
  return (
    <div className="tda-lf__group" role="group" aria-label={label} data-testid={testId}>
      <span className={`tda-lf__group-label${isIdentifier(label) ? " tda-lf__title--fn" : ""}`}>{label}</span>
      <div className="tda-lf__btn-row">
        {options.map((o) => (
          <button
            key={String(o.value)}
            type="button"
            className="tda-lf__btn"
            aria-pressed={o.value === value}
            onClick={() => onChange(o.value)}
          >
            {o.label}
          </button>
        ))}
      </div>
    </div>
  );
}

/** An API name (an option or a function, one word in camelCase or lower case) keeps its case in a label. */
export function isIdentifier(label: string): boolean {
  return /^[a-z][A-Za-z0-9]*$/.test(label);
}

const DW = 300;
const DH = 230;
const PAD = { l: 40, r: 14, t: 24, b: 34 };

/**
 * A persistence diagram of H0 and H1 (and H2 when present) on `[0, max]`, essential pairs on the ∞ row, a
 * dashed diagonal, and, with `at`, the region of the classes present at `at` (birth ≤ at < death) shaded.
 * Points over `max` are drawn at its edge.
 */
export function DiagramPlot({
  pairs,
  max,
  ticks,
  at,
  axis = "birth",
  aria,
  pending,
}: {
  pairs: Pair[] | null;
  max: number;
  ticks: number[];
  at?: number;
  axis?: string;
  aria: string;
  pending?: string;
}) {
  const inf = max * 1.13;
  const x = linear(0, max, PAD.l, DW - PAD.r);
  const y = linear(0, inf, DH - PAD.b, PAD.t);
  const cy = (d: number) => y(d === Infinity ? inf : Math.min(d, max));
  return (
    <svg viewBox={`0 0 ${DW} ${DH}`} className="tda-lf__svg" role="img" aria-label={aria}>
      {at !== undefined ? (
        <rect
          x={x(0)}
          y={y(inf)}
          width={Math.max(0, x(Math.min(at, max)) - x(0))}
          height={Math.max(0, y(Math.min(at, max)) - y(inf))}
          className="tda-lf__present"
        />
      ) : null}
      {ticks.map((v) => (
        <g key={v}>
          <line x1={PAD.l} x2={DW - PAD.r} y1={y(v)} y2={y(v)} className="tda-lf__grid" />
          <line x1={x(v)} x2={x(v)} y1={PAD.t} y2={DH - PAD.b} className="tda-lf__grid" />
          <text x={PAD.l - 6} y={y(v)} className="tda-lf__tick" textAnchor="end" dominantBaseline="middle">
            {fmtTick(v)}
          </text>
          <text x={x(v)} y={DH - PAD.b + 14} className="tda-lf__tick" textAnchor="middle">
            {fmtTick(v)}
          </text>
        </g>
      ))}
      <line x1={PAD.l} x2={DW - PAD.r} y1={y(inf)} y2={y(inf)} className="tda-lf__grid" />
      <text
        x={PAD.l - 6}
        y={y(inf)}
        className="tda-lf__tick tda-lf__inf"
        textAnchor="end"
        dominantBaseline="middle"
      >
        ∞
      </text>
      <line x1={x(0)} y1={y(0)} x2={x(max)} y2={y(max)} className="tda-lf__diag" />
      {pairs === null && pending ? (
        <text
          x={(PAD.l + DW - PAD.r) / 2}
          y={(PAD.t + DH - PAD.b) / 2}
          className="tda-lf__label"
          textAnchor="middle"
        >
          {pending}
        </text>
      ) : null}
      {(pairs ?? []).map((p, i) => (
        <circle
          key={i}
          cx={x(Math.min(p.birth, max)) + (p.dim > 0 && p.death === Infinity ? 6 * p.dim : 0)}
          cy={cy(p.death)}
          r={p.dim === 0 ? 3.2 : 4.2}
          className={`tda-lf__dot tda-lf__dot--h${Math.min(p.dim, 2)}`}
        />
      ))}
      <text x={(PAD.l + DW - PAD.r) / 2} y={DH - 4} className="tda-lf__label" textAnchor="middle">
        {axis}
      </text>
      <text x={PAD.l - 6} y={10} className="tda-lf__label" textAnchor="end">
        death
      </text>
    </svg>
  );
}

function fmtTick(v: number): string {
  return Number.isInteger(v) ? String(v) : fmt(v, 2).replace(/0$/, "");
}

/** The legend of the homology dimensions a figure draws. */
export function Legend({ dims, extra }: { dims: number[]; extra?: ReactNode }) {
  const names = ["H0 components", "H1 loops", "H2 voids"];
  return (
    <ul className="tda-lf__legend">
      {dims.map((d) => (
        <li key={d}>
          <span className={`tda-lf__swatch tda-lf__swatch--h${d}`} aria-hidden="true" />
          <span>{names[d]}</span>
        </li>
      ))}
      {extra}
    </ul>
  );
}
