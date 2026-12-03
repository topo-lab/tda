import { useEffect, useId, useRef, useState } from "react";
import {
  ALPHA_POINTS,
  COMPLEX_H,
  COMPLEX_PAD,
  COMPLEX_SCALE,
  COMPLEX_W,
  DEFAULT_T,
  DEFAULT_W,
  T_MAX,
  WEIGHTED_INDEX,
  W_MAX,
  alphaRows,
  countSimplicesAt,
  diagramAxis,
  extractAlphaSimplices,
  extractDiagramPairs,
  fmt,
  fmtTick,
  pairStatus,
  projectComplexPoint,
  scale,
  weightsFor,
  type AlphaSnapshot,
  type DiagramPair,
} from "./alpha-complex-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./alpha-complex-example.css";
import { AutoRunSwitch, TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/**
 * Interactive figure for the Alpha complex guide: a 14-point planar cloud (x, y, 0) with its
 * regular triangulation, alpha complex simplices at squared radius t, balls of radius √(t + w),
 * and persistence diagram, computed live in the browser with `alphaComplex`, `persistence`, and
 * `bettiNumbers`. Theme variables only.
 */

const STRINGS = {
  /** Header kicker prefix before the function name. */
  headerPrefix: "live:",
  /** Header function identifier (keeps its casing). */
  headerFunction: "alphaComplex",
  /** Toggle button label when the figure is open. */
  hide: "Hide",
  /** Toggle button label when the figure is collapsed. */
  show: "Show",
  /** Title above the left geometry panel. */
  complexPanelTitle: "Regular triangulation & alpha complex at t",
  /** Title above the right persistence diagram panel. */
  diagramPanelTitle: "Persistence diagram (squared radius)",
  /** Placeholder inside the diagram before computation runs. */
  diagramPending: ["Press Compute complex to draw", "the complex and diagram."],
  /** Horizontal axis label on the persistence diagram. */
  axisBirth: "birth",
  /** Vertical axis label on the persistence diagram. */
  axisDeath: "death",
  /** Accessible label for the play button when paused. */
  play: "Play sweep over squared radius t",
  /** Accessible label for the play button when playing. */
  pause: "Pause sweep over squared radius t",
  /** Label for the squared-radius slider. */
  tSliderLabel: "Squared radius t",
  /** Value readout for the squared-radius slider. */
  tSliderValue: (t: number) =>
    `t = ${fmt(t, 3)} (${t >= 0 ? `unweighted radius √t = ${fmt(Math.sqrt(t), 3)}` : "t < 0, weighted point only"})`,
  /** Label for the weight slider of the highlighted point. */
  wSliderLabel: `Weight w of point ${WEIGHTED_INDEX + 1}`,
  /** Value readout for the weight slider. */
  wSliderValue: (w: number) => `w = ${fmt(w, 2)} (vertex created at ${fmt(-w, 2)})`,
  /** Accessible label for the summary readout list. */
  statsAria: "Alpha complex summary at t",
  /** Stat label for active simplices at t. */
  simplicesAtT: (v: number, e: number, tr: number, hidden: number) =>
    `At t: ${v}V, ${e}E, ${tr}T${hidden > 0 ? ` (${hidden} hidden)` : ""}`,
  /** Stat label for Betti numbers at t. */
  bettiAtT: (b0: number, b1: number) => `β(t) = [${b0}, ${b1}]`,
  /** Stat label for the longest H1 pair. */
  mainH1: (b: number, d: number) => `Longest H1: (${fmt(b, 4)}, ${fmt(d, 4)})`,
  /** Stat label when no H1 pair exists. */
  noH1: "H1: none",
  /** Accessible label for the geometry SVG. */
  complexSvgAria: (t: number, w: number, v: number, e: number, tr: number, hidden: number) =>
    `Planar point cloud of ${ALPHA_POINTS.length} points with weight ${fmt(w, 2)} on point ${WEIGHTED_INDEX + 1}. At squared radius ${fmt(t, 3)}, the alpha complex has ${v} vertices, ${e} edges, and ${tr} triangles${hidden > 0 ? `, with ${hidden} hidden points` : ""}.`,
  /** Accessible label for the persistence diagram SVG. */
  diagramSvgAria: (h0Count: number, h1Count: number, t: number) =>
    `Persistence diagram on the squaredRadius scale with ${h0Count} H0 classes and ${h1Count} H1 classes; crosshair at squared radius ${fmt(t, 3)}.`,
  /** Summary label for the collapsible persistence data table. */
  tableSummary: "Data table of persistence pairs",
  /** Caption inside the persistence data table (states rounding). */
  tableCaption: (count: number, w: number, t: number) =>
    `${count} persistence pairs from alphaComplex and persistence (point ${WEIGHTED_INDEX + 1} weight w = ${fmt(w, 2)}, crosshair at t = ${fmt(t, 3)}). Values rounded to 4 decimal places.`,
  /** Table column header: homology dimension. */
  colDim: "Dim",
  /** Table column header: birth filtration value. */
  colBirth: "Birth",
  /** Table column header: death filtration value. */
  colDeath: "Death",
  /** Table column header: persistence (death − birth). */
  colPersistence: "Persistence",
  /** Table column header: status at current t. */
  colStatus: "At t",
  /** Status text for a class alive at t (birth <= t < death). */
  statusActive: "present",
  /** Status text for a class not yet created at t (t < birth). */
  statusPending: "not yet created",
  /** Status text for a class already destroyed at t (death <= t). */
  statusDestroyed: "destroyed",
  /** Figure caption explaining the geometry, weights, and diagram. */
  caption:
    "Fourteen planar points (x, y, 0) in general position. Dashed lines show the regular triangulation (Delaunay when w = 0). Solid edges and shaded triangles show the alpha complex simplices present at squared radius t, over balls of radius √(t + w). Raising weight w on the ringed point (point 12) shifts its creation to −w, destroys the loop at a lower t, and empties nearby power cells so those points become hidden (dashed hollow circles).",
  /** Run button label before the first computation. */
  runIdle: "Compute complex",
  /** Run button label while computing. */
  runBusy: "Computing…",
  /** Run button label after a successful computation. */
  runAgain: "Compute again",
  /** Status line before any computation has run. */
  statusIdle: "The first run loads the WebAssembly module (about 0.8 MB gzipped). The browser keeps it across pages.",
  /** Status line after computation completes. */
  statusDone: (ms: number, total: number, hidden: number, scale: string) =>
    `Computed in ${ms < 1 ? ms.toFixed(2) : ms.toFixed(1)} ms: ${total} simplices${hidden > 0 ? `, ${hidden} hidden` : ""}. Scale: ${scale}.`,
};
const W = COMPLEX_W;
const H = COMPLEX_H;
const PAD_C = COMPLEX_PAD;
const PAD_D = { l: 42, r: 14, t: 22, b: 34 };

type TdaModule = typeof import("@topolab/tda");

function ComplexPanel({
  snap,
  t,
  w,
  clipId,
}: {
  snap: AlphaSnapshot | null;
  t: number;
  w: number;
  clipId: string;
}) {
  const weights = weightsFor(w);
  const counts = snap ? countSimplicesAt(snap, t) : { vertices: 0, edges: 0, triangles: 0 };
  const hiddenSet = new Set(snap?.hidden ?? []);

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      className="tda-ac__svg"
      role="img"
      aria-label={STRINGS.complexSvgAria(t, w, counts.vertices, counts.edges, counts.triangles, snap?.hidden.length ?? 0)}
    >
      <defs>
        <clipPath id={clipId}>
          <rect x={PAD_C} y={PAD_C} width={W - 2 * PAD_C} height={H - 2 * PAD_C} rx={2} />
        </clipPath>
      </defs>
      <rect x={PAD_C} y={PAD_C} width={W - 2 * PAD_C} height={H - 2 * PAD_C} rx={2} className="tda-ac__frame" />
      <g clipPath={`url(#${clipId})`}>
        {/* Weighted balls of radius √(t + w_i) for every non-hidden point where t + w_i > 0 */}
        {ALPHA_POINTS.map((p, i) => {
          if (hiddenSet.has(i)) return null;
          const r2 = t + weights[i]!;
          if (!(r2 > 0)) return null;
          const r = Math.sqrt(r2) * COMPLEX_SCALE;
          const [cx, cy] = projectComplexPoint(p);
          return (
            <circle
              key={`b${i}`}
              cx={cx}
              cy={cy}
              r={r}
              className={i === WEIGHTED_INDEX ? "tda-ac__ball tda-ac__ball--weighted" : "tda-ac__ball"}
            />
          );
        })}

        {/* Ambient regular triangulation edges (all edges of the triangulation, faint dashed) */}
        {snap?.edges.map((e, i) => {
          const [x1, y1] = projectComplexPoint(ALPHA_POINTS[e.u]!);
          const [x2, y2] = projectComplexPoint(ALPHA_POINTS[e.v]!);
          return (
            <line
              key={`bg${i}`}
              x1={x1}
              y1={y1}
              x2={x2}
              y2={y2}
              className="tda-ac__tri-bg"
            />
          );
        })}

        {/* Active alpha complex triangles (filtration <= t) */}
        {snap?.triangles.map((tr, i) => {
          if (tr.filtration > t) return null;
          const [x1, y1] = projectComplexPoint(ALPHA_POINTS[tr.u]!);
          const [x2, y2] = projectComplexPoint(ALPHA_POINTS[tr.v]!);
          const [x3, y3] = projectComplexPoint(ALPHA_POINTS[tr.w]!);
          return (
            <polygon
              key={`tr${i}`}
              points={`${x1.toFixed(1)},${y1.toFixed(1)} ${x2.toFixed(1)},${y2.toFixed(1)} ${x3.toFixed(1)},${y3.toFixed(1)}`}
              className="tda-ac__triangle"
            />
          );
        })}

        {/* Active alpha complex edges (filtration <= t) */}
        {snap?.edges.map((e, i) => {
          if (e.filtration > t) return null;
          const [x1, y1] = projectComplexPoint(ALPHA_POINTS[e.u]!);
          const [x2, y2] = projectComplexPoint(ALPHA_POINTS[e.v]!);
          return (
            <line
              key={`e${i}`}
              x1={x1}
              y1={y1}
              x2={x2}
              y2={y2}
              className="tda-ac__edge"
            />
          );
        })}
      </g>

      {/* Points: active vertices, pending vertices, hidden vertices, and highlight ring on the weighted point */}
      {ALPHA_POINTS.map((p, i) => {
        const isHidden = hiddenSet.has(i);
        const birth = snap ? snap.vertexBirth[i] : 0;
        const active = !isHidden && birth !== null && birth !== undefined && birth <= t;
        const cls = isHidden
          ? "tda-ac__vertex--hidden"
          : active
            ? "tda-ac__vertex"
            : "tda-ac__vertex--pending";
        const [cx, cy] = projectComplexPoint(p);
        return (
          <g key={`p${i}`}>
            {i === WEIGHTED_INDEX ? (
              <circle cx={cx} cy={cy} r={7} className="tda-ac__weighted-ring" />
            ) : null}
            <circle cx={cx} cy={cy} r={isHidden ? 3.5 : 3.2} className={cls} />
          </g>
        );
      })}
    </svg>
  );
}

function DiagramPanel({ snap, t, w }: { snap: AlphaSnapshot | null; t: number; w: number }) {
  const pairs = snap?.pairs ?? [];
  const finiteDeaths = pairs.filter((p) => p.death !== Infinity).map((p) => p.death);
  const maxFinite = finiteDeaths.length > 0 ? Math.max(...finiteDeaths) : T_MAX;
  const { lo, hi, ticks } = diagramAxis(w, maxFinite);
  const inf = hi + (hi - lo) * 0.13;
  const x = scale(lo, hi, PAD_D.l, W - PAD_D.r);
  const y = scale(lo, inf, H - PAD_D.b, PAD_D.t);

  const clampedT = Math.min(Math.max(t, lo), hi);
  const h0Count = pairs.filter((p) => p.dim === 0).length;
  const h1Count = pairs.filter((p) => p.dim === 1).length;

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      className="tda-ac__svg"
      role="img"
      aria-label={STRINGS.diagramSvgAria(h0Count, h1Count, t)}
    >
      {/* Active upper-left quadrant: birth <= t < death */}
      {snap ? (
        <rect
          x={PAD_D.l}
          y={PAD_D.t}
          width={Math.max(0, x(clampedT) - PAD_D.l)}
          height={Math.max(0, y(clampedT) - PAD_D.t)}
          className="tda-ac__active-region"
        />
      ) : null}

      {/* Grid and ticks */}
      {ticks.map((v) => (
        <g key={v}>
          <line x1={PAD_D.l} x2={W - PAD_D.r} y1={y(v)} y2={y(v)} className="tda-ac__grid" />
          <line x1={x(v)} x2={x(v)} y1={PAD_D.t} y2={H - PAD_D.b} className="tda-ac__grid" />
          <text x={PAD_D.l - 6} y={y(v)} className="tda-ac__tick" textAnchor="end" dominantBaseline="middle">
            {fmtTick(v)}
          </text>
          <text x={x(v)} y={H - PAD_D.b + 14} className="tda-ac__tick" textAnchor="middle">
            {fmtTick(v)}
          </text>
        </g>
      ))}

      {/* Essential infinity line and diagonal */}
      <line x1={PAD_D.l} x2={W - PAD_D.r} y1={y(inf)} y2={y(inf)} className="tda-ac__grid" />
      <text x={PAD_D.l - 6} y={y(inf)} className="tda-ac__tick tda-ac__inf" textAnchor="end" dominantBaseline="middle">
        ∞
      </text>
      <line x1={x(lo)} y1={y(lo)} x2={x(hi)} y2={y(hi)} className="tda-ac__diag" />

      {/* Crosshair at t */}
      {snap ? (
        <>
          <line x1={x(clampedT)} x2={x(clampedT)} y1={PAD_D.t} y2={H - PAD_D.b} className="tda-ac__sweep" />
          <line x1={PAD_D.l} x2={W - PAD_D.r} y1={y(clampedT)} y2={y(clampedT)} className="tda-ac__sweep" />
        </>
      ) : (
        <text className="tda-ac__label" textAnchor="middle">
          {STRINGS.diagramPending.map((line, i) => (
            <tspan key={i} x={(PAD_D.l + W - PAD_D.r) / 2} y={(PAD_D.t + H - PAD_D.b) / 2 + (i === 0 ? -7 : 7)}>
              {line}
            </tspan>
          ))}
        </text>
      )}

      {/* Persistence points */}
      {pairs.map((p, idx) => {
        const alive = pairStatus(p, t) === "active";
        return (
          <circle
            key={`${p.dim}-${idx}`}
            cx={x(p.birth)}
            cy={y(p.death === Infinity ? inf : p.death)}
            r={p.dim === 1 ? 4.5 : 3.6}
            className={`tda-ac__dot tda-ac__dot--h${p.dim}`}
            opacity={alive ? 1 : 0.38}
          />
        );
      })}

      <text x={(PAD_D.l + W - PAD_D.r) / 2} y={H - 4} className="tda-ac__label" textAnchor="middle">
        {STRINGS.axisBirth}
      </text>
      <text x={PAD_D.l - 6} y={10} className="tda-ac__label" textAnchor="end">
        {STRINGS.axisDeath}
      </text>
    </svg>
  );
}

function PairsTable({ pairs, w, t }: { pairs: DiagramPair[]; w: number; t: number }) {
  const statusLabel = {
    pending: STRINGS.statusPending,
    active: STRINGS.statusActive,
    destroyed: STRINGS.statusDestroyed,
  } as const;
  const statusOf = (p: DiagramPair) => statusLabel[pairStatus(p, t)];
  return (
    <div className="tda-ac__table-wrap">
      <table>
        <caption>{STRINGS.tableCaption(pairs.length, w, t)}</caption>
        <thead>
          <tr>
            <th scope="col">{STRINGS.colDim}</th>
            <th scope="col">{STRINGS.colBirth}</th>
            <th scope="col">{STRINGS.colDeath}</th>
            <th scope="col">{STRINGS.colPersistence}</th>
            <th scope="col">{STRINGS.colStatus}</th>
          </tr>
        </thead>
        <tbody>
          {pairs.map((p, i) => (
            <tr key={`${p.dim}-${i}`}>
              <th scope="row">H{p.dim}</th>
              <td className="num">{fmt(p.birth, 4)}</td>
              <td className="num">{fmt(p.death, 4)}</td>
              <td className="num">{p.death === Infinity ? "∞" : fmt(p.death - p.birth, 4)}</td>
              <td>{statusOf(p)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

export function AlphaComplexExample() {
  const clipId = useId();
  const figure = useRef<HTMLElement>(null);
  const tdaRef = useRef<TdaModule | null>(null);
  const diagramRef = useRef<{ pairs: Float64Array[]; scale: string; coeff: number } | null>(null);
  const rafCompute = useRef(0);
  const rafPlay = useRef(0);

  const [t, setT] = useState(DEFAULT_T);
  const [w, setW] = useState(DEFAULT_W);
  const [playing, setPlaying] = useState(false);
  const [snap, setSnap] = useState<AlphaSnapshot | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({ status: "idle" });
  const [collapsed, setCollapsed] = useState(false);
  const wRef = useRef(w);
  wRef.current = w;

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  const tMin = -w;

  // Sweep t smoothly only when the user explicitly activates Play (never autoplays).
  useEffect(() => {
    if (!playing) return;
    let last = performance.now();
    const step = (now: number) => {
      // The first frame's timestamp can precede the effect's performance.now(): never step backwards.
      const dt = Math.max(0, (now - last) / 1000);
      last = now;
      const lo = -wRef.current;
      const span = T_MAX - lo;
      setT((cur) => {
        const next = cur + dt * (span / 7);
        if (next >= T_MAX) {
          setPlaying(false);
          return T_MAX;
        }
        return next;
      });
      rafPlay.current = requestAnimationFrame(step);
    };
    rafPlay.current = requestAnimationFrame(step);
    return () => cancelAnimationFrame(rafPlay.current);
  }, [playing]);

  function evaluate(tda: TdaModule, weight: number) {
    const start = performance.now();
    const cloud = tda.pointCloud(alphaRows());
    const complex = tda.alphaComplex(cloud, { weights: weightsFor(weight) });
    const diagram = tda.persistence(complex);
    const ms = performance.now() - start;
    diagramRef.current = diagram;
    const geom = extractAlphaSimplices(complex, ALPHA_POINTS.length);
    const pairs = extractDiagramPairs(diagram.pairs);
    const next: AlphaSnapshot = {
      ...geom,
      pairs,
      scale: complex.scale,
      ms,
    };
    setSnap(next);
    setRun({
      status: "done",
      text: STRINGS.statusDone(ms, geom.simplexCount, geom.hidden.length, complex.scale),
    });
  }

  async function compute() {
    setRun({ status: "running" });
    try {
      let tda = tdaRef.current;
      if (!tda) {
        tda = await import("@topolab/tda");
        await tda.load();
        tdaRef.current = tda;
      }
      evaluate(tda, wRef.current);
    } catch (e) {
      setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
    }
  }

  // Auto-run only when scrolled into view and not collapsed; manual mode waits for the button.
  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel =
        mode === "auto" && figure.current && !figuresCollapsed() ? whenVisible(figure.current, () => void compute()) : () => {};
    };
    arm(liveMode());
    const off = onLiveMode((mode) => {
      if (!tdaRef.current) arm(mode);
    });
    return () => {
      cancel();
      off();
      cancelAnimationFrame(rafCompute.current);
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  // Recompute when weight changes (only if already loaded), throttled to animation frames.
  useEffect(() => {
    if (!tdaRef.current) return;
    cancelAnimationFrame(rafCompute.current);
    rafCompute.current = requestAnimationFrame(() => {
      if (tdaRef.current) evaluate(tdaRef.current, w);
    });
    return () => cancelAnimationFrame(rafCompute.current);
  }, [w]);

  // Keep t within [−w, T_MAX] when w decreases.
  useEffect(() => {
    if (t < -w) setT(-w);
  }, [w, t]);

  const activeCounts = snap ? countSimplicesAt(snap, t) : null;
  const betti =
    tdaRef.current && diagramRef.current
      ? Array.from(tdaRef.current.bettiNumbers(diagramRef.current as Parameters<TdaModule["bettiNumbers"]>[0], t))
      : null;
  const mainH1 = snap?.pairs.find((p) => p.dim === 1) ?? null;

  return (
    <figure className="tda-ac not-content" data-testid="alpha-complex-example" data-collapsed={collapsed} ref={figure}>
      <div className="tda-ac__head">
        <span>
          {STRINGS.headerPrefix} <span className="tda-ac__id">{STRINGS.headerFunction}</span>
        </span>
        <AutoRunSwitch />
        <button
          type="button"
          className="tda-ac__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (!next && !tdaRef.current && liveMode() === "auto") void compute();
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>

      {collapsed ? null : (
        <>
          <div className="tda-ac__panels">
            <div className="tda-ac__panel">
              <p className="tda-ac__title">{STRINGS.complexPanelTitle}</p>
              <ComplexPanel snap={snap} t={t} w={w} clipId={clipId} />
            </div>
            <div className="tda-ac__panel">
              <p className="tda-ac__title">{STRINGS.diagramPanelTitle}</p>
              <DiagramPanel snap={snap} t={t} w={w} />
            </div>
          </div>

          <div className="tda-ac__controls">
            <div className="tda-ac__control-row">
              <button
                type="button"
                className="tda-ac__play"
                aria-label={playing ? STRINGS.pause : STRINGS.play}
                onClick={() => {
                  if (!playing && t >= T_MAX - 1e-6) setT(tMin);
                  setPlaying(!playing);
                }}
              >
                {playing ? (
                  <svg viewBox="0 0 16 16" aria-hidden="true">
                    <path d="M4 3h3v10H4zM9 3h3v10H9z" />
                  </svg>
                ) : (
                  <svg viewBox="0 0 16 16" aria-hidden="true">
                    <path d="M4 2.5l9 5.5-9 5.5z" />
                  </svg>
                )}
              </button>
              <label className="tda-ac__slider">
                <span className="tda-ac__slider-head">
                  <span>{STRINGS.tSliderLabel}</span>
                  <span className="tda-ac__slider-val num">{STRINGS.tSliderValue(t)}</span>
                </span>
                <input
                  type="range"
                  data-testid="alpha-complex-t"
                  min={tMin}
                  max={T_MAX}
                  step={0.005}
                  value={Math.max(t, tMin)}
                  onChange={(e) => {
                    setPlaying(false);
                    setT(Number(e.target.value));
                  }}
                />
              </label>
            </div>

            <div className="tda-ac__control-row">
              <label className="tda-ac__slider">
                <span className="tda-ac__slider-head">
                  <span>{STRINGS.wSliderLabel}</span>
                  <span className="tda-ac__slider-val num">{STRINGS.wSliderValue(w)}</span>
                </span>
                <input
                  type="range"
                  data-testid="alpha-complex-w"
                  min={0}
                  max={W_MAX}
                  step={0.01}
                  value={w}
                  onChange={(e) => setW(Number(e.target.value))}
                />
              </label>
            </div>
          </div>

          {snap && activeCounts && betti ? (
            <ul className="tda-ac__stats" data-testid="alpha-complex-stats" aria-label={STRINGS.statsAria}>
              <li>
                <span className="tda-ac__swatch tda-ac__swatch--h0" aria-hidden="true" />
                <span className="tda-ac__strong num">
                  {STRINGS.simplicesAtT(activeCounts.vertices, activeCounts.edges, activeCounts.triangles, snap.hidden.length)}
                </span>
              </li>
              <li>
                <span className="tda-ac__strong num">{STRINGS.bettiAtT(betti[0] ?? 0, betti[1] ?? 0)}</span>
              </li>
              <li>
                <span className="tda-ac__swatch tda-ac__swatch--h1" aria-hidden="true" />
                <span className="tda-ac__strong num" data-testid="alpha-complex-main-h1">
                  {mainH1 ? STRINGS.mainH1(mainH1.birth, mainH1.death) : STRINGS.noH1}
                </span>
              </li>
            </ul>
          ) : null}

          {snap ? (
            <details className="tda-ac__data" data-testid="alpha-complex-table">
              <summary>{STRINGS.tableSummary}</summary>
              <PairsTable pairs={snap.pairs} w={w} t={t} />
            </details>
          ) : null}

          <figcaption className="tda-ac__caption">{STRINGS.caption}</figcaption>

          <div className="tda-ac__run">
            <button type="button" onClick={() => void compute()} disabled={run.status === "running"}>
              {run.status === "running"
                ? STRINGS.runBusy
                : run.status === "done"
                  ? STRINGS.runAgain
                  : STRINGS.runIdle}
            </button>
            <span role={run.status === "error" ? "alert" : "status"}>{run.text ?? STRINGS.statusIdle}</span>
          </div>
        </>
      )}
    </figure>
  );
}

export default AlphaComplexExample;
