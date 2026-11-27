import { useCallback, useEffect, useId, useRef, useState, useSyncExternalStore } from "react";
import {
  BRUSH_STEP,
  DEFAULT_THRESHOLD,
  GRID_SIZE,
  MAX_VALUE,
  MIN_VALUE,
  defaultImage,
  extractPairs,
  fmtValue,
  greyOpacity,
  groupPairs,
  isPairActive,
  paintPixel,
  vSublevelCells,
  type BrushMode,
  type Construction,
  type PersistencePair,
} from "./cubical-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./cubical-example.css";
import { TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/**
 * Interactive figure for the Cubical complexes guide. The reader paints a 16×16 greyscale image
 * (values 0–9), sweeps the sublevel-set threshold, and switches between the T- and V-constructions.
 * `cubicalPersistence` and `bettiNumbers` run live in the browser via WebAssembly, throttled to
 * animation frames, respecting the site's auto/manual and collapse settings. Theme variables only.
 */

const STRINGS = {
  /** Header bar kicker prefix before the function name. */
  livePrefix: "live:",
  /** Function identifier shown in the header bar. */
  functionId: "cubicalPersistence",
  /** Toggle button label when the figure is expanded. */
  hide: "Hide",
  /** Toggle button label when the figure is collapsed. */
  show: "Show",
  /** Left panel heading above the 16×16 image. */
  imageTitle: "16×16 image & sublevel set",
  /** Right panel heading above the persistence diagram. */
  diagramTitle: "Persistence diagram (H0, H1)",
  /** Accessible label template for the paintable grid SVG. */
  imageAria: (construction: Construction, t: number) =>
    `16 by 16 greyscale image with ${construction}-construction sublevel set at threshold ${t}. Use arrow keys to move the cursor and Space or Enter to paint.`,
  /** Accessible label for the persistence diagram SVG. */
  diagramAria: (construction: Construction, count: number) =>
    `Persistence diagram for ${construction}-construction with ${count} H0 and H1 classes.`,
  /** Placeholder text inside the diagram before the first run in manual mode. */
  diagramIdle: "Press Compute diagram to compute H0 and H1.",
  /** Horizontal axis label of the persistence diagram. */
  axisBirth: "birth",
  /** Vertical axis label of the persistence diagram. */
  axisDeath: "death",
  /** Infinity tick label on the diagram vertical axis. */
  axisInf: "∞",
  /** Group label for the construction toggle buttons. */
  constructionGroup: "Construction",
  /** Button label for T-construction. */
  constructionT: "T (pixels)",
  /** Button label for V-construction. */
  constructionV: "V (vertices)",
  /** Group label for the paint brush buttons. */
  brushGroup: "Brush",
  /** Button label for lowering pixel values (darkening). */
  brushLower: `Lower (−${BRUSH_STEP})`,
  /** Button label for raising pixel values (lightening). */
  brushRaise: `Raise (+${BRUSH_STEP})`,
  /** Button label to restore the initial 16×16 image. */
  reset: "Reset image",
  /** Label for the threshold slider. */
  thresholdLabel: "Sublevel threshold t",
  /** Betti numbers readout prefix. */
  bettiPrefix: (t: number) => `bettiNumbers(diagram, ${t}) =`,
  /** Legend item label for H0 classes. */
  legendH0: "H0 (components)",
  /** Legend item label for H1 classes. */
  legendH1: "H1 (loops)",
  /** Legend hint for highlighted classes at threshold t. */
  legendActive: (t: number) => `Present at t = ${t}: birth ≤ ${t} < death`,
  /** Summary label for the collapsible persistence pairs data table. */
  tableSummary: "Data table",
  /** Screen-reader suffix for the data table summary. */
  tableSummarySr: " of persistence pairs",
  /** Caption for the persistence pairs data table. */
  tableCaption: (construction: Construction, count: number) =>
    `Exact persistence pairs from cubicalPersistence (construction '${construction}', ${count} pairs).`,
  /** Column header for pair index. */
  colIndex: "Pair",
  /** Column header for homology dimension. */
  colDim: "Dimension",
  /** Column header for birth value. */
  colBirth: "Birth",
  /** Column header for death value. */
  colDeath: "Death",
  /** Column header for persistence length. */
  colPersistence: "Persistence",
  /** Figure caption describing the image, T vs V, and painting interaction. */
  caption:
    "Click or drag on the 16×16 grid (values 0–9) to lower or raise pixel values; the diagram updates live. The edge-connected left ring creates an H1 class [1, 9) in both constructions. Pixels on the right diamond touch only at corners. In T-construction, those corners share a vertex, forming one component and creating a second H1 class [2, 8). In V-construction, diagonal vertices have no edge, leaving separate H0 components until value 8 fills the interior.",
  /** Compute button label before the first computation. */
  runIdle: "Compute diagram",
  /** Compute button label while WebAssembly is loading or running. */
  runBusy: "Computing…",
  /** Compute button label after a successful computation. */
  runAgain: "Compute again",
  /** Status message before the first computation. */
  statusIdle: "The first run loads the WebAssembly module (about 0.6 MB gzipped). The browser keeps it across pages.",
  /** Status message after a successful computation. */
  statusDone: (ms: number, construction: Construction, h0Count: number, h1Count: number) =>
    `Computed (${construction}) in ${ms < 1 ? ms.toFixed(2) : ms.toFixed(1)} ms: ${h0Count} H0, ${h1Count} H1.`,
  /** Status prefix when computation fails. */
  statusError: "Computation failed:",
} as const;
type TdaModule = typeof import("@topolab/tda");

const noSubscribe = () => () => {};
function useHydrated(): boolean {
  return useSyncExternalStore(
    noSubscribe,
    () => true,
    () => false,
  );
}

const IMG_W = 320;
const CELL = IMG_W / GRID_SIZE;

const DIAG_W = 340;
const DIAG_H = 300;
const PAD = { l: 38, r: 16, t: 26, b: 36 };

function scale(d0: number, d1: number, r0: number, r1: number) {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}

function ImagePanel({
  values,
  threshold,
  construction,
  brush,
  cursor,
  setCursor,
  onPaintCell,
  onStrokeEnd,
}: {
  values: number[];
  threshold: number;
  construction: Construction;
  brush: BrushMode;
  cursor: { r: number; c: number };
  setCursor: (next: { r: number; c: number }) => void;
  onPaintCell: (r: number, c: number, mode: BrushMode) => void;
  onStrokeEnd: () => void;
}) {
  const svgRef = useRef<SVGSVGElement>(null);
  const dragging = useRef(false);
  const visited = useRef<Set<number>>(new Set());

  const cellFromEvent = (clientX: number, clientY: number): { r: number; c: number } | null => {
    const svg = svgRef.current;
    if (!svg) return null;
    const rect = svg.getBoundingClientRect();
    if (rect.width <= 0 || rect.height <= 0) return null;
    const c = Math.floor(((clientX - rect.left) / rect.width) * GRID_SIZE);
    const r = Math.floor(((clientY - rect.top) / rect.height) * GRID_SIZE);
    if (r < 0 || r >= GRID_SIZE || c < 0 || c >= GRID_SIZE) return null;
    return { r, c };
  };

  const applyAt = (r: number, c: number) => {
    const key = r * GRID_SIZE + c;
    if (visited.current.has(key)) return;
    visited.current.add(key);
    setCursor({ r, c });
    onPaintCell(r, c, brush);
  };

  const vCells = construction === "V" ? vSublevelCells(values, threshold) : null;

  return (
    <svg
      ref={svgRef}
      viewBox={`0 0 ${IMG_W} ${IMG_W}`}
      className="tda-cb__svg tda-cb__grid-svg"
      role="img"
      tabIndex={0}
      aria-label={STRINGS.imageAria(construction, threshold)}
      data-testid="cubical-grid"
      onPointerDown={(e) => {
        if (e.button !== 0 && e.pointerType === "mouse") return;
        e.currentTarget.setPointerCapture(e.pointerId);
        dragging.current = true;
        visited.current.clear();
        const hit = cellFromEvent(e.clientX, e.clientY);
        if (hit) applyAt(hit.r, hit.c);
      }}
      onPointerMove={(e) => {
        if (!dragging.current) return;
        const hit = cellFromEvent(e.clientX, e.clientY);
        if (hit) applyAt(hit.r, hit.c);
      }}
      onPointerUp={() => {
        if (!dragging.current) return;
        dragging.current = false;
        visited.current.clear();
        onStrokeEnd();
      }}
      onPointerCancel={() => {
        dragging.current = false;
        visited.current.clear();
        onStrokeEnd();
      }}
      onKeyDown={(e) => {
        let { r, c } = cursor;
        if (e.key === "ArrowUp") {
          e.preventDefault();
          r = Math.max(0, r - 1);
          setCursor({ r, c });
        } else if (e.key === "ArrowDown") {
          e.preventDefault();
          r = Math.min(GRID_SIZE - 1, r + 1);
          setCursor({ r, c });
        } else if (e.key === "ArrowLeft") {
          e.preventDefault();
          c = Math.max(0, c - 1);
          setCursor({ r, c });
        } else if (e.key === "ArrowRight") {
          e.preventDefault();
          c = Math.min(GRID_SIZE - 1, c + 1);
          setCursor({ r, c });
        } else if (e.key === "Enter") {
          e.preventDefault();
          onPaintCell(r, c, brush);
        } else if (e.key === " ") {
          e.preventDefault();
        } else if (e.key === "-" || e.key === "_") {
          e.preventDefault();
          onPaintCell(r, c, "lower");
        } else if (e.key === "+" || e.key === "=") {
          e.preventDefault();
          onPaintCell(r, c, "raise");
        }
      }}
      onKeyUp={(e) => {
        if (e.key === " ") {
          e.preventDefault();
          onPaintCell(cursor.r, cursor.c, brush);
        }
      }}
    >
      <rect x={0} y={0} width={IMG_W} height={IMG_W} className="tda-cb__canvas-bg" />
      {values.map((v, idx) => {
        const r = Math.floor(idx / GRID_SIZE);
        const c = idx % GRID_SIZE;
        const inSub = v <= threshold;
        return (
          <g key={idx}>
            <rect
              x={c * CELL}
              y={r * CELL}
              width={CELL}
              height={CELL}
              className="tda-cb__pixel"
              fillOpacity={greyOpacity(v)}
            />
            {construction === "T" && inSub ? (
              <rect
                x={c * CELL + 0.5}
                y={r * CELL + 0.5}
                width={CELL - 1}
                height={CELL - 1}
                className="tda-cb__sub-t"
              />
            ) : null}
          </g>
        );
      })}
      {vCells ? (
        <g className="tda-cb__sub-v">
          {vCells.squares.map((sq) => (
            <rect
              key={`s-${sq.r}-${sq.c}`}
              x={(sq.c + 0.5) * CELL}
              y={(sq.r + 0.5) * CELL}
              width={CELL}
              height={CELL}
              className="tda-cb__sub-v-sq"
            />
          ))}
          {vCells.edges.map((ed) => (
            <line
              key={`e-${ed.r1}-${ed.c1}-${ed.r2}-${ed.c2}`}
              x1={(ed.c1 + 0.5) * CELL}
              y1={(ed.r1 + 0.5) * CELL}
              x2={(ed.c2 + 0.5) * CELL}
              y2={(ed.r2 + 0.5) * CELL}
              className="tda-cb__sub-v-edge"
            />
          ))}
          {values.map((v, idx) => {
            if (v > threshold) return null;
            const r = Math.floor(idx / GRID_SIZE);
            const c = idx % GRID_SIZE;
            return (
              <circle
                key={`v-${idx}`}
                cx={(c + 0.5) * CELL}
                cy={(r + 0.5) * CELL}
                r={3.2}
                className="tda-cb__sub-v-vert"
              />
            );
          })}
        </g>
      ) : null}
      <rect
        x={cursor.c * CELL + 1}
        y={cursor.r * CELL + 1}
        width={CELL - 2}
        height={CELL - 2}
        className="tda-cb__cursor"
      />
    </svg>
  );
}

function DiagramPanel({
  pairs,
  threshold,
  construction,
  computed,
}: {
  pairs: PersistencePair[];
  threshold: number;
  construction: Construction;
  computed: boolean;
}) {
  const infVal = MAX_VALUE + 1.3;
  const x = scale(MIN_VALUE, MAX_VALUE, PAD.l, DIAG_W - PAD.r);
  const y = scale(MIN_VALUE, infVal, DIAG_H - PAD.b, PAD.t);
  const ticks = [0, 3, 6, 9];
  const grouped = groupPairs(pairs);
  const tx = x(threshold);
  const ty = y(threshold);

  return (
    <svg
      viewBox={`0 0 ${DIAG_W} ${DIAG_H}`}
      className="tda-cb__svg"
      role="img"
      aria-label={STRINGS.diagramAria(construction, pairs.length)}
      data-testid="cubical-diagram"
    >
      {/* Active quadrant: birth <= t < death */}
      <rect
        x={PAD.l}
        y={PAD.t}
        width={Math.max(0, tx - PAD.l)}
        height={Math.max(0, ty - PAD.t)}
        className="tda-cb__active-quad"
      />
      {ticks.map((v) => (
        <g key={v}>
          <line x1={PAD.l} x2={DIAG_W - PAD.r} y1={y(v)} y2={y(v)} className="tda-cb__grid-line" />
          <line x1={x(v)} x2={x(v)} y1={PAD.t} y2={DIAG_H - PAD.b} className="tda-cb__grid-line" />
          <text x={PAD.l - 7} y={y(v)} className="tda-cb__tick" textAnchor="end" dominantBaseline="middle">
            {v}
          </text>
          <text x={x(v)} y={DIAG_H - PAD.b + 15} className="tda-cb__tick" textAnchor="middle">
            {v}
          </text>
        </g>
      ))}
      <line x1={PAD.l} x2={DIAG_W - PAD.r} y1={y(infVal)} y2={y(infVal)} className="tda-cb__grid-line" />
      <text x={PAD.l - 7} y={y(infVal)} className="tda-cb__tick tda-cb__inf" textAnchor="end" dominantBaseline="middle">
        {STRINGS.axisInf}
      </text>
      <line x1={x(MIN_VALUE)} y1={y(MIN_VALUE)} x2={x(MAX_VALUE)} y2={y(MAX_VALUE)} className="tda-cb__diag" />
      {/* Threshold crosshairs */}
      <line x1={tx} x2={tx} y1={PAD.t} y2={DIAG_H - PAD.b} className="tda-cb__thresh" />
      <line x1={PAD.l} x2={DIAG_W - PAD.r} y1={ty} y2={ty} className="tda-cb__thresh" />

      {!computed ? (
        <text x={(PAD.l + DIAG_W - PAD.r) / 2} y={(PAD.t + DIAG_H - PAD.b) / 2} className="tda-cb__label" textAnchor="middle">
          {STRINGS.diagramIdle}
        </text>
      ) : (
        grouped.map((p) => {
          const cx = x(p.birth);
          const cy = y(p.death === Infinity ? infVal : p.death);
          const active = isPairActive(p, threshold);
          const dimClass = p.dim === 0 ? "tda-cb__pt--h0" : "tda-cb__pt--h1";
          const stateClass = active ? "tda-cb__pt--active" : "tda-cb__pt--inactive";
          const key = `${p.dim}-${p.birth}-${p.death}`;
          return (
            <g key={key} className={`tda-cb__pt ${dimClass} ${stateClass}`}>
              {p.dim === 0 ? (
                <circle cx={cx} cy={cy} r={5.5} />
              ) : (
                <polygon points={`${cx},${cy - 6.5} ${cx + 6.5},${cy} ${cx},${cy + 6.5} ${cx - 6.5},${cy}`} />
              )}
              {p.count > 1 ? (
                <text x={cx + 8} y={cy - 6} className="tda-cb__mult">
                  ×{p.count}
                </text>
              ) : null}
            </g>
          );
        })
      )}

      <text x={(PAD.l + DIAG_W - PAD.r) / 2} y={DIAG_H - 5} className="tda-cb__label" textAnchor="middle">
        {STRINGS.axisBirth}
      </text>
      <text x={PAD.l - 7} y={11} className="tda-cb__label" textAnchor="end">
        {STRINGS.axisDeath}
      </text>
    </svg>
  );
}

export function CubicalExample() {
  const hydrated = useHydrated();
  const thresholdId = useId();
  const tableCaptionId = useId();
  const figureRef = useRef<HTMLElement>(null);
  const tdaRef = useRef<TdaModule | null>(null);
  const diagramRef = useRef<import("@topolab/tda").Diagram | null>(null);
  const rafRef = useRef(0);
  const computedOnce = useRef(false);

  const [values, setValues] = useState<number[]>(() => defaultImage());
  const [construction, setConstruction] = useState<Construction>("T");
  const [brush, setBrush] = useState<BrushMode>("lower");
  const [threshold, setThreshold] = useState<number>(DEFAULT_THRESHOLD);
  const [cursor, setCursor] = useState<{ r: number; c: number }>({ r: 7, c: 12 });
  const [pairs, setPairs] = useState<PersistencePair[]>([]);
  const [betti, setBetti] = useState<number[] | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({ status: "idle" });
  const [collapsed, setCollapsed] = useState(false);

  // Latest values/construction/threshold in refs so rAF-scheduled recomputations always read fresh state.
  const latestRef = useRef({ values, construction, threshold });
  latestRef.current = { values, construction, threshold };

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  const runCompute = useCallback(async (imgValues: number[], mode: Construction, t: number) => {
    setRun((prev) => (prev.status === "done" ? prev : { status: "running" }));
    try {
      let tda = tdaRef.current;
      if (!tda) {
        tda = await import("@topolab/tda");
        await tda.load();
        tdaRef.current = tda;
      }
      const start = performance.now();
      const diagram = tda.cubicalPersistence(
        { values: Float64Array.from(imgValues), shape: [GRID_SIZE, GRID_SIZE] },
        { construction: mode },
      );
      const ms = performance.now() - start;
      diagramRef.current = diagram;
      const b = Array.from(tda.bettiNumbers(diagram, t));
      const extracted = extractPairs(diagram.pairs);
      computedOnce.current = true;
      setPairs(extracted);
      setBetti(b);
      const h0Count = extracted.filter((p) => p.dim === 0).length;
      const h1Count = extracted.filter((p) => p.dim === 1).length;
      setRun({ status: "done", text: STRINGS.statusDone(ms, mode, h0Count, h1Count) });
    } catch (e) {
      setRun({
        status: "error",
        text: `${STRINGS.statusError} ${String(e instanceof Error ? e.message : e)}`,
      });
    }
  }, []);

  const scheduleRecompute = useCallback(() => {
    if (!computedOnce.current) return;
    if (rafRef.current) cancelAnimationFrame(rafRef.current);
    rafRef.current = requestAnimationFrame(() => {
      rafRef.current = 0;
      const { values: v, construction: c, threshold: t } = latestRef.current;
      void runCompute(v, c, t);
    });
  }, [runCompute]);

  useEffect(() => {
    return () => {
      if (rafRef.current) cancelAnimationFrame(rafRef.current);
    };
  }, []);

  // Recompute Betti numbers immediately when threshold moves, reusing the cached diagram.
  useEffect(() => {
    if (!computedOnce.current || !tdaRef.current || !diagramRef.current) return;
    setBetti(Array.from(tdaRef.current.bettiNumbers(diagramRef.current, threshold)));
  }, [threshold]);

  // Auto-run when visible in auto mode, never when collapsed.
  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel =
        mode === "auto" && figureRef.current && !figuresCollapsed()
          ? whenVisible(figureRef.current, () => {
              const cur = latestRef.current;
              void runCompute(cur.values, cur.construction, cur.threshold);
            })
          : () => {};
    };
    arm(liveMode());
    const off = onLiveMode((mode) => {
      if (!computedOnce.current) arm(mode);
    });
    return () => {
      cancel();
      off();
    };
  }, [runCompute]);

  const handlePaintCell = useCallback(
    (r: number, c: number, mode: BrushMode) => {
      setValues((prev) => {
        const next = paintPixel(prev, r, c, mode);
        latestRef.current.values = next;
        scheduleRecompute();
        return next;
      });
    },
    [scheduleRecompute],
  );

  const handleConstructionChange = (next: Construction) => {
    if (next === construction) return;
    setConstruction(next);
    latestRef.current.construction = next;
    scheduleRecompute();
  };

  const handleReset = () => {
    const fresh = defaultImage();
    setValues(fresh);
    setThreshold(DEFAULT_THRESHOLD);
    latestRef.current.values = fresh;
    latestRef.current.threshold = DEFAULT_THRESHOLD;
    scheduleRecompute();
  };

  return (
    <figure className="tda-cb not-content" data-testid="cubical-example" data-collapsed={collapsed} ref={figureRef}>
      <div className="tda-cb__head">
        <span>
          {STRINGS.livePrefix} <span className="tda-cb__id">{STRINGS.functionId}</span>
        </span>
        <button
          type="button"
          className="tda-cb__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (!next && !computedOnce.current && liveMode() === "auto") {
              const cur = latestRef.current;
              void runCompute(cur.values, cur.construction, cur.threshold);
            }
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>

      {collapsed ? null : (
        <>
          <div className="tda-cb__toolbar">
            <div className="tda-cb__group" role="group" aria-label={STRINGS.constructionGroup}>
              <span className="tda-cb__group-label">{STRINGS.constructionGroup}</span>
              <div className="tda-cb__btn-row">
                <button
                  type="button"
                  className="tda-cb__btn"
                  aria-pressed={construction === "T"}
                  data-testid="cubical-mode-t"
                  onClick={() => handleConstructionChange("T")}
                >
                  {STRINGS.constructionT}
                </button>
                <button
                  type="button"
                  className="tda-cb__btn"
                  aria-pressed={construction === "V"}
                  data-testid="cubical-mode-v"
                  onClick={() => handleConstructionChange("V")}
                >
                  {STRINGS.constructionV}
                </button>
              </div>
            </div>

            <div className="tda-cb__group" role="group" aria-label={STRINGS.brushGroup}>
              <span className="tda-cb__group-label">{STRINGS.brushGroup}</span>
              <div className="tda-cb__btn-row">
                <button
                  type="button"
                  className="tda-cb__btn"
                  aria-pressed={brush === "lower"}
                  onClick={() => setBrush("lower")}
                >
                  {STRINGS.brushLower}
                </button>
                <button
                  type="button"
                  className="tda-cb__btn"
                  aria-pressed={brush === "raise"}
                  onClick={() => setBrush("raise")}
                >
                  {STRINGS.brushRaise}
                </button>
                <button type="button" className="tda-cb__btn" onClick={handleReset}>
                  {STRINGS.reset}
                </button>
              </div>
            </div>
          </div>

          <div className="tda-cb__panels">
            <div className="tda-cb__panel">
              <p className="tda-cb__title">{STRINGS.imageTitle}</p>
              <ImagePanel
                values={values}
                threshold={threshold}
                construction={construction}
                brush={brush}
                cursor={cursor}
                setCursor={setCursor}
                onPaintCell={handlePaintCell}
                onStrokeEnd={scheduleRecompute}
              />
            </div>
            <div className="tda-cb__panel">
              <p className="tda-cb__title">{STRINGS.diagramTitle}</p>
              <DiagramPanel
                pairs={pairs}
                threshold={threshold}
                construction={construction}
                computed={run.status === "done"}
              />
            </div>
          </div>

          <div className="tda-cb__controls">
            <label className="tda-cb__slider-label" htmlFor={thresholdId}>
              {STRINGS.thresholdLabel}
            </label>
            <input
              id={thresholdId}
              className="tda-cb__slider"
              type="range"
              min={MIN_VALUE}
              max={MAX_VALUE}
              step={1}
              value={threshold}
              onChange={(e) => setThreshold(Number(e.target.value))}
            />
            <span className="tda-cb__readout">
              t = <span className="num">{threshold}</span> / {MAX_VALUE}
            </span>
          </div>

          <div className="tda-cb__meta">
            <ul className="tda-cb__legend" aria-label={STRINGS.diagramTitle}>
              <li>
                <span className="tda-cb__swatch tda-cb__swatch--h0" aria-hidden="true" />
                <span>{STRINGS.legendH0}</span>
              </li>
              <li>
                <span className="tda-cb__swatch tda-cb__swatch--h1" aria-hidden="true" />
                <span>{STRINGS.legendH1}</span>
              </li>
              <li className="tda-cb__legend-hint">{STRINGS.legendActive(threshold)}</li>
            </ul>
            {betti ? (
              <p className="tda-cb__betti" data-testid="cubical-betti">
                <code>{STRINGS.bettiPrefix(threshold)}</code>{" "}
                <span className="num">[{betti.join(", ")}]</span>
              </p>
            ) : null}
          </div>

          {run.status === "done" ? (
            <details className="tda-cb__data">
              <summary>
                {STRINGS.tableSummary}
                <span className="sr-only">{STRINGS.tableSummarySr}</span>
              </summary>
              <div className="tda-cb__table-wrap" tabIndex={0} role="region" aria-labelledby={tableCaptionId}>
                <table data-testid="cubical-table">
                  <caption id={tableCaptionId}>{STRINGS.tableCaption(construction, pairs.length)}</caption>
                  <thead>
                    <tr>
                      <th scope="col">{STRINGS.colIndex}</th>
                      <th scope="col">{STRINGS.colDim}</th>
                      <th scope="col">{STRINGS.colBirth}</th>
                      <th scope="col">{STRINGS.colDeath}</th>
                      <th scope="col">{STRINGS.colPersistence}</th>
                    </tr>
                  </thead>
                  <tbody>
                    {pairs.map((p, idx) => (
                      <tr key={`${p.dim}-${p.birth}-${p.death}-${idx}`}>
                        <th scope="row">{idx + 1}</th>
                        <td>H{p.dim}</td>
                        <td className="num">{fmtValue(p.birth)}</td>
                        <td className="num">{fmtValue(p.death)}</td>
                        <td className="num">
                          {p.death === Infinity ? STRINGS.axisInf : fmtValue(p.death - p.birth)}
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </details>
          ) : null}

          <figcaption className="tda-cb__caption">{STRINGS.caption}</figcaption>

          <div className="tda-cb__run">
            <button
              type="button"
              onClick={() => void runCompute(values, construction, threshold)}
              disabled={!hydrated || run.status === "running"}
            >
              {run.status === "running" ? STRINGS.runBusy : run.status === "done" ? STRINGS.runAgain : STRINGS.runIdle}
            </button>
            <span role="status">{run.text ?? STRINGS.statusIdle}</span>
          </div>
        </>
      )}
    </figure>
  );
}

export default CubicalExample;
