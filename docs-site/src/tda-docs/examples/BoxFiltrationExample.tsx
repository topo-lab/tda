import { useCallback, useEffect, useId, useRef, useState, useSyncExternalStore } from "react";
import {
  DEFAULT_GROWTH,
  DEFAULT_STEP,
  DEFAULT_STEP_SIZE,
  WORLD_MAX,
  WORLD_MIN,
  activeSimplicesAt,
  clampPoint,
  defaultPoints,
  extractBoxPairs,
  fmtBoxNum,
  gridTicks,
  groupBoxPairs,
  isBoxPairActive,
  scale,
  stepValue,
  type BoxComplexSlice,
  type BoxPair,
} from "./box-filtration-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./box-filtration-example.css";
import { AutoRunSwitch, TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/**
 * Interactive figure for the Box filtration guide. Shows twelve planar points whose axis-aligned
 * boxes grow asymmetrically with the discrete step j, the nerve's edges and triangles at step j,
 * and the persistence diagram (H0, H1) on the grid of multiples of `stepSize`. The reader can
 * sweep step j, vary `growth`, or drag points; `boxFiltrationPersistence` and `bettiNumbers` run
 * live in the browser via WebAssembly, throttled to animation frames. Theme variables only.
 */

const STRINGS = {
  /** Header bar kicker prefix before the function name. */
  livePrefix: "live:",
  /** Function identifier shown in the header bar. */
  functionId: "boxFiltrationPersistence",
  /** Toggle button label when the figure is expanded. */
  hide: "Hide",
  /** Toggle button label when the figure is collapsed. */
  show: "Show",
  /** Left panel heading above the boxes and nerve plot. */
  planeTitle: "Axis-aligned boxes & nerve",
  /** Right panel heading above the persistence diagram. */
  diagramTitle: "Persistence diagram (H0, H1)",
  /** Accessible label for the boxes and nerve SVG. */
  planeAria: (step: number, val: string, edgeCount: number, triCount: number) =>
    `Planar point cloud with axis-aligned boxes and nerve at step ${step} (scale ${val}): ${edgeCount} edges and ${triCount} triangles. Drag a point, or use arrow keys to move the selected point and bracket keys to switch points.`,
  /** Accessible label for the persistence diagram SVG. */
  diagramAria: (count: number, stepSize: number) =>
    `Persistence diagram of the box filtration on multiples of ${stepSize}, with ${count} H0 and H1 classes.`,
  /**
   * Placeholder text inside the diagram before the first computation in manual mode, as two lines:
   * at the diagram's 11-unit mono size one line is wider than the plot.
   */
  diagramIdle: ["Press Compute filtration to compute", "the boxes, nerve, and diagram."],
  /** Horizontal axis label of the persistence diagram. */
  axisBirth: "birth (j · stepSize)",
  /** Vertical axis label of the persistence diagram. */
  axisDeath: "death",
  /** Infinity tick label on the diagram vertical axis. */
  axisInf: "∞",
  /** Accessible label for the play button when stopped. */
  play: "Play step sweep",
  /** Accessible label for the play button when running. */
  pause: "Pause step sweep",
  /** Label for the step slider. */
  stepLabel: "Step j",
  /** Label for the growth aggressiveness slider. */
  growthLabel: "Growth α",
  /** Button label to restore the initial planar points and parameters. */
  reset: "Reset",
  /** Legend label for H0 classes. */
  legendH0: "H0 (components)",
  /** Legend label for H1 classes. */
  legendH1: "H1 (loops)",
  /** Legend label for active nerve simplices at the current step. */
  legendNerve: (edges: number, tris: number) => `Nerve: ${edges} edges, ${tris} triangles`,
  /** Betti numbers readout for H0 and H1 at the current step. */
  bettiReadout: (val: string, b0: number, b1: number) => `At scale ${val}: β0 = ${b0}, β1 = ${b1}`,
  /** Summary label for the collapsible persistence pairs data table. */
  tableSummary: "Data table",
  /** Screen-reader suffix for the data table summary. */
  tableSummarySr: " of box filtration pairs",
  /** Caption for the persistence pairs table, stating the rounding applied. */
  tableCaption: (count: number, stepSize: number, growth: number, numSteps: number) =>
    `Persistence pairs (H0, H1) from boxFiltrationPersistence (stepSize = ${stepSize}, growth = ${growth.toFixed(2)}, numSteps = ${numSteps}; ${count} pairs). Values rounded to three decimal places.`,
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
  /** Figure caption explaining asymmetric box growth, the Helly nerve, and discrete steps. */
  caption:
    "Axis-aligned boxes on twelve planar points with stepSize = 0.1. At step j, each box expands asymmetrically inside its ℓ∞ ball of radius j · stepSize, adding edges and triangles to the nerve. Drag any point to reshape the cover, or vary growth α from 0 (no growth) through 0.5 (adaptive rectangles) to 1 (ℓ∞ squares). Classes are created and destroyed at grid steps, so all birth and death values are multiples of stepSize.",
  /** Compute button label before the first computation. */
  runIdle: "Compute filtration",
  /** Compute button label while running. */
  runBusy: "Computing…",
  /** Compute button label after a successful computation. */
  runAgain: "Compute again",
  /** Status message before the first computation. */
  statusIdle: "The first run loads the WebAssembly module (about 0.8 MB gzipped). The browser keeps it across pages.",
  /** Status message after a successful computation. */
  statusDone: (ms: number, numSteps: number, numEdges: number, capHits: number) =>
    `Computed in ${ms < 1 ? ms.toFixed(2) : ms.toFixed(1)} ms: ${numSteps} steps, ${numEdges} edges, ${capHits} cap hits.`,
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

const PLANE_W = 320;
const PLANE_PAD = 1;

const DIAG_W = 340;
const DIAG_H = 300;
const PAD = { l: 44, r: 16, t: 26, b: 38 };

function PlanePanel({
  points,
  complex,
  step,
  selected,
  setSelected,
  onMovePoint,
  clipId,
}: {
  points: [number, number][];
  complex: BoxComplexSlice | null;
  step: number;
  selected: number;
  setSelected: (idx: number) => void;
  onMovePoint: (idx: number, x: number, y: number) => void;
  clipId: string;
}) {
  const svgRef = useRef<SVGSVGElement>(null);
  const draggingIdx = useRef<number | null>(null);

  const sx = scale(WORLD_MIN, WORLD_MAX, PLANE_PAD, PLANE_W - PLANE_PAD);
  const sy = scale(WORLD_MIN, WORLD_MAX, PLANE_W - PLANE_PAD, PLANE_PAD);
  const invX = scale(PLANE_PAD, PLANE_W - PLANE_PAD, WORLD_MIN, WORLD_MAX);
  const invY = scale(PLANE_W - PLANE_PAD, PLANE_PAD, WORLD_MIN, WORLD_MAX);

  const worldFromEvent = (clientX: number, clientY: number): [number, number] | null => {
    const svg = svgRef.current;
    if (!svg) return null;
    const rect = svg.getBoundingClientRect();
    if (rect.width <= 0 || rect.height <= 0) return null;
    const px = ((clientX - rect.left) / rect.width) * PLANE_W;
    const py = ((clientY - rect.top) / rect.height) * PLANE_W;
    return [invX(px), invY(py)];
  };

  const clampedStep = complex ? Math.min(step, complex.numSteps) : 0;
  const boxesAtStep = complex?.boxes[clampedStep] ?? [];
  const { edges, triangles } = complex ? activeSimplicesAt(complex, clampedStep) : { edges: [], triangles: [] };
  const valStr = fmtBoxNum(stepValue(clampedStep, complex?.stepSize ?? DEFAULT_STEP_SIZE));

  return (
    <svg
      ref={svgRef}
      viewBox={`0 0 ${PLANE_W} ${PLANE_W}`}
      className="tda-bx__svg tda-bx__plane"
      role="img"
      tabIndex={0}
      aria-label={STRINGS.planeAria(clampedStep, valStr, edges.length, triangles.length)}
      data-testid="box-plane"
      onPointerMove={(e) => {
        if (draggingIdx.current === null) return;
        const pos = worldFromEvent(e.clientX, e.clientY);
        if (pos) onMovePoint(draggingIdx.current, pos[0], pos[1]);
      }}
      onPointerUp={() => {
        draggingIdx.current = null;
      }}
      onPointerCancel={() => {
        draggingIdx.current = null;
      }}
      onKeyDown={(e) => {
        const pt = points[selected];
        if (!pt) return;
        const delta = 0.06;
        if (e.key === "ArrowUp") {
          e.preventDefault();
          onMovePoint(selected, pt[0], pt[1] + delta);
        } else if (e.key === "ArrowDown") {
          e.preventDefault();
          onMovePoint(selected, pt[0], pt[1] - delta);
        } else if (e.key === "ArrowLeft") {
          e.preventDefault();
          onMovePoint(selected, pt[0] - delta, pt[1]);
        } else if (e.key === "ArrowRight") {
          e.preventDefault();
          onMovePoint(selected, pt[0] + delta, pt[1]);
        } else if (e.key === "]" || e.key === "n") {
          e.preventDefault();
          setSelected((selected + 1) % points.length);
        } else if (e.key === "[" || e.key === "p") {
          e.preventDefault();
          setSelected((selected + points.length - 1) % points.length);
        }
      }}
    >
      <defs>
        <clipPath id={clipId}>
          <rect x={PLANE_PAD} y={PLANE_PAD} width={PLANE_W - 2 * PLANE_PAD} height={PLANE_W - 2 * PLANE_PAD} />
        </clipPath>
      </defs>

      <rect
        x={PLANE_PAD}
        y={PLANE_PAD}
        width={PLANE_W - 2 * PLANE_PAD}
        height={PLANE_W - 2 * PLANE_PAD}
        className="tda-bx__plane-bg"
      />
      <line x1={PLANE_PAD} x2={PLANE_W - PLANE_PAD} y1={sy(0)} y2={sy(0)} className="tda-bx__axis-line" />
      <line x1={sx(0)} x2={sx(0)} y1={PLANE_PAD} y2={PLANE_W - PLANE_PAD} className="tda-bx__axis-line" />

      <g clipPath={`url(#${clipId})`}>
        {/* Axis-aligned boxes at step j */}
        {boxesAtStep.map((b, i) => {
          const x0 = sx(b.lower[0]!);
          const x1 = sx(b.upper[0]!);
          const y0 = sy(b.upper[1]!);
          const y1 = sy(b.lower[1]!);
          const w = Math.max(0, x1 - x0);
          const h = Math.max(0, y1 - y0);
          if (w < 0.5 && h < 0.5) return null;
          return <rect key={`box-${i}`} x={x0} y={y0} width={w} height={h} className="tda-bx__box" />;
        })}

        {/* Nerve triangles (2-simplices) */}
        {triangles.map(([a, b, c], idx) => {
          const pa = points[a]!;
          const pb = points[b]!;
          const pc = points[c]!;
          return (
            <polygon
              key={`tri-${idx}`}
              points={`${sx(pa[0]).toFixed(1)},${sy(pa[1]).toFixed(1)} ${sx(pb[0]).toFixed(1)},${sy(pb[1]).toFixed(1)} ${sx(pc[0]).toFixed(1)},${sy(pc[1]).toFixed(1)}`}
              className="tda-bx__tri"
            />
          );
        })}

        {/* Nerve edges (1-simplices) */}
        {edges.map(([a, b], idx) => {
          const pa = points[a]!;
          const pb = points[b]!;
          return (
            <line
              key={`edge-${idx}`}
              x1={sx(pa[0])}
              y1={sy(pa[1])}
              x2={sx(pb[0])}
              y2={sy(pb[1])}
              className="tda-bx__edge"
            />
          );
        })}
      </g>

      {/* Planar points with generous drag hit targets */}
      {points.map((p, i) => {
        const cx = sx(p[0]);
        const cy = sy(p[1]);
        const isSel = i === selected;
        return (
          <g
            key={`pt-${i}`}
            className="tda-bx__pt-handle"
            onPointerDown={(e) => {
              if (e.button !== 0 && e.pointerType === "mouse") return;
              e.stopPropagation();
              svgRef.current?.setPointerCapture(e.pointerId);
              draggingIdx.current = i;
              setSelected(i);
            }}
          >
            <circle cx={cx} cy={cy} r={14} className="tda-bx__pt-hit" />
            {isSel ? <circle cx={cx} cy={cy} r={7} className="tda-bx__pt-sel" /> : null}
            <circle cx={cx} cy={cy} r={4} className="tda-bx__pt-dot" />
          </g>
        );
      })}
    </svg>
  );
}

function DiagramPanel({
  pairs,
  complex,
  step,
  computed,
}: {
  pairs: BoxPair[];
  complex: BoxComplexSlice | null;
  step: number;
  computed: boolean;
}) {
  const stepSize = complex?.stepSize ?? DEFAULT_STEP_SIZE;
  const numSteps = Math.max(1, complex?.numSteps ?? 19);
  const maxVal = stepValue(numSteps, stepSize);
  const infVal = maxVal * 1.15;
  const curVal = stepValue(Math.min(step, numSteps), stepSize);

  const x = scale(0, maxVal, PAD.l, DIAG_W - PAD.r);
  const y = scale(0, infVal, DIAG_H - PAD.b, PAD.t);
  const ticks = gridTicks(numSteps, stepSize);
  const grouped = groupBoxPairs(pairs);
  const tx = x(curVal);
  const ty = y(curVal);

  return (
    <svg
      viewBox={`0 0 ${DIAG_W} ${DIAG_H}`}
      className="tda-bx__svg"
      role="img"
      aria-label={STRINGS.diagramAria(pairs.length, stepSize)}
      data-testid="box-diagram"
    >
      {/* Active quadrant: birth <= scale < death */}
      <rect
        x={PAD.l}
        y={PAD.t}
        width={Math.max(0, tx - PAD.l)}
        height={Math.max(0, ty - PAD.t)}
        className="tda-bx__active-quad"
      />
      {/* Faint step gridlines showing values live on multiples of stepSize */}
      {ticks.map((v) => (
        <g key={v}>
          <line x1={PAD.l} x2={DIAG_W - PAD.r} y1={y(v)} y2={y(v)} className="tda-bx__grid-line" />
          <line x1={x(v)} x2={x(v)} y1={PAD.t} y2={DIAG_H - PAD.b} className="tda-bx__grid-line" />
          <text x={PAD.l - 7} y={y(v)} className="tda-bx__tick" textAnchor="end" dominantBaseline="middle">
            {fmtBoxNum(v)}
          </text>
          <text x={x(v)} y={DIAG_H - PAD.b + 15} className="tda-bx__tick" textAnchor="middle">
            {fmtBoxNum(v)}
          </text>
        </g>
      ))}
      <line x1={PAD.l} x2={DIAG_W - PAD.r} y1={y(infVal)} y2={y(infVal)} className="tda-bx__grid-line" />
      <text x={PAD.l - 7} y={y(infVal)} className="tda-bx__tick tda-bx__inf" textAnchor="end" dominantBaseline="middle">
        {STRINGS.axisInf}
      </text>
      <line x1={x(0)} y1={y(0)} x2={x(maxVal)} y2={y(maxVal)} className="tda-bx__diag" />

      {/* Current scale crosshairs */}
      <line x1={tx} x2={tx} y1={PAD.t} y2={DIAG_H - PAD.b} className="tda-bx__thresh" />
      <line x1={PAD.l} x2={DIAG_W - PAD.r} y1={ty} y2={ty} className="tda-bx__thresh" />

      {!computed ? (
        <text className="tda-bx__label" textAnchor="middle">
          {STRINGS.diagramIdle.map((line, i) => (
            <tspan key={i} x={(PAD.l + DIAG_W - PAD.r) / 2} y={(PAD.t + DIAG_H - PAD.b) / 2 + (i === 0 ? -7 : 7)}>
              {line}
            </tspan>
          ))}
        </text>
      ) : (
        grouped.map((p) => {
          const cx = x(p.birth);
          const cy = y(p.death === Infinity ? infVal : p.death);
          const active = isBoxPairActive(p, curVal);
          const dimClass = p.dim === 0 ? "tda-bx__dpt--h0" : "tda-bx__dpt--h1";
          const stateClass = active ? "tda-bx__dpt--active" : "tda-bx__dpt--inactive";
          const key = `${p.dim}-${p.birth.toFixed(6)}-${p.death === Infinity ? "inf" : p.death.toFixed(6)}`;
          return (
            <g key={key} className={`tda-bx__dpt ${dimClass} ${stateClass}`}>
              {p.dim === 0 ? (
                <circle cx={cx} cy={cy} r={5.5} />
              ) : (
                <polygon points={`${cx},${cy - 6.5} ${cx + 6.5},${cy} ${cx},${cy + 6.5} ${cx - 6.5},${cy}`} />
              )}
              {p.count > 1 ? (
                <text x={cx + 8} y={cy - 6} className="tda-bx__mult">
                  ×{p.count}
                </text>
              ) : null}
            </g>
          );
        })
      )}

      <text x={(PAD.l + DIAG_W - PAD.r) / 2} y={DIAG_H - 5} className="tda-bx__label" textAnchor="middle">
        {STRINGS.axisBirth}
      </text>
      <text x={PAD.l - 7} y={11} className="tda-bx__label" textAnchor="end">
        {STRINGS.axisDeath}
      </text>
    </svg>
  );
}

export function BoxFiltrationExample() {
  const hydrated = useHydrated();
  const stepId = useId();
  const growthId = useId();
  const clipId = useId();
  const tableCaptionId = useId();
  const figureRef = useRef<HTMLElement>(null);
  const tdaRef = useRef<TdaModule | null>(null);
  const diagramRef = useRef<import("@topolab/tda").Diagram | null>(null);
  const rafRef = useRef(0);
  const computedOnce = useRef(false);

  const [points, setPoints] = useState<[number, number][]>(() => defaultPoints());
  const [growth, setGrowth] = useState<number>(DEFAULT_GROWTH);
  const [step, setStep] = useState<number>(DEFAULT_STEP);
  const [selected, setSelected] = useState<number>(0);
  const [playing, setPlaying] = useState<boolean>(false);
  const [complex, setComplex] = useState<BoxComplexSlice | null>(null);
  const [pairs, setPairs] = useState<BoxPair[]>([]);
  const [betti, setBetti] = useState<[number, number] | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({ status: "idle" });
  const [collapsed, setCollapsed] = useState<boolean>(false);

  const latestRef = useRef({ points, growth, step });
  latestRef.current = { points, growth, step };

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  const runCompute = useCallback(async (pts: [number, number][], g: number, curStep: number) => {
    setRun((prev) => (prev.status === "done" ? prev : { status: "running" }));
    try {
      let tda = tdaRef.current;
      if (!tda) {
        tda = await import("@topolab/tda");
        await tda.load();
        tdaRef.current = tda;
      }
      const start = performance.now();
      const res = tda.boxFiltrationPersistence(tda.pointCloud(pts), {
        stepSize: DEFAULT_STEP_SIZE,
        growth: g,
        maxSimplexDim: 2,
        boxes: true,
        complex: true,
      });
      const ms = performance.now() - start;
      const boxComplex = res.complex!;
      const clampedStep = Math.min(curStep, boxComplex.numSteps);
      const val = stepValue(clampedStep, boxComplex.stepSize);
      const b = tda.bettiNumbers(res, val);

      diagramRef.current = res;
      computedOnce.current = true;
      setComplex({
        vertices: boxComplex.vertices,
        offsets: boxComplex.offsets,
        filtrations: boxComplex.filtrations,
        numSteps: boxComplex.numSteps,
        stepSize: boxComplex.stepSize,
        growth: boxComplex.growth,
        maxBirthStep: boxComplex.maxBirthStep,
        numEdges: boxComplex.numEdges,
        boxes: boxComplex.boxes ?? [],
        iterationCapHits: boxComplex.diagnostics.iterationCapHits,
      });
      setPairs(extractBoxPairs(res.pairs));
      setBetti([b[0] ?? 0, b[1] ?? 0]);
      if (clampedStep !== curStep) setStep(clampedStep);
      setRun({
        status: "done",
        text: STRINGS.statusDone(ms, boxComplex.numSteps, boxComplex.numEdges, boxComplex.diagnostics.iterationCapHits),
      });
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
      const cur = latestRef.current;
      void runCompute(cur.points, cur.growth, cur.step);
    });
  }, [runCompute]);

  useEffect(() => {
    return () => {
      if (rafRef.current) cancelAnimationFrame(rafRef.current);
    };
  }, []);

  // Recompute Betti numbers immediately when step changes, reusing the cached diagram.
  useEffect(() => {
    if (!computedOnce.current || !tdaRef.current || !diagramRef.current || !complex) return;
    const clamped = Math.min(step, complex.numSteps);
    const b = tdaRef.current.bettiNumbers(diagramRef.current, stepValue(clamped, complex.stepSize));
    setBetti([b[0] ?? 0, b[1] ?? 0]);
  }, [step, complex]);

  // Step playback (only when the reader clicks Play; never autoplays).
  useEffect(() => {
    if (!playing || !complex) return;
    const maxStep = complex.numSteps;
    const id = window.setInterval(() => {
      setStep((cur) => {
        if (cur >= maxStep) {
          setPlaying(false);
          return maxStep;
        }
        return cur + 1;
      });
    }, 360);
    return () => window.clearInterval(id);
  }, [playing, complex]);

  // Auto-run when scrolled into view in auto mode, never when collapsed.
  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel =
        mode === "auto" && figureRef.current && !figuresCollapsed()
          ? whenVisible(figureRef.current, () => {
              const cur = latestRef.current;
              void runCompute(cur.points, cur.growth, cur.step);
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

  const handleMovePoint = useCallback(
    (idx: number, x: number, y: number) => {
      const clamped = clampPoint(x, y);
      setPoints((prev) => {
        const next = prev.map((p, i) => (i === idx ? clamped : p));
        latestRef.current.points = next;
        scheduleRecompute();
        return next;
      });
    },
    [scheduleRecompute],
  );

  const handleGrowthChange = (next: number) => {
    setGrowth(next);
    latestRef.current.growth = next;
    scheduleRecompute();
  };

  const handleReset = () => {
    setPlaying(false);
    const fresh = defaultPoints();
    setPoints(fresh);
    setGrowth(DEFAULT_GROWTH);
    setStep(DEFAULT_STEP);
    latestRef.current = { points: fresh, growth: DEFAULT_GROWTH, step: DEFAULT_STEP };
    scheduleRecompute();
  };

  const numSteps = complex?.numSteps ?? 19;
  const clampedStep = Math.min(step, numSteps);
  const currentScaleStr = fmtBoxNum(stepValue(clampedStep, complex?.stepSize ?? DEFAULT_STEP_SIZE));
  const { edges, triangles } = complex ? activeSimplicesAt(complex, clampedStep) : { edges: [], triangles: [] };

  return (
    <figure className="tda-bx not-content" data-testid="box-filtration-example" data-collapsed={collapsed} ref={figureRef}>
      <div className="tda-bx__head">
        <span>
          {STRINGS.livePrefix} <span className="tda-bx__id">{STRINGS.functionId}</span>
        </span>
        <AutoRunSwitch />
        <button
          type="button"
          className="tda-bx__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (next) setPlaying(false);
            if (!next && !computedOnce.current && liveMode() === "auto") {
              const cur = latestRef.current;
              void runCompute(cur.points, cur.growth, cur.step);
            }
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>

      {collapsed ? null : (
        <>
          <div className="tda-bx__panels">
            <div className="tda-bx__panel">
              <p className="tda-bx__title">{STRINGS.planeTitle}</p>
              <PlanePanel
                points={points}
                complex={complex}
                step={clampedStep}
                selected={selected}
                setSelected={setSelected}
                onMovePoint={handleMovePoint}
                clipId={clipId}
              />
            </div>
            <div className="tda-bx__panel">
              <p className="tda-bx__title">{STRINGS.diagramTitle}</p>
              <DiagramPanel
                pairs={pairs}
                complex={complex}
                step={clampedStep}
                computed={run.status === "done"}
              />
            </div>
          </div>

          <div className="tda-bx__controls">
            <button
              type="button"
              className="tda-bx__play"
              aria-label={playing ? STRINGS.pause : STRINGS.play}
              disabled={!complex}
              onClick={() => {
                if (!playing && clampedStep >= numSteps) setStep(0);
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
            <label className="tda-bx__slider-label" htmlFor={stepId}>
              {STRINGS.stepLabel}
            </label>
            <input
              id={stepId}
              className="tda-bx__slider"
              type="range"
              min={0}
              max={numSteps}
              step={1}
              value={clampedStep}
              data-testid="box-step-slider"
              onChange={(e) => {
                setPlaying(false);
                setStep(Number(e.target.value));
              }}
            />
            <span className="tda-bx__readout" data-testid="box-step-readout">
              j = <span className="num">{clampedStep}</span> (t = <span className="num">{currentScaleStr}</span>)
            </span>
          </div>

          <div className="tda-bx__controls tda-bx__controls--secondary">
            <label className="tda-bx__slider-label" htmlFor={growthId}>
              {STRINGS.growthLabel}
            </label>
            <input
              id={growthId}
              className="tda-bx__slider"
              type="range"
              min={0}
              max={1}
              step={0.05}
              value={growth}
              data-testid="box-growth-slider"
              onChange={(e) => handleGrowthChange(Number(e.target.value))}
            />
            <span className="tda-bx__readout" data-testid="box-growth-readout">
              α = <span className="num">{growth.toFixed(2)}</span>
            </span>
            <button type="button" className="tda-bx__btn" onClick={handleReset}>
              {STRINGS.reset}
            </button>
          </div>

          <div className="tda-bx__meta">
            <ul className="tda-bx__legend" aria-label={STRINGS.diagramTitle}>
              <li>
                <span className="tda-bx__swatch tda-bx__swatch--h0" aria-hidden="true" />
                <span>{STRINGS.legendH0}</span>
              </li>
              <li>
                <span className="tda-bx__swatch tda-bx__swatch--h1" aria-hidden="true" />
                <span>{STRINGS.legendH1}</span>
              </li>
              {complex ? <li>{STRINGS.legendNerve(edges.length, triangles.length)}</li> : null}
            </ul>
            {betti ? (
              <p className="tda-bx__betti" data-testid="box-betti">
                <span className="num">{STRINGS.bettiReadout(currentScaleStr, betti[0], betti[1])}</span>
              </p>
            ) : null}
          </div>

          {run.status === "done" && complex ? (
            <details className="tda-bx__data">
              <summary>
                {STRINGS.tableSummary}
                <span className="sr-only">{STRINGS.tableSummarySr}</span>
              </summary>
              <div className="tda-bx__table-wrap" tabIndex={0} role="region" aria-labelledby={tableCaptionId}>
                <table data-testid="box-table">
                  <caption id={tableCaptionId}>
                    {STRINGS.tableCaption(pairs.length, complex.stepSize, complex.growth, complex.numSteps)}
                  </caption>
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
                      <tr key={`${p.dim}-${idx}`}>
                        <th scope="row">{idx + 1}</th>
                        <td>H{p.dim}</td>
                        <td className="num">{fmtBoxNum(p.birth)}</td>
                        <td className="num">{fmtBoxNum(p.death)}</td>
                        <td className="num">
                          {p.death === Infinity ? STRINGS.axisInf : fmtBoxNum(p.death - p.birth)}
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </details>
          ) : null}

          <figcaption className="tda-bx__caption">{STRINGS.caption}</figcaption>

          <div className="tda-bx__run">
            <button
              type="button"
              onClick={() => void runCompute(points, growth, step)}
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

export default BoxFiltrationExample;
