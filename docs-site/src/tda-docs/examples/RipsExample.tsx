import { useCallback, useEffect, useId, useRef, useState, useSyncExternalStore } from "react";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import {
  DOMAIN_HALF,
  INITIAL_SCALE,
  barsOf,
  clampCoord,
  extractSimplices,
  fmt,
  fmtTick,
  initialPoints,
  longestH1PairIndex,
  niceTicks,
  sampleNoisyCircle,
  scaleMaxFor,
  type Bar,
  type Point2D,
  type RepData,
  type RepKind,
  type RipsEdge,
  type RipsTriangle,
} from "./rips-example";
import "./rips-example.css";
import { AutoRunSwitch, TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/** All user-visible copy for the Rips complex figure, grouped for editing. */
const STRINGS = {
  /** Header kicker prefix before the package function names. */
  livePrefix: "live:",
  /** Package function names shown in the header bar. */
  liveId: "ripsComplex, ripsPersistence",
  /** Header button label when the figure is open. */
  hideButton: "Hide",
  /** Header button label when the figure is collapsed. */
  showButton: "Show",
  /** Title above the left panel (simplicial complex). */
  complexTitle: "Vietoris–Rips complex",
  /** Short interaction hint beside the complex title. */
  dragHint: "drag points",
  /** Title above the right panel (persistence barcode). */
  barcodeTitle: "Persistence barcode (H0, H1)",
  /** Placeholder text inside the barcode panel before WebAssembly runs. */
  barcodePlaceholder: "Press Compute to draw the barcode.",
  /** Horizontal axis label of the persistence barcode. */
  barcodeAxisLabel: "edge length",
  /** Dimension labels on the barcode. */
  dimLabel: (dim: number) => `H${dim}`,
  /** Accessible name of the complex SVG. */
  cloudAriaLabel: (
    pointCount: number,
    scaleText: string,
    edgeCount: number,
    triCount: number,
    repSummary: string,
  ) =>
    `Vietoris–Rips complex on ${pointCount} points at edge length ${scaleText}, with ${edgeCount} edges and ${triCount} triangles. ${repSummary}`,
  /** Accessible fragment describing the highlighted H1 representative. */
  repSummaryActive: (kind: RepKind, edgeCount: number, birth: string, death: string) =>
    `Highlighted H1 representative ${kind === "cycles" ? "cycle" : "cocycle"} (${edgeCount} edges) for bar [${birth}, ${death}).`,
  /** Accessible fragment when no H1 class exists. */
  repSummaryNone: "No H1 classes in this point cloud.",
  /** Accessible fragment before the first computation. */
  repSummaryIdle: "Not yet computed.",
  /** Accessible name of the barcode SVG. */
  barcodeAriaLabel: (h0Count: number, h1Count: number, scaleText: string) =>
    `Persistence barcode with ${h0Count} H0 bars and ${h1Count} H1 bars, edge-length cursor at ${scaleText}.`,
  /** Accessible name of the Play button (sweeping edge length). */
  playLabel: "Play edge-length sweep",
  /** Accessible name of the Pause button. */
  pauseLabel: "Pause edge-length sweep",
  /** Visible label of the edge-length slider. */
  sliderLabel: "Edge length",
  /** Numeric readout of edge length and corresponding ball radius (half the edge length). */
  scaleValue: (s: string) => `s = ${s}`,
  /** Parenthetical ball-radius note next to the edge length. */
  ballRadiusNote: (r: string) => `(radius ${r})`,
  /** Button that draws a fresh 20-point noisy circle. */
  newSampleButton: "New sample",
  /** Button that restores the initial 20-point circle and edge length. */
  resetButton: "Reset",
  /** Label before the Cycle / Cocycle toggle buttons. */
  repGroupLabel: "H1 representative:",
  /** Accessible name for the Cycle / Cocycle button group. */
  repGroupAriaLabel: "H1 representative kind",
  /** Toggle button for homology representative cycles. */
  cyclesButton: "Cycle",
  /** Toggle button for cohomology representative cocycles. */
  cocyclesButton: "Cocycle",
  /** Betti-0 readout label. */
  betti0: (n: number) => `β₀ = ${n}`,
  /** Betti-1 readout label. */
  betti1: (n: number) => `β₁ = ${n}`,
  /** Simplex counts at the current edge length. */
  simplexCounts: (edges: number, tris: number) =>
    `${edges} ${edges === 1 ? "edge" : "edges"} · ${tris} ${tris === 1 ? "triangle" : "triangles"}`,
  /** Summary of the highlighted H1 bar and its representative edge count. */
  h1Summary: (birth: string, death: string, kind: RepKind, edges: number, state: string) =>
    `H1 [${birth}, ${death}) · ${kind === "cycles" ? "cycle" : "cocycle"}: ${edges} ${edges === 1 ? "edge" : "edges"} (${state})`,
  /** State of the highlighted H1 class when s < birth. */
  h1StateBefore: "not yet created",
  /** State of the highlighted H1 class when birth <= s < death. */
  h1StateAlive: "present at s",
  /** State of the highlighted H1 class when s >= death. */
  h1StateAfter: "destroyed",
  /** Notice in the stats strip when the cloud has no H1 classes. */
  noH1Stats: "No H1 classes in this point cloud",
  /** Summary label for the collapsible data tables. */
  dataTablesSummary: "Data tables (persistence pairs, representative, points)",
  /** Caption of the persistence pairs table. */
  pairsTableCaption: (count: number, scale: string, s: string, b0: number, b1: number) =>
    `Persistence pairs from ripsPersistence (${count} bars, scale '${scale}', coeff 2; rounded to four decimal places). At edge length s = ${s}: β₀ = ${b0}, β₁ = ${b1}.`,
  /** Column headers of the persistence pairs table. */
  pairsCols: { bar: "Bar", dim: "Dimension", birth: "Birth", death: "Death", persistence: "Persistence" },
  /** Caption of the representative simplices table. */
  repTableCaption: (kind: RepKind, pairIndex: number, birth: string, death: string, count: number) =>
    `Materialized H1 representative ${kind === "cycles" ? "cycle" : "cocycle"} for pair ${pairIndex} ([${birth}, ${death}), rounded to four decimal places): ${count} edges.`,
  /** Column headers of the representative simplices table. */
  repCols: { edge: "Edge", vertices: "Vertices", coeff: "Coeff" },
  /** Caption of the point cloud coordinates table. */
  pointsTableCaption: (count: number) =>
    `${count} points in the point cloud (exact three-decimal coordinates passed to pointCloud).`,
  /** Column headers of the point cloud table. */
  pointsCols: { point: "Point", x: "x", y: "y" },
  /** Explanatory figure caption. */
  figcaption:
    "Twenty points on a noisy circle. Drag any point or draw a new sample. At edge length s (ball radius s / 2), ripsComplex includes every edge of length ≤ s and every triangle whose three edges are present. The barcode plots H0 and H1 from ripsPersistence at cursor s, with Betti numbers from bettiNumbers. Violet highlights materialize(result.representatives) for the longest H1 bar: a cycle present when the class is created (faded once triangles destroy it) or a cocycle cutting the loop across its interval. Lengths are rounded to three decimal places (four in the tables).",
  /** Footer compute button in idle state. */
  computeIdle: "Compute",
  /** Footer compute button while computing. */
  computeRunning: "Computing…",
  /** Footer compute button after a run. */
  computeDone: "Compute again",
  /** Footer status before WebAssembly loads. */
  statusIdle: "The first run loads the WebAssembly module (about 0.8 MB gzipped). The browser keeps it across pages.",
  /** Footer status while computing. */
  statusRunning: "Loading the WebAssembly module and computing…",
  /** Footer status after computing. */
  statusDone: (ms: string, scaleName: string, totalSimplices: number) =>
    `Computed in ${ms} ms (scale '${scaleName}', ${totalSimplices} simplices).`,
  /** Footer status when computation fails. */
  statusError: "Computation failed.",
} as const;
type TdaModule = typeof import("@topolab/tda");
type RipsDiagram = ReturnType<TdaModule["ripsPersistence"]>;

interface Computed {
  scaleName: string;
  totalSimplices: number;
  edges: RipsEdge[];
  triangles: RipsTriangle[];
  bars: Bar[];
  diagram: RipsDiagram;
  reps: RepData[];
  repKind: RepKind;
}

const CLOUD_SIZE = 320;
const CLOUD_PAD = 18;
const BAR_WIDTH = 360;
const BAR_LEFT = 32;
const BAR_RIGHT = BAR_WIDTH - 14;
const BAR_TOP = 14;
const H0_PITCH = 9;
const SECTION_GAP = 16;
const H1_PITCH = 16;
const BAR_BOTTOM = 38;

function linScale(d0: number, d1: number, r0: number, r1: number) {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}

const noSubscribe = () => () => {};

/** False in server HTML and until the island hydrates. */
function useHydrated(): boolean {
  return useSyncExternalStore(
    noSubscribe,
    () => true,
    () => false,
  );
}

function CloudPanel({
  points,
  visibleEdges,
  visibleTris,
  rep,
  repKind,
  scale,
  computed,
  dragging,
  onDragStart,
  onDragMove,
  onDragEnd,
}: {
  points: Point2D[];
  visibleEdges: RipsEdge[];
  visibleTris: RipsTriangle[];
  rep: RepData | null;
  repKind: RepKind;
  scale: number;
  computed: boolean;
  dragging: number | null;
  onDragStart: (index: number, e: React.PointerEvent<SVGSVGElement>) => void;
  onDragMove: (e: React.PointerEvent<SVGSVGElement>) => void;
  onDragEnd: (e: React.PointerEvent<SVGSVGElement>) => void;
}) {
  const x = linScale(-DOMAIN_HALF, DOMAIN_HALF, CLOUD_PAD, CLOUD_SIZE - CLOUD_PAD);
  const y = linScale(-DOMAIN_HALF, DOMAIN_HALF, CLOUD_SIZE - CLOUD_PAD, CLOUD_PAD);

  const isRepAlive = rep !== null && rep.birth <= scale && scale < rep.death;
  const isRepDestroyed = rep !== null && scale >= rep.death;
  const showRep =
    computed && rep !== null && (repKind === "cocycles" || isRepAlive || isRepDestroyed);

  const repClass =
    repKind === "cycles"
      ? isRepDestroyed
        ? "tda-rp__rep tda-rp__rep--destroyed"
        : "tda-rp__rep tda-rp__rep--cycle"
      : isRepAlive
        ? "tda-rp__rep tda-rp__rep--cocycle"
        : "tda-rp__rep tda-rp__rep--cocycle-dim";

  const repSummary = !computed
    ? STRINGS.repSummaryIdle
    : rep
      ? STRINGS.repSummaryActive(repKind, rep.simplices.length, fmt(rep.birth), fmt(rep.death))
      : STRINGS.repSummaryNone;

  function handlePointerDown(e: React.PointerEvent<SVGSVGElement>) {
    const svg = e.currentTarget;
    const rect = svg.getBoundingClientRect();
    if (rect.width <= 0 || rect.height <= 0) return;
    const sx = ((e.clientX - rect.left) / rect.width) * CLOUD_SIZE;
    const sy = ((e.clientY - rect.top) / rect.height) * CLOUD_SIZE;
    let best = -1;
    let bestDist2 = 22 * 22;
    for (let i = 0; i < points.length; i++) {
      const dx = x(points[i]![0]) - sx;
      const dy = y(points[i]![1]) - sy;
      const d2 = dx * dx + dy * dy;
      if (d2 <= bestDist2) {
        bestDist2 = d2;
        best = i;
      }
    }
    if (best >= 0) {
      svg.setPointerCapture(e.pointerId);
      onDragStart(best, e);
    }
  }

  return (
    <svg
      viewBox={`0 0 ${CLOUD_SIZE} ${CLOUD_SIZE}`}
      className={`tda-rp__svg tda-rp__svg--cloud${dragging !== null ? " tda-rp__svg--dragging" : ""}`}
      role="img"
      aria-label={STRINGS.cloudAriaLabel(
        points.length,
        fmt(scale),
        visibleEdges.length,
        visibleTris.length,
        repSummary,
      )}
      onPointerDown={handlePointerDown}
      onPointerMove={onDragMove}
      onPointerUp={onDragEnd}
      onPointerCancel={onDragEnd}
    >
      <line x1={CLOUD_PAD} x2={CLOUD_SIZE - CLOUD_PAD} y1={y(0)} y2={y(0)} className="tda-rp__axis-guide" />
      <line x1={x(0)} x2={x(0)} y1={CLOUD_PAD} y2={CLOUD_SIZE - CLOUD_PAD} className="tda-rp__axis-guide" />
      {visibleTris.map((tri, idx) => {
        const pa = points[tri.a]!;
        const pb = points[tri.b]!;
        const pc = points[tri.c]!;
        return (
          <polygon
            key={idx}
            points={`${x(pa[0]).toFixed(1)},${y(pa[1]).toFixed(1)} ${x(pb[0]).toFixed(1)},${y(pb[1]).toFixed(1)} ${x(pc[0]).toFixed(1)},${y(pc[1]).toFixed(1)}`}
            className="tda-rp__tri"
          />
        );
      })}
      {visibleEdges.map((edge, idx) => {
        const pu = points[edge.u]!;
        const pv = points[edge.v]!;
        return (
          <line
            key={idx}
            x1={x(pu[0]).toFixed(1)}
            y1={y(pu[1]).toFixed(1)}
            x2={x(pv[0]).toFixed(1)}
            y2={y(pv[1]).toFixed(1)}
            className="tda-rp__edge"
          />
        );
      })}
      {showRep && rep
        ? rep.simplices.map(([u, v], idx) => {
            const pu = points[u];
            const pv = points[v];
            if (!pu || !pv) return null;
            return (
              <line
                key={`r-${idx}`}
                x1={x(pu[0]).toFixed(1)}
                y1={y(pu[1]).toFixed(1)}
                x2={x(pv[0]).toFixed(1)}
                y2={y(pv[1]).toFixed(1)}
                className={repClass}
              />
            );
          })
        : null}
      {points.map((pt, i) => {
        const cx = x(pt[0]);
        const cy = y(pt[1]);
        const active = dragging === i;
        return (
          <g key={i}>
            {active ? <circle cx={cx} cy={cy} r={9} className="tda-rp__point-ring" /> : null}
            <circle
              cx={cx}
              cy={cy}
              r={active ? 5.5 : 4.25}
              className={active ? "tda-rp__point--active" : "tda-rp__point"}
            />
            <circle cx={cx} cy={cy} r={18} className="tda-rp__hit" />
          </g>
        );
      })}
    </svg>
  );
}

function BarcodePanel({
  bars,
  computed,
  scale,
  scaleMax,
  selectedH1,
  onSelectH1,
}: {
  bars: Bar[];
  computed: boolean;
  scale: number;
  scaleMax: number;
  selectedH1: number | null;
  onSelectH1: (pairIndex: number) => void;
}) {
  const h0 = bars.filter((b) => b.dim === 0);
  const h1 = bars.filter((b) => b.dim === 1);
  const h0Rows = Math.max(h0.length, 20);
  const h1Rows = Math.max(h1.length, 1);
  const h0End = BAR_TOP + h0Rows * H0_PITCH;
  const h1Start = h0End + SECTION_GAP;
  const plotBottom = h1Start + h1Rows * H1_PITCH + 8;
  const height = plotBottom + BAR_BOTTOM;

  const sx = (v: number) => BAR_LEFT + (Math.min(Math.max(v, 0), scaleMax) / scaleMax) * (BAR_RIGHT - BAR_LEFT);
  const ticks = niceTicks(scaleMax);
  const cursorX = sx(scale);

  return (
    <svg
      viewBox={`0 0 ${BAR_WIDTH} ${height}`}
      className="tda-rp__svg"
      role="img"
      aria-label={STRINGS.barcodeAriaLabel(h0.length, h1.length, fmt(scale))}
    >
      {ticks.map((v) => (
        <g key={v}>
          <line x1={sx(v)} x2={sx(v)} y1={BAR_TOP - 4} y2={plotBottom} className="tda-rp__grid" />
          <text x={sx(v)} y={plotBottom + 14} textAnchor="middle" className="tda-rp__tick">
            {fmtTick(v)}
          </text>
        </g>
      ))}
      <line x1={BAR_LEFT} x2={BAR_RIGHT} y1={plotBottom} y2={plotBottom} className="tda-rp__grid" />
      <text x={(BAR_LEFT + BAR_RIGHT) / 2} y={height - 6} textAnchor="middle" className="tda-rp__label">
        {STRINGS.barcodeAxisLabel}
      </text>

      {!computed ? (
        <text x={(BAR_LEFT + BAR_RIGHT) / 2} y={(BAR_TOP + plotBottom) / 2} textAnchor="middle" className="tda-rp__empty">
          {STRINGS.barcodePlaceholder}
        </text>
      ) : (
        <>
          <text x={4} y={BAR_TOP + H0_PITCH / 2 + 3.5} className="tda-rp__dim-label tda-rp__dim-label--h0">
            {STRINGS.dimLabel(0)}
          </text>
          {h0.map((bar, idx) => {
            const yy = BAR_TOP + idx * H0_PITCH + H0_PITCH / 2;
            const alive = bar.birth <= scale && scale < bar.death;
            const x1 = sx(bar.birth);
            const x2 = bar.death === Infinity ? BAR_RIGHT : sx(bar.death);
            return (
              <g key={`h0-${bar.pairIndex}`} opacity={alive ? 1 : 0.35}>
                <line x1={x1} x2={x2} y1={yy} y2={yy} className="tda-rp__bar tda-rp__bar--h0" />
                {bar.death === Infinity ? (
                  <path
                    d={`M${BAR_RIGHT - 5},${yy - 3}L${BAR_RIGHT},${yy}L${BAR_RIGHT - 5},${yy + 3}`}
                    className="tda-rp__bar tda-rp__bar--h0"
                  />
                ) : null}
              </g>
            );
          })}

          <line
            x1={BAR_LEFT}
            x2={BAR_RIGHT}
            y1={h0End + SECTION_GAP / 2}
            y2={h0End + SECTION_GAP / 2}
            className="tda-rp__grid"
          />

          <text x={4} y={h1Start + H1_PITCH / 2 + 3.5} className="tda-rp__dim-label tda-rp__dim-label--h1">
            {STRINGS.dimLabel(1)}
          </text>
          {h1.length === 0 ? (
            <text x={BAR_LEFT + 4} y={h1Start + H1_PITCH / 2 + 3.5} className="tda-rp__empty">
              {STRINGS.noH1Stats}
            </text>
          ) : (
            h1.map((bar, idx) => {
              const yy = h1Start + idx * H1_PITCH + H1_PITCH / 2;
              const alive = bar.birth <= scale && scale < bar.death;
              const selected = bar.pairIndex === selectedH1;
              const x1 = sx(bar.birth);
              const x2 = bar.death === Infinity ? BAR_RIGHT : sx(bar.death);
              return (
                <g key={`h1-${bar.pairIndex}`}>
                  {selected ? (
                    <rect
                      x={BAR_LEFT}
                      y={yy - H1_PITCH / 2}
                      width={BAR_RIGHT - BAR_LEFT}
                      height={H1_PITCH}
                      className="tda-rp__bar-band"
                    />
                  ) : null}
                  <line
                    x1={x1}
                    x2={Math.max(x2, x1 + 2)}
                    y1={yy}
                    y2={yy}
                    opacity={alive || selected ? 1 : 0.4}
                    className={`tda-rp__bar tda-rp__bar--h1${selected ? " tda-rp__bar--selected" : ""}`}
                  />
                  {bar.death === Infinity ? (
                    <path
                      d={`M${BAR_RIGHT - 5},${yy - 3}L${BAR_RIGHT},${yy}L${BAR_RIGHT - 5},${yy + 3}`}
                      className="tda-rp__bar tda-rp__bar--h1"
                    />
                  ) : null}
                  {h1.length > 1 ? (
                    <rect
                      x={BAR_LEFT}
                      y={yy - H1_PITCH / 2}
                      width={BAR_RIGHT - BAR_LEFT}
                      height={H1_PITCH}
                      className="tda-rp__bar-hit"
                      onClick={() => onSelectH1(bar.pairIndex)}
                    />
                  ) : null}
                </g>
              );
            })
          )}

          <line x1={cursorX} x2={cursorX} y1={BAR_TOP - 4} y2={plotBottom} className="tda-rp__cursor" />
          <polygon
            points={`${cursorX},${plotBottom} ${cursorX - 4},${plotBottom + 5} ${cursorX + 4},${plotBottom + 5}`}
            className="tda-rp__cursor-mark"
          />
        </>
      )}
    </svg>
  );
}

/**
 * Interactive figure for the Rips complex guide: draggable 20-point noisy circle,
 * live `ripsComplex` edges and triangles at the chosen edge length, `ripsPersistence`
 * H0/H1 barcode with `bettiNumbers`, and highlighted H1 representative cycle or cocycle.
 */
export function RipsExample() {
  const hydrated = useHydrated();
  const sliderId = useId();
  const pairsCaptionId = useId();
  const repCaptionId = useId();
  const pointsCaptionId = useId();

  const figureRef = useRef<HTMLElement>(null);
  const tdaRef = useRef<TdaModule | null>(null);
  const seedRef = useRef(8);
  const dragRafRef = useRef(0);
  const playRafRef = useRef(0);
  const pendingPointsRef = useRef<Point2D[] | null>(null);
  const draggingRef = useRef<number | null>(null);
  const computedRef = useRef(false);

  const [points, setPoints] = useState<Point2D[]>(() => initialPoints());
  const [isModified, setIsModified] = useState(false);
  const [scale, setScale] = useState<number>(INITIAL_SCALE);
  const [repKind, setRepKind] = useState<RepKind>("cycles");
  const [selectedH1, setSelectedH1] = useState<number | null>(null);
  const [dragging, setDragging] = useState<number | null>(null);
  const [playing, setPlaying] = useState(false);
  const [collapsed, setCollapsed] = useState(false);
  const [computed, setComputed] = useState<Computed | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({
    status: "idle",
  });

  // Keep latest values accessible inside rAF / event handlers without re-binding listeners.
  const pointsRef = useRef(points);
  pointsRef.current = points;
  const repKindRef = useRef(repKind);
  repKindRef.current = repKind;

  // Read the reader's last collapsed preference after hydration.
  useEffect(() => setCollapsed(figuresCollapsed()), []);

  const runCompute = useCallback(async (pts: Point2D[], kind: RepKind) => {
    setRun((prev) => (prev.status === "done" ? prev : { status: "running" }));
    try {
      let tda = tdaRef.current;
      if (!tda) {
        tda = await import("@topolab/tda");
        await tda.load();
        tdaRef.current = tda;
      }
      const start = performance.now();
      const cloud = tda.pointCloud(pts);
      const complex = tda.ripsComplex(cloud, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
      const diagram = tda.ripsPersistence(cloud, {
        maxDim: 1,
        representatives: { kind, dims: [1] },
      });
      const materialized = diagram.representatives ? tda.materialize(diagram.representatives) : [];
      const ms = performance.now() - start;

      const { edges, triangles } = extractSimplices(complex);
      const bars = barsOf(diagram.pairs);
      const reps: RepData[] = materialized
        .filter((r) => r.dim === 1)
        .map((r) => ({
          dim: r.dim,
          pairIndex: r.pairIndex,
          birth: r.birth,
          death: r.death,
          simplices: r.simplices.map((s) => [s[0]!, s[1]!]),
          coefficients: r.coefficients,
          vertices: r.vertices,
        }));

      computedRef.current = true;
      setComputed({
        scaleName: diagram.scale,
        totalSimplices: complex.filtrations.length,
        edges,
        triangles,
        bars,
        diagram,
        reps,
        repKind: kind,
      });
      setSelectedH1((prev) => {
        if (prev !== null && reps.some((r) => r.pairIndex === prev)) return prev;
        return longestH1PairIndex(bars);
      });
      setRun({
        status: "done",
        text: STRINGS.statusDone(ms < 1 ? ms.toFixed(2) : ms.toFixed(1), diagram.scale, complex.filtrations.length),
      });
    } catch (e) {
      setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
    }
  }, []);

  // Auto-run only when visible and not collapsed, matching live-setting.ts.
  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel =
        mode === "auto" && figureRef.current && !figuresCollapsed()
          ? whenVisible(figureRef.current, () => {
              void runCompute(pointsRef.current, repKindRef.current);
            })
          : () => {};
    };
    arm(liveMode());
    const off = onLiveMode((mode) => {
      if (!computedRef.current) arm(mode);
    });
    return () => {
      cancel();
      off();
    };
  }, [runCompute]);

  // Cancel any scheduled animation frames on unmount.
  useEffect(() => {
    return () => {
      if (dragRafRef.current) cancelAnimationFrame(dragRafRef.current);
      if (playRafRef.current) cancelAnimationFrame(playRafRef.current);
    };
  }, []);

  const scaleMax = computed ? scaleMaxFor(computed.bars) : 2;
  const clampedScale = Math.min(scale, scaleMax);

  // Opt-in parameter sweep via Play button (never autoplays).
  useEffect(() => {
    if (!playing) return;
    let last = performance.now();
    const sweepDurationSec = 6;
    const step = (now: number) => {
      // The first frame's timestamp can precede the effect's performance.now(): never step backwards.
      const dt = Math.max(0, (now - last) / 1000);
      last = now;
      setScale((cur) => {
        const next = cur + (dt * scaleMax) / sweepDurationSec;
        if (next >= scaleMax) {
          setPlaying(false);
          return scaleMax;
        }
        return next;
      });
      playRafRef.current = requestAnimationFrame(step);
    };
    playRafRef.current = requestAnimationFrame(step);
    return () => cancelAnimationFrame(playRafRef.current);
  }, [playing, scaleMax]);

  function scheduleRecompute(nextPoints: Point2D[]) {
    pendingPointsRef.current = nextPoints;
    if (dragRafRef.current) return;
    dragRafRef.current = requestAnimationFrame(() => {
      dragRafRef.current = 0;
      const latest = pendingPointsRef.current;
      pendingPointsRef.current = null;
      if (!latest) return;
      setPoints(latest);
      if (computedRef.current) void runCompute(latest, repKindRef.current);
    });
  }

  function pointerToWorld(e: React.PointerEvent<SVGSVGElement>): Point2D | null {
    const rect = e.currentTarget.getBoundingClientRect();
    if (rect.width <= 0 || rect.height <= 0) return null;
    const sx = ((e.clientX - rect.left) / rect.width) * CLOUD_SIZE;
    const sy = ((e.clientY - rect.top) / rect.height) * CLOUD_SIZE;
    const invX = linScale(CLOUD_PAD, CLOUD_SIZE - CLOUD_PAD, -DOMAIN_HALF, DOMAIN_HALF);
    const invY = linScale(CLOUD_SIZE - CLOUD_PAD, CLOUD_PAD, -DOMAIN_HALF, DOMAIN_HALF);
    return [clampCoord(invX(sx)), clampCoord(invY(sy))];
  }

  function handleDragStart(index: number, e: React.PointerEvent<SVGSVGElement>) {
    draggingRef.current = index;
    setDragging(index);
    setPlaying(false);
    const pos = pointerToWorld(e);
    if (!pos) return;
    const next = pointsRef.current.map((p, i) => (i === index ? pos : p));
    setIsModified(true);
    scheduleRecompute(next);
  }

  function handleDragMove(e: React.PointerEvent<SVGSVGElement>) {
    const index = draggingRef.current;
    if (index === null) return;
    const pos = pointerToWorld(e);
    if (!pos) return;
    const base = pendingPointsRef.current ?? pointsRef.current;
    const next = base.map((p, i) => (i === index ? pos : p));
    scheduleRecompute(next);
  }

  function handleDragEnd(e: React.PointerEvent<SVGSVGElement>) {
    if (draggingRef.current === null) return;
    if (e.currentTarget.hasPointerCapture(e.pointerId)) {
      e.currentTarget.releasePointerCapture(e.pointerId);
    }
    draggingRef.current = null;
    setDragging(null);
    if (dragRafRef.current) {
      cancelAnimationFrame(dragRafRef.current);
      dragRafRef.current = 0;
    }
    const latest = pendingPointsRef.current;
    pendingPointsRef.current = null;
    if (latest) {
      setPoints(latest);
      if (computedRef.current) void runCompute(latest, repKindRef.current);
    }
  }

  function handleNewSample() {
    setPlaying(false);
    const next = sampleNoisyCircle(seedRef.current++);
    setPoints(next);
    setIsModified(true);
    setSelectedH1(null);
    if (computedRef.current) void runCompute(next, repKindRef.current);
  }

  function handleReset() {
    setPlaying(false);
    const next = initialPoints();
    setPoints(next);
    setScale(INITIAL_SCALE);
    setIsModified(false);
    setSelectedH1(null);
    if (computedRef.current) void runCompute(next, repKindRef.current);
  }

  function handleRepKind(nextKind: RepKind) {
    if (nextKind === repKind) return;
    setRepKind(nextKind);
    if (computedRef.current) void runCompute(pointsRef.current, nextKind);
  }

  const activeRep =
    computed && computed.reps.length > 0
      ? (computed.reps.find((r) => r.pairIndex === selectedH1) ?? computed.reps[0]!)
      : null;

  const betti =
    computed && tdaRef.current ? Array.from(tdaRef.current.bettiNumbers(computed.diagram, clampedScale)) : null;

  const visibleEdges = computed ? computed.edges.filter((e) => e.filtration <= clampedScale) : [];
  const visibleTris = computed ? computed.triangles.filter((t) => t.filtration <= clampedScale) : [];
  const visibleEdgeCount = visibleEdges.length;
  const visibleTriCount = visibleTris.length;

  const activeH1State = activeRep
    ? clampedScale < activeRep.birth
      ? STRINGS.h1StateBefore
      : clampedScale < activeRep.death
        ? STRINGS.h1StateAlive
        : STRINGS.h1StateAfter
    : null;

  return (
    <figure className="tda-rp not-content" data-testid="rips-example" data-collapsed={collapsed} ref={figureRef}>
      <div className="tda-rp__head">
        <span>
          {STRINGS.livePrefix} <span className="tda-rp__id">{STRINGS.liveId}</span>
        </span>
        <AutoRunSwitch />
        <button
          type="button"
          className="tda-rp__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (next) setPlaying(false);
            if (!next && !computedRef.current && liveMode() === "auto") {
              void runCompute(pointsRef.current, repKindRef.current);
            }
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>

      {collapsed ? null : (
        <>
          <div className="tda-rp__panels">
            <div className="tda-rp__panel">
              <div className="tda-rp__panel-head">
                <p className="tda-rp__title">{STRINGS.complexTitle}</p>
                <span className="tda-rp__hint">{STRINGS.dragHint}</span>
              </div>
              <CloudPanel
                points={points}
                visibleEdges={visibleEdges}
                visibleTris={visibleTris}
                rep={activeRep}
                repKind={computed ? computed.repKind : repKind}
                scale={clampedScale}
                computed={computed !== null}
                dragging={dragging}
                onDragStart={handleDragStart}
                onDragMove={handleDragMove}
                onDragEnd={handleDragEnd}
              />
            </div>

            <div className="tda-rp__panel">
              <div className="tda-rp__panel-head">
                <p className="tda-rp__title">{STRINGS.barcodeTitle}</p>
              </div>
              <BarcodePanel
                bars={computed ? computed.bars : []}
                computed={computed !== null}
                scale={clampedScale}
                scaleMax={scaleMax}
                selectedH1={activeRep ? activeRep.pairIndex : null}
                onSelectH1={setSelectedH1}
              />
            </div>
          </div>

          <div className="tda-rp__controls">
            <button
              type="button"
              className="tda-rp__play"
              aria-label={playing ? STRINGS.pauseLabel : STRINGS.playLabel}
              onClick={() => {
                if (!playing && clampedScale >= scaleMax) setScale(0);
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
            <label htmlFor={sliderId} className="tda-rp__slider-label">
              {STRINGS.sliderLabel}
            </label>
            <input
              id={sliderId}
              type="range"
              className="tda-rp__slider-input"
              min={0}
              max={scaleMax}
              step={0.005}
              value={clampedScale}
              onChange={(e) => {
                setPlaying(false);
                setScale(Number(e.target.value));
              }}
            />
            <span className="tda-rp__scale-readout">
              {STRINGS.scaleValue(fmt(clampedScale))}{" "}
              <span className="tda-rp__scale-radius">{STRINGS.ballRadiusNote(fmt(clampedScale / 2))}</span>
            </span>
          </div>

          <div className="tda-rp__toolbar">
            <div className="tda-rp__actions">
              <button type="button" className="tda-rp__btn" onClick={handleNewSample}>
                {STRINGS.newSampleButton}
              </button>
              <button
                type="button"
                className="tda-rp__btn"
                onClick={handleReset}
                disabled={!isModified && Math.abs(clampedScale - INITIAL_SCALE) < 1e-6}
              >
                {STRINGS.resetButton}
              </button>
            </div>
            <div className="tda-rp__rep-group" role="group" aria-label={STRINGS.repGroupAriaLabel}>
              <span className="tda-rp__group-label">{STRINGS.repGroupLabel}</span>
              <button
                type="button"
                className="tda-rp__btn"
                aria-pressed={repKind === "cycles"}
                onClick={() => handleRepKind("cycles")}
              >
                {STRINGS.cyclesButton}
              </button>
              <button
                type="button"
                className="tda-rp__btn"
                aria-pressed={repKind === "cocycles"}
                onClick={() => handleRepKind("cocycles")}
              >
                {STRINGS.cocyclesButton}
              </button>
            </div>
          </div>

          {computed && betti ? (
            <div className="tda-rp__stats" data-testid="rips-example-stats">
              <span className="tda-rp__stat">
                <span className="tda-rp__swatch tda-rp__swatch--h0" aria-hidden="true" />
                {STRINGS.betti0(betti[0] ?? 0)}
              </span>
              <span className="tda-rp__stat">
                <span className="tda-rp__swatch tda-rp__swatch--h1" aria-hidden="true" />
                {STRINGS.betti1(betti[1] ?? 0)}
              </span>
              <span className="tda-rp__stat tda-rp__stat--muted">
                {STRINGS.simplexCounts(visibleEdgeCount, visibleTriCount)}
              </span>
              <span className="tda-rp__stat" data-testid="rips-example-h1">
                {activeRep && activeH1State
                  ? STRINGS.h1Summary(
                      fmt(activeRep.birth),
                      fmt(activeRep.death),
                      computed.repKind,
                      activeRep.simplices.length,
                      activeH1State,
                    )
                  : STRINGS.noH1Stats}
              </span>
            </div>
          ) : null}

          {computed && betti ? (
            <details className="tda-rp__details">
              <summary>{STRINGS.dataTablesSummary}</summary>
              <div className="tda-rp__tables">
                <div tabIndex={0} role="region" aria-labelledby={pairsCaptionId} className="tda-rp__table-wrap">
                  <table>
                    <caption id={pairsCaptionId}>
                      {STRINGS.pairsTableCaption(
                        computed.bars.length,
                        computed.scaleName,
                        fmt(clampedScale, 4),
                        betti[0] ?? 0,
                        betti[1] ?? 0,
                      )}
                    </caption>
                    <thead>
                      <tr>
                        <th scope="col">{STRINGS.pairsCols.bar}</th>
                        <th scope="col">{STRINGS.pairsCols.dim}</th>
                        <th scope="col">{STRINGS.pairsCols.birth}</th>
                        <th scope="col">{STRINGS.pairsCols.death}</th>
                        <th scope="col">{STRINGS.pairsCols.persistence}</th>
                      </tr>
                    </thead>
                    <tbody>
                      {computed.bars.map((bar, index) => (
                        <tr key={`${bar.dim}-${bar.pairIndex}`}>
                          <th scope="row">{index + 1}</th>
                          <td>{STRINGS.dimLabel(bar.dim)}</td>
                          <td>{fmt(bar.birth, 4)}</td>
                          <td>{fmt(bar.death, 4)}</td>
                          <td>{bar.death === Infinity ? "∞" : fmt(bar.death - bar.birth, 4)}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>

                {activeRep ? (
                  <div tabIndex={0} role="region" aria-labelledby={repCaptionId} className="tda-rp__table-wrap">
                    <table>
                      <caption id={repCaptionId}>
                        {STRINGS.repTableCaption(
                          computed.repKind,
                          activeRep.pairIndex,
                          fmt(activeRep.birth, 4),
                          fmt(activeRep.death, 4),
                          activeRep.simplices.length,
                        )}
                      </caption>
                      <thead>
                        <tr>
                          <th scope="col">{STRINGS.repCols.edge}</th>
                          <th scope="col">{STRINGS.repCols.vertices}</th>
                          <th scope="col">{STRINGS.repCols.coeff}</th>
                        </tr>
                      </thead>
                      <tbody>
                        {activeRep.simplices.map((simplex, idx) => (
                          <tr key={idx}>
                            <th scope="row">{idx + 1}</th>
                            <td>{`[${simplex[0]}, ${simplex[1]}]`}</td>
                            <td>{activeRep.coefficients[idx]}</td>
                          </tr>
                        ))}
                      </tbody>
                    </table>
                  </div>
                ) : null}

                <div tabIndex={0} role="region" aria-labelledby={pointsCaptionId} className="tda-rp__table-wrap">
                  <table>
                    <caption id={pointsCaptionId}>{STRINGS.pointsTableCaption(points.length)}</caption>
                    <thead>
                      <tr>
                        <th scope="col">{STRINGS.pointsCols.point}</th>
                        <th scope="col">{STRINGS.pointsCols.x}</th>
                        <th scope="col">{STRINGS.pointsCols.y}</th>
                      </tr>
                    </thead>
                    <tbody>
                      {points.map((pt, idx) => (
                        <tr key={idx}>
                          <th scope="row">{idx}</th>
                          <td>{fmt(pt[0], 3)}</td>
                          <td>{fmt(pt[1], 3)}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              </div>
            </details>
          ) : null}

          {run.status === "error" && run.text ? (
            <pre className="tda-rp__error" role="alert">
              {run.text}
            </pre>
          ) : null}

          <figcaption className="tda-rp__caption">{STRINGS.figcaption}</figcaption>

          <div className="tda-rp__run">
            <button
              type="button"
              onClick={() => void runCompute(pointsRef.current, repKindRef.current)}
              disabled={!hydrated || run.status === "running"}
            >
              {run.status === "running"
                ? STRINGS.computeRunning
                : run.status === "done"
                  ? STRINGS.computeDone
                  : STRINGS.computeIdle}
            </button>
            <span role="status">
              {run.status === "running"
                ? STRINGS.statusRunning
                : run.status === "error"
                  ? STRINGS.statusError
                  : (run.text ?? STRINGS.statusIdle)}
            </span>
          </div>
        </>
      )}
    </figure>
  );
}

export default RipsExample;
