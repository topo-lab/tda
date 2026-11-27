import { useEffect, useId, useRef, useState } from "react";
import {
  DOMAIN_MAX,
  DOMAIN_MIN,
  INITIAL_D,
  INITIAL_E,
  WASSERSTEIN_ORDERS,
  clampPoint,
  clonePoints,
  flattenDiagram,
  formatFixed,
  matchingSegments,
  pointLabel,
  type DiagramPoint,
  type MatchedSegment,
  type PointRef,
  type WassersteinOrder,
} from "./diagram-distances-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./diagram-distances-example.css";
import { TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/** All user-visible copy in one object for copy editing. */
const STRINGS = {
  /** Header kicker prefix before the package function names. */
  headerPrefix: "live:",
  /** Header function identifiers (case preserved). */
  headerIds: "diagramBottleneck · diagramWasserstein",
  /** Collapse button label when the figure is open. */
  hide: "Hide",
  /** Collapse button label when the figure is hidden. */
  show: "Show",
  /** Left panel heading. */
  bottleneckTitle: "Bottleneck",
  /** Right panel heading prefix before the selected order q. */
  wassersteinTitlePrefix: "Wasserstein",
  /** Distance readout prefix in the Bottleneck panel. */
  bottleneckReadoutBase: "d",
  /** Subscript on the Bottleneck distance readout. */
  bottleneckReadoutSub: "B",
  /** Distance readout prefix in the Wasserstein panel (followed by order). */
  wassersteinReadoutPrefix: "W",
  /** Placeholder shown in distance readouts before the first computation. */
  pendingValue: "—",
  /** Placeholder shown inside an SVG before the first computation. */
  notComputedYet: "Matchings appear after computation.",
  /** Horizontal diagram axis label. */
  axisBirth: "birth",
  /** Vertical diagram axis label. */
  axisDeath: "death",
  /** Accessible description of the Bottleneck SVG panel. */
  bottleneckSvgLabel: (distance: string) =>
    `Persistence diagrams D and E with optimal bottleneck matching. Bottleneck distance: ${distance}.`,
  /** Accessible description of the Wasserstein SVG panel. */
  wassersteinSvgLabel: (order: number, distance: string) =>
    `Persistence diagrams D and E with optimal order-${order} Wasserstein matching. Distance: ${distance}.`,
  /** Legend label for diagram D points. */
  legendD: "Diagram D (circle)",
  /** Legend label for diagram E points. */
  legendE: "Diagram E (diamond)",
  /** Legend label for point-to-point matched segments. */
  legendMatched: "Point match",
  /** Legend label for diagonal matched segments. */
  legendDiagonal: "Diagonal match",
  /** Legend label for the bottleneck-attaining segment. */
  legendAttaining: "Bottleneck edge",
  /** Group label for the Wasserstein order selector. */
  orderLabel: "Wasserstein order q",
  /** Label for the selected point dropdown (keyboard/tap alternative to dragging). */
  pointSelectLabel: "Selected point",
  /** Label for the birth coordinate slider of the selected point. */
  birthSliderLabel: "Birth",
  /** Label for the death coordinate slider of the selected point. */
  deathSliderLabel: "Death",
  /** Reset button label to restore the initial diagrams. */
  resetButton: "Reset points",
  /** Disclosure summary for the numeric data table. */
  tableSummary: "Data table",
  /** Screen-reader suffix on the disclosure summary. */
  tableSummarySr: " of diagram points and optimal matchings",
  /** Table caption describing the points and rounding. */
  tableCaption: (order: number) =>
    `Coordinates of diagrams D and E and optimal matchings returned by diagramBottleneck and diagramWasserstein (order ${order}, L∞ ground metric). Values are rounded to 3 decimals.`,
  /** Table column headers. */
  colMatcher: "Matcher",
  colPair: "Matched pair",
  colCost: "Segment L∞",
  colDistance: "Returned distance",
  /** Label for the diagonal endpoint in the matching table. */
  diagonalName: "diagonal",
  /** Compute button labels by run state. */
  computeIdle: "Compute distances",
  computeRunning: "Computing…",
  computeDone: "Compute again",
  /** Status text before the WebAssembly module has loaded. */
  statusIdle: "First run loads the WebAssembly module (about 0.6 MB gzipped). The browser caches it across pages.",
  /** Status text while computing. */
  statusRunning: "Loading module and computing…",
  /** Status text after computing, with elapsed milliseconds. */
  statusDone: (ms: number) => `Computed in the browser in ${ms < 1 ? ms.toFixed(2) : ms.toFixed(1)} ms.`,
  /** Caption explaining the figure and interactions. */
  caption:
    "Drag points of D (circles) or E (diamonds), or select one below to edit its birth and death. Both panels show the same two diagrams with optimal matchings returned by diagramBottleneck and diagramWasserstein under the L∞ ground metric (distances rounded to 3 decimals). Dashed segments match points to the nearest point on the diagonal. The highlighted edge on the left attains the bottleneck distance. On the initial diagrams, order q = 1 chooses a different matching from bottleneck. Raising q to 2 or 4 switches to the bottleneck matching as the Wasserstein distance decreases toward dB.",
} as const;
type TdaModule = typeof import("@topolab/tda");

interface DistanceResult {
  bottleneck: { distance: number; matching: number[] };
  wasserstein: { distance: number; matching: number[] };
  ms: number;
}

const W = 360;
const H = 300;
const PAD = { l: 38, r: 16, t: 18, b: 38 };
const TICKS = [0, 1, 2, 3, 4] as const;
const HIT_RADIUS_SVG = 22;

function sx(v: number): number {
  return PAD.l + ((v - DOMAIN_MIN) / (DOMAIN_MAX - DOMAIN_MIN)) * (W - PAD.l - PAD.r);
}

function sy(v: number): number {
  return H - PAD.b - ((v - DOMAIN_MIN) / (DOMAIN_MAX - DOMAIN_MIN)) * (H - PAD.t - PAD.b);
}

function invX(px: number): number {
  return DOMAIN_MIN + ((px - PAD.l) / (W - PAD.l - PAD.r)) * (DOMAIN_MAX - DOMAIN_MIN);
}

function invY(py: number): number {
  return DOMAIN_MIN + ((H - PAD.b - py) / (H - PAD.t - PAD.b)) * (DOMAIN_MAX - DOMAIN_MIN);
}

function diamondPath(cx: number, cy: number, r: number): string {
  return `M${cx.toFixed(1)},${(cy - r).toFixed(1)}L${(cx + r).toFixed(1)},${cy.toFixed(1)}L${cx.toFixed(1)},${(cy + r).toFixed(1)}L${(cx - r).toFixed(1)},${cy.toFixed(1)}Z`;
}

function svgCoords(svg: SVGSVGElement, clientX: number, clientY: number): { x: number; y: number } {
  const rect = svg.getBoundingClientRect();
  return {
    x: ((clientX - rect.left) / rect.width) * W,
    y: ((clientY - rect.top) / rect.height) * H,
  };
}

function findNearestPoint(
  D: readonly DiagramPoint[],
  E: readonly DiagramPoint[],
  x: number,
  y: number,
): PointRef | null {
  let best: PointRef | null = null;
  let bestDist = HIT_RADIUS_SVG;
  D.forEach((p, index) => {
    const dist = Math.hypot(sx(p.birth) - x, sy(p.death) - y);
    if (dist <= bestDist) {
      bestDist = dist;
      best = { side: "D", index };
    }
  });
  E.forEach((p, index) => {
    const dist = Math.hypot(sx(p.birth) - x, sy(p.death) - y);
    if (dist <= bestDist) {
      bestDist = dist;
      best = { side: "E", index };
    }
  });
  return best;
}

function DiagramSvg({
  D,
  E,
  segments,
  attainingDistance,
  selected,
  dragging,
  ariaLabel,
  hasResult,
  onSelect,
  onDragStart,
  onDragMove,
  onDragEnd,
}: {
  D: readonly DiagramPoint[];
  E: readonly DiagramPoint[];
  segments: readonly MatchedSegment[];
  attainingDistance: number | null;
  selected: PointRef;
  dragging: PointRef | null;
  ariaLabel: string;
  hasResult: boolean;
  onSelect: (ref: PointRef) => void;
  onDragStart: (ref: PointRef) => void;
  onDragMove: (ref: PointRef, next: DiagramPoint) => void;
  onDragEnd: () => void;
}) {
  const svgRef = useRef<SVGSVGElement>(null);
  const activeDrag = useRef<PointRef | null>(null);

  function handlePointerDown(e: React.PointerEvent<SVGSVGElement>) {
    if (e.button !== 0 || !svgRef.current) return;
    const pt = svgCoords(svgRef.current, e.clientX, e.clientY);
    const hit = findNearestPoint(D, E, pt.x, pt.y);
    if (!hit) return;
    e.preventDefault();
    activeDrag.current = hit;
    onSelect(hit);
    onDragStart(hit);
    svgRef.current.setPointerCapture(e.pointerId);
  }

  function handlePointerMove(e: React.PointerEvent<SVGSVGElement>) {
    const target = activeDrag.current;
    if (!target || !svgRef.current || !svgRef.current.hasPointerCapture(e.pointerId)) return;
    const pt = svgCoords(svgRef.current, e.clientX, e.clientY);
    onDragMove(target, clampPoint(invX(pt.x), invY(pt.y)));
  }

  function handlePointerEnd() {
    if (!activeDrag.current) return;
    activeDrag.current = null;
    onDragEnd();
  }

  return (
    <svg
      ref={svgRef}
      viewBox={`0 0 ${W} ${H}`}
      className={`tda-dd__svg${dragging ? " tda-dd__svg--dragging" : ""}`}
      role="img"
      aria-label={ariaLabel}
      onPointerDown={handlePointerDown}
      onPointerMove={handlePointerMove}
      onPointerUp={handlePointerEnd}
      onLostPointerCapture={handlePointerEnd}
    >
      {/* Lower-triangle shading below y = x (not part of persistence diagram space). */}
      <polygon
        points={`${sx(DOMAIN_MIN)},${sy(DOMAIN_MIN)} ${sx(DOMAIN_MAX)},${sy(DOMAIN_MIN)} ${sx(DOMAIN_MAX)},${sy(DOMAIN_MAX)}`}
        className="tda-dd__below"
      />
      {TICKS.map((v) => (
        <g key={v}>
          <line x1={PAD.l} x2={W - PAD.r} y1={sy(v)} y2={sy(v)} className="tda-dd__grid" />
          <line x1={sx(v)} x2={sx(v)} y1={PAD.t} y2={H - PAD.b} className="tda-dd__grid" />
          <text x={PAD.l - 8} y={sy(v)} className="tda-dd__tick" textAnchor="end" dominantBaseline="middle">
            {v}
          </text>
          <text x={sx(v)} y={H - PAD.b + 15} className="tda-dd__tick" textAnchor="middle">
            {v}
          </text>
        </g>
      ))}
      <line x1={sx(DOMAIN_MIN)} y1={sy(DOMAIN_MIN)} x2={sx(DOMAIN_MAX)} y2={sy(DOMAIN_MAX)} className="tda-dd__diag" />
      <text x={(PAD.l + W - PAD.r) / 2} y={H - 4} className="tda-dd__label" textAnchor="middle">
        {STRINGS.axisBirth}
      </text>
      <text x={PAD.l} y={10} className="tda-dd__label" textAnchor="start">
        {STRINGS.axisDeath}
      </text>

      {!hasResult ? (
        <text x={(PAD.l + W - PAD.r) / 2} y={PAD.t + 16} className="tda-dd__pending" textAnchor="middle">
          {STRINGS.notComputedYet}
        </text>
      ) : null}

      {/* Matching segments returned by the package. */}
      {segments.map((seg, idx) => {
        const isAttaining =
          attainingDistance !== null &&
          attainingDistance > 0 &&
          Math.abs(seg.linfCost - attainingDistance) <= 1e-6;
        const cls = [
          "tda-dd__seg",
          seg.toDiagonal ? "tda-dd__seg--diag" : "tda-dd__seg--pair",
          isAttaining ? "tda-dd__seg--attaining" : "",
        ]
          .filter(Boolean)
          .join(" ");
        return (
          <g key={idx}>
            <line
              x1={sx(seg.from.birth)}
              y1={sy(seg.from.death)}
              x2={sx(seg.to.birth)}
              y2={sy(seg.to.death)}
              className={cls}
            />
            {seg.toDiagonal ? (
              <circle
                cx={sx(seg.to.birth)}
                cy={sy(seg.to.death)}
                r={2.5}
                className={isAttaining ? "tda-dd__proj tda-dd__proj--attaining" : "tda-dd__proj"}
              />
            ) : null}
          </g>
        );
      })}

      {/* Diagram D points (circles). */}
      {D.map((p, i) => {
        const cx = sx(p.birth);
        const cy = sy(p.death);
        const isSelected = selected.side === "D" && selected.index === i;
        return (
          <g key={`D-${i}`} className="tda-dd__handle">
            {isSelected ? <circle cx={cx} cy={cy} r={11} className="tda-dd__ring" /> : null}
            <circle cx={cx} cy={cy} r={6} className="tda-dd__pt-d" />
            <text x={cx - 8} y={cy + 14} className="tda-dd__pt-label" textAnchor="end">
              D{i + 1}
            </text>
          </g>
        );
      })}

      {/* Diagram E points (diamonds). */}
      {E.map((p, i) => {
        const cx = sx(p.birth);
        const cy = sy(p.death);
        const isSelected = selected.side === "E" && selected.index === i;
        return (
          <g key={`E-${i}`} className="tda-dd__handle">
            {isSelected ? <circle cx={cx} cy={cy} r={11} className="tda-dd__ring" /> : null}
            <path d={diamondPath(cx, cy, 7)} className="tda-dd__pt-e" />
            <text x={cx + 9} y={cy - 7} className="tda-dd__pt-label" textAnchor="start">
              E{i + 1}
            </text>
          </g>
        );
      })}
    </svg>
  );
}

export function DiagramDistancesExample() {
  const idPrefix = useId();
  const figureRef = useRef<HTMLElement>(null);
  const tdaRef = useRef<TdaModule | null>(null);
  const rafRef = useRef<number>(0);

  const [D, setD] = useState<DiagramPoint[]>(() => clonePoints(INITIAL_D));
  const [E, setE] = useState<DiagramPoint[]>(() => clonePoints(INITIAL_E));
  const [order, setOrder] = useState<WassersteinOrder>(1);
  const [selected, setSelected] = useState<PointRef>({ side: "D", index: 1 });
  const [dragging, setDragging] = useState<PointRef | null>(null);
  const [result, setResult] = useState<DistanceResult | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({
    status: "idle",
  });
  const [collapsed, setCollapsed] = useState(false);

  // Latest inputs for async compute() and rAF-throttled updates.
  const latestRef = useRef({ D, E, order });
  latestRef.current = { D, E, order };

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  function runWithLoaded(tda: TdaModule, dPts: readonly DiagramPoint[], ePts: readonly DiagramPoint[], q: number) {
    const flatD = flattenDiagram(dPts);
    const flatE = flattenDiagram(ePts);
    const start = performance.now();
    const b = tda.diagramBottleneck(flatD, flatE);
    const w = tda.diagramWasserstein(flatD, flatE, { order: q });
    const ms = performance.now() - start;
    setResult({
      bottleneck: { distance: b.distance, matching: Array.from(b.matching) },
      wasserstein: { distance: w.distance, matching: Array.from(w.matching) },
      ms,
    });
    setRun({ status: "done", text: STRINGS.statusDone(ms) });
  }

  async function compute() {
    setRun({ status: "running", text: STRINGS.statusRunning });
    try {
      let tda = tdaRef.current;
      if (!tda) {
        tda = await import("@topolab/tda");
        await tda.load();
        tdaRef.current = tda;
      }
      const { D: curD, E: curE, order: curQ } = latestRef.current;
      runWithLoaded(tda, curD, curE, curQ);
    } catch (e) {
      setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
    }
  }

  function scheduleRecompute(nextD: readonly DiagramPoint[], nextE: readonly DiagramPoint[], nextQ: number) {
    if (!tdaRef.current) return;
    if (rafRef.current) cancelAnimationFrame(rafRef.current);
    rafRef.current = requestAnimationFrame(() => {
      rafRef.current = 0;
      if (tdaRef.current) runWithLoaded(tdaRef.current, nextD, nextE, nextQ);
    });
  }

  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel =
        mode === "auto" && figureRef.current && !figuresCollapsed()
          ? whenVisible(figureRef.current, compute)
          : () => {};
    };
    arm(liveMode());
    const off = onLiveMode((mode) => {
      if (!tdaRef.current) arm(mode);
    });
    return () => {
      cancel();
      off();
      if (rafRef.current) cancelAnimationFrame(rafRef.current);
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  function updatePoint(ref: PointRef, next: DiagramPoint) {
    if (ref.side === "D") {
      const nextD = D.map((p, i) => (i === ref.index ? next : p));
      setD(nextD);
      scheduleRecompute(nextD, E, order);
    } else {
      const nextE = E.map((p, i) => (i === ref.index ? next : p));
      setE(nextE);
      scheduleRecompute(D, nextE, order);
    }
  }

  function handleOrderChange(nextQ: WassersteinOrder) {
    setOrder(nextQ);
    scheduleRecompute(D, E, nextQ);
  }

  function handleReset() {
    const nextD = clonePoints(INITIAL_D);
    const nextE = clonePoints(INITIAL_E);
    setD(nextD);
    setE(nextE);
    setOrder(1);
    scheduleRecompute(nextD, nextE, 1);
  }

  const bottleneckSegs = result ? matchingSegments(D, E, result.bottleneck.matching) : [];
  const wassersteinSegs = result ? matchingSegments(D, E, result.wasserstein.matching) : [];

  const bText = result ? formatFixed(result.bottleneck.distance) : STRINGS.pendingValue;
  const wText = result ? formatFixed(result.wasserstein.distance) : STRINGS.pendingValue;

  const activePoint = selected.side === "D" ? D[selected.index]! : E[selected.index]!;
  const allPointRefs: PointRef[] = [
    ...D.map((_, index) => ({ side: "D" as const, index })),
    ...E.map((_, index) => ({ side: "E" as const, index })),
  ];

  const pointSelectId = `${idPrefix}-point`;
  const birthId = `${idPrefix}-birth`;
  const deathId = `${idPrefix}-death`;
  const tableCaptionId = `${idPrefix}-table-caption`;

  return (
    <figure
      className="tda-dd not-content"
      data-testid="diagram-distances-example"
      data-collapsed={collapsed}
      ref={figureRef}
    >
      <div className="tda-dd__head">
        <span className="tda-dd__head-label">
          {STRINGS.headerPrefix} <span className="tda-dd__id">{STRINGS.headerIds}</span>
        </span>
        <button
          type="button"
          className="tda-dd__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (!next && result === null && liveMode() === "auto") void compute();
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>

      {collapsed ? null : (
        <>
          <div className="tda-dd__panels">
            <div className="tda-dd__panel">
              <div className="tda-dd__panel-head">
                <p className="tda-dd__title">
                  {STRINGS.bottleneckTitle} <span className="tda-dd__math">(L∞)</span>
                </p>
                <span className="tda-dd__metric" data-testid="dd-bottleneck-distance">
                  {STRINGS.bottleneckReadoutBase}
                  <sub>{STRINGS.bottleneckReadoutSub}</sub> = <span className="num">{bText}</span>
                </span>
              </div>
              <DiagramSvg
                D={D}
                E={E}
                segments={bottleneckSegs}
                attainingDistance={result ? result.bottleneck.distance : null}
                selected={selected}
                dragging={dragging}
                ariaLabel={STRINGS.bottleneckSvgLabel(bText)}
                hasResult={result !== null}
                onSelect={setSelected}
                onDragStart={setDragging}
                onDragMove={updatePoint}
                onDragEnd={() => setDragging(null)}
              />
            </div>

            <div className="tda-dd__panel">
              <div className="tda-dd__panel-head">
                <p className="tda-dd__title">
                  {STRINGS.wassersteinTitlePrefix} <span className="tda-dd__math">(q = {order})</span>
                </p>
                <span className="tda-dd__metric" data-testid="dd-wasserstein-distance">
                  {STRINGS.wassersteinReadoutPrefix}
                  <sub>{order}</sub> = <span className="num">{wText}</span>
                </span>
              </div>
              <DiagramSvg
                D={D}
                E={E}
                segments={wassersteinSegs}
                attainingDistance={null}
                selected={selected}
                dragging={dragging}
                ariaLabel={STRINGS.wassersteinSvgLabel(order, wText)}
                hasResult={result !== null}
                onSelect={setSelected}
                onDragStart={setDragging}
                onDragMove={updatePoint}
                onDragEnd={() => setDragging(null)}
              />
            </div>
          </div>

          <ul className="tda-dd__legend" role="list">
            <li>
              <span className="tda-dd__swatch tda-dd__swatch--d" aria-hidden="true" />
              {STRINGS.legendD}
            </li>
            <li>
              <span className="tda-dd__swatch tda-dd__swatch--e" aria-hidden="true" />
              {STRINGS.legendE}
            </li>
            <li>
              <span className="tda-dd__swatch tda-dd__swatch--pair" aria-hidden="true" />
              {STRINGS.legendMatched}
            </li>
            <li>
              <span className="tda-dd__swatch tda-dd__swatch--diag" aria-hidden="true" />
              {STRINGS.legendDiagonal}
            </li>
            <li>
              <span className="tda-dd__swatch tda-dd__swatch--attaining" aria-hidden="true" />
              {STRINGS.legendAttaining}
            </li>
          </ul>

          <div className="tda-dd__controls">
            <div className="tda-dd__order-group" role="group" aria-label={STRINGS.orderLabel}>
              <span className="tda-dd__control-label">{STRINGS.orderLabel}</span>
              <div className="tda-dd__order-buttons">
                {WASSERSTEIN_ORDERS.map((q) => (
                  <button
                    key={q}
                    type="button"
                    className="tda-dd__btn"
                    aria-pressed={order === q}
                    data-testid={`dd-order-${q}`}
                    onClick={() => handleOrderChange(q)}
                  >
                    q = {q}
                  </button>
                ))}
                <button type="button" className="tda-dd__btn" onClick={handleReset}>
                  {STRINGS.resetButton}
                </button>
              </div>
            </div>

            <div className="tda-dd__point-editor">
              <div className="tda-dd__select-wrap">
                <label htmlFor={pointSelectId} className="tda-dd__control-label">
                  {STRINGS.pointSelectLabel}
                </label>
                <select
                  id={pointSelectId}
                  className="tda-dd__select"
                  value={`${selected.side}-${selected.index}`}
                  onChange={(e) => {
                    const [side, idx] = e.target.value.split("-");
                    setSelected({ side: side as "D" | "E", index: Number(idx) });
                  }}
                >
                  {allPointRefs.map((ref) => {
                    const pt = ref.side === "D" ? D[ref.index]! : E[ref.index]!;
                    return (
                      <option key={`${ref.side}-${ref.index}`} value={`${ref.side}-${ref.index}`}>
                        {pointLabel(ref)} ({formatFixed(pt.birth, 2)}, {formatFixed(pt.death, 2)})
                      </option>
                    );
                  })}
                </select>
              </div>

              <div className="tda-dd__slider-wrap">
                <label htmlFor={birthId} className="tda-dd__control-label">
                  {STRINGS.birthSliderLabel}: <span className="num">{formatFixed(activePoint.birth, 2)}</span>
                </label>
                <input
                  id={birthId}
                  type="range"
                  className="tda-dd__range"
                  min={DOMAIN_MIN}
                  max={activePoint.death}
                  step={0.05}
                  value={activePoint.birth}
                  onChange={(e) => updatePoint(selected, clampPoint(Number(e.target.value), activePoint.death))}
                />
              </div>

              <div className="tda-dd__slider-wrap">
                <label htmlFor={deathId} className="tda-dd__control-label">
                  {STRINGS.deathSliderLabel}: <span className="num">{formatFixed(activePoint.death, 2)}</span>
                </label>
                <input
                  id={deathId}
                  type="range"
                  className="tda-dd__range"
                  min={activePoint.birth}
                  max={DOMAIN_MAX}
                  step={0.05}
                  value={activePoint.death}
                  onChange={(e) => updatePoint(selected, clampPoint(activePoint.birth, Number(e.target.value)))}
                />
              </div>
            </div>
          </div>

          <details className="tda-dd__data">
            <summary>
              {STRINGS.tableSummary}
              <span className="sr-only">{STRINGS.tableSummarySr}</span>
            </summary>
            <div className="tda-dd__table-wrap" tabIndex={0} role="region" aria-labelledby={tableCaptionId}>
              <table>
                <caption id={tableCaptionId}>{STRINGS.tableCaption(order)}</caption>
                <thead>
                  <tr>
                    <th scope="col">{STRINGS.colMatcher}</th>
                    <th scope="col">{STRINGS.colPair}</th>
                    <th scope="col">{STRINGS.colCost}</th>
                    <th scope="col">{STRINGS.colDistance}</th>
                  </tr>
                </thead>
                <tbody>
                  {result ? (
                    <>
                      {bottleneckSegs.map((seg, idx) => (
                        <tr key={`b-${idx}`}>
                          <th scope="row">{idx === 0 ? STRINGS.bottleneckTitle : ""}</th>
                          <td>
                            {seg.dIndex >= 0 ? `D${seg.dIndex + 1}` : STRINGS.diagonalName} ↔{" "}
                            {seg.eIndex >= 0 ? `E${seg.eIndex + 1}` : STRINGS.diagonalName}
                          </td>
                          <td className="num">{formatFixed(seg.linfCost)}</td>
                          <td className="num">{idx === 0 ? formatFixed(result.bottleneck.distance) : ""}</td>
                        </tr>
                      ))}
                      {wassersteinSegs.map((seg, idx) => (
                        <tr key={`w-${idx}`}>
                          <th scope="row">
                            {idx === 0 ? `${STRINGS.wassersteinTitlePrefix} (q = ${order})` : ""}
                          </th>
                          <td>
                            {seg.dIndex >= 0 ? `D${seg.dIndex + 1}` : STRINGS.diagonalName} ↔{" "}
                            {seg.eIndex >= 0 ? `E${seg.eIndex + 1}` : STRINGS.diagonalName}
                          </td>
                          <td className="num">{formatFixed(seg.linfCost)}</td>
                          <td className="num">{idx === 0 ? formatFixed(result.wasserstein.distance) : ""}</td>
                        </tr>
                      ))}
                    </>
                  ) : (
                    <tr>
                      <td colSpan={4}>{STRINGS.notComputedYet}</td>
                    </tr>
                  )}
                </tbody>
              </table>
            </div>
          </details>

          <figcaption className="tda-dd__caption">{STRINGS.caption}</figcaption>

          <div className="tda-dd__run">
            <button type="button" onClick={compute} disabled={run.status === "running"}>
              {run.status === "running"
                ? STRINGS.computeRunning
                : run.status === "done"
                  ? STRINGS.computeDone
                  : STRINGS.computeIdle}
            </button>
            <span role="status">{run.text ?? STRINGS.statusIdle}</span>
          </div>
        </>
      )}
    </figure>
  );
}

export default DiagramDistancesExample;
