import { useEffect, useId, useRef, useState } from "react";
import {
  DEFAULT_RESOLUTION,
  DEFAULT_SIGMA,
  DOMAIN_MAX,
  DOMAIN_MIN,
  IMAGE_BOUNDS,
  INITIAL_POINTS,
  LANDSCAPE_LAYERS,
  MAX_RESOLUTION,
  MAX_SIGMA,
  MIN_RESOLUTION,
  MIN_SIGMA,
  arrayMax,
  clampPoint,
  clonePoints,
  evaluationGrid,
  flattenDiagram,
  formatFixed,
  polylinePath,
  stepPath,
  type DiagramPoint,
} from "./vectorizations-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./vectorizations-example.css";
import { TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/** All user-visible copy in one object for copy editing. */
const STRINGS = {
  /** Header kicker prefix before the package function names. */
  headerPrefix: "live:",
  /** Header function identifiers (case preserved). */
  headerIds: "persistenceLandscape · persistenceImage · bettiCurve",
  /** Collapse button label when the figure is open. */
  hide: "Hide",
  /** Collapse button label when the figure is hidden. */
  show: "Show",
  /** Top-left panel heading. */
  diagramTitle: "Persistence diagram",
  /** Top-right panel heading. */
  landscapeTitle: "Persistence landscape",
  /** Bottom-left panel heading. */
  imageTitle: "Persistence image",
  /** Bottom-right panel heading. */
  bettiTitle: "Betti curve",
  /** Math suffix on the Betti curve panel heading. */
  bettiTitleMath: "β(t)",
  /** Short prompt in the diagram header. */
  diagramHint: "Drag points",
  /** Placeholder before the first computation. */
  pendingValue: "—",
  /** Placeholder inside computed panels before the first run. */
  notComputedYet: "Shown after computation.",
  /** Axis labels. */
  axisBirth: "birth",
  axisDeath: "death",
  axisPersistence: "persistence",
  axisT: "t",
  axisLambda: "λk(t)",
  axisBetti: "β(t)",
  /** Accessible description for the persistence diagram SVG. */
  diagramSvgLabel: (count: number) =>
    `Persistence diagram with ${count} draggable points plotted by birth and death.`,
  /** Accessible description for the persistence landscape SVG. */
  landscapeSvgLabel: (peak: string) =>
    `Persistence landscape layers lambda 1, lambda 2, and lambda 3 for t from 0 to 4. Peak lambda 1: ${peak}.`,
  /** Accessible description for the persistence image SVG. */
  imageSvgLabel: (resolution: number, sigma: string, peak: string) =>
    `Persistence image heat map at ${resolution} by ${resolution} resolution with sigma ${sigma} over birth and persistence from 0 to 4. Peak pixel value: ${peak}.`,
  /** Accessible description for the Betti curve SVG. */
  bettiSvgLabel: (peak: string) =>
    `Betti curve counting homology classes present at t from 0 to 4. Maximum Betti number: ${peak}.`,
  /** Image slider labels. */
  sigmaLabel: "Gaussian σ",
  resolutionLabel: "Resolution",
  /** Reset button label. */
  resetButton: "Reset",
  /** Selected point keyboard controls. */
  pointSelectLabel: "Selected point",
  birthSliderLabel: "Birth",
  deathSliderLabel: "Death",
  /** Readout labels on the panels. */
  peakPrefix: "max =",
  bettiPeakPrefix: "max β =",
  /** Disclosure summary for the numeric data table. */
  tableSummary: "Data table",
  /** Screen-reader suffix on the disclosure summary. */
  tableSummarySr: " of diagram points and computed vectorization peaks",
  /** Table caption. */
  tableCaption: (resolution: number, sigma: string) =>
    `Diagram points and summary values computed by persistenceLandscape (3 layers), persistenceImage (${resolution}×${resolution}, σ = ${sigma}), and bettiCurve. Non-integer values are rounded to 3 decimals.`,
  /** Table headers. */
  colItem: "Quantity",
  colDetail: "Parameters / coordinates",
  colValue: "Computed value",
  /** Compute button labels by run state. */
  computeIdle: "Compute vectorizations",
  computeRunning: "Computing…",
  computeDone: "Compute again",
  /** Status messages. */
  statusIdle: "First run loads the WebAssembly module (about 0.6 MB gzipped). The browser caches it across pages.",
  statusRunning: "Loading module and computing…",
  statusDone: (ms: number) => `Computed in the browser in ${ms < 1 ? ms.toFixed(2) : ms.toFixed(1)} ms.`,
  /** Explanatory caption below the figure. */
  caption:
    "Drag a point in the diagram or edit the selected point below to update all three vectorizations. The first three persistence landscape layers λ₁, λ₂, λ₃ come from persistenceLandscape. The weighted Gaussian heat map in (birth, persistence) coordinates comes from persistenceImage, using unnormalized Gaussians with σ and resolution set below (pixel values rounded to 3 decimals). The Betti curve from bettiCurve gives the step count of classes created by t and not yet destroyed.",
} as const;
type TdaModule = typeof import("@topolab/tda");

interface VectResult {
  landscape: number[][];
  landscapePeaks: number[];
  imageValues: number[];
  imageShape: [number, number];
  imagePeak: number;
  betti: number[];
  bettiPeak: number;
  ms: number;
}

const GRID = evaluationGrid();
const LAYER_COLOURS = ["var(--chart-1)", "var(--chart-2)", "var(--chart-3)"] as const;
const TICKS = [0, 1, 2, 3, 4] as const;

const W = 360;
const H = 260;
const PAD = { l: 38, r: 16, t: 18, b: 36 };
const HIT_RADIUS_SVG = 22;

function scale(d0: number, d1: number, r0: number, r1: number) {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}

const diagX = scale(DOMAIN_MIN, DOMAIN_MAX, PAD.l, W - PAD.r);
const diagY = scale(DOMAIN_MIN, DOMAIN_MAX, H - PAD.b, PAD.t);
const invDiagX = scale(PAD.l, W - PAD.r, DOMAIN_MIN, DOMAIN_MAX);
const invDiagY = scale(H - PAD.b, PAD.t, DOMAIN_MIN, DOMAIN_MAX);

function svgCoords(svg: SVGSVGElement, clientX: number, clientY: number): { x: number; y: number } {
  const rect = svg.getBoundingClientRect();
  return {
    x: ((clientX - rect.left) / rect.width) * W,
    y: ((clientY - rect.top) / rect.height) * H,
  };
}

function DiagramPanel({
  points,
  selectedIndex,
  dragging,
  onSelect,
  onDragStart,
  onDragMove,
  onDragEnd,
}: {
  points: readonly DiagramPoint[];
  selectedIndex: number;
  dragging: boolean;
  onSelect: (index: number) => void;
  onDragStart: () => void;
  onDragMove: (index: number, next: DiagramPoint) => void;
  onDragEnd: () => void;
}) {
  const svgRef = useRef<SVGSVGElement>(null);
  const activeIdx = useRef<number | null>(null);

  function handlePointerDown(e: React.PointerEvent<SVGSVGElement>) {
    if (e.button !== 0 || !svgRef.current) return;
    const pt = svgCoords(svgRef.current, e.clientX, e.clientY);
    let best: number | null = null;
    let bestDist = HIT_RADIUS_SVG;
    points.forEach((p, idx) => {
      const dist = Math.hypot(diagX(p.birth) - pt.x, diagY(p.death) - pt.y);
      if (dist <= bestDist) {
        bestDist = dist;
        best = idx;
      }
    });
    if (best === null) return;
    e.preventDefault();
    activeIdx.current = best;
    onSelect(best);
    onDragStart();
    svgRef.current.setPointerCapture(e.pointerId);
  }

  function handlePointerMove(e: React.PointerEvent<SVGSVGElement>) {
    const idx = activeIdx.current;
    if (idx === null || !svgRef.current || !svgRef.current.hasPointerCapture(e.pointerId)) return;
    const pt = svgCoords(svgRef.current, e.clientX, e.clientY);
    onDragMove(idx, clampPoint(invDiagX(pt.x), invDiagY(pt.y)));
  }

  function handlePointerEnd() {
    if (activeIdx.current === null) return;
    activeIdx.current = null;
    onDragEnd();
  }

  return (
    <svg
      ref={svgRef}
      viewBox={`0 0 ${W} ${H}`}
      className={`tda-vz__svg tda-vz__svg--drag${dragging ? " tda-vz__svg--dragging" : ""}`}
      role="img"
      aria-label={STRINGS.diagramSvgLabel(points.length)}
      onPointerDown={handlePointerDown}
      onPointerMove={handlePointerMove}
      onPointerUp={handlePointerEnd}
      onLostPointerCapture={handlePointerEnd}
    >
      <polygon
        points={`${diagX(DOMAIN_MIN)},${diagY(DOMAIN_MIN)} ${diagX(DOMAIN_MAX)},${diagY(DOMAIN_MIN)} ${diagX(DOMAIN_MAX)},${diagY(DOMAIN_MAX)}`}
        className="tda-vz__below"
      />
      {TICKS.map((v) => (
        <g key={v}>
          <line x1={PAD.l} x2={W - PAD.r} y1={diagY(v)} y2={diagY(v)} className="tda-vz__grid" />
          <line x1={diagX(v)} x2={diagX(v)} y1={PAD.t} y2={H - PAD.b} className="tda-vz__grid" />
          <text x={PAD.l - 8} y={diagY(v)} className="tda-vz__tick" textAnchor="end" dominantBaseline="middle">
            {v}
          </text>
          <text x={diagX(v)} y={H - PAD.b + 15} className="tda-vz__tick" textAnchor="middle">
            {v}
          </text>
        </g>
      ))}
      <line x1={diagX(DOMAIN_MIN)} y1={diagY(DOMAIN_MIN)} x2={diagX(DOMAIN_MAX)} y2={diagY(DOMAIN_MAX)} className="tda-vz__diag" />
      {points.map((p, i) => {
        const cx = diagX(p.birth);
        const cy = diagY(p.death);
        return (
          <g key={i}>
            {i === selectedIndex ? <circle cx={cx} cy={cy} r={11} className="tda-vz__ring" /> : null}
            <circle cx={cx} cy={cy} r={6} className="tda-vz__pt" />
            <text x={cx + 9} y={cy - 6} className="tda-vz__pt-label" textAnchor="start">
              P{i + 1}
            </text>
          </g>
        );
      })}
      <text x={(PAD.l + W - PAD.r) / 2} y={H - 4} className="tda-vz__label" textAnchor="middle">
        {STRINGS.axisBirth}
      </text>
      <text x={PAD.l} y={10} className="tda-vz__label" textAnchor="start">
        {STRINGS.axisDeath}
      </text>
    </svg>
  );
}

function LandscapePanel({ result }: { result: VectResult | null }) {
  const yMax = 2;
  const x = scale(DOMAIN_MIN, DOMAIN_MAX, PAD.l, W - PAD.r);
  const y = scale(0, yMax, H - PAD.b, PAD.t);
  const peakText = result ? formatFixed(result.landscapePeaks[0] ?? 0) : STRINGS.pendingValue;

  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="tda-vz__svg" role="img" aria-label={STRINGS.landscapeSvgLabel(peakText)}>
      {[0, 0.5, 1, 1.5, 2].map((v) => (
        <g key={v}>
          <line x1={PAD.l} x2={W - PAD.r} y1={y(v)} y2={y(v)} className="tda-vz__grid" />
          <text x={PAD.l - 8} y={y(v)} className="tda-vz__tick" textAnchor="end" dominantBaseline="middle">
            {v.toFixed(1)}
          </text>
        </g>
      ))}
      {TICKS.map((v) => (
        <text key={v} x={x(v)} y={H - PAD.b + 15} className="tda-vz__tick" textAnchor="middle">
          {v}
        </text>
      ))}
      {result ? (
        result.landscape.map((layer, idx) => (
          <path
            key={idx}
            d={polylinePath(GRID, layer, x, y)}
            className="tda-vz__curve"
            style={{ stroke: LAYER_COLOURS[idx % LAYER_COLOURS.length] }}
          />
        ))
      ) : (
        <text x={(PAD.l + W - PAD.r) / 2} y={(PAD.t + H - PAD.b) / 2} className="tda-vz__pending" textAnchor="middle">
          {STRINGS.notComputedYet}
        </text>
      )}
      <text x={(PAD.l + W - PAD.r) / 2} y={H - 4} className="tda-vz__label" textAnchor="middle">
        {STRINGS.axisT}
      </text>
      <text x={PAD.l} y={10} className="tda-vz__label" textAnchor="start">
        {STRINGS.axisLambda}
      </text>
    </svg>
  );
}

function ImagePanel({
  result,
  resolution,
  sigma,
}: {
  result: VectResult | null;
  resolution: number;
  sigma: number;
}) {
  const x = scale(IMAGE_BOUNDS.birthMin, IMAGE_BOUNDS.birthMax, PAD.l, W - PAD.r);
  const y = scale(IMAGE_BOUNDS.persMin, IMAGE_BOUNDS.persMax, H - PAD.b, PAD.t);
  const plotW = W - PAD.l - PAD.r;
  const plotH = H - PAD.t - PAD.b;
  const peakText = result ? formatFixed(result.imagePeak) : STRINGS.pendingValue;

  const rows = result ? result.imageShape[0] : resolution;
  const cols = result ? result.imageShape[1] : resolution;
  const cellW = plotW / cols;
  const cellH = plotH / rows;

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      className="tda-vz__svg"
      role="img"
      aria-label={STRINGS.imageSvgLabel(resolution, formatFixed(sigma, 2), peakText)}
    >
      <rect x={PAD.l} y={PAD.t} width={plotW} height={plotH} className="tda-vz__img-frame" />
      {result && result.imagePeak > 0
        ? result.imageValues.map((val, idx) => {
            const r = Math.floor(idx / cols);
            const c = idx % cols;
            const norm = val / result.imagePeak;
            if (norm < 0.005) return null;
            // Row 0 is the lowest persistence (bottom of the plot), per persistenceImage docs.
            const rx = PAD.l + c * cellW;
            const ry = H - PAD.b - (r + 1) * cellH;
            return (
              <rect
                key={idx}
                x={rx}
                y={ry}
                width={cellW + 0.4}
                height={cellH + 0.4}
                className="tda-vz__pixel"
                fillOpacity={Math.min(1, norm)}
              />
            );
          })
        : null}
      {!result ? (
        <text x={(PAD.l + W - PAD.r) / 2} y={(PAD.t + H - PAD.b) / 2} className="tda-vz__pending" textAnchor="middle">
          {STRINGS.notComputedYet}
        </text>
      ) : null}
      {TICKS.map((v) => (
        <g key={v}>
          <text x={PAD.l - 8} y={y(v)} className="tda-vz__tick" textAnchor="end" dominantBaseline="middle">
            {v}
          </text>
          <text x={x(v)} y={H - PAD.b + 15} className="tda-vz__tick" textAnchor="middle">
            {v}
          </text>
        </g>
      ))}
      <text x={(PAD.l + W - PAD.r) / 2} y={H - 4} className="tda-vz__label" textAnchor="middle">
        {STRINGS.axisBirth}
      </text>
      <text x={PAD.l} y={10} className="tda-vz__label" textAnchor="start">
        {STRINGS.axisPersistence}
      </text>
    </svg>
  );
}

function BettiPanel({ result, pointCount }: { result: VectResult | null; pointCount: number }) {
  const yMax = Math.max(pointCount, 4);
  const x = scale(DOMAIN_MIN, DOMAIN_MAX, PAD.l, W - PAD.r);
  const y = scale(0, yMax, H - PAD.b, PAD.t);
  const peakText = result ? String(result.bettiPeak) : STRINGS.pendingValue;
  const lineD = result ? stepPath(GRID, result.betti, x, y) : "";
  const areaD = result ? `${lineD}L${x(DOMAIN_MAX).toFixed(1)},${y(0).toFixed(1)}L${x(DOMAIN_MIN).toFixed(1)},${y(0).toFixed(1)}Z` : "";

  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="tda-vz__svg" role="img" aria-label={STRINGS.bettiSvgLabel(peakText)}>
      {Array.from({ length: yMax + 1 }, (_, v) => (
        <g key={v}>
          <line x1={PAD.l} x2={W - PAD.r} y1={y(v)} y2={y(v)} className="tda-vz__grid" />
          <text x={PAD.l - 8} y={y(v)} className="tda-vz__tick" textAnchor="end" dominantBaseline="middle">
            {v}
          </text>
        </g>
      ))}
      {TICKS.map((v) => (
        <text key={v} x={x(v)} y={H - PAD.b + 15} className="tda-vz__tick" textAnchor="middle">
          {v}
        </text>
      ))}
      {result ? (
        <>
          <path d={areaD} className="tda-vz__betti-fill" />
          <path d={lineD} className="tda-vz__betti-line" />
        </>
      ) : (
        <text x={(PAD.l + W - PAD.r) / 2} y={(PAD.t + H - PAD.b) / 2} className="tda-vz__pending" textAnchor="middle">
          {STRINGS.notComputedYet}
        </text>
      )}
      <text x={(PAD.l + W - PAD.r) / 2} y={H - 4} className="tda-vz__label" textAnchor="middle">
        {STRINGS.axisT}
      </text>
      <text x={PAD.l} y={10} className="tda-vz__label" textAnchor="start">
        {STRINGS.axisBetti}
      </text>
    </svg>
  );
}

export function VectorizationsExample() {
  const idPrefix = useId();
  const figureRef = useRef<HTMLElement>(null);
  const tdaRef = useRef<TdaModule | null>(null);
  const rafRef = useRef<number>(0);

  const [points, setPoints] = useState<DiagramPoint[]>(() => clonePoints(INITIAL_POINTS));
  const [sigma, setSigma] = useState<number>(DEFAULT_SIGMA);
  const [resolution, setResolution] = useState<number>(DEFAULT_RESOLUTION);
  const [selectedIndex, setSelectedIndex] = useState<number>(0);
  const [dragging, setDragging] = useState<boolean>(false);
  const [result, setResult] = useState<VectResult | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({
    status: "idle",
  });
  const [collapsed, setCollapsed] = useState<boolean>(false);

  const latestRef = useRef({ points, sigma, resolution });
  latestRef.current = { points, sigma, resolution };

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  function runWithLoaded(tda: TdaModule, pts: readonly DiagramPoint[], sig: number, res: number) {
    const flat = flattenDiagram(pts);
    const start = performance.now();
    const landscape = tda.persistenceLandscape(flat, { grid: GRID, layers: LANDSCAPE_LAYERS });
    const image = tda.persistenceImage(flat, { resolution: res, sigma: sig, bounds: IMAGE_BOUNDS });
    const bettiCurves = tda.bettiCurve({ pairs: [Float64Array.from(flat)], scale: "value", coeff: 2 }, GRID);
    const ms = performance.now() - start;

    const landPlain = landscape.map((l) => Array.from(l));
    const imgPlain = Array.from(image.values);
    const bettiPlain = Array.from(bettiCurves[0]!);
    setResult({
      landscape: landPlain,
      landscapePeaks: landPlain.map((l) => arrayMax(l)),
      imageValues: imgPlain,
      imageShape: image.shape,
      imagePeak: arrayMax(imgPlain),
      betti: bettiPlain,
      bettiPeak: arrayMax(bettiPlain),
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
      const { points: curPts, sigma: curSig, resolution: curRes } = latestRef.current;
      runWithLoaded(tda, curPts, curSig, curRes);
    } catch (e) {
      setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
    }
  }

  function scheduleRecompute(nextPts: readonly DiagramPoint[], nextSig: number, nextRes: number) {
    if (!tdaRef.current) return;
    if (rafRef.current) cancelAnimationFrame(rafRef.current);
    rafRef.current = requestAnimationFrame(() => {
      rafRef.current = 0;
      if (tdaRef.current) runWithLoaded(tdaRef.current, nextPts, nextSig, nextRes);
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

  function updatePoint(index: number, next: DiagramPoint) {
    const nextPts = points.map((p, i) => (i === index ? next : p));
    setPoints(nextPts);
    scheduleRecompute(nextPts, sigma, resolution);
  }

  function handleSigmaChange(nextSig: number) {
    setSigma(nextSig);
    scheduleRecompute(points, nextSig, resolution);
  }

  function handleResolutionChange(nextRes: number) {
    setResolution(nextRes);
    scheduleRecompute(points, sigma, nextRes);
  }

  function handleReset() {
    const nextPts = clonePoints(INITIAL_POINTS);
    setPoints(nextPts);
    setSigma(DEFAULT_SIGMA);
    setResolution(DEFAULT_RESOLUTION);
    scheduleRecompute(nextPts, DEFAULT_SIGMA, DEFAULT_RESOLUTION);
  }

  const activePoint = points[selectedIndex]!;
  const sigmaId = `${idPrefix}-sigma`;
  const resId = `${idPrefix}-res`;
  const pointSelectId = `${idPrefix}-pt`;
  const birthId = `${idPrefix}-birth`;
  const deathId = `${idPrefix}-death`;
  const tableCaptionId = `${idPrefix}-caption`;

  return (
    <figure
      className="tda-vz not-content"
      data-testid="vectorizations-example"
      data-collapsed={collapsed}
      ref={figureRef}
    >
      <div className="tda-vz__head">
        <span className="tda-vz__head-label">
          {STRINGS.headerPrefix} <span className="tda-vz__id">{STRINGS.headerIds}</span>
        </span>
        <button
          type="button"
          className="tda-vz__toggle"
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
          <div className="tda-vz__panels">
            <div className="tda-vz__panel">
              <div className="tda-vz__panel-head">
                <p className="tda-vz__title">{STRINGS.diagramTitle}</p>
                <span className="tda-vz__metric">{STRINGS.diagramHint}</span>
              </div>
              <DiagramPanel
                points={points}
                selectedIndex={selectedIndex}
                dragging={dragging}
                onSelect={setSelectedIndex}
                onDragStart={() => setDragging(true)}
                onDragMove={updatePoint}
                onDragEnd={() => setDragging(false)}
              />
            </div>

            <div className="tda-vz__panel">
              <div className="tda-vz__panel-head">
                <p className="tda-vz__title">{STRINGS.landscapeTitle}</p>
                <span className="tda-vz__metric" data-testid="vz-landscape-peak">
                  λ₁ {STRINGS.peakPrefix}{" "}
                  <span className="num">
                    {result ? formatFixed(result.landscapePeaks[0] ?? 0) : STRINGS.pendingValue}
                  </span>
                </span>
              </div>
              <LandscapePanel result={result} />
            </div>

            <div className="tda-vz__panel">
              <div className="tda-vz__panel-head">
                <p className="tda-vz__title">
                  {STRINGS.imageTitle} ({resolution}×{resolution})
                </p>
                <span className="tda-vz__metric" data-testid="vz-image-peak">
                  {STRINGS.peakPrefix}{" "}
                  <span className="num">{result ? formatFixed(result.imagePeak) : STRINGS.pendingValue}</span>
                </span>
              </div>
              <ImagePanel result={result} resolution={resolution} sigma={sigma} />
            </div>

            <div className="tda-vz__panel">
              <div className="tda-vz__panel-head">
                <p className="tda-vz__title">
                  {STRINGS.bettiTitle} <span className="tda-vz__math">{STRINGS.bettiTitleMath}</span>
                </p>
                <span className="tda-vz__metric" data-testid="vz-betti-peak">
                  {STRINGS.bettiPeakPrefix}{" "}
                  <span className="num">{result ? result.bettiPeak : STRINGS.pendingValue}</span>
                </span>
              </div>
              <BettiPanel result={result} pointCount={points.length} />
            </div>
          </div>

          <ul className="tda-vz__legend" role="list">
            {LAYER_COLOURS.map((color, idx) => (
              <li key={idx}>
                <span className="tda-vz__swatch" style={{ background: color }} aria-hidden="true" />
                <span>
                  λ<sub>{idx + 1}</sub>:{" "}
                  <span className="num">
                    {result ? formatFixed(result.landscapePeaks[idx] ?? 0) : STRINGS.pendingValue}
                  </span>
                </span>
              </li>
            ))}
          </ul>

          <div className="tda-vz__controls">
            <div className="tda-vz__img-controls">
              <div className="tda-vz__slider-wrap">
                <label htmlFor={sigmaId} className="tda-vz__control-label">
                  {STRINGS.sigmaLabel}: <span className="num">{formatFixed(sigma, 2)}</span>
                </label>
                <input
                  id={sigmaId}
                  type="range"
                  className="tda-vz__range"
                  data-testid="vz-sigma"
                  min={MIN_SIGMA}
                  max={MAX_SIGMA}
                  step={0.05}
                  value={sigma}
                  onChange={(e) => handleSigmaChange(Number(e.target.value))}
                />
              </div>

              <div className="tda-vz__slider-wrap">
                <label htmlFor={resId} className="tda-vz__control-label">
                  {STRINGS.resolutionLabel}:{" "}
                  <span className="num">
                    {resolution}×{resolution}
                  </span>
                </label>
                <input
                  id={resId}
                  type="range"
                  className="tda-vz__range"
                  data-testid="vz-resolution"
                  min={MIN_RESOLUTION}
                  max={MAX_RESOLUTION}
                  step={2}
                  value={resolution}
                  onChange={(e) => handleResolutionChange(Number(e.target.value))}
                />
              </div>

              <button type="button" className="tda-vz__btn" onClick={handleReset}>
                {STRINGS.resetButton}
              </button>
            </div>

            <div className="tda-vz__point-editor">
              <div className="tda-vz__select-wrap">
                <label htmlFor={pointSelectId} className="tda-vz__control-label">
                  {STRINGS.pointSelectLabel}
                </label>
                <select
                  id={pointSelectId}
                  className="tda-vz__select"
                  value={selectedIndex}
                  onChange={(e) => setSelectedIndex(Number(e.target.value))}
                >
                  {points.map((p, idx) => (
                    <option key={idx} value={idx}>
                      P{idx + 1} ({formatFixed(p.birth, 2)}, {formatFixed(p.death, 2)})
                    </option>
                  ))}
                </select>
              </div>

              <div className="tda-vz__slider-wrap">
                <label htmlFor={birthId} className="tda-vz__control-label">
                  {STRINGS.birthSliderLabel}: <span className="num">{formatFixed(activePoint.birth, 2)}</span>
                </label>
                <input
                  id={birthId}
                  type="range"
                  className="tda-vz__range"
                  min={DOMAIN_MIN}
                  max={activePoint.death}
                  step={0.05}
                  value={activePoint.birth}
                  onChange={(e) => updatePoint(selectedIndex, clampPoint(Number(e.target.value), activePoint.death))}
                />
              </div>

              <div className="tda-vz__slider-wrap">
                <label htmlFor={deathId} className="tda-vz__control-label">
                  {STRINGS.deathSliderLabel}: <span className="num">{formatFixed(activePoint.death, 2)}</span>
                </label>
                <input
                  id={deathId}
                  type="range"
                  className="tda-vz__range"
                  min={activePoint.birth}
                  max={DOMAIN_MAX}
                  step={0.05}
                  value={activePoint.death}
                  onChange={(e) => updatePoint(selectedIndex, clampPoint(activePoint.birth, Number(e.target.value)))}
                />
              </div>
            </div>
          </div>

          <details className="tda-vz__data">
            <summary>
              {STRINGS.tableSummary}
              <span className="sr-only">{STRINGS.tableSummarySr}</span>
            </summary>
            <div className="tda-vz__table-wrap" tabIndex={0} role="region" aria-labelledby={tableCaptionId}>
              <table>
                <caption id={tableCaptionId}>{STRINGS.tableCaption(resolution, formatFixed(sigma, 2))}</caption>
                <thead>
                  <tr>
                    <th scope="col">{STRINGS.colItem}</th>
                    <th scope="col">{STRINGS.colDetail}</th>
                    <th scope="col">{STRINGS.colValue}</th>
                  </tr>
                </thead>
                <tbody>
                  {points.map((p, idx) => (
                    <tr key={`pt-${idx}`}>
                      <th scope="row">Point P{idx + 1}</th>
                      <td className="num">
                        ({formatFixed(p.birth, 2)}, {formatFixed(p.death, 2)})
                      </td>
                      <td className="num">persistence = {formatFixed(p.death - p.birth, 2)}</td>
                    </tr>
                  ))}
                  {result ? (
                    <>
                      {result.landscapePeaks.map((peak, idx) => (
                        <tr key={`l-${idx}`}>
                          <th scope="row">Landscape λ{idx + 1}</th>
                          <td>{GRID.length} grid points on [0, 4]</td>
                          <td className="num">max = {formatFixed(peak)}</td>
                        </tr>
                      ))}
                      <tr>
                        <th scope="row">Persistence image</th>
                        <td className="num">
                          {result.imageShape[0]}×{result.imageShape[1]}, σ = {formatFixed(sigma, 2)}
                        </td>
                        <td className="num">max = {formatFixed(result.imagePeak)}</td>
                      </tr>
                      <tr>
                        <th scope="row">Betti curve</th>
                        <td>{GRID.length} grid points on [0, 4]</td>
                        <td className="num">max β = {result.bettiPeak}</td>
                      </tr>
                    </>
                  ) : (
                    <tr>
                      <td colSpan={3}>{STRINGS.notComputedYet}</td>
                    </tr>
                  )}
                </tbody>
              </table>
            </div>
          </details>

          <figcaption className="tda-vz__caption">{STRINGS.caption}</figcaption>

          <div className="tda-vz__run">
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

export default VectorizationsExample;
