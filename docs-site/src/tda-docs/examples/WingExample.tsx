import { useEffect, useId, useRef, useState } from "react";
import {
  DEFAULT_EPS,
  DEFAULT_THETA_DEG,
  DIAGRAM_TICKS,
  EPS_MAX,
  EPS_STEP,
  MAX_THETA_DEG,
  MIN_THETA_DEG,
  NORMALS_K,
  POINTS_COUNT,
  SPINE_RATIO,
  THETA_STEP_DEG,
  countSimplicesAt,
  curvatureSummary,
  degToRad,
  edgesPath,
  extractPairs,
  extractSimplices,
  fmt,
  longestFinite,
  sampleBean,
  trianglesPath,
  wingPolygonPoints,
  type CurvatureSummary,
  type DiagramPair,
  type Simplices2D,
  type WingRecord,
} from "./wing-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./wing-example.css";
import { TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/**
 * Interactive figure for the Wing complex guide: draws the 24-point planar curve of varying curvature,
 * the curvature-adaptive concave hexagon wings returned by `wings()`, the flag complex at scale ε, and
 * its persistence diagram from `wingPersistence()`. Theme variables only.
 */

const STRINGS = {
  /** Header prefix before the package function name. */
  headerPrefix: "live: ",
  /** Package function name shown in the header. */
  headerFn: "wingPersistence",
  /** Collapse button label when open. */
  hide: "Hide",
  /** Collapse button label when collapsed. */
  show: "Show",
  /** Title of the left geometry and complex panel. */
  geomTitle: "Wings and complex",
  /** Title of the right persistence diagram panel. */
  diagTitle: "Persistence diagram (H0, H1)",
  /** Live Betti readout shown next to the geometry panel title. */
  bettiInline: (b0: number, b1: number) => `β0 = ${b0}, β1 = ${b1}`,
  /** Accessible label for the wings and complex SVG. */
  geomAria: (eps: number, thetaDeg: number) =>
    `Twenty-four planar points on a curve of varying curvature with concave hexagon wings (angle ${thetaDeg} degrees) and wing complex at scale ${fmt(eps, 2)}`,
  /** Accessible label for the persistence diagram SVG. */
  diagAria: (eps: number, thetaDeg: number) =>
    `Wing complex persistence diagram in H0 and H1 for wing angle ${thetaDeg} degrees with scale cursor at ${fmt(eps, 2)}`,
  /** Placeholder inside the diagram before computation runs in manual mode. */
  pendingDiagram: "Diagram appears after computation.",
  /** Horizontal axis label on the persistence diagram. */
  axisBirth: "birth",
  /** Vertical axis label on the persistence diagram. */
  axisDeath: "death",
  /** Infinity line label on the persistence diagram. */
  axisInf: "∞",
  /** Label for the scale slider. */
  epsLabel: "Wing scale ε",
  /** Readout for the scale slider. */
  epsReadout: (eps: number) => `ε = ${fmt(eps, 2)}`,
  /** Label for the wing angle slider. */
  thetaLabel: "Wing angle θ",
  /** Readout for the wing angle slider in degrees and radians. */
  thetaReadout: (deg: number) => `θ = ${deg}° (${fmt(degToRad(deg))} rad)`,
  /** Accessible label for the legend list. */
  legendAria: "Figure legend",
  /** Legend item for H0 classes and wings. */
  legendH0: "H0 / wings",
  /** Legend item for H1 classes and triangles. */
  legendH1: "H1 / triangles",
  /** Legend item for estimated normal ticks. */
  legendNormal: "unit normal α",
  /** Legend item explaining the shaded active region on the diagram. */
  legendAlive: "shaded: classes present at ε (birth ≤ ε < death)",
  /** Heading for the main H1 summary block. */
  summaryH1Label: (edges: number, triangles: number) => `Main H1 · ${edges} edges, ${triangles} triangles`,
  /** Value for the main H1 summary block. */
  summaryH1Value: (p: DiagramPair | null) =>
    p ? `[${fmt(p.birth)}, ${fmt(p.death)}) · persistence ${fmt(p.death - p.birth)}` : "none",
  /** Heading for the curvature summary block. */
  summaryCurvatureLabel: (stats: CurvatureSummary) => {
    const srcText = Object.entries(stats.sources)
      .map(([k, n]) => `${n} ${k}`)
      .join(", ");
    return `Normals (${srcText})`;
  },
  /** Value for the curvature radius range. */
  summaryCurvatureValue: (stats: CurvatureSummary) =>
    `Curvature radius R ∈ [${fmt(stats.minRadius, 2)}, ${fmt(stats.maxRadius, 2)}]`,
  /** Summary toggle label for the persistence pairs data table. */
  pairsTableSummary: "Data table: persistence pairs (H0, H1)",
  /** Caption for the persistence pairs data table, stating rounding. */
  pairsTableCaption: (thetaDeg: number, eps: number) =>
    `H0 and H1 persistence pairs of the wing complex (q = 1/3, θ = ${thetaDeg}°, normals = ${NORMALS_K}). Scale cursor at ε = ${fmt(eps, 2)}. Values are rounded to three decimals.`,
  /** Summary toggle label for the wing geometry data table. */
  wingsTableSummary: "Data table: fitted wings, normals, and curvature radii",
  /** Caption for the wing geometry data table, stating rounding. */
  wingsTableCaption: (thetaDeg: number) =>
    `${POINTS_COUNT} fitted wings returned by wings() (q = 1/3, θ = ${thetaDeg}°, normals = ${NORMALS_K}). Values are rounded to three decimals.`,
  /** Table column header: dimension. */
  colDim: "Dimension",
  /** Table column header: birth. */
  colBirth: "Birth",
  /** Table column header: death. */
  colDeath: "Death",
  /** Table column header: persistence. */
  colPersistence: "Persistence",
  /** Table column header: point index. */
  colIndex: "Point",
  /** Table column header: point coordinates. */
  colPoint: "(x, y)",
  /** Table column header: unit normal vector. */
  colNormal: "Normal α",
  /** Table column header: normal provenance. */
  colSource: "Source",
  /** Table column header: curvature radius. */
  colRadius: "Curvature radius",
  /** Explanatory figure caption. */
  caption:
    "Twenty-four planar points lie on a curve of varying curvature (q = 1/3, normals = 6). Each concave hexagon is a wing from wings() at scale ε, with estimated unit normal α shown as a tick. Normals point outward on the convex lobes and flip across the two inflection points of the upper indentation. Edges and triangles enter when wings meet pairwise. The H1 class is created when neighbouring wings bridge the curve and destroyed when wings cross the interior. Values are rounded to three decimals.",
  /** Run button label before first run. */
  btnCompute: "Compute wings",
  /** Run button label while computing. */
  btnRunning: "Computing…",
  /** Run button label after a run completes. */
  btnAgain: "Compute again",
  /** Initial status message before WASM loads. */
  statusIdle:
    "The first run loads the WebAssembly module (about 0.6 MB gzipped). The browser reuses it across pages.",
  /** Status message after computing in the browser. */
  statusDone: (ms: number, thetaDeg: number, simplices: number) =>
    `Computed in the browser: ${ms.toFixed(1)} ms (θ = ${thetaDeg}°, ${simplices} simplices).`,
};
const POINTS = sampleBean();

const W = 360;
const H = 250;
const PAD = { l: 38, r: 14, t: 22, b: 34 };

/** Isotropic world-to-SVG projection centered on the bean curve (72 px per world unit). */
const WORLD_SCALE = 72;
const WORLD_Y_MID = -0.35;
const sxWorld = (x: number) => W / 2 + x * WORLD_SCALE;
const syWorld = (y: number) => H / 2 - (y - WORLD_Y_MID) * WORLD_SCALE;
const NORMAL_TICK_LEN = 0.2;

function linear(d0: number, d1: number, r0: number, r1: number) {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}

type TdaModule = typeof import("@topolab/tda");
type Diagram = ReturnType<TdaModule["wingPersistence"]>;

interface Computed {
  wings: WingRecord[];
  simplices: Simplices2D;
  pairs: DiagramPair[];
  diagram: Diagram;
  simplexCount: number;
  curvature: CurvatureSummary;
}

function WingsPanel({
  wings,
  simplices,
  eps,
  ariaLabel,
}: {
  wings: WingRecord[] | null;
  simplices: Simplices2D | null;
  eps: number;
  ariaLabel: string;
}) {
  const clipId = useId();
  const triD = simplices ? trianglesPath(simplices.triangles, POINTS, eps, sxWorld, syWorld) : "";
  const edgeD = simplices ? edgesPath(simplices.edges, POINTS, eps, sxWorld, syWorld) : "";

  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="tda-wg__svg" role="img" aria-label={ariaLabel}>
      <defs>
        <clipPath id={clipId}>
          <rect x={1} y={1} width={W - 2} height={H - 2} rx={3} />
        </clipPath>
      </defs>
      <g clipPath={`url(#${clipId})`}>
        {triD ? <path d={triD} className="tda-wg__tri" /> : null}
        {wings
          ? wings.map((w, i) => (
              <polygon key={i} points={wingPolygonPoints(w, eps, sxWorld, syWorld)} className="tda-wg__wing" />
            ))
          : null}
        {edgeD ? <path d={edgeD} className="tda-wg__edge" /> : null}
        {wings
          ? wings.map((w, i) => (
              <line
                key={`n-${i}`}
                x1={sxWorld(w.point[0])}
                y1={syWorld(w.point[1])}
                x2={sxWorld(w.point[0] + NORMAL_TICK_LEN * w.normal[0])}
                y2={syWorld(w.point[1] + NORMAL_TICK_LEN * w.normal[1])}
                className="tda-wg__normal"
              />
            ))
          : null}
        {POINTS.map((p, i) => (
          <circle key={i} cx={sxWorld(p[0])} cy={syWorld(p[1])} r={2.6} className="tda-wg__point" />
        ))}
      </g>
      <rect x={0.5} y={0.5} width={W - 1} height={H - 1} rx={3} className="tda-wg__frame" />
    </svg>
  );
}

function DiagramPanel({
  pairs,
  eps,
  ariaLabel,
}: {
  pairs: DiagramPair[] | null;
  eps: number;
  ariaLabel: string;
}) {
  const inf = EPS_MAX * 1.12;
  const x = linear(0, EPS_MAX, PAD.l, W - PAD.r);
  const y = linear(0, inf, H - PAD.b, PAD.t);
  const ex = x(Math.min(eps, EPS_MAX));
  const ey = y(Math.min(eps, EPS_MAX));

  const h0 = pairs ? pairs.filter((p) => p.dim === 0) : [];
  const h1 = pairs ? pairs.filter((p) => p.dim === 1) : [];

  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="tda-wg__svg" role="img" aria-label={ariaLabel}>
      <rect
        x={PAD.l}
        y={PAD.t}
        width={Math.max(ex - PAD.l, 0)}
        height={Math.max(ey - PAD.t, 0)}
        className="tda-wg__alive-box"
      />
      <line x1={x(0)} y1={y(0)} x2={x(EPS_MAX)} y2={y(EPS_MAX)} className="tda-wg__diag" />
      <line x1={PAD.l} x2={W - PAD.r} y1={y(inf)} y2={y(inf)} className="tda-wg__grid" />
      <text x={PAD.l - 6} y={y(inf)} className="tda-wg__tick tda-wg__inf" textAnchor="end" dominantBaseline="middle">
        {STRINGS.axisInf}
      </text>
      {DIAGRAM_TICKS.map((v) => (
        <g key={v}>
          <line x1={PAD.l} x2={W - PAD.r} y1={y(v)} y2={y(v)} className="tda-wg__grid" />
          <text x={PAD.l - 6} y={y(v)} className="tda-wg__tick" textAnchor="end" dominantBaseline="middle">
            {v.toFixed(1)}
          </text>
          <text x={x(v)} y={H - PAD.b + 14} className="tda-wg__tick" textAnchor="middle">
            {v.toFixed(1)}
          </text>
        </g>
      ))}
      <line x1={ex} x2={ex} y1={PAD.t} y2={ey} className="tda-wg__cursor" />
      <line x1={PAD.l} x2={ex} y1={ey} y2={ey} className="tda-wg__cursor" />
      {pairs === null ? (
        <text x={(PAD.l + W - PAD.r) / 2} y={(PAD.t + H - PAD.b) / 2} className="tda-wg__label" textAnchor="middle">
          {STRINGS.pendingDiagram}
        </text>
      ) : (
        <>
          {h0.map((p, i) => {
            const alive = p.birth <= eps && eps < p.death;
            const cy = y(p.death === Infinity ? inf : Math.min(p.death, EPS_MAX));
            return (
              <circle
                key={`h0-${i}`}
                cx={x(Math.min(p.birth, EPS_MAX))}
                cy={cy}
                r={3.5}
                className={`tda-wg__dot tda-wg__dot--h0${alive ? "" : " tda-wg__dot--dim"}`}
              />
            );
          })}
          {h1.map((p, i) => {
            const alive = p.birth <= eps && eps < p.death;
            const cy = y(p.death === Infinity ? inf : Math.min(p.death, EPS_MAX));
            return (
              <circle
                key={`h1-${i}`}
                cx={x(Math.min(p.birth, EPS_MAX))}
                cy={cy}
                r={5}
                className={`tda-wg__dot tda-wg__dot--h1${alive ? "" : " tda-wg__dot--dim"}`}
              />
            );
          })}
        </>
      )}
      <text x={(PAD.l + W - PAD.r) / 2} y={H - 4} className="tda-wg__label" textAnchor="middle">
        {STRINGS.axisBirth}
      </text>
      <text x={PAD.l - 6} y={9} className="tda-wg__label" textAnchor="end">
        {STRINGS.axisDeath}
      </text>
    </svg>
  );
}

function PairsTable({ pairs, thetaDeg, eps }: { pairs: DiagramPair[]; thetaDeg: number; eps: number }) {
  const ordered = [...pairs.filter((p) => p.dim === 1), ...pairs.filter((p) => p.dim === 0)];
  return (
    <div className="tda-wg__table-wrap">
      <table>
        <caption>{STRINGS.pairsTableCaption(thetaDeg, eps)}</caption>
        <thead>
          <tr>
            <th scope="col">{STRINGS.colDim}</th>
            <th scope="col">{STRINGS.colBirth}</th>
            <th scope="col">{STRINGS.colDeath}</th>
            <th scope="col">{STRINGS.colPersistence}</th>
          </tr>
        </thead>
        <tbody>
          {ordered.map((p, i) => (
            <tr key={i}>
              <td>H{p.dim}</td>
              <td>{fmt(p.birth)}</td>
              <td>{fmt(p.death)}</td>
              <td>{p.death === Infinity ? STRINGS.axisInf : fmt(p.death - p.birth)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

function WingsTable({ wings, thetaDeg }: { wings: WingRecord[]; thetaDeg: number }) {
  return (
    <div className="tda-wg__table-wrap">
      <table>
        <caption>{STRINGS.wingsTableCaption(thetaDeg)}</caption>
        <thead>
          <tr>
            <th scope="col">{STRINGS.colIndex}</th>
            <th scope="col">{STRINGS.colPoint}</th>
            <th scope="col">{STRINGS.colNormal}</th>
            <th scope="col">{STRINGS.colSource}</th>
            <th scope="col">{STRINGS.colRadius}</th>
          </tr>
        </thead>
        <tbody>
          {wings.map((w, i) => (
            <tr key={i}>
              <th scope="row">{i + 1}</th>
              <td>
                ({fmt(w.point[0])}, {fmt(w.point[1])})
              </td>
              <td>
                ({fmt(w.normal[0])}, {fmt(w.normal[1])})
              </td>
              <td>{w.normalSource}</td>
              <td>{fmt(w.curvatureRadius)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

export function WingExample() {
  const figure = useRef<HTMLElement>(null);
  const tdaRef = useRef<TdaModule | null>(null);
  const rafRef = useRef(0);
  const thetaRef = useRef(DEFAULT_THETA_DEG);

  const [eps, setEps] = useState(DEFAULT_EPS);
  const [thetaDeg, setThetaDeg] = useState(DEFAULT_THETA_DEG);
  const [computed, setComputed] = useState<Computed | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({
    status: "idle",
  });
  const [collapsed, setCollapsed] = useState(false);

  // Restore the reader's last Hide/Show choice after hydration (SSR renders open).
  useEffect(() => setCollapsed(figuresCollapsed()), []);

  function runWingSync(tda: TdaModule, deg: number): Computed & { ms: number } {
    const pc = tda.pointCloud(POINTS);
    const theta = degToRad(deg);
    const start = performance.now();
    const rawWings = tda.wings(pc, { q: SPINE_RATIO, theta, normals: NORMALS_K });
    const wp = tda.wingPersistence(pc, {
      q: SPINE_RATIO,
      theta,
      normals: NORMALS_K,
      maxSimplexDim: 2,
      complex: true,
    });
    const ms = performance.now() - start;
    const wings: WingRecord[] = rawWings.map((w) => ({
      point: [w.point[0]!, w.point[1]!],
      normal: [w.normal[0]!, w.normal[1]!],
      normalSource: w.normalSource,
      curvatureRadius: w.curvatureRadius,
      neighborhoodScale: w.neighborhoodScale,
      outline: w.outline.map((v) => [v[0]!, v[1]!]),
    }));
    const simplices = extractSimplices(wp.complex!);
    return {
      wings,
      simplices,
      pairs: extractPairs(wp.pairs),
      diagram: wp,
      simplexCount: wp.complex!.filtrations.length,
      curvature: curvatureSummary(wings),
      ms,
    };
  }

  async function compute(targetDeg = thetaRef.current) {
    setRun({ status: "running" });
    try {
      const tda = tdaRef.current ?? (await import("@topolab/tda"));
      await tda.load();
      tdaRef.current = tda;
      const fresh = runWingSync(tda, targetDeg);
      setComputed(fresh);
      setRun({
        status: "done",
        text: STRINGS.statusDone(fresh.ms, targetDeg, fresh.simplexCount),
      });
    } catch (e) {
      setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
    }
  }

  function handleThetaChange(nextDeg: number) {
    thetaRef.current = nextDeg;
    setThetaDeg(nextDeg);
    if (!tdaRef.current || !computed) return;
    cancelAnimationFrame(rafRef.current);
    rafRef.current = requestAnimationFrame(() => {
      const tda = tdaRef.current;
      if (!tda) return;
      const fresh = runWingSync(tda, thetaRef.current);
      setComputed(fresh);
      setRun({
        status: "done",
        text: STRINGS.statusDone(fresh.ms, thetaRef.current, fresh.simplexCount),
      });
    });
  }

  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel =
        mode === "auto" && figure.current && !figuresCollapsed()
          ? whenVisible(figure.current, () => void compute(thetaRef.current))
          : () => {};
    };
    arm(liveMode());
    const off = onLiveMode((mode) => {
      if (!tdaRef.current) arm(mode);
    });
    return () => {
      cancel();
      off();
      cancelAnimationFrame(rafRef.current);
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  const betti =
    computed && tdaRef.current ? Array.from(tdaRef.current.bettiNumbers(computed.diagram, eps)) : null;
  const mainH1 = computed ? longestFinite(computed.pairs, 1) : null;
  const counts = computed ? countSimplicesAt(computed.simplices, eps) : null;

  return (
    <figure className="tda-wg not-content" data-testid="wing-example" data-collapsed={collapsed} ref={figure}>
      <div className="tda-wg__head">
        <span>
          {STRINGS.headerPrefix}
          <span className="tda-wg__id">{STRINGS.headerFn}</span>
        </span>
        <button
          type="button"
          className="tda-wg__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (!next && !computed && liveMode() === "auto") void compute(thetaRef.current);
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>
      {collapsed ? null : (
        <>
          <div className="tda-wg__panels">
            <div className="tda-wg__panel">
              <div className="tda-wg__title-row">
                <p className="tda-wg__title">{STRINGS.geomTitle}</p>
                {betti ? (
                  <span className="tda-wg__betti" data-testid="wing-betti">
                    {STRINGS.bettiInline(betti[0] ?? 0, betti[1] ?? 0)}
                  </span>
                ) : null}
              </div>
              <WingsPanel
                wings={computed?.wings ?? null}
                simplices={computed?.simplices ?? null}
                eps={eps}
                ariaLabel={STRINGS.geomAria(eps, thetaDeg)}
              />
            </div>
            <div className="tda-wg__panel">
              <div className="tda-wg__title-row">
                <p className="tda-wg__title">{STRINGS.diagTitle}</p>
              </div>
              <DiagramPanel
                pairs={computed?.pairs ?? null}
                eps={eps}
                ariaLabel={STRINGS.diagAria(eps, thetaDeg)}
              />
            </div>
          </div>

          <div className="tda-wg__controls">
            <label className="tda-wg__slider">
              <span className="tda-wg__slider-head">
                <span>{STRINGS.epsLabel}</span>
                <span className="tda-wg__slider-val">{STRINGS.epsReadout(eps)}</span>
              </span>
              <input
                type="range"
                min={0}
                max={EPS_MAX}
                step={EPS_STEP}
                value={eps}
                data-testid="wing-eps-slider"
                onChange={(e) => setEps(Number(e.target.value))}
              />
            </label>
            <label className="tda-wg__slider">
              <span className="tda-wg__slider-head">
                <span>{STRINGS.thetaLabel}</span>
                <span className="tda-wg__slider-val">{STRINGS.thetaReadout(thetaDeg)}</span>
              </span>
              <input
                type="range"
                min={MIN_THETA_DEG}
                max={MAX_THETA_DEG}
                step={THETA_STEP_DEG}
                value={thetaDeg}
                data-testid="wing-theta-slider"
                onChange={(e) => handleThetaChange(Number(e.target.value))}
              />
            </label>
          </div>

          <ul className="tda-wg__legend" aria-label={STRINGS.legendAria}>
            <li>
              <span className="tda-wg__swatch tda-wg__swatch--h0" aria-hidden="true" />
              <span>{STRINGS.legendH0}</span>
            </li>
            <li>
              <span className="tda-wg__swatch tda-wg__swatch--h1" aria-hidden="true" />
              <span>{STRINGS.legendH1}</span>
            </li>
            <li>
              <span className="tda-wg__swatch tda-wg__swatch--norm" aria-hidden="true" />
              <span>{STRINGS.legendNormal}</span>
            </li>
            <li>
              <span>{STRINGS.legendAlive}</span>
            </li>
          </ul>

          {computed && counts ? (
            <div className="tda-wg__summary" data-testid="wing-summary">
              <p className="tda-wg__summary-item" data-testid="wing-h1">
                <span className="tda-wg__summary-label">
                  {STRINGS.summaryH1Label(counts.edges, counts.triangles)}
                </span>
                <span>{STRINGS.summaryH1Value(mainH1)}</span>
              </p>
              <p className="tda-wg__summary-item" data-testid="wing-curvature">
                <span className="tda-wg__summary-label">{STRINGS.summaryCurvatureLabel(computed.curvature)}</span>
                <span>{STRINGS.summaryCurvatureValue(computed.curvature)}</span>
              </p>
            </div>
          ) : null}

          {computed ? (
            <div className="tda-wg__tables">
              <details className="tda-wg__data">
                <summary>{STRINGS.pairsTableSummary}</summary>
                <PairsTable pairs={computed.pairs} thetaDeg={thetaDeg} eps={eps} />
              </details>
              <details className="tda-wg__data">
                <summary>{STRINGS.wingsTableSummary}</summary>
                <WingsTable wings={computed.wings} thetaDeg={thetaDeg} />
              </details>
            </div>
          ) : null}

          <figcaption className="tda-wg__caption">{STRINGS.caption}</figcaption>

          <div className="tda-wg__run">
            <button type="button" onClick={() => void compute(thetaRef.current)} disabled={run.status === "running"}>
              {run.status === "running"
                ? STRINGS.btnRunning
                : run.status === "done"
                  ? STRINGS.btnAgain
                  : STRINGS.btnCompute}
            </button>
            <span role="status">{run.text ?? STRINGS.statusIdle}</span>
          </div>
        </>
      )}
    </figure>
  );
}

export default WingExample;
