import { useEffect, useId, useRef, useState } from "react";
import {
  AXES_STEP,
  DEFAULT_AXES,
  DEFAULT_SCALE,
  DIAGRAM_TICKS,
  MAX_AXES,
  MIN_AXES,
  NEIGHBORS,
  POINTS_COUNT,
  SCALE_MAX,
  SCALE_STEP,
  WORLD,
  edgesPath,
  ellipsoidSvgAngleDeg,
  extractPairs,
  extractSimplices,
  fmt,
  longestFinite,
  sampleEllipse,
  trianglesPath,
  type DiagramPair,
  type FittedEllipsoid,
  type Simplices2D,
} from "./ellipsoid-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./ellipsoid-example.css";
import { TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/**
 * Interactive figure for the Ellipsoid complexes guide: compares isotropic Rips (balls) against the
 * Rips-type ellipsoid complex (`ellipsoids` and `ellipsoidRipsPersistence`) on 20 points sampled along an
 * elongated ellipse. Theme variables only.
 */

const STRINGS = {
  /** Header prefix before the package function name. */
  headerPrefix: "live: ",
  /** Package function name shown in the header. */
  headerFn: "ellipsoidRipsPersistence",
  /** Collapse button label when open. */
  hide: "Hide",
  /** Collapse button label when collapsed. */
  show: "Show",
  /** Title of the top-left isotropic Rips geometry panel. */
  ripsGeomTitle: "Rips (balls)",
  /** Title of the top-right ellipsoid geometry panel. */
  ellipsoidGeomTitle: (q: number) => `Ellipsoid (axes = ${fmt(q, 2)})`,
  /** Title of the bottom-left Rips persistence diagram panel. */
  ripsDiagTitle: "Rips diagram (H0, H1)",
  /** Title of the bottom-right ellipsoid persistence diagram panel. */
  ellipsoidDiagTitle: (q: number) => `Ellipsoid diagram (axes = ${fmt(q, 2)})`,
  /** Live Betti readout shown next to a geometry panel title. */
  bettiInline: (b0: number, b1: number) => `β0 = ${b0}, β1 = ${b1}`,
  /** Accessible label for the Rips geometry SVG. */
  ripsGeomAria: (f: number) =>
    `Twenty points on an ellipse with isotropic balls and Rips complex at edge-length scale ${fmt(f, 2)}`,
  /** Accessible label for the ellipsoid geometry SVG. */
  ellipsoidGeomAria: (f: number, q: number) =>
    `Twenty points on an ellipse with PCA-oriented ellipsoids (axes = ${fmt(q, 2)}) and ellipsoid complex at edge-length scale ${fmt(f, 2)}`,
  /** Accessible label for the Rips persistence diagram SVG. */
  ripsDiagAria: (f: number) =>
    `Rips persistence diagram in H0 and H1 with scale cursor at ${fmt(f, 2)}`,
  /** Accessible label for the ellipsoid persistence diagram SVG. */
  ellipsoidDiagAria: (f: number, q: number) =>
    `Ellipsoid persistence diagram in H0 and H1 (axes = ${fmt(q, 2)}) with scale cursor at ${fmt(f, 2)}`,
  /** Placeholder inside diagrams before computation runs in manual mode. */
  pendingDiagram: "Diagrams appear after computation.",
  /** Horizontal axis label on persistence diagrams. */
  axisBirth: "birth",
  /** Vertical axis label on persistence diagrams. */
  axisDeath: "death",
  /** Infinity line label on persistence diagrams. */
  axisInf: "∞",
  /** Label for the scale slider. */
  scaleLabel: "Scale f",
  /** Readout for the scale slider showing both edge-length and radius values. */
  scaleReadout: (f: number) => `f = ${fmt(f, 2)} (r = ${fmt(f / 2, 2)})`,
  /** Label for the axis ratio slider. */
  axesLabel: "Axis ratio",
  /** Readout for the axis ratio slider. */
  axesReadout: (q: number) => `axes = ${fmt(q, 2)} (1 : ${fmt(1 / q, 2)})`,
  /** Accessible label for the diagram legend list. */
  legendAria: "Diagram legend",
  /** Legend item for H0 classes. */
  legendH0: "H0 (components)",
  /** Legend item for H1 classes. */
  legendH1: "H1 (loops)",
  /** Legend item explaining the shaded active region on diagrams. */
  legendAlive: "shaded: classes present at scale f (birth ≤ f < death)",
  /** Heading for the Rips main H1 summary block. */
  summaryRipsLabel: "Rips main H1",
  /** Heading for the ellipsoid main H1 summary block. */
  summaryEllipsoidLabel: (q: number) => `Ellipsoid main H1 (axes = ${fmt(q, 2)})`,
  /** Formatted interval and persistence value for a main H1 class. */
  summaryPairValue: (p: DiagramPair | null) =>
    p ? `[${fmt(p.birth)}, ${fmt(p.death)}) · persistence ${fmt(p.death - p.birth)}` : "none",
  /** Summary toggle label for the persistence pairs data table. */
  tableSummary: "Data table: persistence pairs (Rips vs ellipsoid)",
  /** Caption for the persistence pairs data table, stating rounding. */
  tableCaption: (q: number, f: number) =>
    `H0 and H1 persistence pairs for the ${POINTS_COUNT}-point ellipse (neighbors = ${NEIGHBORS}, axes = ${fmt(q, 2)}). Scale cursor: f = ${fmt(f, 2)}. Values are rounded to three decimals.`,
  /** Table column header: complex name. */
  colComplex: "Complex",
  /** Table column header: homology dimension. */
  colDim: "Dimension",
  /** Table column header: birth value. */
  colBirth: "Birth",
  /** Table column header: death value. */
  colDeath: "Death",
  /** Table column header: persistence (death - birth). */
  colPersistence: "Persistence",
  /** Complex label in the data table for Rips. */
  rowRips: "Rips (balls)",
  /** Complex label in the data table for the ellipsoid complex. */
  rowEllipsoid: (q: number) => `Ellipsoid (q = ${fmt(q, 2)})`,
  /** Explanatory figure caption. */
  caption:
    "Twenty points are sampled around an ellipse with semi-axes 2.0 and 0.7 (neighbors = 5). On the left, isotropic balls cross the narrow axis early and destroy the H1 loop. On the right, ellipsoids oriented by local PCA frames from ellipsoids() stretch along the tangent and stay narrow across the normal, so the loop persists to larger scales. Setting axes to 1 reproduces the Rips diagram. Values are rounded to three decimals.",
  /** Run button label before first run. */
  btnCompute: "Compute complexes",
  /** Run button label while computing. */
  btnRunning: "Computing…",
  /** Run button label after a run completes. */
  btnAgain: "Compute again",
  /** Initial status message before WASM loads. */
  statusIdle:
    "First run loads the WebAssembly module (about 0.6 MB gzipped). The browser caches it across pages.",
  /** Status message after computing in the browser. */
  statusDone: (ms: number, q: number, simplices: number) =>
    `Computed in the browser in ${ms.toFixed(1)} ms (axes = ${fmt(q, 2)}, ${simplices} simplices).`,
};
const POINTS = sampleEllipse();

const GW = 360;
const GH = 210;
const DW = 360;
const DH = 250;
const DPAD = { l: 38, r: 14, t: 22, b: 34 };

const sxWorld = (x: number) => ((x - WORLD.xMin) / (WORLD.xMax - WORLD.xMin)) * GW;
const syWorld = (y: number) => ((WORLD.yMax - y) / (WORLD.yMax - WORLD.yMin)) * GH;
const WORLD_SCALE = GW / (WORLD.xMax - WORLD.xMin);

function linear(d0: number, d1: number, r0: number, r1: number) {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}

type TdaModule = typeof import("@topolab/tda");
type Diagram = ReturnType<TdaModule["ripsPersistence"]>;

interface Computed {
  ripsSimplices: Simplices2D;
  ripsPairs: DiagramPair[];
  ripsDiagram: Diagram;
  ellipsoidList: FittedEllipsoid[];
  ellipsoidSimplices: Simplices2D;
  ellipsoidPairs: DiagramPair[];
  ellipsoidDiagram: Diagram;
  simplexCount: number;
}

function GeometryPanel({
  mode,
  scale,
  axes,
  ellipsoids,
  simplices,
  ariaLabel,
}: {
  mode: "rips" | "ellipsoid";
  scale: number;
  axes: number;
  ellipsoids: FittedEllipsoid[] | null;
  simplices: Simplices2D | null;
  ariaLabel: string;
}) {
  const clipId = useId();
  const radius = scale / 2;
  const triD = simplices ? trianglesPath(simplices.triangles, POINTS, scale, sxWorld, syWorld) : "";
  const edgeD = simplices ? edgesPath(simplices.edges, POINTS, scale, sxWorld, syWorld) : "";

  return (
    <svg viewBox={`0 0 ${GW} ${GH}`} className="tda-el__svg" role="img" aria-label={ariaLabel}>
      <defs>
        <clipPath id={clipId}>
          <rect x={1} y={1} width={GW - 2} height={GH - 2} rx={3} />
        </clipPath>
      </defs>
      <g clipPath={`url(#${clipId})`}>
        {triD ? <path d={triD} className="tda-el__tri" /> : null}
        {mode === "rips"
          ? POINTS.map((p, i) => (
              <circle
                key={i}
                cx={sxWorld(p[0])}
                cy={syWorld(p[1])}
                r={Math.max(radius * WORLD_SCALE, 0)}
                className="tda-el__shape"
              />
            ))
          : ellipsoids
            ? ellipsoids.map((el, i) => {
                const cx = sxWorld(el.center[0]);
                const cy = syWorld(el.center[1]);
                const rx = Math.max(radius * el.semiAxes[0] * WORLD_SCALE, 0);
                const ry = Math.max(radius * el.semiAxes[1] * WORLD_SCALE, 0);
                const deg = ellipsoidSvgAngleDeg(el.frame0);
                return (
                  <ellipse
                    key={`${axes}-${i}`}
                    cx={cx}
                    cy={cy}
                    rx={rx}
                    ry={ry}
                    transform={`rotate(${deg.toFixed(2)} ${cx.toFixed(2)} ${cy.toFixed(2)})`}
                    className="tda-el__shape"
                  />
                );
              })
            : null}
        {edgeD ? <path d={edgeD} className="tda-el__edge" /> : null}
        {POINTS.map((p, i) => (
          <circle key={i} cx={sxWorld(p[0])} cy={syWorld(p[1])} r={2.8} className="tda-el__point" />
        ))}
      </g>
      <rect x={0.5} y={0.5} width={GW - 1} height={GH - 1} rx={3} className="tda-el__frame" />
    </svg>
  );
}

function DiagramPanel({
  pairs,
  scale,
  ariaLabel,
}: {
  pairs: DiagramPair[] | null;
  scale: number;
  ariaLabel: string;
}) {
  const inf = SCALE_MAX * 1.12;
  const x = linear(0, SCALE_MAX, DPAD.l, DW - DPAD.r);
  const y = linear(0, inf, DH - DPAD.b, DPAD.t);
  const fx = x(Math.min(scale, SCALE_MAX));
  const fy = y(Math.min(scale, SCALE_MAX));

  const h0 = pairs ? pairs.filter((p) => p.dim === 0) : [];
  const h1 = pairs ? pairs.filter((p) => p.dim === 1) : [];

  return (
    <svg viewBox={`0 0 ${DW} ${DH}`} className="tda-el__svg" role="img" aria-label={ariaLabel}>
      <rect
        x={DPAD.l}
        y={DPAD.t}
        width={Math.max(fx - DPAD.l, 0)}
        height={Math.max(fy - DPAD.t, 0)}
        className="tda-el__alive-box"
      />
      <line x1={x(0)} y1={y(0)} x2={x(SCALE_MAX)} y2={y(SCALE_MAX)} className="tda-el__diag" />
      <line x1={DPAD.l} x2={DW - DPAD.r} y1={y(inf)} y2={y(inf)} className="tda-el__grid" />
      <text x={DPAD.l - 6} y={y(inf)} className="tda-el__tick tda-el__inf" textAnchor="end" dominantBaseline="middle">
        {STRINGS.axisInf}
      </text>
      {DIAGRAM_TICKS.map((v) => (
        <g key={v}>
          <line x1={DPAD.l} x2={DW - DPAD.r} y1={y(v)} y2={y(v)} className="tda-el__grid" />
          <text x={DPAD.l - 6} y={y(v)} className="tda-el__tick" textAnchor="end" dominantBaseline="middle">
            {v}
          </text>
          <text x={x(v)} y={DH - DPAD.b + 14} className="tda-el__tick" textAnchor="middle">
            {v}
          </text>
        </g>
      ))}
      <line x1={fx} x2={fx} y1={DPAD.t} y2={fy} className="tda-el__cursor" />
      <line x1={DPAD.l} x2={fx} y1={fy} y2={fy} className="tda-el__cursor" />
      {pairs === null ? (
        <text
          x={(DPAD.l + DW - DPAD.r) / 2}
          y={(DPAD.t + DH - DPAD.b) / 2}
          className="tda-el__label"
          textAnchor="middle"
        >
          {STRINGS.pendingDiagram}
        </text>
      ) : (
        <>
          {h0.map((p, i) => {
            const alive = p.birth <= scale && scale < p.death;
            const cy = y(p.death === Infinity ? inf : Math.min(p.death, SCALE_MAX));
            return (
              <circle
                key={`h0-${i}`}
                cx={x(Math.min(p.birth, SCALE_MAX))}
                cy={cy}
                r={3.5}
                className={`tda-el__dot tda-el__dot--h0${alive ? "" : " tda-el__dot--dim"}`}
              />
            );
          })}
          {h1.map((p, i) => {
            const alive = p.birth <= scale && scale < p.death;
            const cy = y(p.death === Infinity ? inf : Math.min(p.death, SCALE_MAX));
            return (
              <circle
                key={`h1-${i}`}
                cx={x(Math.min(p.birth, SCALE_MAX))}
                cy={cy}
                r={5}
                className={`tda-el__dot tda-el__dot--h1${alive ? "" : " tda-el__dot--dim"}`}
              />
            );
          })}
        </>
      )}
      <text x={(DPAD.l + DW - DPAD.r) / 2} y={DH - 4} className="tda-el__label" textAnchor="middle">
        {STRINGS.axisBirth}
      </text>
      <text x={DPAD.l - 6} y={9} className="tda-el__label" textAnchor="end">
        {STRINGS.axisDeath}
      </text>
    </svg>
  );
}

function PairsTable({ computed, axes, scale }: { computed: Computed; axes: number; scale: number }) {
  const rows: { label: string; pair: DiagramPair }[] = [
    ...computed.ripsPairs.filter((p) => p.dim === 1).map((pair) => ({ label: STRINGS.rowRips, pair })),
    ...computed.ellipsoidPairs
      .filter((p) => p.dim === 1)
      .map((pair) => ({ label: STRINGS.rowEllipsoid(axes), pair })),
    ...computed.ripsPairs.filter((p) => p.dim === 0).map((pair) => ({ label: STRINGS.rowRips, pair })),
    ...computed.ellipsoidPairs
      .filter((p) => p.dim === 0)
      .map((pair) => ({ label: STRINGS.rowEllipsoid(axes), pair })),
  ];
  return (
    <div className="tda-el__table-wrap">
      <table>
        <caption>{STRINGS.tableCaption(axes, scale)}</caption>
        <thead>
          <tr>
            <th scope="col">{STRINGS.colComplex}</th>
            <th scope="col">{STRINGS.colDim}</th>
            <th scope="col">{STRINGS.colBirth}</th>
            <th scope="col">{STRINGS.colDeath}</th>
            <th scope="col">{STRINGS.colPersistence}</th>
          </tr>
        </thead>
        <tbody>
          {rows.map((r, i) => (
            <tr key={i}>
              <td>{r.label}</td>
              <td>H{r.pair.dim}</td>
              <td>{fmt(r.pair.birth)}</td>
              <td>{fmt(r.pair.death)}</td>
              <td>{r.pair.death === Infinity ? STRINGS.axisInf : fmt(r.pair.death - r.pair.birth)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

export function EllipsoidExample() {
  const figure = useRef<HTMLElement>(null);
  const tdaRef = useRef<TdaModule | null>(null);
  const ripsCacheRef = useRef<{
    simplices: Simplices2D;
    pairs: DiagramPair[];
    diagram: Diagram;
  } | null>(null);
  const rafRef = useRef(0);
  const axesRef = useRef(DEFAULT_AXES);

  const [scale, setScale] = useState(DEFAULT_SCALE);
  const [axes, setAxes] = useState(DEFAULT_AXES);
  const [computed, setComputed] = useState<Computed | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({
    status: "idle",
  });
  const [collapsed, setCollapsed] = useState(false);

  // Restore the reader's last Hide/Show choice after hydration (SSR renders open).
  useEffect(() => setCollapsed(figuresCollapsed()), []);

  function runEllipsoidSync(tda: TdaModule, q: number): Computed & { ms: number } {
    const pc = tda.pointCloud(POINTS);
    const start = performance.now();
    if (!ripsCacheRef.current) {
      const ripsC = tda.ripsComplex(pc, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
      const ripsD = tda.ripsPersistence(pc, { maxDim: 1 });
      ripsCacheRef.current = {
        simplices: extractSimplices(ripsC),
        pairs: extractPairs(ripsD.pairs),
        diagram: ripsD,
      };
    }
    const fitted = tda.ellipsoids(pc, { neighbors: NEIGHBORS, axes: q });
    const er = tda.ellipsoidRipsPersistence(pc, {
      neighbors: NEIGHBORS,
      axes: q,
      maxSimplexDim: 2,
      complex: true,
    });
    const ms = performance.now() - start;
    const ellipsoidList: FittedEllipsoid[] = fitted.map((el) => ({
      center: [el.center[0]!, el.center[1]!],
      frame0: [el.frame[0]![0]!, el.frame[0]![1]!],
      semiAxes: [el.semiAxes[0]!, el.semiAxes[1]!],
    }));
    const ellipsoidSimplices = extractSimplices(er.complex!);
    return {
      ripsSimplices: ripsCacheRef.current.simplices,
      ripsPairs: ripsCacheRef.current.pairs,
      ripsDiagram: ripsCacheRef.current.diagram,
      ellipsoidList,
      ellipsoidSimplices,
      ellipsoidPairs: extractPairs(er.pairs),
      ellipsoidDiagram: er,
      simplexCount: er.complex!.filtrations.length,
      ms,
    };
  }

  async function compute(targetAxes = axesRef.current) {
    setRun({ status: "running" });
    try {
      const tda = tdaRef.current ?? (await import("@topolab/tda"));
      await tda.load();
      tdaRef.current = tda;
      const fresh = runEllipsoidSync(tda, targetAxes);
      setComputed(fresh);
      setRun({
        status: "done",
        text: STRINGS.statusDone(fresh.ms, targetAxes, fresh.simplexCount),
      });
    } catch (e) {
      setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
    }
  }

  function handleAxesChange(nextQ: number) {
    axesRef.current = nextQ;
    setAxes(nextQ);
    if (!tdaRef.current || !computed) return;
    cancelAnimationFrame(rafRef.current);
    rafRef.current = requestAnimationFrame(() => {
      const tda = tdaRef.current;
      if (!tda) return;
      const fresh = runEllipsoidSync(tda, axesRef.current);
      setComputed(fresh);
      setRun({
        status: "done",
        text: STRINGS.statusDone(fresh.ms, axesRef.current, fresh.simplexCount),
      });
    });
  }

  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel =
        mode === "auto" && figure.current && !figuresCollapsed()
          ? whenVisible(figure.current, () => void compute(axesRef.current))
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

  const ripsBetti =
    computed && tdaRef.current ? Array.from(tdaRef.current.bettiNumbers(computed.ripsDiagram, scale)) : null;
  const ellipsoidBetti =
    computed && tdaRef.current ? Array.from(tdaRef.current.bettiNumbers(computed.ellipsoidDiagram, scale)) : null;
  const ripsMainH1 = computed ? longestFinite(computed.ripsPairs, 1) : null;
  const ellipsoidMainH1 = computed ? longestFinite(computed.ellipsoidPairs, 1) : null;

  return (
    <figure className="tda-el not-content" data-testid="ellipsoid-example" data-collapsed={collapsed} ref={figure}>
      <div className="tda-el__head">
        <span>
          {STRINGS.headerPrefix}
          <span className="tda-el__id">{STRINGS.headerFn}</span>
        </span>
        <button
          type="button"
          className="tda-el__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (!next && !computed && liveMode() === "auto") void compute(axesRef.current);
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>
      {collapsed ? null : (
        <>
          <div className="tda-el__panels">
            <div className="tda-el__panel">
              <div className="tda-el__title-row">
                <p className="tda-el__title">{STRINGS.ripsGeomTitle}</p>
                {ripsBetti ? (
                  <span className="tda-el__betti" data-testid="ellipsoid-rips-betti">
                    {STRINGS.bettiInline(ripsBetti[0] ?? 0, ripsBetti[1] ?? 0)}
                  </span>
                ) : null}
              </div>
              <GeometryPanel
                mode="rips"
                scale={scale}
                axes={1}
                ellipsoids={null}
                simplices={computed?.ripsSimplices ?? null}
                ariaLabel={STRINGS.ripsGeomAria(scale)}
              />
            </div>
            <div className="tda-el__panel">
              <div className="tda-el__title-row">
                <p className="tda-el__title">{STRINGS.ellipsoidGeomTitle(axes)}</p>
                {ellipsoidBetti ? (
                  <span className="tda-el__betti" data-testid="ellipsoid-aniso-betti">
                    {STRINGS.bettiInline(ellipsoidBetti[0] ?? 0, ellipsoidBetti[1] ?? 0)}
                  </span>
                ) : null}
              </div>
              <GeometryPanel
                mode="ellipsoid"
                scale={scale}
                axes={axes}
                ellipsoids={computed?.ellipsoidList ?? null}
                simplices={computed?.ellipsoidSimplices ?? null}
                ariaLabel={STRINGS.ellipsoidGeomAria(scale, axes)}
              />
            </div>
          </div>

          <div className="tda-el__panels">
            <div className="tda-el__panel">
              <div className="tda-el__title-row">
                <p className="tda-el__title">{STRINGS.ripsDiagTitle}</p>
              </div>
              <DiagramPanel
                pairs={computed?.ripsPairs ?? null}
                scale={scale}
                ariaLabel={STRINGS.ripsDiagAria(scale)}
              />
            </div>
            <div className="tda-el__panel">
              <div className="tda-el__title-row">
                <p className="tda-el__title">{STRINGS.ellipsoidDiagTitle(axes)}</p>
              </div>
              <DiagramPanel
                pairs={computed?.ellipsoidPairs ?? null}
                scale={scale}
                ariaLabel={STRINGS.ellipsoidDiagAria(scale, axes)}
              />
            </div>
          </div>

          <div className="tda-el__controls">
            <label className="tda-el__slider">
              <span className="tda-el__slider-head">
                <span>{STRINGS.scaleLabel}</span>
                <span className="tda-el__slider-val">{STRINGS.scaleReadout(scale)}</span>
              </span>
              <input
                type="range"
                min={0}
                max={SCALE_MAX}
                step={SCALE_STEP}
                value={scale}
                data-testid="ellipsoid-scale-slider"
                onChange={(e) => setScale(Number(e.target.value))}
              />
            </label>
            <label className="tda-el__slider">
              <span className="tda-el__slider-head">
                <span>{STRINGS.axesLabel}</span>
                <span className="tda-el__slider-val">{STRINGS.axesReadout(axes)}</span>
              </span>
              <input
                type="range"
                min={MIN_AXES}
                max={MAX_AXES}
                step={AXES_STEP}
                value={axes}
                data-testid="ellipsoid-axes-slider"
                onChange={(e) => handleAxesChange(Number(e.target.value))}
              />
            </label>
          </div>

          <ul className="tda-el__legend" aria-label={STRINGS.legendAria}>
            <li>
              <span className="tda-el__swatch tda-el__swatch--h0" aria-hidden="true" />
              <span>{STRINGS.legendH0}</span>
            </li>
            <li>
              <span className="tda-el__swatch tda-el__swatch--h1" aria-hidden="true" />
              <span>{STRINGS.legendH1}</span>
            </li>
            <li>
              <span>{STRINGS.legendAlive}</span>
            </li>
          </ul>

          {computed ? (
            <div className="tda-el__summary" data-testid="ellipsoid-summary">
              <p className="tda-el__summary-item" data-testid="ellipsoid-rips-h1">
                <span className="tda-el__summary-label">{STRINGS.summaryRipsLabel}</span>
                <span>{STRINGS.summaryPairValue(ripsMainH1)}</span>
              </p>
              <p className="tda-el__summary-item" data-testid="ellipsoid-aniso-h1">
                <span className="tda-el__summary-label">{STRINGS.summaryEllipsoidLabel(axes)}</span>
                <span>{STRINGS.summaryPairValue(ellipsoidMainH1)}</span>
              </p>
            </div>
          ) : null}

          {computed ? (
            <details className="tda-el__data">
              <summary>{STRINGS.tableSummary}</summary>
              <PairsTable computed={computed} axes={axes} scale={scale} />
            </details>
          ) : null}

          <figcaption className="tda-el__caption">{STRINGS.caption}</figcaption>

          <div className="tda-el__run">
            <button type="button" onClick={() => void compute(axesRef.current)} disabled={run.status === "running"}>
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

export default EllipsoidExample;
