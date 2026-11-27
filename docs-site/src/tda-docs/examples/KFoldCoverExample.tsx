import { useEffect, useId, useMemo, useRef, useState } from "react";
import {
  DEFAULT_K,
  DEFAULT_T,
  KFOLD_POINTS,
  K_VALUES,
  OUTLIER_INDEX,
  SLICE_BOUND,
  T_MAX,
  fmt3,
  kFoldRows,
  kthSquaredDistanceGrid,
  pairsOf,
  sublevelContourPath,
  type Pair,
} from "./k-fold-cover-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./k-fold-cover-example.css";
import { TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/** All user-visible copy for the k-fold cover figure. */
const STRINGS = {
  /** Header prefix before the function name. */
  headerPrefix: "live: ",
  /** Package function shown in the header bar. */
  functionName: "kFoldCoverPersistence",
  /** Toggle button label when the figure is open. */
  hide: "Hide",
  /** Toggle button label when the figure is collapsed. */
  show: "Show",
  /** Left panel heading. */
  coverTitle: (k: number) => `${k}-fold cover slice (z = 0)`,
  /** Right panel heading. */
  diagramTitle: "Persistence diagram (H0, H1)",
  /** Accessible label for the k-fold cover slice SVG. */
  coverAriaLabel: (k: number, t: number, r: number) =>
    `z = 0 cross-section of the ${k}-fold cover at squared radius ${fmt3(t)} (ball radius ${fmt3(r)}) for ${KFOLD_POINTS.length} points`,
  /** Accessible label for the persistence diagram SVG. */
  diagramAriaLabel: (k: number) => `Persistence diagram of the ${k}-fold cover in H0 and H1, with squared-radius axes`,
  /** Placeholder text inside the diagram before computation. */
  diagramEmpty: "Diagram appears after computation.",
  /** Horizontal axis label on the persistence diagram. */
  axisBirth: "birth",
  /** Vertical axis label on the persistence diagram. */
  axisDeath: "death",
  /** Accessible name for the k button group. */
  kGroupLabel: "Cover multiplicity k",
  /** Visible prefix next to the k selector buttons. */
  kPrefix: "k =",
  /** Visible label for the squared-radius slider. */
  sliderLabel: (t: number, r: number) => `Squared radius t = ${fmt3(t)} (ball radius √t = ${fmt3(r)})`,
  /** Readout label for Betti numbers at t. */
  bettiLabel: (t: number) => `bettiNumbers(diagram, ${fmt3(t)}) =`,
  /** Readout label for the longest H1 class. */
  leadH1Label: "Longest H1 pair:",
  /** Fallback when no H1 pair exists for the current k. */
  noH1: "none",
  /** Readout label for mosaic vertex count. */
  mosaicLabel: "Mosaic vertices:",
  /** Legend item for the interior outlier marker. */
  outlierLegend: "Interior outlier",
  /** Disclosure label for the persistence-pair table. */
  tableSummary: "Data table of persistence pairs",
  /** Table caption describing the current k and rounding. */
  tableCaption: (k: number, count: number) =>
    `Persistence pairs returned by kFoldCoverPersistence for k = ${k} (${count} pairs). Values are rounded to three decimals.`,
  /** Table column headers. */
  colIndex: "Pair",
  colDim: "Dim",
  colBirth: "Birth",
  colDeath: "Death",
  colPersistence: "Death − birth",
  /** Explanatory figure caption. */
  caption:
    "Nineteen points in R³ lie near the plane z = 0 (|z| ≤ 0.006 for full 3D affine rank): eighteen on a ring and one outlier near its centre. On the left, the shaded region is the z = 0 slice covered by at least k balls of radius √t. On the right, kFoldCoverPersistence(points, { k }) gives the exact diagram in squared radius. At k = 1, the outlier destroys the ring's H1 class at 0.319. From k = 2 on, a lone point cannot be covered k times, so the ring class persists past 0.92. Values are rounded to three decimals.",
  /** Compute button labels by run state. */
  runIdle: "Compute diagram",
  runRunning: "Computing…",
  runDone: "Compute again",
  /** Status message before the first run. */
  statusIdle: "The first run loads the WebAssembly module (about 0.6 MB gzipped). The browser reuses it across pages.",
  /** Status message after a run completes. */
  statusDone: (k: number, ms: number, vertices: number, anomalies: number) =>
    `Computed k = ${k} in the browser: ${ms.toFixed(1)} ms, ${vertices} mosaic vertices, ${anomalies} interval anomalies.`,
};
const W = 320;
const H = 260;
const PAD = { l: 38, r: 14, t: 22, b: 32 };

function linScale(d0: number, d1: number, r0: number, r1: number) {
  return (v: number) => r0 + ((v - d0) / (d1 - d0)) * (r1 - r0);
}

interface CoverResult {
  k: number;
  pairs: Pair[];
  mosaicVertices: number;
  intervalAnomalies: number;
  betti: (t: number) => number[];
  ms: number;
}

function CoverSlicePanel({ k, t, grid }: { k: number; t: number; grid: Float64Array }) {
  const clipId = useId();
  const S = 260;
  const pad = 10;
  const sx = linScale(-SLICE_BOUND, SLICE_BOUND, pad, S - pad);
  const sy = linScale(-SLICE_BOUND, SLICE_BOUND, S - pad, pad);
  const rWorld = Math.sqrt(Math.max(t, 0));
  const rPx = (rWorld / (2 * SLICE_BOUND)) * (S - 2 * pad);
  const coverPath = sublevelContourPath(grid, t, sx, sy);

  return (
    <svg viewBox={`0 0 ${S} ${S}`} className="tda-kf__svg" role="img" aria-label={STRINGS.coverAriaLabel(k, t, rWorld)}>
      <defs>
        <clipPath id={clipId}>
          <rect x={pad} y={pad} width={S - 2 * pad} height={S - 2 * pad} />
        </clipPath>
      </defs>
      <rect x={pad} y={pad} width={S - 2 * pad} height={S - 2 * pad} className="tda-kf__frame" />
      <g clipPath={`url(#${clipId})`}>
        {rPx > 0
          ? KFOLD_POINTS.map((p, i) => (
              <circle key={`b${i}`} cx={sx(p[0])} cy={sy(p[1])} r={rPx} className="tda-kf__ball" />
            ))
          : null}
        {coverPath ? <path d={coverPath} fillRule="evenodd" className="tda-kf__cover" /> : null}
        {KFOLD_POINTS.map((p, i) => (
          <circle
            key={`p${i}`}
            cx={sx(p[0])}
            cy={sy(p[1])}
            r={i === OUTLIER_INDEX ? 4.5 : 3.2}
            className={i === OUTLIER_INDEX ? "tda-kf__outlier" : "tda-kf__pt"}
          />
        ))}
      </g>
    </svg>
  );
}

function DiagramPanel({ k, t, pairs }: { k: number; t: number; pairs: Pair[] | null }) {
  const inf = T_MAX * 1.12;
  const x = linScale(0, T_MAX, PAD.l, W - PAD.r);
  const y = linScale(0, inf, H - PAD.b, PAD.t);
  const ticks = [0, 0.25, 0.5, 0.75, 1];
  const leadH1 = pairs?.find((p) => p.dim === 1) ?? null;

  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="tda-kf__svg" role="img" aria-label={STRINGS.diagramAriaLabel(k)}>
      <rect x={PAD.l} y={y(inf)} width={Math.max(0, x(t) - PAD.l)} height={Math.max(0, y(t) - y(inf))} className="tda-kf__alive-box" />
      <line x1={x(0)} y1={y(0)} x2={x(T_MAX)} y2={y(T_MAX)} className="tda-kf__diag" />
      <line x1={PAD.l} x2={W - PAD.r} y1={y(inf)} y2={y(inf)} className="tda-kf__grid" />
      <text x={PAD.l - 6} y={y(inf)} className="tda-kf__tick tda-kf__inf" textAnchor="end" dominantBaseline="middle">
        ∞
      </text>
      {ticks.map((v) => (
        <g key={v}>
          <line x1={PAD.l} x2={W - PAD.r} y1={y(v)} y2={y(v)} className="tda-kf__grid" />
          <text x={PAD.l - 6} y={y(v)} className="tda-kf__tick" textAnchor="end" dominantBaseline="middle">
            {v.toFixed(2)}
          </text>
          <text x={x(v)} y={H - PAD.b + 14} className="tda-kf__tick" textAnchor="middle">
            {v.toFixed(2)}
          </text>
        </g>
      ))}
      <line x1={x(t)} x2={x(t)} y1={y(inf)} y2={H - PAD.b} className="tda-kf__cursor" />
      <line x1={PAD.l} x2={W - PAD.r} y1={y(t)} y2={y(t)} className="tda-kf__cursor" />
      {pairs === null ? (
        <text x={(PAD.l + W - PAD.r) / 2} y={(PAD.t + H - PAD.b) / 2} className="tda-kf__label" textAnchor="middle">
          {STRINGS.diagramEmpty}
        </text>
      ) : (
        pairs
          .filter((p) => p.dim === 0 || p.dim === 1)
          .map((p, i) => {
            const alive = p.birth <= t && t < p.death;
            const isLead = leadH1 === p;
            const cy = y(p.death === Infinity ? inf : Math.min(p.death, T_MAX));
            const cx = x(Math.min(p.birth, T_MAX));
            const cls = [
              "tda-kf__dot",
              p.dim === 0 ? "tda-kf__dot--h0" : "tda-kf__dot--h1",
              alive ? "" : "tda-kf__dot--dim",
              isLead ? "tda-kf__dot--lead" : "",
            ]
              .filter(Boolean)
              .join(" ");
            return <circle key={i} cx={cx} cy={cy} r={isLead ? 6 : p.dim === 1 ? 4.2 : 3.4} className={cls} />;
          })
      )}
      <text x={(PAD.l + W - PAD.r) / 2} y={H - 4} className="tda-kf__label" textAnchor="middle">
        {STRINGS.axisBirth}
      </text>
      <text x={PAD.l - 6} y={10} className="tda-kf__label" textAnchor="end">
        {STRINGS.axisDeath}
      </text>
    </svg>
  );
}

export function KFoldCoverExample() {
  const sliderId = useId();
  const tableCaptionId = useId();
  const figureRef = useRef<HTMLElement>(null);
  const rafRef = useRef(0);
  const computedOnce = useRef(false);
  const latestK = useRef<number>(DEFAULT_K);

  const [k, setK] = useState<number>(DEFAULT_K);
  const [t, setT] = useState<number>(DEFAULT_T);
  const [result, setResult] = useState<CoverResult | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({ status: "idle" });
  const [collapsed, setCollapsed] = useState(false);

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  const grid = useMemo(() => kthSquaredDistanceGrid(KFOLD_POINTS, k), [k]);

  async function computeFor(targetK: number) {
    latestK.current = targetK;
    computedOnce.current = true;
    setRun({ status: "running" });
    try {
      const tda = await import("@topolab/tda");
      await tda.load();
      if (latestK.current !== targetK) return;
      const start = performance.now();
      const res = tda.kFoldCoverPersistence(tda.pointCloud(kFoldRows()), {
        k: targetK,
        complex: true,
      });
      const ms = performance.now() - start;
      if (latestK.current !== targetK) return;
      const pairs = pairsOf(res.pairs);
      const mosaicVertices = res.complex ? res.complex.mosaicVertices.length : 0;
      const intervalAnomalies = res.complex ? res.complex.diagnostics.intervalAnomalies : 0;
      setResult({
        k: targetK,
        pairs,
        mosaicVertices,
        intervalAnomalies,
        betti: (x: number) => Array.from(tda.bettiNumbers(res, x)),
        ms,
      });
      setRun({
        status: "done",
        text: STRINGS.statusDone(targetK, ms, mosaicVertices, intervalAnomalies),
      });
    } catch (e) {
      setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
    }
  }

  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel =
        mode === "auto" && figureRef.current && !figuresCollapsed()
          ? whenVisible(figureRef.current, () => void computeFor(latestK.current))
          : () => {};
    };
    arm(liveMode());
    const off = onLiveMode((mode) => {
      if (!computedOnce.current) arm(mode);
    });
    return () => {
      cancel();
      off();
      cancelAnimationFrame(rafRef.current);
    };
  }, []);

  function selectK(nextK: number) {
    setK(nextK);
    latestK.current = nextK;
    if (!computedOnce.current) return;
    cancelAnimationFrame(rafRef.current);
    rafRef.current = requestAnimationFrame(() => {
      void computeFor(nextK);
    });
  }

  const r = Math.sqrt(Math.max(t, 0));
  const betti = result ? result.betti(t) : null;
  const leadH1 = result ? (result.pairs.find((p) => p.dim === 1) ?? null) : null;
  const activeResult = result;

  return (
    <figure className="tda-kf not-content" data-testid="kfold-cover-example" data-collapsed={collapsed} ref={figureRef}>
      <div className="tda-kf__head">
        <span>
          {STRINGS.headerPrefix}
          <span className="tda-kf__id">{STRINGS.functionName}</span>
        </span>
        <button
          type="button"
          className="tda-kf__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (!next && !computedOnce.current && liveMode() === "auto") void computeFor(k);
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>
      {collapsed ? null : (
        <>
          <div className="tda-kf__panels">
            <div className="tda-kf__panel">
              <p className="tda-kf__title">{STRINGS.coverTitle(k)}</p>
              <CoverSlicePanel k={k} t={t} grid={grid} />
            </div>
            <div className="tda-kf__panel">
              <p className="tda-kf__title">{STRINGS.diagramTitle}</p>
              <DiagramPanel k={k} t={t} pairs={activeResult ? activeResult.pairs : null} />
            </div>
          </div>

          <div className="tda-kf__controls">
            <div className="tda-kf__kgroup" role="group" aria-label={STRINGS.kGroupLabel}>
              <span className="tda-kf__klabel">{STRINGS.kPrefix}</span>
              {K_VALUES.map((val) => (
                <button
                  key={val}
                  type="button"
                  className="tda-kf__kbtn"
                  aria-pressed={k === val}
                  onClick={() => selectK(val)}
                >
                  {val}
                </button>
              ))}
            </div>
            <div className="tda-kf__slider">
              <label htmlFor={sliderId} className="tda-kf__slider-label">
                {STRINGS.sliderLabel(t, r)}
              </label>
              <input
                id={sliderId}
                type="range"
                min={0}
                max={T_MAX}
                step={0.005}
                value={t}
                onChange={(e) => setT(Number(e.target.value))}
              />
            </div>
          </div>

          <ul className="tda-kf__stats" role="list" data-testid="kfold-cover-stats">
            <li>
              <span className="tda-kf__swatch tda-kf__swatch--h1" aria-hidden="true" />
              {STRINGS.leadH1Label}{" "}
              <strong data-testid="kfold-cover-lead-h1">
                {leadH1
                  ? `(${fmt3(leadH1.birth)}, ${fmt3(leadH1.death)}), persistence ${fmt3(leadH1.death - leadH1.birth)}`
                  : activeResult
                    ? STRINGS.noH1
                    : "—"}
              </strong>
            </li>
            <li>
              <span className="tda-kf__swatch tda-kf__swatch--h0" aria-hidden="true" />
              {STRINGS.bettiLabel(t)} <strong>{betti ? `[${betti.join(", ")}]` : "—"}</strong>
            </li>
            <li>
              {STRINGS.mosaicLabel} <strong>{activeResult ? activeResult.mosaicVertices : "—"}</strong>
            </li>
            <li>
              <span className="tda-kf__swatch tda-kf__swatch--outlier" aria-hidden="true" />
              {STRINGS.outlierLegend}
            </li>
          </ul>

          {activeResult ? (
            <details className="tda-kf__data">
              <summary>{STRINGS.tableSummary}</summary>
              <div className="tda-kf__table-wrap" tabIndex={0} role="region" aria-labelledby={tableCaptionId}>
                <table>
                  <caption id={tableCaptionId}>
                    {STRINGS.tableCaption(activeResult.k, activeResult.pairs.length)}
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
                    {activeResult.pairs.map((p, idx) => (
                      <tr key={idx}>
                        <th scope="row">{idx + 1}</th>
                        <td>H{p.dim}</td>
                        <td>{fmt3(p.birth)}</td>
                        <td>{fmt3(p.death)}</td>
                        <td>{p.death === Infinity ? "∞" : fmt3(p.death - p.birth)}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </details>
          ) : null}

          <figcaption className="tda-kf__caption">{STRINGS.caption}</figcaption>

          <div className="tda-kf__run">
            <button type="button" onClick={() => void computeFor(k)} disabled={run.status === "running"}>
              {run.status === "running" ? STRINGS.runRunning : run.status === "done" ? STRINGS.runDone : STRINGS.runIdle}
            </button>
            <span role="status">{run.text ?? STRINGS.statusIdle}</span>
          </div>
        </>
      )}
    </figure>
  );
}

export default KFoldCoverExample;
