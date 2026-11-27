import { useEffect, useId, useRef, useState } from "react";
import {
  COUPLED_POINTS,
  DEFAULT_COLORS,
  DEFAULT_T,
  POINT_LABEL_OFFSETS,
  T_MAX,
  barsOf,
  coupledRows,
  fmt3,
  type Bar,
  type SimplexEntry,
} from "./coupled-alpha-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./coupled-alpha-example.css";
import { TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/** All user-visible copy for the Coupled alpha (2D) figure. */
const STRINGS = {
  /** Header prefix before the function name. */
  headerPrefix: "live: ",
  /** Package function shown in the header bar. */
  functionName: "coupledAlphaComplex",
  /** Toggle button label when the figure is open. */
  hide: "Hide",
  /** Toggle button label when the figure is collapsed. */
  show: "Show",
  /** Left panel heading. */
  complexTitle: "Coupled alpha complex at t",
  /** Right panel heading. */
  barcodeTitle: "Barcodes (survivors vs whole)",
  /** Accessible label for the complex SVG. */
  complexAriaLabel: (t: number, survivors: number, deleted: number) =>
    `Coupled alpha complex at squared radius ${fmt3(t)} with ${survivors} survivor points (colour 0) and ${deleted} deleted points (colour 1)`,
  /** Accessible label for the stacked barcodes SVG. */
  barcodeAriaLabel: (t: number) =>
    `Persistence barcodes of the colour-0 subcomplex and whole coupled complex in H0 and H1, with sweep line at squared radius ${fmt3(t)}`,
  /** Section heading inside the barcode SVG for the colour-0 subcomplex. */
  lowerBarcodeLabel: "Colour-0 subcomplex (survivors)",
  /** Section heading inside the barcode SVG for the whole coupled complex. */
  upperBarcodeLabel: "Whole coupled complex (all points)",
  /** Placeholder inside the barcode panel before computation. */
  barcodeEmpty: "Barcodes appear after computation.",
  /** Visible label for the squared-radius slider. */
  sliderLabel: (t: number, r: number) => `Squared radius t = ${fmt3(t)} (ball radius √t = ${fmt3(r)})`,
  /** Prefix next to the point-colour toggle buttons. */
  pointsPrefix: "Toggle colour (0 survivor / 1 deleted):",
  /** Reset button label. */
  resetColors: "Reset",
  /** Accessible name for the point-colour toggle group. */
  pointsGroupLabel: "Point colours (toggle between survivor and deleted)",
  /** Accessible label for each point toggle button. */
  pointButtonAria: (index: number, deleted: boolean) =>
    `Point ${index}, currently ${deleted ? "deleted (colour 1)" : "survivor (colour 0)"}`,
  /** Readout labels for Betti numbers and simplex counts at t. */
  lowerBettiLabel: "Survivors Betti at t:",
  upperBettiLabel: "Whole Betti at t:",
  simplexCountLabel: "Simplices ≤ t (survivors / whole):",
  /** Disclosure label for the persistence-pair data table. */
  tableSummary: "Data table of H1 pairs and point colours",
  /** Table caption describing both complexes and rounding. */
  tableCaption: (lowerCount: number, upperCount: number) =>
    `H1 persistence pairs of the colour-0 subcomplex (${lowerCount}) and whole coupled complex (${upperCount}). Squared radii are rounded to three decimals.`,
  /** Table column headers. */
  colComplex: "Complex",
  colBirth: "Birth",
  colDeath: "Death",
  colPersistence: "Death − birth",
  /** Complex names in the data table. */
  lowerName: "Colour-0 (survivors)",
  upperName: "Whole coupled",
  /** Empty-row fallback in the H1 table. */
  noH1Row: "No H1 pairs",
  /** Explanatory figure caption. */
  caption:
    "Nine planar points are coloured 0 (survivors, solid circles) or 1 (deleted, open diamonds). Select any point or its button below to toggle its colour. On the left, solid edges and filled triangles form the colour-0 subcomplex (the survivors' exact alpha complex). Dashed edges and tinted triangles include at least one deleted point. On the right, toggling a point updates the survivors' barcode while the whole complex's barcode stays fixed. Values are rounded to three decimals.",
  /** Compute button labels by run state. */
  runIdle: "Compute complex",
  runRunning: "Computing…",
  runDone: "Compute again",
  /** Status message before the first run. */
  statusIdle: "The first run loads the WebAssembly module (about 0.6 MB gzipped). The browser reuses it across pages.",
  /** Status message after a run completes. */
  statusDone: (ms: number, lowerTotal: number, upperTotal: number) =>
    `Computed in the browser: ${ms.toFixed(1)} ms (${lowerTotal} colour-0 simplices of ${upperTotal} total).`,
};
interface CoupledResult {
  simplices: SimplexEntry[];
  lowerBars: Bar[];
  upperBars: Bar[];
  lowerTotal: number;
  upperTotal: number;
  bettiLower: (t: number) => number[];
  bettiUpper: (t: number) => number[];
  ms: number;
}

function linScale(d0: number, d1: number, r0: number, r1: number) {
  return (v: number) => r0 + ((v - d0) / (d1 - d0)) * (r1 - r0);
}

function ComplexPanel({
  colors,
  t,
  simplices,
  onToggle,
}: {
  colors: readonly (0 | 1)[];
  t: number;
  simplices: SimplexEntry[] | null;
  onToggle: (index: number) => void;
}) {
  const clipId = useId();
  const W = 360;
  const H = 260;
  const xMin = -2.15;
  const xMax = 1.95;
  const yMin = -1.48;
  const yMax = 1.48;
  const sx = linScale(xMin, xMax, 12, W - 12);
  const sy = linScale(yMin, yMax, H - 12, 12);
  const rWorld = Math.sqrt(Math.max(t, 0));
  const rPx = (rWorld / (xMax - xMin)) * (W - 24);

  const active = simplices ? simplices.filter((s) => s.filtration <= t + 1e-12) : [];
  const mixedTris = active.filter((s) => s.vertices.length === 3 && !s.survivorOnly);
  const survTris = active.filter((s) => s.vertices.length === 3 && s.survivorOnly);
  const mixedEdges = active.filter((s) => s.vertices.length === 2 && !s.survivorOnly);
  const survEdges = active.filter((s) => s.vertices.length === 2 && s.survivorOnly);

  const survivors = colors.filter((c) => c === 0).length;
  const deleted = colors.length - survivors;

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      className="tda-ca__svg"
      role="img"
      aria-label={STRINGS.complexAriaLabel(t, survivors, deleted)}
    >
      <defs>
        <clipPath id={clipId}>
          <rect x={4} y={4} width={W - 8} height={H - 8} />
        </clipPath>
      </defs>
      <g clipPath={`url(#${clipId})`}>
        {rPx > 0
          ? COUPLED_POINTS.map((p, i) => (
              <circle
                key={`b${i}`}
                cx={sx(p[0])}
                cy={sy(p[1])}
                r={rPx}
                className={colors[i] === 0 ? "tda-ca__ball--surv" : "tda-ca__ball--del"}
              />
            ))
          : null}
        {mixedTris.map((s, idx) => {
          const pts = s.vertices
            .map((v) => `${sx(COUPLED_POINTS[v]![0]).toFixed(1)},${sy(COUPLED_POINTS[v]![1]).toFixed(1)}`)
            .join(" ");
          return <polygon key={`mt${idx}`} points={pts} className="tda-ca__tri--mixed" />;
        })}
        {survTris.map((s, idx) => {
          const pts = s.vertices
            .map((v) => `${sx(COUPLED_POINTS[v]![0]).toFixed(1)},${sy(COUPLED_POINTS[v]![1]).toFixed(1)}`)
            .join(" ");
          return <polygon key={`st${idx}`} points={pts} className="tda-ca__tri--surv" />;
        })}
        {mixedEdges.map((s, idx) => {
          const a = COUPLED_POINTS[s.vertices[0]!]!;
          const b = COUPLED_POINTS[s.vertices[1]!]!;
          return (
            <line
              key={`me${idx}`}
              x1={sx(a[0])}
              y1={sy(a[1])}
              x2={sx(b[0])}
              y2={sy(b[1])}
              className="tda-ca__edge--mixed"
            />
          );
        })}
        {survEdges.map((s, idx) => {
          const a = COUPLED_POINTS[s.vertices[0]!]!;
          const b = COUPLED_POINTS[s.vertices[1]!]!;
          return (
            <line
              key={`se${idx}`}
              x1={sx(a[0])}
              y1={sy(a[1])}
              x2={sx(b[0])}
              y2={sy(b[1])}
              className="tda-ca__edge--surv"
            />
          );
        })}
        {COUPLED_POINTS.map((p, i) => {
          const cx = sx(p[0]);
          const cy = sy(p[1]);
          const isDel = colors[i] === 1;
          const [dx, dy] = POINT_LABEL_OFFSETS[i] ?? [8, -7];
          return (
            <g key={`p${i}`} onClick={() => onToggle(i)}>
              <circle cx={cx} cy={cy} r={16} className="tda-ca__pt-hit" />
              {isDel ? (
                <polygon
                  points={`${cx},${cy - 6} ${cx + 6},${cy} ${cx},${cy + 6} ${cx - 6},${cy}`}
                  className="tda-ca__pt--del"
                />
              ) : (
                <circle cx={cx} cy={cy} r={5.5} className="tda-ca__pt--surv" />
              )}
              <text x={cx + dx} y={cy + dy} textAnchor="middle" className="tda-ca__pt-idx">
                {i}
              </text>
            </g>
          );
        })}
      </g>
    </svg>
  );
}

function BarcodesPanel({
  lowerBars,
  upperBars,
  t,
}: {
  lowerBars: Bar[] | null;
  upperBars: Bar[] | null;
  t: number;
}) {
  const W = 360;
  const left = 30;
  const right = W - 14;
  const rowH = 8.5;
  const sx = linScale(0, T_MAX, left, right);
  const ticks = [0, 0.15, 0.3, 0.45, 0.6];

  // Keep H0 bars plus H1 bars with persistence > 0.005 or top bars so layout stays compact and readable.
  const keep = (bars: Bar[]) => {
    const h0 = bars.filter((b) => b.dim === 0);
    const h1 = bars.filter((b) => b.dim === 1);
    return [...h0, ...h1];
  };

  const lower = lowerBars ? keep(lowerBars) : [];
  const upper = upperBars ? keep(upperBars) : [];

  const lowerTop = 18;
  const lowerRows = Math.max(lower.length, 4);
  const dividerY = lowerTop + lowerRows * rowH + 14;
  const upperTop = dividerY + 20;
  const upperRows = Math.max(upper.length, 4);
  const axisY = upperTop + upperRows * rowH + 10;
  const H = axisY + 18;

  const renderSection = (bars: Bar[], topY: number, prefix: string) =>
    bars.map((bar, i) => {
      const yy = topY + i * rowH + rowH / 2;
      const showDim = i === 0 || bars[i - 1]!.dim !== bar.dim;
      const x1 = sx(Math.max(bar.birth, 0));
      const x2 = bar.death === Infinity ? right : sx(Math.min(bar.death, T_MAX));
      return (
        <g key={`${prefix}${i}`}>
          {showDim ? (
            <text x={4} y={yy + 3} className="tda-ca__axis">
              H{bar.dim}
            </text>
          ) : null}
          <line
            x1={x1}
            x2={Math.max(x2, x1 + 1.5)}
            y1={yy}
            y2={yy}
            className={`tda-ca__bar tda-ca__bar--h${bar.dim}`}
          />
          {bar.death === Infinity ? (
            <path
              d={`M ${right - 4} ${yy - 2.5} L ${right} ${yy} L ${right - 4} ${yy + 2.5}`}
              className={`tda-ca__bar tda-ca__bar--h${bar.dim}`}
            />
          ) : null}
        </g>
      );
    });

  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="tda-ca__svg" role="img" aria-label={STRINGS.barcodeAriaLabel(t)}>
      <text x={left} y={12} className="tda-ca__sublabel">
        {STRINGS.lowerBarcodeLabel}
      </text>
      {lowerBars === null ? (
        <text x={(left + right) / 2} y={lowerTop + 18} className="tda-ca__axis" textAnchor="middle">
          {STRINGS.barcodeEmpty}
        </text>
      ) : (
        renderSection(lower, lowerTop, "l")
      )}

      <line x1={left} x2={right} y1={dividerY} y2={dividerY} className="tda-ca__divider" />
      <text x={left} y={dividerY + 14} className="tda-ca__sublabel">
        {STRINGS.upperBarcodeLabel}
      </text>
      {upperBars === null ? null : renderSection(upper, upperTop, "u")}

      <line x1={sx(t)} x2={sx(t)} y1={lowerTop - 2} y2={axisY - 2} className="tda-ca__sweep" />
      {ticks.map((v) => (
        <text key={v} x={sx(v)} y={H - 4} textAnchor="middle" className="tda-ca__axis">
          {v.toFixed(2)}
        </text>
      ))}
    </svg>
  );
}

export function CoupledAlphaExample() {
  const sliderId = useId();
  const tableCaptionId = useId();
  const figureRef = useRef<HTMLElement>(null);
  const rafRef = useRef(0);
  const computedOnce = useRef(false);
  const runSeq = useRef(0);
  const latestColors = useRef<(0 | 1)[]>([...DEFAULT_COLORS]);

  const [colors, setColors] = useState<(0 | 1)[]>([...DEFAULT_COLORS]);
  const [t, setT] = useState<number>(DEFAULT_T);
  const [result, setResult] = useState<CoupledResult | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({ status: "idle" });
  const [collapsed, setCollapsed] = useState(false);

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  async function computeFor(targetColors: readonly (0 | 1)[]) {
    computedOnce.current = true;
    const seq = ++runSeq.current;
    const snap = [...targetColors];
    latestColors.current = snap;
    setRun({ status: "running" });
    try {
      const tda = await import("@topolab/tda");
      await tda.load();
      if (runSeq.current !== seq) return;
      const start = performance.now();
      const upper = tda.coupledAlphaComplex(tda.pointCloud(coupledRows()), {
        colors: snap,
        maxSimplexDim: 2,
      });
      const matUpper = tda.materialize(upper);
      const simplices: SimplexEntry[] = matUpper.map((s) => ({
        vertices: s.vertices,
        filtration: s.filtration,
        survivorOnly: s.vertices.every((v) => snap[v] === 0),
      }));
      const lowerList = matUpper.filter((s) => s.vertices.every((v) => snap[v] === 0));
      const lower = tda.flatten(lowerList, "squaredRadius");
      const upperDiagram = tda.persistence(upper);
      const lowerDiagram = tda.persistence(lower);
      const ms = performance.now() - start;
      if (runSeq.current !== seq) return;

      setResult({
        simplices,
        lowerBars: barsOf(lowerDiagram.pairs),
        upperBars: barsOf(upperDiagram.pairs),
        lowerTotal: lowerList.length,
        upperTotal: matUpper.length,
        bettiLower: (x: number) => Array.from(tda.bettiNumbers(lowerDiagram, x)),
        bettiUpper: (x: number) => Array.from(tda.bettiNumbers(upperDiagram, x)),
        ms,
      });
      setRun({
        status: "done",
        text: STRINGS.statusDone(ms, lowerList.length, matUpper.length),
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
          ? whenVisible(figureRef.current, () => void computeFor(latestColors.current))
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

  function updateColors(next: (0 | 1)[]) {
    setColors(next);
    latestColors.current = next;
    if (!computedOnce.current) return;
    cancelAnimationFrame(rafRef.current);
    rafRef.current = requestAnimationFrame(() => {
      void computeFor(next);
    });
  }

  function togglePoint(index: number) {
    const next = [...colors] as (0 | 1)[];
    next[index] = next[index] === 0 ? 1 : 0;
    updateColors(next);
  }

  const r = Math.sqrt(Math.max(t, 0));
  const lowerBetti = result ? result.bettiLower(t) : null;
  const upperBetti = result ? result.bettiUpper(t) : null;
  const activeCount = result ? result.simplices.filter((s) => s.filtration <= t + 1e-12) : null;
  const activeSurvCount = activeCount ? activeCount.filter((s) => s.survivorOnly).length : null;
  const lowerH1 = result ? result.lowerBars.filter((b) => b.dim === 1) : [];
  const upperH1 = result ? result.upperBars.filter((b) => b.dim === 1) : [];

  return (
    <figure className="tda-ca not-content" data-testid="coupled-alpha-example" data-collapsed={collapsed} ref={figureRef}>
      <div className="tda-ca__head">
        <span>
          {STRINGS.headerPrefix}
          <span className="tda-ca__id">{STRINGS.functionName}</span>
        </span>
        <button
          type="button"
          className="tda-ca__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (!next && !computedOnce.current && liveMode() === "auto") void computeFor(colors);
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>
      {collapsed ? null : (
        <>
          <div className="tda-ca__panels">
            <div className="tda-ca__panel">
              <p className="tda-ca__title">{STRINGS.complexTitle}</p>
              <ComplexPanel colors={colors} t={t} simplices={result ? result.simplices : null} onToggle={togglePoint} />
            </div>
            <div className="tda-ca__panel">
              <p className="tda-ca__title">{STRINGS.barcodeTitle}</p>
              <BarcodesPanel
                lowerBars={result ? result.lowerBars : null}
                upperBars={result ? result.upperBars : null}
                t={t}
              />
            </div>
          </div>

          <div className="tda-ca__controls">
            <div className="tda-ca__slider">
              <label htmlFor={sliderId} className="tda-ca__slider-label">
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

            <div className="tda-ca__ptrow" role="group" aria-label={STRINGS.pointsGroupLabel}>
              <span className="tda-ca__ptrow-label">{STRINGS.pointsPrefix}</span>
              {colors.map((c, idx) => (
                <button
                  key={idx}
                  type="button"
                  className="tda-ca__ptbtn"
                  aria-pressed={c === 1}
                  aria-label={STRINGS.pointButtonAria(idx, c === 1)}
                  data-testid={`coupled-alpha-pt-${idx}`}
                  onClick={() => togglePoint(idx)}
                >
                  <span
                    className={`tda-ca__swatch ${c === 0 ? "tda-ca__swatch--surv" : "tda-ca__swatch--del"}`}
                    aria-hidden="true"
                  />
                  P{idx}
                </button>
              ))}
              <button
                type="button"
                className="tda-ca__reset"
                onClick={() => updateColors([...DEFAULT_COLORS])}
              >
                {STRINGS.resetColors}
              </button>
            </div>
          </div>

          <ul className="tda-ca__stats" role="list" data-testid="coupled-alpha-stats">
            <li>
              {STRINGS.lowerBettiLabel}{" "}
              <strong data-testid="coupled-alpha-betti-lower">
                {lowerBetti ? `[${lowerBetti.join(", ")}]` : "—"}
              </strong>
            </li>
            <li>
              {STRINGS.upperBettiLabel}{" "}
              <strong data-testid="coupled-alpha-betti-upper">
                {upperBetti ? `[${upperBetti.join(", ")}]` : "—"}
              </strong>
            </li>
            <li>
              {STRINGS.simplexCountLabel}{" "}
              <strong>{activeCount && activeSurvCount !== null ? `${activeSurvCount} / ${activeCount.length}` : "—"}</strong>
            </li>
          </ul>

          {result ? (
            <details className="tda-ca__data">
              <summary>{STRINGS.tableSummary}</summary>
              <div className="tda-ca__table-wrap" tabIndex={0} role="region" aria-labelledby={tableCaptionId}>
                <table>
                  <caption id={tableCaptionId}>{STRINGS.tableCaption(lowerH1.length, upperH1.length)}</caption>
                  <thead>
                    <tr>
                      <th scope="col">{STRINGS.colComplex}</th>
                      <th scope="col">{STRINGS.colBirth}</th>
                      <th scope="col">{STRINGS.colDeath}</th>
                      <th scope="col">{STRINGS.colPersistence}</th>
                    </tr>
                  </thead>
                  <tbody>
                    {lowerH1.length === 0 ? (
                      <tr>
                        <th scope="row">{STRINGS.lowerName}</th>
                        <td colSpan={3}>{STRINGS.noH1Row}</td>
                      </tr>
                    ) : (
                      lowerH1.map((b, i) => (
                        <tr key={`lh1-${i}`}>
                          <th scope="row">{STRINGS.lowerName}</th>
                          <td>{fmt3(b.birth)}</td>
                          <td>{fmt3(b.death)}</td>
                          <td>{fmt3(b.death - b.birth)}</td>
                        </tr>
                      ))
                    )}
                    {upperH1.length === 0 ? (
                      <tr>
                        <th scope="row">{STRINGS.upperName}</th>
                        <td colSpan={3}>{STRINGS.noH1Row}</td>
                      </tr>
                    ) : (
                      upperH1.map((b, i) => (
                        <tr key={`uh1-${i}`}>
                          <th scope="row">{STRINGS.upperName}</th>
                          <td>{fmt3(b.birth)}</td>
                          <td>{fmt3(b.death)}</td>
                          <td>{fmt3(b.death - b.birth)}</td>
                        </tr>
                      ))
                    )}
                  </tbody>
                </table>
              </div>
            </details>
          ) : null}

          <figcaption className="tda-ca__caption">{STRINGS.caption}</figcaption>

          <div className="tda-ca__run">
            <button type="button" onClick={() => void computeFor(colors)} disabled={run.status === "running"}>
              {run.status === "running" ? STRINGS.runRunning : run.status === "done" ? STRINGS.runDone : STRINGS.runIdle}
            </button>
            <span role="status">{run.text ?? STRINGS.statusIdle}</span>
          </div>
        </>
      )}
    </figure>
  );
}

export default CoupledAlphaExample;
