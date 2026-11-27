import { useEffect, useRef, useState } from "react";
import {
  CECH_DIAGRAM_MAX,
  CECH_PREVIEW_RADIUS,
  CW_POINTS,
  DEFAULT_LANDMARKS,
  DEFAULT_RELAXATION,
  LANDMARKS_MAX,
  LANDMARKS_MIN,
  RELAXATION_MAX,
  RELAXATION_MIN,
  RELAXATION_STEP,
  WITNESS_DIAGRAM_MAX,
  cwRows,
  extractComplex2D,
  extractPairs,
  farthestPointLandmarks,
  fmt,
  fmtTick,
  type ComplexSummary,
  type Pair,
} from "./cech-witness-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./cech-witness-example.css";
import { TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/**
 * Interactive figure for the Čech and witness guide: compares on the same 40-point two-loop cloud
 * the Delaunay–Čech filtration (`cechPersistence` with `complex: true`, scale `'radius'`) against
 * the relaxed weak witness complex (`witnessComplex` + `persistence`, scale `'squaredRelaxation'`)
 * as the reader varies the landmark count and relaxation cutoff. Theme variables only.
 */

const STRINGS = {
  /** Header kicker prefix before the function names. */
  headerPrefix: "live:",
  /** Header function identifiers (keep their casing). */
  headerFunction: "cechPersistence, witnessComplex",
  /** Toggle button label when the figure is open. */
  hide: "Hide",
  /** Toggle button label when the figure is collapsed. */
  show: "Show",
  /** Title above the Delaunay–Čech geometry panel. */
  cechGeomTitle: "Delaunay–Čech complex",
  /** Sub-readout above the Delaunay–Čech geometry panel once computed. */
  cechGeomSub: (simplices: number) =>
    `${CW_POINTS.length} points, ${simplices} simplices (r ≤ ${fmt(CECH_PREVIEW_RADIUS, 2)} solid)`,
  /** Sub-readout above the Delaunay–Čech geometry panel before computation. */
  cechGeomPending: `${CW_POINTS.length} points (two rings)`,
  /** Title above the witness geometry panel. */
  witnessGeomTitle: "Witness complex on landmarks",
  /** Sub-readout above the witness geometry panel once computed. */
  witnessGeomSub: (landmarks: number, simplices: number, a: number) =>
    `${landmarks} landmarks, ${simplices} simplices at a ≤ ${fmt(a, 2)}`,
  /** Sub-readout above the witness geometry panel before computation. */
  witnessGeomPending: (landmarks: number) => `${landmarks} farthest-point landmarks`,
  /** Title above the Delaunay–Čech persistence diagram. */
  cechDiagTitle: "Delaunay–Čech diagram (radius)",
  /** Title above the witness persistence diagram. */
  witnessDiagTitle: "Witness diagram (squared relaxation)",
  /** Placeholder inside a diagram before computation runs. */
  diagramPending: "Press Compute both complexes to draw the diagrams.",
  /** Horizontal axis label for the Delaunay–Čech diagram. */
  cechAxisBirth: "birth (radius)",
  /** Vertical axis label for the Delaunay–Čech diagram. */
  cechAxisDeath: "death",
  /** Horizontal axis label for the witness diagram. */
  witnessAxisBirth: "birth (squared relaxation)",
  /** Vertical axis label for the witness diagram. */
  witnessAxisDeath: "death",
  /** Inline label on the witness diagram's relaxation cutoff line. */
  cutoffLabel: (a: number) => `a = ${fmt(a, 2)}`,
  /** Label for the landmark count slider. */
  landmarksLabel: "Landmarks (farthest-point sampling)",
  /** Value readout for the landmark count slider. */
  landmarksValue: (L: number) => `${L} / ${CW_POINTS.length}`,
  /** Label for the max squared relaxation slider. */
  relaxationLabel: "Max squared relaxation a",
  /** Value readout for the relaxation slider. */
  relaxationValue: (a: number) => `a = ${fmt(a, 2)}`,
  /** Legend entry for H0 classes. */
  legendH0: "H0 components",
  /** Legend entry for H1 classes. */
  legendH1: "H1 loops",
  /** Readout for the two main H1 pairs of Delaunay–Čech. */
  cechH1Readout: (pairs: Pair[]) => {
    const top = pairs.filter((p) => p.dim === 1).slice(0, 2);
    return top.length > 0
      ? `Delaunay–Čech H1: ${top.map((p) => `(${fmt(p.birth, 3)}, ${fmt(p.death, 3)})`).join(", ")}`
      : "Delaunay–Čech H1: none";
  },
  /** Readout for all H1 pairs of the witness complex. */
  witnessH1Readout: (pairs: Pair[]) => {
    const h1 = pairs.filter((p) => p.dim === 1);
    return h1.length > 0
      ? `Witness H1 (${h1.length}): ${h1.map((p) => `(${fmt(p.birth, 3)}, ${fmt(p.death, 3)})`).join(", ")}`
      : "Witness H1: none";
  },
  /** Accessible label for the legend and H1 readout list. */
  legendAria: "Homology summary for Delaunay–Čech and witness complexes",
  /** Accessible label for the Delaunay–Čech geometry SVG. */
  cechGeomAria: (simplices: number | null) =>
    simplices === null
      ? `Planar point cloud of ${CW_POINTS.length} points on two rings.`
      : `Delaunay–Čech complex on ${CW_POINTS.length} points (${simplices} simplices total), highlighting simplices with enclosing-ball radius at most ${fmt(CECH_PREVIEW_RADIUS, 2)}.`,
  /** Accessible label for the witness geometry SVG. */
  witnessGeomAria: (landmarks: number, a: number, simplices: number | null) =>
    simplices === null
      ? `The same ${CW_POINTS.length} points with ${landmarks} farthest-point landmarks highlighted.`
      : `Relaxed weak witness complex on ${landmarks} landmarks at max squared relaxation ${fmt(a, 2)}, containing ${simplices} simplices.`,
  /** Accessible label for the Delaunay–Čech persistence diagram SVG. */
  cechDiagAria: (h0: number, h1: number) =>
    `Delaunay–Čech persistence diagram on the radius scale with ${h0} H0 classes and ${h1} H1 classes.`,
  /** Accessible label for the witness persistence diagram SVG. */
  witnessDiagAria: (h0: number, h1: number, a: number) =>
    `Witness complex persistence diagram on the squaredRelaxation scale with ${h0} H0 classes and ${h1} H1 classes up to squared relaxation ${fmt(a, 2)}.`,
  /** Summary label for the collapsible data tables. */
  tableSummary: "Data tables of persistence pairs",
  /** Caption for the Delaunay–Čech pairs table. */
  cechTableCaption: (shown: number, total: number) =>
    `Delaunay–Čech pairs (scale: radius; all H1 and longest H0, ${shown} of ${total}). Values rounded to 4 decimal places.`,
  /** Caption for the witness pairs table. */
  witnessTableCaption: (count: number, landmarks: number, a: number) =>
    `Witness complex pairs (${landmarks} landmarks, a = ${fmt(a, 2)}, scale: squaredRelaxation; ${count} pairs). Values rounded to 4 decimal places.`,
  /** Table column header: dimension. */
  colDim: "Dim",
  /** Table column header: birth value. */
  colBirth: "Birth",
  /** Table column header: death value. */
  colDeath: "Death",
  /** Figure caption explaining the side-by-side comparison. */
  caption:
    "Forty planar points on two rings of different radii. Left: Delaunay–Čech complex (full triangulation dashed, simplices with radius ≤ 0.30 solid) and its diagram on the radius scale, where both loops appear. Right: relaxed weak witness complex on farthest-point landmarks (highlighted) and its diagram on the squaredRelaxation scale. With too few landmarks, the smaller loop is not created. Raising max squared relaxation a fills first the smaller loop and then the larger one, destroying each class at a finite value instead of ∞.",
  /** Run button label before the first computation. */
  runIdle: "Compute both complexes",
  /** Run button label while computing. */
  runBusy: "Computing…",
  /** Run button label after a successful computation. */
  runAgain: "Compute again",
  /** Status line before any computation has run. */
  statusIdle: "The first run loads the WebAssembly module (about 0.6 MB gzipped). The browser keeps it across pages.",
  /** Status line after computation completes. */
  statusDone: (ms: number, dcSimplices: number, wSimplices: number) =>
    `Computed in ${ms < 1 ? ms.toFixed(2) : ms.toFixed(1)} ms: Delaunay–Čech ${dcSimplices} simplices, witness ${wSimplices} simplices.`,
};
const GW = 340;
const GH = 220;
const DW = 340;
const DH = 230;
const PAD_D = { l: 38, r: 16, t: 22, b: 34 };

function scale(d0: number, d1: number, r0: number, r1: number) {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}

/** Shared coordinate projection for the two-loop cloud (x in [-1.7, 1.5], y in [-1.05, 1.0]). */
function projectPoint(p: readonly [number, number]): [number, number] {
  const pad = 16;
  const xMin = -1.72;
  const xMax = 1.52;
  const yMin = -1.06;
  const yMax = 1.02;
  const s = Math.min((GW - 2 * pad) / (xMax - xMin), (GH - 2 * pad) / (yMax - yMin));
  const cx = (xMin + xMax) / 2;
  const cy = (yMin + yMax) / 2;
  return [GW / 2 + (p[0] - cx) * s, GH / 2 - (p[1] - cy) * s];
}

function CechGeomPanel({ cech }: { cech: ComplexSummary | null }) {
  return (
    <svg
      viewBox={`0 0 ${GW} ${GH}`}
      className="tda-cw__svg"
      role="img"
      aria-label={STRINGS.cechGeomAria(cech ? cech.simplexCount : null)}
    >
      <rect x={8} y={8} width={GW - 16} height={GH - 16} rx={2} className="tda-cw__frame" />

      {/* Full Delaunay triangulation edges faint */}
      {cech?.edges.map((e, i) => {
        const [x1, y1] = projectPoint(CW_POINTS[e.u]!);
        const [x2, y2] = projectPoint(CW_POINTS[e.v]!);
        return <line key={`bg${i}`} x1={x1} y1={y1} x2={x2} y2={y2} className="tda-cw__tri-bg" />;
      })}

      {/* Highlighted Delaunay–Čech triangles up to CECH_PREVIEW_RADIUS */}
      {cech?.triangles.map((tr, i) => {
        if (tr.filtration > CECH_PREVIEW_RADIUS) return null;
        const [x1, y1] = projectPoint(CW_POINTS[tr.u]!);
        const [x2, y2] = projectPoint(CW_POINTS[tr.v]!);
        const [x3, y3] = projectPoint(CW_POINTS[tr.w]!);
        return (
          <polygon
            key={`tr${i}`}
            points={`${x1.toFixed(1)},${y1.toFixed(1)} ${x2.toFixed(1)},${y2.toFixed(1)} ${x3.toFixed(1)},${y3.toFixed(1)}`}
            className="tda-cw__triangle"
          />
        );
      })}

      {/* Highlighted Delaunay–Čech edges up to CECH_PREVIEW_RADIUS */}
      {cech?.edges.map((e, i) => {
        if (e.filtration > CECH_PREVIEW_RADIUS) return null;
        const [x1, y1] = projectPoint(CW_POINTS[e.u]!);
        const [x2, y2] = projectPoint(CW_POINTS[e.v]!);
        return <line key={`e${i}`} x1={x1} y1={y1} x2={x2} y2={y2} className="tda-cw__edge" />;
      })}

      {CW_POINTS.map((p, i) => {
        const [cx, cy] = projectPoint(p);
        return <circle key={`p${i}`} cx={cx} cy={cy} r={2.5} className="tda-cw__point" />;
      })}
    </svg>
  );
}

function WitnessGeomPanel({
  witness,
  landmarkIds,
  relaxation,
}: {
  witness: ComplexSummary | null;
  landmarkIds: number[];
  relaxation: number;
}) {
  return (
    <svg
      viewBox={`0 0 ${GW} ${GH}`}
      className="tda-cw__svg"
      role="img"
      aria-label={STRINGS.witnessGeomAria(landmarkIds.length, relaxation, witness ? witness.simplexCount : null)}
    >
      <rect x={8} y={8} width={GW - 16} height={GH - 16} rx={2} className="tda-cw__frame" />

      {/* Witness triangles (vertex ids index landmarkIds) */}
      {witness?.triangles.map((tr, i) => {
        const pu = CW_POINTS[landmarkIds[tr.u]!];
        const pv = CW_POINTS[landmarkIds[tr.v]!];
        const pw = CW_POINTS[landmarkIds[tr.w]!];
        if (!pu || !pv || !pw) return null;
        const [x1, y1] = projectPoint(pu);
        const [x2, y2] = projectPoint(pv);
        const [x3, y3] = projectPoint(pw);
        return (
          <polygon
            key={`tr${i}`}
            points={`${x1.toFixed(1)},${y1.toFixed(1)} ${x2.toFixed(1)},${y2.toFixed(1)} ${x3.toFixed(1)},${y3.toFixed(1)}`}
            className="tda-cw__triangle"
          />
        );
      })}

      {/* Witness edges */}
      {witness?.edges.map((e, i) => {
        const pu = CW_POINTS[landmarkIds[e.u]!];
        const pv = CW_POINTS[landmarkIds[e.v]!];
        if (!pu || !pv) return null;
        const [x1, y1] = projectPoint(pu);
        const [x2, y2] = projectPoint(pv);
        return <line key={`e${i}`} x1={x1} y1={y1} x2={x2} y2={y2} className="tda-cw__edge" />;
      })}

      {/* All 40 witness points (faint) */}
      {CW_POINTS.map((p, i) => {
        const [cx, cy] = projectPoint(p);
        return <circle key={`w${i}`} cx={cx} cy={cy} r={2} className="tda-cw__witness-pt" />;
      })}

      {/* Selected FPS landmarks (prominent) */}
      {landmarkIds.map((ptIdx) => {
        const [cx, cy] = projectPoint(CW_POINTS[ptIdx]!);
        return <circle key={`l${ptIdx}`} cx={cx} cy={cy} r={3.8} className="tda-cw__landmark" />;
      })}
    </svg>
  );
}

interface GroupedPoint {
  dim: number;
  birth: number;
  death: number;
  count: number;
}

/** Group points that fall on the exact same pixel bucket so stacked classes (such as two (0, ∞) loops) show ×n. */
function groupOverlapping(pairs: Pair[]): GroupedPoint[] {
  const map = new Map<string, GroupedPoint>();
  for (const p of pairs) {
    const bk = p.birth.toFixed(3);
    const dk = p.death === Infinity ? "inf" : p.death.toFixed(3);
    const key = `${p.dim}:${bk}:${dk}`;
    const existing = map.get(key);
    if (existing) existing.count++;
    else map.set(key, { dim: p.dim, birth: p.birth, death: p.death, count: 1 });
  }
  return Array.from(map.values());
}

function DiagramSvg({
  pairs,
  maxVal,
  ticks,
  axisBirth,
  axisDeath,
  ariaLabel,
  cutoff,
}: {
  pairs: Pair[] | null;
  maxVal: number;
  ticks: number[];
  axisBirth: string;
  axisDeath: string;
  ariaLabel: string;
  cutoff?: number;
}) {
  const inf = maxVal * 1.13;
  const x = scale(0, maxVal, PAD_D.l, DW - PAD_D.r);
  const y = scale(0, inf, DH - PAD_D.b, PAD_D.t);
  const grouped = pairs ? groupOverlapping(pairs) : [];

  return (
    <svg viewBox={`0 0 ${DW} ${DH}`} className="tda-cw__svg" role="img" aria-label={ariaLabel}>
      {ticks.map((v) => (
        <g key={v}>
          <line x1={PAD_D.l} x2={DW - PAD_D.r} y1={y(v)} y2={y(v)} className="tda-cw__grid" />
          <line x1={x(v)} x2={x(v)} y1={PAD_D.t} y2={DH - PAD_D.b} className="tda-cw__grid" />
          <text x={PAD_D.l - 6} y={y(v)} className="tda-cw__tick" textAnchor="end" dominantBaseline="middle">
            {fmtTick(v)}
          </text>
          <text x={x(v)} y={DH - PAD_D.b + 14} className="tda-cw__tick" textAnchor="middle">
            {fmtTick(v)}
          </text>
        </g>
      ))}

      {/* Essential infinity line and diagonal */}
      <line x1={PAD_D.l} x2={DW - PAD_D.r} y1={y(inf)} y2={y(inf)} className="tda-cw__grid" />
      <text x={PAD_D.l - 6} y={y(inf)} className="tda-cw__tick tda-cw__inf" textAnchor="end" dominantBaseline="middle">
        ∞
      </text>
      <line x1={x(0)} y1={y(0)} x2={x(maxVal)} y2={y(maxVal)} className="tda-cw__diag" />

      {/* Optional relaxation cutoff line on the witness diagram */}
      {cutoff !== undefined && pairs !== null ? (
        <g>
          <line
            x1={PAD_D.l}
            x2={DW - PAD_D.r}
            y1={y(Math.min(cutoff, maxVal))}
            y2={y(Math.min(cutoff, maxVal))}
            className="tda-cw__cutoff"
          />
          <text
            x={DW - PAD_D.r - 2}
            y={y(Math.min(cutoff, maxVal)) - 4}
            className="tda-cw__tick tda-cw__cutoff-label"
            textAnchor="end"
          >
            {STRINGS.cutoffLabel(cutoff)}
          </text>
        </g>
      ) : null}

      {pairs === null ? (
        <text x={(PAD_D.l + DW - PAD_D.r) / 2} y={(PAD_D.t + DH - PAD_D.b) / 2} className="tda-cw__label" textAnchor="middle">
          {STRINGS.diagramPending}
        </text>
      ) : null}

      {grouped.map((g, idx) => {
        const cx = x(Math.min(g.birth, maxVal));
        const cy = y(g.death === Infinity ? inf : Math.min(g.death, maxVal));
        // Slight horizontal offset for H1 essential dot when an H0 essential dot also sits at (0, ∞).
        const offsetX = g.dim === 1 && g.birth === 0 && g.death === Infinity ? 12 : 0;
        return (
          <g key={`${g.dim}-${idx}`}>
            <circle cx={cx + offsetX} cy={cy} r={g.dim === 1 ? 4.6 : 3.5} className={`tda-cw__dot tda-cw__dot--h${g.dim}`} />
            {g.dim === 1 && g.count > 1 ? (
              <text x={cx + offsetX + 8} y={cy} className="tda-cw__tick" dominantBaseline="middle">
                ×{g.count}
              </text>
            ) : null}
          </g>
        );
      })}

      <text x={(PAD_D.l + DW - PAD_D.r) / 2} y={DH - 4} className="tda-cw__label" textAnchor="middle">
        {axisBirth}
      </text>
      <text x={PAD_D.l - 6} y={10} className="tda-cw__label" textAnchor="end">
        {axisDeath}
      </text>
    </svg>
  );
}

function selectRowsForTable(pairs: Pair[], maxH0: number): Pair[] {
  const h1 = pairs.filter((p) => p.dim === 1);
  const h0 = pairs.filter((p) => p.dim === 0).slice(0, maxH0);
  return [...h1, ...h0];
}

function PairTable({ rows, caption }: { rows: Pair[]; caption: string }) {
  return (
    <div className="tda-cw__table-wrap">
      <table>
        <caption>{caption}</caption>
        <thead>
          <tr>
            <th scope="col">{STRINGS.colDim}</th>
            <th scope="col">{STRINGS.colBirth}</th>
            <th scope="col">{STRINGS.colDeath}</th>
          </tr>
        </thead>
        <tbody>
          {rows.map((p, i) => (
            <tr key={`${p.dim}-${i}`}>
              <th scope="row">H{p.dim}</th>
              <td className="num">{fmt(p.birth, 4)}</td>
              <td className="num">{fmt(p.death, 4)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

type TdaModule = typeof import("@topolab/tda");

export function CechWitnessExample() {
  const figure = useRef<HTMLElement>(null);
  const tdaRef = useRef<TdaModule | null>(null);
  const cechRef = useRef<ComplexSummary | null>(null);
  const rafRef = useRef(0);

  const [landmarks, setLandmarks] = useState(DEFAULT_LANDMARKS);
  const [relaxation, setRelaxation] = useState(DEFAULT_RELAXATION);
  const [cech, setCech] = useState<ComplexSummary | null>(null);
  const [witness, setWitness] = useState<ComplexSummary | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({ status: "idle" });
  const [collapsed, setCollapsed] = useState(false);

  const paramsRef = useRef({ landmarks, relaxation });
  paramsRef.current = { landmarks, relaxation };

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  const landmarkIds = farthestPointLandmarks(CW_POINTS, landmarks);

  function computeWitnessOnly(tda: TdaModule, L: number, a: number) {
    const cloud = tda.pointCloud(cwRows());
    let dc = cechRef.current;
    const start = performance.now();
    if (!dc) {
      const dcRes = tda.cechPersistence(cloud, { maxRadius: Infinity, maxSimplexDim: 2, complex: true });
      const geom = extractComplex2D(dcRes.complex!);
      dc = { ...geom, pairs: extractPairs(dcRes.pairs), scale: dcRes.scale };
      cechRef.current = dc;
      setCech(dc);
    }
    const wc = tda.witnessComplex(cloud, { landmarks: L, maxSquaredRelaxation: a, maxSimplexDim: 2 });
    const wd = tda.persistence(wc);
    const ms = performance.now() - start;
    const wGeom = extractComplex2D(wc);
    const wSummary: ComplexSummary = {
      ...wGeom,
      pairs: extractPairs(wd.pairs),
      scale: wd.scale,
    };
    setWitness(wSummary);
    setRun({ status: "done", text: STRINGS.statusDone(ms, dc.simplexCount, wSummary.simplexCount) });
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
      // Force fresh recomputation of both when Compute button is clicked.
      cechRef.current = null;
      const { landmarks: L, relaxation: a } = paramsRef.current;
      computeWitnessOnly(tda, L, a);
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
      cancelAnimationFrame(rafRef.current);
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  // Recompute witness complex on slider change once loaded, throttled to animation frames.
  useEffect(() => {
    if (!tdaRef.current) return;
    cancelAnimationFrame(rafRef.current);
    rafRef.current = requestAnimationFrame(() => {
      if (tdaRef.current) computeWitnessOnly(tdaRef.current, landmarks, relaxation);
    });
    return () => cancelAnimationFrame(rafRef.current);
  }, [landmarks, relaxation]);

  const cechH0Count = cech ? cech.pairs.filter((p) => p.dim === 0).length : 0;
  const cechH1Count = cech ? cech.pairs.filter((p) => p.dim === 1).length : 0;
  const witnessH0Count = witness ? witness.pairs.filter((p) => p.dim === 0).length : 0;
  const witnessH1Count = witness ? witness.pairs.filter((p) => p.dim === 1).length : 0;

  const cechTableRows = cech ? selectRowsForTable(cech.pairs, 5) : [];
  const witnessTableRows = witness ? selectRowsForTable(witness.pairs, 10) : [];

  return (
    <figure className="tda-cw not-content" data-testid="cech-witness-example" data-collapsed={collapsed} ref={figure}>
      <div className="tda-cw__head">
        <span>
          {STRINGS.headerPrefix} <span className="tda-cw__id">{STRINGS.headerFunction}</span>
        </span>
        <button
          type="button"
          className="tda-cw__toggle"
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
          <div className="tda-cw__columns">
            <div className="tda-cw__col">
              <div className="tda-cw__panel">
                <p className="tda-cw__title">{STRINGS.cechGeomTitle}</p>
                <p className="tda-cw__sub num" data-testid="cech-summary">
                  {cech ? STRINGS.cechGeomSub(cech.simplexCount) : STRINGS.cechGeomPending}
                </p>
                <CechGeomPanel cech={cech} />
              </div>
              <div className="tda-cw__panel">
                <p className="tda-cw__title">{STRINGS.cechDiagTitle}</p>
                <DiagramSvg
                  pairs={cech ? cech.pairs : null}
                  maxVal={CECH_DIAGRAM_MAX}
                  ticks={[0, 0.25, 0.5, 0.75, 1]}
                  axisBirth={STRINGS.cechAxisBirth}
                  axisDeath={STRINGS.cechAxisDeath}
                  ariaLabel={STRINGS.cechDiagAria(cechH0Count, cechH1Count)}
                />
              </div>
            </div>

            <div className="tda-cw__col">
              <div className="tda-cw__panel">
                <p className="tda-cw__title">{STRINGS.witnessGeomTitle}</p>
                <p className="tda-cw__sub num" data-testid="witness-summary">
                  {witness
                    ? STRINGS.witnessGeomSub(landmarks, witness.simplexCount, relaxation)
                    : STRINGS.witnessGeomPending(landmarks)}
                </p>
                <WitnessGeomPanel witness={witness} landmarkIds={landmarkIds} relaxation={relaxation} />
              </div>
              <div className="tda-cw__panel">
                <p className="tda-cw__title">{STRINGS.witnessDiagTitle}</p>
                <DiagramSvg
                  pairs={witness ? witness.pairs : null}
                  maxVal={WITNESS_DIAGRAM_MAX}
                  ticks={[0, 0.5, 1, 1.5, 2]}
                  axisBirth={STRINGS.witnessAxisBirth}
                  axisDeath={STRINGS.witnessAxisDeath}
                  ariaLabel={STRINGS.witnessDiagAria(witnessH0Count, witnessH1Count, relaxation)}
                  cutoff={relaxation}
                />
              </div>
            </div>
          </div>

          <div className="tda-cw__controls">
            <label className="tda-cw__slider">
              <span className="tda-cw__slider-head">
                <span>{STRINGS.landmarksLabel}</span>
                <span className="tda-cw__slider-val num">{STRINGS.landmarksValue(landmarks)}</span>
              </span>
              <input
                type="range"
                data-testid="witness-landmarks"
                min={LANDMARKS_MIN}
                max={LANDMARKS_MAX}
                step={1}
                value={landmarks}
                onChange={(e) => setLandmarks(Number(e.target.value))}
              />
            </label>

            <label className="tda-cw__slider">
              <span className="tda-cw__slider-head">
                <span>{STRINGS.relaxationLabel}</span>
                <span className="tda-cw__slider-val num">{STRINGS.relaxationValue(relaxation)}</span>
              </span>
              <input
                type="range"
                data-testid="witness-relaxation"
                min={RELAXATION_MIN}
                max={RELAXATION_MAX}
                step={RELAXATION_STEP}
                value={relaxation}
                onChange={(e) => setRelaxation(Number(e.target.value))}
              />
            </label>
          </div>

          {cech && witness ? (
            <ul className="tda-cw__legend" aria-label={STRINGS.legendAria}>
              <li>
                <span className="tda-cw__swatch tda-cw__swatch--h0" aria-hidden="true" />
                <span>{STRINGS.legendH0}</span>
              </li>
              <li>
                <span className="tda-cw__swatch tda-cw__swatch--h1" aria-hidden="true" />
                <span>{STRINGS.legendH1}</span>
              </li>
              <li className="num" data-testid="cech-h1-readout">
                {STRINGS.cechH1Readout(cech.pairs)}
              </li>
              <li className="num" data-testid="witness-h1-readout">
                {STRINGS.witnessH1Readout(witness.pairs)}
              </li>
            </ul>
          ) : null}

          {cech && witness ? (
            <details className="tda-cw__data" data-testid="cech-witness-table">
              <summary>{STRINGS.tableSummary}</summary>
              <div className="tda-cw__tables">
                <PairTable
                  rows={cechTableRows}
                  caption={STRINGS.cechTableCaption(cechTableRows.length, cech.pairs.length)}
                />
                <PairTable
                  rows={witnessTableRows}
                  caption={STRINGS.witnessTableCaption(witness.pairs.length, landmarks, relaxation)}
                />
              </div>
            </details>
          ) : null}

          <figcaption className="tda-cw__caption">{STRINGS.caption}</figcaption>

          <div className="tda-cw__run">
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

export default CechWitnessExample;
