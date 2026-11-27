import { useEffect, useId, useRef, useState } from "react";
import {
  MIN_PERSISTENCE,
  VOC_POINTS,
  fmt3,
  sortCycles,
  vocRows,
  type CycleItem,
} from "./volume-optimal-cycles-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./volume-optimal-cycles-example.css";
import { TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/** All user-visible copy for the Volume-optimal cycles figure. */
const STRINGS = {
  /** Header prefix before the function name. */
  headerPrefix: "live: ",
  /** Package function shown in the header bar. */
  functionName: "volumeOptimalCycles",
  /** Toggle button label when the figure is open. */
  hide: "Hide",
  /** Toggle button label when the figure is collapsed. */
  show: "Show",
  /** Left panel heading. */
  meshTitle: "Volume-optimal cycle and bounded volume",
  /** Right panel heading. */
  diagramTitle: "H1 persistence diagram",
  /** Accessible label for the planar triangulation + cycle SVG. */
  meshAriaLabel: (selected: CycleItem | null, index: number) =>
    selected
      ? `Planar alpha triangulation of ${VOC_POINTS.length} points showing H1 pair ${index + 1} (${fmt3(selected.birth)}, ${fmt3(selected.death)}): cycle of ${selected.cycleSimplices.length} edges bounding ${selected.volumeSimplices.length} triangles`
      : `Planar point cloud of ${VOC_POINTS.length} points before volume-optimal cycle computation`,
  /** Accessible label for the H1 persistence diagram SVG. */
  diagramAriaLabel: (count: number) =>
    `H1 persistence diagram of ${count} finite pairs with persistence above ${MIN_PERSISTENCE}, on squared-radius axes`,
  /** Placeholder text inside the diagram before computation. */
  diagramEmpty: "H1 pairs appear after computation.",
  /** Horizontal axis label on the persistence diagram. */
  axisBirth: "birth",
  /** Vertical axis label on the persistence diagram. */
  axisDeath: "death",
  /** Accessible name for the H1 pair selector group. */
  pairGroupLabel: "Select an H1 pair to draw its volume-optimal cycle",
  /** Button text for each H1 pair. */
  pairButtonText: (index: number, c: CycleItem) =>
    `#${index + 1} (${fmt3(c.birth)}, ${fmt3(c.death)}) · ${c.volumeSimplices.length} ${c.volumeSimplices.length === 1 ? "tri" : "tris"}`,
  /** Selected pair stat labels. */
  statPair: "Selected H1 pair:",
  statVolume: "Optimal volume:",
  statCycle: "Cycle boundary:",
  statVertices: "Cycle vertices:",
  /** Singular/plural units for volume triangles and cycle edges. */
  trianglesUnit: (n: number) => `${n} ${n === 1 ? "triangle" : "triangles"}`,
  edgesUnit: (n: number) => `${n} ${n === 1 ? "edge" : "edges"}`,
  /** Disclosure label for the data table. */
  tableSummary: "Data table of volume-optimal H1 cycles",
  /** Table caption describing the query and rounding. */
  tableCaption: (count: number) =>
    `${count} finite H1 pairs returned by volumeOptimalCycles(alphaComplex(points), { dim: 1, minPersistence: ${MIN_PERSISTENCE} }). Squared radii are rounded to three decimals.`,
  /** Table column headers. */
  colIndex: "Pair",
  colBirth: "Birth",
  colDeath: "Death",
  colPersistence: "Death − birth",
  colVolume: "Volume (triangles)",
  colEdges: "Cycle (edges)",
  colVertices: "Vertex IDs",
  /** Explanatory figure caption. */
  caption:
    "Twenty-one planar points (embedded in z = 0) are triangulated by alphaComplex and passed to volumeOptimalCycles(complex, { dim: 1, minPersistence: 0.02 }). Select an H1 pair below or on the diagram to shade the triangles of its minimum-size persistent volume and trace its boundary cycle. Squared radii are rounded to three decimals.",
  /** Compute button labels by run state. */
  runIdle: "Compute cycles",
  runRunning: "Computing…",
  runDone: "Compute again",
  /** Status message before the first run. */
  statusIdle: "The first run loads the WebAssembly module (about 0.6 MB gzipped). The browser reuses it across pages.",
  /** Status message after a run completes. */
  statusDone: (ms: number, count: number, simplices: number) =>
    `Computed in the browser: ${ms.toFixed(1)} ms (${count} H1 cycles from ${simplices} alpha simplices).`,
};
interface VocResult {
  meshEdges: [number, number][];
  cycles: CycleItem[];
  simplexCount: number;
  ms: number;
}

function linScale(d0: number, d1: number, r0: number, r1: number) {
  return (v: number) => r0 + ((v - d0) / (d1 - d0)) * (r1 - r0);
}

function MeshPanel({
  meshEdges,
  selected,
  selectedIndex,
}: {
  meshEdges: [number, number][];
  selected: CycleItem | null;
  selectedIndex: number;
}) {
  const W = 380;
  const H = 250;
  const sx = linScale(-1.62, 1.48, 16, W - 16);
  const sy = linScale(-0.95, 0.9, H - 16, 16);
  const cycleVertSet = new Set(selected ? selected.cycleVertices : []);

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      className="tda-voc__svg"
      role="img"
      aria-label={STRINGS.meshAriaLabel(selected, selectedIndex)}
    >
      {meshEdges.map(([u, v], idx) => {
        const a = VOC_POINTS[u]!;
        const b = VOC_POINTS[v]!;
        return (
          <line
            key={`e${idx}`}
            x1={sx(a[0])}
            y1={sy(a[1])}
            x2={sx(b[0])}
            y2={sy(b[1])}
            className="tda-voc__mesh-edge"
          />
        );
      })}
      {selected
        ? selected.volumeSimplices.map((tri, idx) => {
            const pts = tri
              .map((v) => `${sx(VOC_POINTS[v]![0]).toFixed(1)},${sy(VOC_POINTS[v]![1]).toFixed(1)}`)
              .join(" ");
            return <polygon key={`t${idx}`} points={pts} className="tda-voc__vol-tri" />;
          })
        : null}
      {selected
        ? selected.cycleSimplices.map(([u, v], idx) => {
            const a = VOC_POINTS[u!]!;
            const b = VOC_POINTS[v!]!;
            return (
              <line
                key={`c${idx}`}
                x1={sx(a[0])}
                y1={sy(a[1])}
                x2={sx(b[0])}
                y2={sy(b[1])}
                className="tda-voc__cycle-edge"
              />
            );
          })
        : null}
      {VOC_POINTS.map((p, i) => (
        <circle
          key={`p${i}`}
          cx={sx(p[0])}
          cy={sy(p[1])}
          r={cycleVertSet.has(i) ? 4.4 : 3.2}
          className={cycleVertSet.has(i) ? "tda-voc__pt--cycle" : "tda-voc__pt"}
        />
      ))}
    </svg>
  );
}

function DiagramPanel({
  cycles,
  selectedIndex,
  onSelect,
}: {
  cycles: CycleItem[] | null;
  selectedIndex: number;
  onSelect: (index: number) => void;
}) {
  const W = 280;
  const H = 250;
  const pad = { l: 38, r: 16, t: 20, b: 34 };
  const maxVal = 0.5;
  const x = linScale(0, maxVal, pad.l, W - pad.r);
  const y = linScale(0, maxVal, H - pad.b, pad.t);
  const ticks = [0, 0.1, 0.2, 0.3, 0.4, 0.5];
  const sel = cycles && cycles[selectedIndex] ? cycles[selectedIndex]! : null;

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      className="tda-voc__svg"
      role="img"
      aria-label={STRINGS.diagramAriaLabel(cycles ? cycles.length : 0)}
    >
      <line x1={x(0)} y1={y(0)} x2={x(maxVal)} y2={y(maxVal)} className="tda-voc__diag" />
      {ticks.map((v) => (
        <g key={v}>
          <line x1={pad.l} x2={W - pad.r} y1={y(v)} y2={y(v)} className="tda-voc__grid" />
          <text x={pad.l - 6} y={y(v)} className="tda-voc__tick" textAnchor="end" dominantBaseline="middle">
            {v.toFixed(1)}
          </text>
          <text x={x(v)} y={H - pad.b + 14} className="tda-voc__tick" textAnchor="middle">
            {v.toFixed(1)}
          </text>
        </g>
      ))}
      {sel ? (
        <>
          <line x1={x(sel.birth)} x2={x(sel.birth)} y1={y(sel.death)} y2={H - pad.b} className="tda-voc__guide" />
          <line x1={pad.l} x2={x(sel.birth)} y1={y(sel.death)} y2={y(sel.death)} className="tda-voc__guide" />
        </>
      ) : null}
      {cycles === null ? (
        <text x={(pad.l + W - pad.r) / 2} y={(pad.t + H - pad.b) / 2} className="tda-voc__label" textAnchor="middle">
          {STRINGS.diagramEmpty}
        </text>
      ) : (
        cycles.map((c, idx) => {
          const cx = x(c.birth);
          const cy = y(c.death);
          const isSel = idx === selectedIndex;
          const labelPos =
            idx === 3
              ? { dx: -7, dy: -5, anchor: "end" as const }
              : idx === 4
                ? { dx: 8, dy: 8, anchor: "start" as const }
                : { dx: 8, dy: -5, anchor: "start" as const };
          return (
            <g key={idx} onClick={() => onSelect(idx)}>
              <circle cx={cx} cy={cy} r={14} className="tda-voc__dot-hit" />
              {isSel ? <circle cx={cx} cy={cy} r={9.5} className="tda-voc__dot-halo" /> : null}
              <circle
                cx={cx}
                cy={cy}
                r={isSel ? 5.5 : 4.2}
                className={isSel ? "tda-voc__dot tda-voc__dot--sel" : "tda-voc__dot"}
              />
              <text x={cx + labelPos.dx} y={cy + labelPos.dy} textAnchor={labelPos.anchor} className="tda-voc__dot-num">
                #{idx + 1}
              </text>
            </g>
          );
        })
      )}
      <text x={(pad.l + W - pad.r) / 2} y={H - 4} className="tda-voc__label" textAnchor="middle">
        {STRINGS.axisBirth}
      </text>
      <text x={pad.l - 6} y={10} className="tda-voc__label" textAnchor="end">
        {STRINGS.axisDeath}
      </text>
    </svg>
  );
}

export function VolumeOptimalCyclesExample() {
  const tableCaptionId = useId();
  const figureRef = useRef<HTMLElement>(null);
  const computedOnce = useRef(false);

  const [result, setResult] = useState<VocResult | null>(null);
  const [selectedIndex, setSelectedIndex] = useState(0);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({ status: "idle" });
  const [collapsed, setCollapsed] = useState(false);

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  async function compute() {
    computedOnce.current = true;
    setRun({ status: "running" });
    try {
      const tda = await import("@topolab/tda");
      await tda.load();
      const start = performance.now();
      const complex = tda.alphaComplex(tda.pointCloud(vocRows()));
      const rawCycles = tda.volumeOptimalCycles(complex, { dim: 1, minPersistence: MIN_PERSISTENCE });
      const cycles = sortCycles(tda.materialize(rawCycles));
      const meshEdges: [number, number][] = [];
      for (const s of tda.materialize(complex)) {
        if (s.vertices.length === 2) meshEdges.push([s.vertices[0]!, s.vertices[1]!]);
      }
      const ms = performance.now() - start;
      setResult({ meshEdges, cycles, simplexCount: complex.filtrations.length, ms });
      setSelectedIndex((cur) => (cur < cycles.length ? cur : 0));
      setRun({ status: "done", text: STRINGS.statusDone(ms, cycles.length, complex.filtrations.length) });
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
          ? whenVisible(figureRef.current, () => void compute())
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
  }, []);

  const selected = result && result.cycles[selectedIndex] ? result.cycles[selectedIndex]! : null;

  return (
    <figure className="tda-voc not-content" data-testid="voc-example" data-collapsed={collapsed} ref={figureRef}>
      <div className="tda-voc__head">
        <span>
          {STRINGS.headerPrefix}
          <span className="tda-voc__id">{STRINGS.functionName}</span>
        </span>
        <button
          type="button"
          className="tda-voc__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (!next && !computedOnce.current && liveMode() === "auto") void compute();
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>
      {collapsed ? null : (
        <>
          <div className="tda-voc__panels">
            <div className="tda-voc__panel">
              <p className="tda-voc__title">{STRINGS.meshTitle}</p>
              <MeshPanel
                meshEdges={result ? result.meshEdges : []}
                selected={selected}
                selectedIndex={selectedIndex}
              />
            </div>
            <div className="tda-voc__panel">
              <p className="tda-voc__title">{STRINGS.diagramTitle}</p>
              <DiagramPanel
                cycles={result ? result.cycles : null}
                selectedIndex={selectedIndex}
                onSelect={setSelectedIndex}
              />
            </div>
          </div>

          {result ? (
            <div className="tda-voc__pairs" role="group" aria-label={STRINGS.pairGroupLabel}>
              {result.cycles.map((c, idx) => (
                <button
                  key={idx}
                  type="button"
                  className="tda-voc__pairbtn"
                  aria-pressed={idx === selectedIndex}
                  data-testid={`voc-pair-${idx}`}
                  onClick={() => setSelectedIndex(idx)}
                >
                  {STRINGS.pairButtonText(idx, c)}
                </button>
              ))}
            </div>
          ) : null}

          <ul className="tda-voc__stats" role="list" data-testid="voc-stats">
            <li>
              {STRINGS.statPair}{" "}
              <strong data-testid="voc-selected-pair">
                {selected
                  ? `(${fmt3(selected.birth)}, ${fmt3(selected.death)}), persistence ${fmt3(selected.persistence)}`
                  : "—"}
              </strong>
            </li>
            <li>
              {STRINGS.statVolume}{" "}
              <strong data-testid="voc-selected-volume">
                {selected ? STRINGS.trianglesUnit(selected.volumeSimplices.length) : "—"}
              </strong>
            </li>
            <li>
              {STRINGS.statCycle}{" "}
              <strong>{selected ? STRINGS.edgesUnit(selected.cycleSimplices.length) : "—"}</strong>
            </li>
            <li>
              {STRINGS.statVertices}{" "}
              <strong>{selected ? `[${selected.cycleVertices.join(", ")}]` : "—"}</strong>
            </li>
          </ul>

          {result ? (
            <details className="tda-voc__data">
              <summary>{STRINGS.tableSummary}</summary>
              <div className="tda-voc__table-wrap" tabIndex={0} role="region" aria-labelledby={tableCaptionId}>
                <table>
                  <caption id={tableCaptionId}>{STRINGS.tableCaption(result.cycles.length)}</caption>
                  <thead>
                    <tr>
                      <th scope="col">{STRINGS.colIndex}</th>
                      <th scope="col">{STRINGS.colBirth}</th>
                      <th scope="col">{STRINGS.colDeath}</th>
                      <th scope="col">{STRINGS.colPersistence}</th>
                      <th scope="col">{STRINGS.colVolume}</th>
                      <th scope="col">{STRINGS.colEdges}</th>
                      <th scope="col">{STRINGS.colVertices}</th>
                    </tr>
                  </thead>
                  <tbody>
                    {result.cycles.map((c, idx) => (
                      <tr key={idx}>
                        <th scope="row">#{idx + 1}</th>
                        <td>{fmt3(c.birth)}</td>
                        <td>{fmt3(c.death)}</td>
                        <td>{fmt3(c.persistence)}</td>
                        <td>{c.volumeSimplices.length}</td>
                        <td>{c.cycleSimplices.length}</td>
                        <td>{c.cycleVertices.join(", ")}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </details>
          ) : null}

          <figcaption className="tda-voc__caption">{STRINGS.caption}</figcaption>

          <div className="tda-voc__run">
            <button type="button" onClick={() => void compute()} disabled={run.status === "running"}>
              {run.status === "running" ? STRINGS.runRunning : run.status === "done" ? STRINGS.runDone : STRINGS.runIdle}
            </button>
            <span role="status">{run.text ?? STRINGS.statusIdle}</span>
          </div>
        </>
      )}
    </figure>
  );
}

export default VolumeOptimalCyclesExample;
