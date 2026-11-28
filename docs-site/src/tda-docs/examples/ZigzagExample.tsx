import { useCallback, useEffect, useRef, useState } from "react";
import {
  DEFAULT_STEP,
  VERTEX_POS,
  ZIGZAG_SEQUENCES,
  activeBetti,
  complexAt,
  zigzagBarsOf,
  type ZigzagBar,
  type ZigzagSequenceId,
  type ZigzagStep,
} from "./zigzag-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./zigzag-example.css";
import { AutoRunSwitch, TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/** All user-visible strings in one place for copy editing. */
const STRINGS = {
  // Header bar kicker before the function name.
  kicker: "live:",
  // Function name displayed in the header bar.
  fnName: "zigzagPersistence",
  // Collapse toggle label when open.
  hide: "Hide",
  // Collapse toggle label when collapsed.
  show: "Show",
  // Accessible group label for sequence preset buttons.
  presetsLabel: "Zigzag operation sequence",
  // Preset button label for the loop break-and-rebuild sequence.
  presetBreakRebuild: "Break & rebuild",
  // Preset button label for the triangle cap-and-puncture sequence.
  presetCapPuncture: "Cap & puncture",
  // Preset button label for the two-loops merge sequence.
  presetMergeLoops: "Merge loops",
  // Left panel heading.
  complexTitle: "Complex after operation",
  // Right panel heading.
  barcodeTitle: "Zigzag barcode (operation indices)",
  // Placeholder inside the barcode panel before computation runs.
  barcodePlaceholder: "Zigzag barcode appears after computation.",
  // Barcode horizontal axis label.
  axisLabel: "operation index (+ insert, − remove)",
  // Play button accessible label.
  play: "Play operations",
  // Pause button accessible label.
  pause: "Pause operations",
  // Step slider accessible label.
  sliderLabel: "Operation index",
  // Step readout prefix.
  stepPrefix: "op",
  // Verb for an insertion operation.
  verbInsert: "insert",
  // Verb for a removal operation.
  verbRemove: "remove",
  // Cell kind label for a 0-cell.
  cellVertex: "vertex",
  // Cell kind label for a 1-cell.
  cellEdge: "edge",
  // Cell kind label for a 2-cell.
  cellTriangle: "triangle",
  // Active Betti readout label before counts.
  bettiLabel: "Classes present:",
  // Accessible label for the barcode legend list.
  legendLabel: "Barcode legend",
  // Legend item for H0 bars.
  legendH0: "H0 (components)",
  // Legend item for H1 bars.
  legendH1: "H1 (loops)",
  // Legend item for filled endpoint dot.
  legendInsertEnd: "filled dot: insertion",
  // Legend item for hollow endpoint ring.
  legendRemoveEnd: "open ring: removal",
  // Summary toggle for the barcode data table.
  tableSummary: "Data table of zigzag bars",
  // Data table caption prefix.
  tableCaption: "Zigzag persistence bars on operation indices (Z/2).",
  // Table column header: homology dimension.
  colDim: "Dim",
  // Table column header: creation operation index.
  colBirth: "Birth op",
  // Table column header: destruction operation index.
  colDeath: "Death op",
  // Table column header: interval endpoint kinds.
  colKinds: "Created / destroyed by",
  // Table column header: interval length in operations.
  colLength: "Length",
  // Label for a class that persists after the final operation.
  persists: "persists",
  // Infinity symbol for classes persisting past the last operation.
  infinity: "∞",
  // Run button label while idle.
  runIdle: "Compute zigzag barcode",
  // Run button label while running.
  runRunning: "Computing…",
  // Run button label after a run.
  runAgain: "Compute again",
  // Default status message before WASM loads.
  statusIdle: "First run loads the WebAssembly module (about 0.6 MB gzipped). The browser caches it across pages.",
  // Status message format after computing.
  statusDone: (ms: number, ops: number, barCount: number) =>
    `Computed in the browser in ${ms.toFixed(2)} ms (${ops} operations, ${barCount} bars, Z/2).`,
  // SVG aria-label for the complex panel.
  complexAria: (step: number, total: number, opText: string) =>
    `Simplicial complex after operation ${step} of ${total - 1}: ${opText}`,
  // SVG aria-label for the barcode panel.
  barcodeAria: (barCount: number, step: number) =>
    `Zigzag persistence barcode with ${barCount} bars on operation indices, cursor at operation ${step}`,
  // Figure caption explaining the display.
  caption:
    "Each step inserts or removes one cell of a four-vertex complex, and zigzagPersistence computes the barcode on operation indices. Bars present at the selected operation stay at full strength. A filled endpoint marks an insertion and an open ring marks a removal. Either operation can create or destroy a class.",
} as const;
const PRESET_ORDER: readonly { readonly id: ZigzagSequenceId; readonly label: string }[] = [
  { id: "break-rebuild", label: STRINGS.presetBreakRebuild },
  { id: "cap-puncture", label: STRINGS.presetCapPuncture },
  { id: "merge-loops", label: STRINGS.presetMergeLoops },
];

function formatStep(step: ZigzagStep, index: number): string {
  const verb = step.type === "insert" ? STRINGS.verbInsert : STRINGS.verbRemove;
  const kind = step.dim === 0 ? STRINGS.cellVertex : step.dim === 1 ? STRINGS.cellEdge : STRINGS.cellTriangle;
  const verts = step.dim === 0 ? String(step.verts[0]) : `{${step.verts.join(", ")}}`;
  return `${STRINGS.stepPrefix} ${index}: ${verb} ${kind} ${verts}`;
}

function ComplexPanel({ steps, step }: { steps: readonly ZigzagStep[]; step: number }) {
  const W = 240;
  const H = 220;
  const pad = 26;
  const px = (v: number) => pad + VERTEX_POS[v]![0] * (W - 2 * pad);
  const py = (v: number) => pad + VERTEX_POS[v]![1] * (H - 2 * pad);
  const snap = complexAt(steps, step);
  const { changed } = snap;
  const labelOffset: Readonly<Record<number, readonly [number, number]>> = {
    0: [-14, -10],
    1: [14, -10],
    2: [14, 14],
    3: [-14, 14],
  };

  const ghostEdges: readonly [number, number][] = [
    [0, 1],
    [1, 2],
    [2, 3],
    [3, 0],
    [0, 2],
  ];

  const triPoints = (verts: readonly number[]) =>
    verts.map((v) => `${px(v).toFixed(1)},${py(v).toFixed(1)}`).join(" ");

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      className="tda-zz__svg tda-zz__complex-svg"
      role="img"
      aria-label={STRINGS.complexAria(step, steps.length, formatStep(changed, step))}
    >
      {/* Reference frame of the four-vertex square */}
      {ghostEdges.map(([u, v]) => (
        <line key={`g-${u}-${v}`} x1={px(u)} y1={py(u)} x2={px(v)} y2={py(v)} className="tda-zz__ghost-edge" />
      ))}
      {[0, 1, 2, 3].map((v) => (
        <circle key={`gv-${v}`} cx={px(v)} cy={py(v)} r={4.5} className="tda-zz__ghost-vertex" />
      ))}

      {/* Present 2-cells */}
      {snap.triangles.map((tri) => {
        const added = changed.type === "insert" && changed.cell === tri.cell;
        return (
          <polygon
            key={`t-${tri.cell}`}
            points={triPoints(tri.verts)}
            className={added ? "tda-zz__tri tda-zz__tri--added" : "tda-zz__tri"}
          />
        );
      })}
      {/* Just-removed 2-cell */}
      {changed.type === "remove" && changed.dim === 2 ? (
        <polygon points={triPoints(changed.verts)} className="tda-zz__tri--removed" />
      ) : null}

      {/* Present edges */}
      {snap.edges.map((e) => {
        const added = changed.type === "insert" && changed.cell === e.cell;
        return (
          <line
            key={`e-${e.cell}`}
            x1={px(e.verts[0])}
            y1={py(e.verts[0])}
            x2={px(e.verts[1])}
            y2={py(e.verts[1])}
            className={added ? "tda-zz__edge tda-zz__edge--added" : "tda-zz__edge"}
          />
        );
      })}
      {/* Just-removed edge */}
      {changed.type === "remove" && changed.dim === 1 ? (
        <line
          x1={px(changed.verts[0]!)}
          y1={py(changed.verts[0]!)}
          x2={px(changed.verts[1]!)}
          y2={py(changed.verts[1]!)}
          className="tda-zz__edge--removed"
        />
      ) : null}

      {/* Present vertices */}
      {snap.vertices.map((v) => {
        const added = changed.type === "insert" && changed.cell === v;
        return (
          <circle
            key={`v-${v}`}
            cx={px(v)}
            cy={py(v)}
            r={added ? 7 : 6}
            className={added ? "tda-zz__vertex--added" : "tda-zz__vertex"}
          />
        );
      })}
      {/* Just-removed vertex */}
      {changed.type === "remove" && changed.dim === 0 ? (
        <circle cx={px(changed.cell)} cy={py(changed.cell)} r={6.5} className="tda-zz__vertex--removed" />
      ) : null}

      {/* Vertex labels */}
      {[0, 1, 2, 3].map((v) => {
        const [dx, dy] = labelOffset[v]!;
        return (
          <text key={`lbl-${v}`} x={px(v) + dx} y={py(v) + dy} textAnchor="middle" className="tda-zz__vlabel">
            {v}
          </text>
        );
      })}
    </svg>
  );
}

function BarcodePanel({
  steps,
  bars,
  step,
  computed,
}: {
  steps: readonly ZigzagStep[];
  bars: readonly ZigzagBar[];
  step: number;
  computed: boolean;
}) {
  const n = steps.length;
  const W = 400;
  const left = 32;
  const right = W - 22;
  const rowH = 15;
  const top = 14;
  const rows = Math.max(bars.length, 6);
  const plotBottom = top + rows * rowH + 8;
  const H = plotBottom + 44;
  const sx = (idx: number) => left + (idx / n) * (right - left);

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      className="tda-zz__svg"
      role="img"
      aria-label={STRINGS.barcodeAria(bars.length, step)}
    >
      {/* Vertical grid lines per operation index */}
      {steps.map((op, i) => (
        <g key={`op-${i}`}>
          <line x1={sx(i)} x2={sx(i)} y1={top - 4} y2={plotBottom} className="tda-zz__grid" />
          <text x={sx(i)} y={plotBottom + 14} textAnchor="middle" className="tda-zz__tick">
            {i}
          </text>
          <text
            x={sx(i)}
            y={plotBottom + 26}
            textAnchor="middle"
            className={op.type === "insert" ? "tda-zz__kind-ins" : "tda-zz__kind-rem"}
          >
            {op.type === "insert" ? "+" : "−"}
          </text>
        </g>
      ))}
      <text x={right + 6} y={plotBottom + 14} textAnchor="start" className="tda-zz__tick tda-zz__inf">
        {STRINGS.infinity}
      </text>
      <text x={(left + right) / 2} y={H - 3} textAnchor="middle" className="tda-zz__label">
        {STRINGS.axisLabel}
      </text>

      {!computed ? (
        <text x={(left + right) / 2} y={(top + plotBottom) / 2} textAnchor="middle" className="tda-zz__label">
          {STRINGS.barcodePlaceholder}
        </text>
      ) : (
        bars.map((bar, i) => {
          const yy = top + i * rowH + rowH / 2;
          const dimLabel = i === 0 || bars[i - 1]!.dim !== bar.dim ? `H${bar.dim}` : null;
          const active = bar.birth <= step && step < bar.death;
          const x1 = sx(bar.birth);
          const x2 = bar.death === Infinity ? right : sx(bar.death);
          const groupClass = bar.dim === 0 ? "tda-zz__bar-group--h0" : "tda-zz__bar-group--h1";
          return (
            <g key={`bar-${i}`} className={groupClass} opacity={active ? 1 : 0.32}>
              {dimLabel ? (
                <text x={4} y={yy + 3.5} className="tda-zz__tick">
                  {dimLabel}
                </text>
              ) : null}
              <line x1={x1} x2={x2} y1={yy} y2={yy} className="tda-zz__bar" />
              <circle
                cx={x1}
                cy={yy}
                r={3.5}
                className={bar.birthKind === "insert" ? "tda-zz__end-insert" : "tda-zz__end-remove"}
              />
              {bar.death === Infinity ? (
                <path d={`M ${right - 5} ${yy - 3.5} L ${right} ${yy} L ${right - 5} ${yy + 3.5}`} className="tda-zz__bar" />
              ) : (
                <circle
                  cx={x2}
                  cy={yy}
                  r={3.5}
                  className={bar.deathKind === "insert" ? "tda-zz__end-insert" : "tda-zz__end-remove"}
                />
              )}
            </g>
          );
        })
      )}

      {/* Cursor at the selected operation index */}
      <line x1={sx(step)} x2={sx(step)} y1={top - 6} y2={plotBottom + 2} className="tda-zz__cursor" />
    </svg>
  );
}

export function ZigzagExample() {
  const [seqId, setSeqId] = useState<ZigzagSequenceId>("break-rebuild");
  const [step, setStep] = useState<number>(DEFAULT_STEP["break-rebuild"]);
  const [playing, setPlaying] = useState(false);
  const [computedResult, setComputedResult] = useState<{
    readonly id: ZigzagSequenceId;
    readonly bars: readonly ZigzagBar[];
  } | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({ status: "idle" });
  const [collapsed, setCollapsed] = useState(false);
  const figure = useRef<HTMLElement>(null);
  const rafRef = useRef(0);
  const computedRef = useRef(false);
  const reqIdRef = useRef(0);

  const steps = ZIGZAG_SEQUENCES[seqId];
  const computed = computedResult !== null && computedResult.id === seqId;
  const bars = computed ? computedResult.bars : [];

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  const computeFor = useCallback(async (id: ZigzagSequenceId) => {
    const reqId = ++reqIdRef.current;
    const seq = ZIGZAG_SEQUENCES[id];
    setRun({ status: "running" });
    try {
      const tda = await import("@topolab/tda");
      await tda.load();
      if (reqId !== reqIdRef.current) return;
      const ops = seq.map((s) =>
        s.type === "insert" ? tda.insertOp(s.cell, [...s.boundary], s.dim) : tda.removeOp(s.cell),
      );
      const start = performance.now();
      const z = tda.zigzagPersistence(ops);
      const ms = performance.now() - start;
      const nextBars = zigzagBarsOf(z.indexPairs, seq);
      computedRef.current = true;
      setComputedResult({ id, bars: nextBars });
      setRun({ status: "done", text: STRINGS.statusDone(ms, ops.length, nextBars.length) });
    } catch (e) {
      if (reqId !== reqIdRef.current) return;
      setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
    }
  }, []);

  // Auto-run once visible when in "auto" mode and not collapsed.
  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel =
        mode === "auto" && figure.current && !figuresCollapsed()
          ? whenVisible(figure.current, () => void computeFor(seqId))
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
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  // Recompute on sequence change when already computed, throttled to animation frames.
  useEffect(() => {
    if (!computedRef.current || collapsed) return;
    cancelAnimationFrame(rafRef.current);
    rafRef.current = requestAnimationFrame(() => {
      void computeFor(seqId);
    });
    return () => cancelAnimationFrame(rafRef.current);
  }, [seqId, collapsed, computeFor]);

  // Step playback (only starts on explicit Play click; no autoplay).
  useEffect(() => {
    if (!playing) return;
    const id = window.setInterval(() => {
      setStep((cur) => {
        if (cur >= steps.length - 1) {
          setPlaying(false);
          return cur;
        }
        return cur + 1;
      });
    }, 650);
    return () => window.clearInterval(id);
  }, [playing, steps.length]);

  const currentOp = steps[step]!;
  const [b0, b1] = computed ? activeBetti(bars, step) : [null, null];

  return (
    <figure className="tda-zz not-content" data-testid="zigzag-example" data-collapsed={collapsed} ref={figure}>
      <div className="tda-zz__head">
        <span>
          {STRINGS.kicker} <span className="tda-zz__id">{STRINGS.fnName}</span>
        </span>
        <AutoRunSwitch />
        <button
          type="button"
          className="tda-zz__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (next) setPlaying(false);
            if (!next && !computedRef.current && liveMode() === "auto") void computeFor(seqId);
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>

      {collapsed ? null : (
        <>
          <div className="tda-zz__presets" role="group" aria-label={STRINGS.presetsLabel}>
            {PRESET_ORDER.map((preset) => (
              <button
                key={preset.id}
                type="button"
                className="tda-zz__preset"
                aria-pressed={seqId === preset.id}
                onClick={() => {
                  setPlaying(false);
                  setSeqId(preset.id);
                  setStep(DEFAULT_STEP[preset.id]);
                }}
              >
                {preset.label}
              </button>
            ))}
          </div>

          <div className="tda-zz__panels">
            <div className="tda-zz__panel">
              <p className="tda-zz__title">{STRINGS.complexTitle}</p>
              <ComplexPanel steps={steps} step={step} />
            </div>
            <div className="tda-zz__panel">
              <p className="tda-zz__title">{STRINGS.barcodeTitle}</p>
              <BarcodePanel steps={steps} bars={bars} step={step} computed={computed} />
            </div>
          </div>

          <div className="tda-zz__controls">
            <button
              type="button"
              className="tda-zz__play"
              aria-label={playing ? STRINGS.pause : STRINGS.play}
              onClick={() => {
                if (!playing && step >= steps.length - 1) setStep(0);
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
            <label className="tda-zz__slider">
              <span className="sr-only">{STRINGS.sliderLabel}</span>
              <input
                type="range"
                min={0}
                max={steps.length - 1}
                step={1}
                value={step}
                onChange={(e) => {
                  setPlaying(false);
                  setStep(Number(e.target.value));
                }}
              />
            </label>
            <span className="tda-zz__step-readout" data-testid="zigzag-step">
              {STRINGS.stepPrefix} <span className="num">{step}</span> / {steps.length - 1}
            </span>
          </div>

          <div className="tda-zz__summary">
            <p className="tda-zz__op-text" data-testid="zigzag-op">
              {formatStep(currentOp, step)}
            </p>
            {b0 !== null && b1 !== null ? (
              <p className="tda-zz__betti" data-testid="zigzag-betti">
                {STRINGS.bettiLabel}{" "}
                <strong>
                  β0 = <span className="num">{b0}</span>, β1 = <span className="num">{b1}</span>
                </strong>
              </p>
            ) : null}
          </div>

          <ul className="tda-zz__legend" aria-label={STRINGS.legendLabel}>
            <li>
              <span className="tda-zz__swatch tda-zz__swatch--h0" aria-hidden="true" />
              {STRINGS.legendH0}
            </li>
            <li>
              <span className="tda-zz__swatch tda-zz__swatch--h1" aria-hidden="true" />
              {STRINGS.legendH1}
            </li>
            <li>
              <span className="tda-zz__swatch tda-zz__swatch--ins" aria-hidden="true" />
              {STRINGS.legendInsertEnd}
            </li>
            <li>
              <span className="tda-zz__swatch tda-zz__swatch--rem" aria-hidden="true" />
              {STRINGS.legendRemoveEnd}
            </li>
          </ul>

          {computed ? (
            <details className="tda-zz__data" data-testid="zigzag-table">
              <summary>{STRINGS.tableSummary}</summary>
              <div className="tda-zz__table-wrap">
                <table>
                  <caption>{STRINGS.tableCaption}</caption>
                  <thead>
                    <tr>
                      <th scope="col">{STRINGS.colDim}</th>
                      <th scope="col">{STRINGS.colBirth}</th>
                      <th scope="col">{STRINGS.colDeath}</th>
                      <th scope="col">{STRINGS.colKinds}</th>
                      <th scope="col">{STRINGS.colLength}</th>
                    </tr>
                  </thead>
                  <tbody>
                    {bars.map((bar, i) => (
                      <tr key={i}>
                        <td>H{bar.dim}</td>
                        <td className="num">{bar.birth}</td>
                        <td className="num">{bar.death === Infinity ? STRINGS.infinity : bar.death}</td>
                        <td>
                          {bar.birthKind === "insert" ? STRINGS.verbInsert : STRINGS.verbRemove} /{" "}
                          {bar.deathKind === "persists"
                            ? STRINGS.persists
                            : bar.deathKind === "insert"
                              ? STRINGS.verbInsert
                              : STRINGS.verbRemove}
                        </td>
                        <td className="num">{bar.death === Infinity ? STRINGS.infinity : bar.death - bar.birth}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </details>
          ) : null}

          <figcaption className="tda-zz__caption">{STRINGS.caption}</figcaption>

          <div className="tda-zz__run">
            <button type="button" onClick={() => void computeFor(seqId)} disabled={run.status === "running"}>
              {run.status === "running" ? STRINGS.runRunning : run.status === "done" ? STRINGS.runAgain : STRINGS.runIdle}
            </button>
            <span role="status">{run.text ?? STRINGS.statusIdle}</span>
          </div>
        </>
      )}
    </figure>
  );
}

export default ZigzagExample;
