import { useCallback, useEffect, useRef, useState } from "react";
import {
  EDGE_LENGTHS,
  PRESET_CONFIGS,
  cloudPoints,
  complexAtVertex,
  dimAtVertex,
  formatDimVector,
  matchingPreset,
  plainFiltration,
  type LadderPresetId,
  type PlainLadderFiltration,
  type PlainSummand,
} from "./ladder-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./ladder-example.css";

/** All user-visible strings in one place for copy editing. */
const STRINGS = {
  // Header bar kicker before the function name.
  kicker: "live:",
  // Function name displayed in the header bar.
  fnName: "decomposeCL4",
  // Collapse toggle label when open.
  hide: "Hide",
  // Collapse toggle label when collapsed.
  show: "Show",
  // Accessible group label for preset buttons.
  presetsGroup: "Point-cloud thinning presets",
  // Preset button: inscribed square kept (default).
  presetSquare: "Square (4 kept)",
  // Preset button: 3 points kept (no lower loop).
  presetTriangle: "Triangle (3 kept)",
  // Preset button: center point added in upper row only.
  presetCenter: "With center point",
  // Preset button: all 8 octagon points kept.
  presetAll: "All 8 kept",
  // Accessible group label for homology dimension buttons.
  dimGroup: "Homology dimension",
  // Dimension toggle button for H0.
  dimH0: "H0",
  // Dimension toggle button for H1.
  dimH1: "H1",
  // Short label next to the optional center point in the cloud.
  centerLabel: "c",
  // Homology dimension badge inside each ladder vertex cell.
  bettiBadge: (dim: number, value: number) => `β${dim}=${value}`,
  // Left top panel heading.
  cloudTitle: "Thinning subset",
  // Helper text under the thinning subset heading.
  cloudHint: "Click any point to toggle it in the lower row.",
  // Legend label for points kept in both rows.
  legendKept: "both rows",
  // Legend label for points in the upper row only.
  legendUpper: "upper only",
  // Accessible label for the point cloud SVG.
  cloudAria: (keptCount: number, total: number) =>
    `Point cloud of ${total} points, ${keptCount} kept in the lower row. Activate a point to toggle whether it is kept.`,
  // Accessible label for an individual clickable point.
  pointAria: (index: number, isCenter: boolean, kept: boolean) =>
    `${isCenter ? "Center point" : `Point ${index}`}: ${kept ? "kept in lower and upper rows" : "upper row only"}. Activate to toggle.`,
  // Right top panel heading.
  decompTitle: (dim: number) => `Exact decomposition in H${dim} (CL(4))`,
  // Placeholder inside decomposition panel before computation.
  decompPlaceholder: "The exact CL(4) decomposition appears once computed.",
  // Empty decomposition message when homology is zero everywhere.
  decompZero: "Zero module (no non-zero summands).",
  // Tag for a two-row coupled interval summand.
  kindCoupled: "two-row coupled interval",
  // Tag for an upper-row-only interval summand.
  kindUpper: "upper row only",
  // Tag for a lower-row-only interval summand.
  kindLower: "lower row only",
  // Tag for a non-interval indecomposable summand.
  kindNonInterval: "non-interval indecomposable",
  // Meta readout line under the summands list.
  metaLine: (isInterval: boolean, simplices: number) =>
    `isIntervalDecomposable: ${isInterval ? "true" : "false"} · ${simplices} simplices · GF(2)`,
  // Accessible label for a mini ladder support SVG.
  miniAria: (name: string) => `Support of summand ${name} on the two-by-four commutative ladder`,
  // Bottom panel heading.
  ladderTitle: "Ladder filtration CL(4)",
  // Placeholder inside ladder filtration panel before computation.
  ladderPlaceholder: "The two-row Rips thinning ladder appears once computed.",
  // Upper row axis label.
  rowUpper: "Row 2",
  // Upper row sub-label.
  rowUpperSub: "full",
  // Lower row axis label.
  rowLower: "Row 1",
  // Lower row sub-label.
  rowLowerSub: "kept",
  // Column header format.
  colHeader: (col: number, length: number) => `c${col} · ${length}`,
  // Accessible label for the 2 x 4 ladder filtration SVG.
  ladderAria: (dim: number, keptCount: number, total: number) =>
    `Two-row commutative ladder filtration CL(4): upper row is the Rips complex of all ${total} points, lower row is the Rips complex of ${keptCount} kept points, annotated with H${dim} dimensions.`,
  // Summary toggle for the data table.
  tableSummary: "Data table of summands",
  // Caption for the summands table.
  tableCaption: (dim: number) => `Indecomposable summands of H${dim} returned by decomposeCL4 over GF(2).`,
  // Table column header: summand name.
  colName: "Summand",
  // Table column header: upper row span.
  colUpperSpan: "Row 2",
  // Table column header: lower row span.
  colLowerSpan: "Row 1",
  // Table column header: dimension vector.
  colDimVec: "Dim vector",
  // Table column header: multiplicity.
  colMult: "Multiplicity",
  // Dash for an absent row span in the table.
  none: "—",
  // Run button label while idle.
  runIdle: "Compute decomposition",
  // Run button label while running.
  runRunning: "Computing…",
  // Run button label after a run.
  runAgain: "Compute again",
  // Default status message before ladder WASM loads.
  statusIdle: "Loads @topolab/tda/ladder (about 0.19 MB WebAssembly) on the first run.",
  // Status message after computing.
  statusDone: (ms: number, summandCount: number, simplices: number) =>
    `Computed in this browser in ${ms.toFixed(1)} ms (@topolab/tda/ladder, ${simplices} simplices, ${summandCount} ${summandCount === 1 ? "summand" : "summands"}).`,
  // Figure caption explaining the display.
  caption:
    "Upper row (row 2): Vietoris–Rips complexes of all points at edge lengths ℓ = 0.8, 1.5, 1.9, 2.1. Lower row (row 1): Vietoris–Rips complexes of the kept subset. Vertical arrows are the inclusions from row 1 into row 2. Toggling points or adding a center point recomputes ripsThinningLadder and decomposeCL4 live, showing which two-row coupled or single-row interval summands appear.",
} as const;

const PRESET_LIST: readonly { readonly id: LadderPresetId; readonly label: string }[] = [
  { id: "square", label: STRINGS.presetSquare },
  { id: "triangle", label: STRINGS.presetTriangle },
  { id: "center", label: STRINGS.presetCenter },
  { id: "all", label: STRINGS.presetAll },
];

interface ComputeResult {
  readonly points: readonly (readonly [number, number])[];
  readonly keep: readonly boolean[];
  readonly filtration: PlainLadderFiltration;
  readonly summands: readonly PlainSummand[];
  readonly isIntervalDecomposable: boolean;
  readonly dim: 0 | 1;
}

function PointCloudPicker({
  points,
  keep,
  withCenter,
  onToggle,
}: {
  points: readonly (readonly [number, number])[];
  keep: readonly boolean[];
  withCenter: boolean;
  onToggle: (index: number) => void;
}) {
  const S = 220;
  const cx = S / 2;
  const cy = S / 2;
  const r = 74;
  const keptCount = keep.filter(Boolean).length;

  return (
    <svg
      viewBox={`0 0 ${S} ${S}`}
      className="tda-cl__cloud-svg"
      role="img"
      aria-label={STRINGS.cloudAria(keptCount, points.length)}
    >
      <circle cx={cx} cy={cy} r={r} className="tda-cl__ring" />
      {points.map(([px, py], i) => {
        const x = cx + px * r;
        const y = cy - py * r;
        const isCenter = withCenter && i === points.length - 1;
        const kept = keep[i] ?? false;
        const lx = isCenter ? x + 14 : cx + px * (r + 18);
        const ly = isCenter ? y - 10 : cy - py * (r + 18);
        return (
          <g
            key={i}
            className="tda-cl__pt-btn"
            role="button"
            tabIndex={0}
            aria-pressed={kept}
            aria-label={STRINGS.pointAria(i, isCenter, kept)}
            onClick={() => onToggle(i)}
            onKeyDown={(e) => {
              if (e.key === "Enter" || e.key === " ") {
                e.preventDefault();
                onToggle(i);
              }
            }}
          >
            <circle cx={x} cy={y} r={22} className="tda-cl__pt-hit" />
            <circle cx={x} cy={y} r={11} className="tda-cl__pt-focus" />
            <circle cx={x} cy={y} r={7} className={kept ? "tda-cl__pt--kept" : "tda-cl__pt--upper"} />
            <text x={lx} y={ly} textAnchor="middle" dominantBaseline="middle" className="tda-cl__pt-label">
              {isCenter ? STRINGS.centerLabel : i}
            </text>
          </g>
        );
      })}
    </svg>
  );
}

function MiniLadder({ summand, dim }: { summand: PlainSummand; dim: 0 | 1 }) {
  const W = 104;
  const H = 44;
  const xs = [16, 40, 64, 88];
  const yUpper = 12;
  const yLower = 32;
  const dimAt = (c: number, row: 1 | 2) => summand.dimensionVector[(row - 1) * 4 + (c - 1)] ?? 0;

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      className={`tda-cl__mini-svg ${dim === 0 ? "tda-cl__dim--h0" : "tda-cl__dim--h1"}`}
      role="img"
      aria-label={STRINGS.miniAria(summand.name)}
    >
      {/* Horizontal segments */}
      {[1, 2, 3].map((c) => {
        const upOn = dimAt(c, 2) > 0 && dimAt(c + 1, 2) > 0;
        const loOn = dimAt(c, 1) > 0 && dimAt(c + 1, 1) > 0;
        return (
          <g key={`h-${c}`}>
            <line
              x1={xs[c - 1]}
              x2={xs[c]}
              y1={yUpper}
              y2={yUpper}
              className={upOn ? "tda-cl__mini-edge-on" : "tda-cl__mini-edge-off"}
            />
            <line
              x1={xs[c - 1]}
              x2={xs[c]}
              y1={yLower}
              y2={yLower}
              className={loOn ? "tda-cl__mini-edge-on" : "tda-cl__mini-edge-off"}
            />
          </g>
        );
      })}
      {/* Vertical segments */}
      {[1, 2, 3, 4].map((c) => {
        const bothOn = dimAt(c, 1) > 0 && dimAt(c, 2) > 0;
        return (
          <line
            key={`v-${c}`}
            x1={xs[c - 1]}
            x2={xs[c - 1]}
            y1={yLower}
            y2={yUpper}
            className={bothOn ? "tda-cl__mini-edge-on" : "tda-cl__mini-edge-off"}
          />
        );
      })}
      {/* Vertices */}
      {[1, 2, 3, 4].map((c) => {
        const du = dimAt(c, 2);
        const dl = dimAt(c, 1);
        return (
          <g key={`n-${c}`}>
            <circle cx={xs[c - 1]} cy={yUpper} r={du > 0 ? 5.5 : 3.5} className={du > 0 ? "tda-cl__mini-node-on" : "tda-cl__mini-node-off"} />
            {du > 1 ? (
              <text x={xs[c - 1]} y={yUpper + 0.5} textAnchor="middle" dominantBaseline="middle" className="tda-cl__mini-num">
                {du}
              </text>
            ) : null}
            <circle cx={xs[c - 1]} cy={yLower} r={dl > 0 ? 5.5 : 3.5} className={dl > 0 ? "tda-cl__mini-node-on" : "tda-cl__mini-node-off"} />
            {dl > 1 ? (
              <text x={xs[c - 1]} y={yLower + 0.5} textAnchor="middle" dominantBaseline="middle" className="tda-cl__mini-num">
                {dl}
              </text>
            ) : null}
          </g>
        );
      })}
    </svg>
  );
}

function LadderGrid({
  result,
  focusedSummand,
}: {
  result: ComputeResult;
  focusedSummand: PlainSummand | null;
}) {
  const { points, keep, filtration, summands, dim } = result;
  const W = 540;
  const H = 258;
  const left = 58;
  const top = 28;
  const cellW = 102;
  const cellH = 92;
  const gapX = 22;
  const gapY = 34;
  const colX = (c: number) => left + (c - 1) * (cellW + gapX);
  const rowY = (row: 1 | 2) => (row === 2 ? top : top + cellH + gapY);
  const keptCount = keep.filter(Boolean).length;
  const dimClass = dim === 0 ? "tda-cl__dim--h0" : "tda-cl__dim--h1";

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      className={`tda-cl__ladder-svg ${dimClass}`}
      role="img"
      aria-label={STRINGS.ladderAria(dim, keptCount, points.length)}
    >
      {/* Column headers */}
      {[1, 2, 3, 4].map((c) => (
        <text key={`ch-${c}`} x={colX(c) + cellW / 2} y={15} textAnchor="middle" className="tda-cl__col-label">
          {STRINGS.colHeader(c, EDGE_LENGTHS[c - 1]!)}
        </text>
      ))}

      {/* Row labels */}
      <g>
        <text x={left - 10} y={rowY(2) + cellH / 2 - 6} textAnchor="end" className="tda-cl__row-label">
          {STRINGS.rowUpper}
        </text>
        <text x={left - 10} y={rowY(2) + cellH / 2 + 9} textAnchor="end" className="tda-cl__row-label">
          ({STRINGS.rowUpperSub})
        </text>
        <text x={left - 10} y={rowY(1) + cellH / 2 - 6} textAnchor="end" className="tda-cl__row-label">
          {STRINGS.rowLower}
        </text>
        <text x={left - 10} y={rowY(1) + cellH / 2 + 9} textAnchor="end" className="tda-cl__row-label">
          ({STRINGS.rowLowerSub})
        </text>
      </g>

      {/* Horizontal arrows */}
      {([2, 1] as const).map((row) =>
        [1, 2, 3].map((c) => {
          const x1 = colX(c) + cellW + 4;
          const x2 = colX(c + 1) - 8;
          const y = rowY(row) + cellH / 2;
          return (
            <g key={`ha-${row}-${c}`}>
              <line x1={x1} x2={x2} y1={y} y2={y} className="tda-cl__arrow" />
              <polygon points={`${x2},${y - 3.5} ${x2 + 5},${y} ${x2},${y + 3.5}`} className="tda-cl__arrow-head" />
            </g>
          );
        }),
      )}

      {/* Vertical arrows (row 1 -> row 2) */}
      {[1, 2, 3, 4].map((c) => {
        const x = colX(c) + cellW / 2;
        const y1 = rowY(1) - 5;
        const y2 = rowY(2) + cellH + 7;
        return (
          <g key={`va-${c}`}>
            <line x1={x} x2={x} y1={y1} y2={y2} className="tda-cl__arrow" />
            <polygon points={`${x - 3.5},${y2} ${x},${y2 - 5} ${x + 3.5},${y2}`} className="tda-cl__arrow-head" />
          </g>
        );
      })}

      {/* The 8 simplicial complex cells */}
      {([2, 1] as const).map((row) =>
        [1, 2, 3, 4].map((c) => {
          const x0 = colX(c);
          const y0 = rowY(row);
          const cx = x0 + cellW / 2;
          const cy = y0 + cellH / 2 + 6;
          const scale = 28;
          const px = (v: number) => cx + points[v]![0] * scale;
          const py = (v: number) => cy - points[v]![1] * scale;
          const complex = complexAtVertex(filtration, c, row);
          const hDim = dimAtVertex(summands, filtration.n, c, row);
          const hl =
            focusedSummand !== null && (focusedSummand.dimensionVector[(row - 1) * 4 + (c - 1)] ?? 0) > 0;
          return (
            <g key={`cell-${row}-${c}`}>
              <rect
                x={x0}
                y={y0}
                width={cellW}
                height={cellH}
                rx={4}
                className={hl ? "tda-cl__cell-box tda-cl__cell-box--hl" : "tda-cl__cell-box"}
              />
              {complex.triangles.map((t, idx) => (
                <polygon
                  key={`tr-${idx}`}
                  points={`${px(t[0]).toFixed(1)},${py(t[0]).toFixed(1)} ${px(t[1]).toFixed(1)},${py(t[1]).toFixed(1)} ${px(t[2]).toFixed(1)},${py(t[2]).toFixed(1)}`}
                  className="tda-cl__tri"
                />
              ))}
              {complex.edges.map((e, idx) => (
                <line
                  key={`ed-${idx}`}
                  x1={px(e[0])}
                  y1={py(e[0])}
                  x2={px(e[1])}
                  y2={py(e[1])}
                  className="tda-cl__edge"
                />
              ))}
              {complex.vertices.map((v) => (
                <circle
                  key={`vx-${v}`}
                  cx={px(v)}
                  cy={py(v)}
                  r={2.5}
                  className={keep[v] ? "tda-cl__v-kept" : "tda-cl__v-upper"}
                />
              ))}
              <text
                x={x0 + cellW - 5}
                y={y0 + 14}
                textAnchor="end"
                className={hDim > 0 ? "tda-cl__dim-badge" : "tda-cl__dim-badge tda-cl__dim-badge--zero"}
              >
                {STRINGS.bettiBadge(dim, hDim)}
              </text>
            </g>
          );
        }),
      )}
    </svg>
  );
}

function summandKindLabel(kind: PlainSummand["kind"]): string {
  if (kind === "coupled") return STRINGS.kindCoupled;
  if (kind === "upper") return STRINGS.kindUpper;
  if (kind === "lower") return STRINGS.kindLower;
  return STRINGS.kindNonInterval;
}

export function LadderExample() {
  const [withCenter, setWithCenter] = useState(PRESET_CONFIGS.square.withCenter);
  const [keep, setKeep] = useState<readonly boolean[]>(PRESET_CONFIGS.square.keep);
  const [dim, setDim] = useState<0 | 1>(1);
  const [result, setResult] = useState<ComputeResult | null>(null);
  const [focusIdx, setFocusIdx] = useState<number | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({ status: "idle" });
  const [collapsed, setCollapsed] = useState(false);
  const figure = useRef<HTMLElement>(null);
  const rafRef = useRef(0);
  const computedRef = useRef(false);
  const reqIdRef = useRef(0);

  const points = cloudPoints(withCenter);
  const activePreset = matchingPreset(withCenter, keep);

  useEffect(() => setCollapsed(figuresCollapsed()), []);

  const computeFor = useCallback(
    async (center: boolean, keepFlags: readonly boolean[], q: 0 | 1) => {
      const reqId = ++reqIdRef.current;
      setRun({ status: "running" });
      try {
        const [core, ladder] = await Promise.all([import("@topolab/tda"), import("@topolab/tda/ladder")]);
        await ladder.load();
        if (reqId !== reqIdRef.current) return;
        const pts = cloudPoints(center).map((p) => [p[0], p[1]]);
        const cloud = core.pointCloud(pts);
        const start = performance.now();
        const filt = ladder.ripsThinningLadder(cloud, {
          keep: [...keepFlags],
          edgeLengths: [...EDGE_LENGTHS],
        });
        const decomp = ladder.decomposeCL4(filt, { dim: q });
        const ms = performance.now() - start;
        const summands: PlainSummand[] = decomp.summands.map((s) => {
          const upper = s.interval?.upper ?? null;
          const lower = s.interval?.lower ?? null;
          const kind: PlainSummand["kind"] =
            s.interval === null ? "non-interval" : upper && lower ? "coupled" : upper ? "upper" : "lower";
          return {
            name: s.name,
            cl4Name: s.cl4Name,
            multiplicity: s.multiplicity,
            upper,
            lower,
            dimensionVector: [...s.dimensionVector],
            kind,
          };
        });
        const plain = plainFiltration(filt);
        computedRef.current = true;
        setResult({
          points: cloudPoints(center),
          keep: [...keepFlags],
          filtration: plain,
          summands,
          isIntervalDecomposable: decomp.isIntervalDecomposable,
          dim: q,
        });
        setFocusIdx(null);
        setRun({
          status: "done",
          text: STRINGS.statusDone(ms, summands.length, plain.lower.length),
        });
      } catch (e) {
        if (reqId !== reqIdRef.current) return;
        setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
      }
    },
    [],
  );

  // Auto-run once visible when in "auto" mode and not collapsed.
  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel =
        mode === "auto" && figure.current && !figuresCollapsed()
          ? whenVisible(figure.current, () => void computeFor(withCenter, keep, dim))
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

  // Recompute on input change when already computed, throttled to animation frames.
  useEffect(() => {
    if (!computedRef.current || collapsed) return;
    cancelAnimationFrame(rafRef.current);
    rafRef.current = requestAnimationFrame(() => {
      void computeFor(withCenter, keep, dim);
    });
    return () => cancelAnimationFrame(rafRef.current);
  }, [withCenter, keep, dim, collapsed, computeFor]);

  const applyPreset = (id: LadderPresetId) => {
    const cfg = PRESET_CONFIGS[id];
    setWithCenter(cfg.withCenter);
    setKeep([...cfg.keep]);
  };

  const togglePoint = (index: number) => {
    setKeep((cur) => cur.map((v, i) => (i === index ? !v : v)));
  };

  const focusedSummand = result && focusIdx !== null ? (result.summands[focusIdx] ?? null) : null;

  return (
    <figure className="tda-cl not-content" data-testid="ladder-example" data-collapsed={collapsed} ref={figure}>
      <div className="tda-cl__head">
        <span>
          {STRINGS.kicker} <span className="tda-cl__id">{STRINGS.fnName}</span>
        </span>
        <button
          type="button"
          className="tda-cl__toggle"
          aria-expanded={!collapsed}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (!next && !computedRef.current && liveMode() === "auto") void computeFor(withCenter, keep, dim);
          }}
        >
          {collapsed ? STRINGS.show : STRINGS.hide}
          <svg viewBox="0 0 16 16" aria-hidden="true">
            <path d={collapsed ? "M4 6l4 4 4-4" : "M4 10l4-4 4 4"} />
          </svg>
        </button>
      </div>

      {collapsed ? null : (
        <>
          <div className="tda-cl__toolbar">
            <div className="tda-cl__group" role="group" aria-label={STRINGS.presetsGroup}>
              {PRESET_LIST.map((preset) => (
                <button
                  key={preset.id}
                  type="button"
                  className="tda-cl__btn"
                  aria-pressed={activePreset === preset.id}
                  onClick={() => applyPreset(preset.id)}
                >
                  {preset.label}
                </button>
              ))}
            </div>
            <div className="tda-cl__group" role="group" aria-label={STRINGS.dimGroup}>
              <button
                type="button"
                className="tda-cl__btn"
                aria-pressed={dim === 0}
                onClick={() => setDim(0)}
              >
                {STRINGS.dimH0}
              </button>
              <button
                type="button"
                className="tda-cl__btn"
                aria-pressed={dim === 1}
                onClick={() => setDim(1)}
              >
                {STRINGS.dimH1}
              </button>
            </div>
          </div>

          <div className="tda-cl__top">
            <div className="tda-cl__panel">
              <p className="tda-cl__title">{STRINGS.cloudTitle}</p>
              <p className="tda-cl__hint">{STRINGS.cloudHint}</p>
              <PointCloudPicker points={points} keep={keep} withCenter={withCenter} onToggle={togglePoint} />
              <ul className="tda-cl__cloud-legend">
                <li>
                  <span className="tda-cl__dot-kept" aria-hidden="true" />
                  {STRINGS.legendKept}
                </li>
                <li>
                  <span className="tda-cl__dot-upper" aria-hidden="true" />
                  {STRINGS.legendUpper}
                </li>
              </ul>
            </div>

            <div className="tda-cl__panel">
              <p className="tda-cl__title">{STRINGS.decompTitle(dim)}</p>
              {!result ? (
                <p className="tda-cl__placeholder">{STRINGS.decompPlaceholder}</p>
              ) : result.summands.length === 0 ? (
                <p className="tda-cl__placeholder" data-testid="ladder-summands">
                  {STRINGS.decompZero}
                </p>
              ) : (
                <>
                  <ul className="tda-cl__summands" data-testid="ladder-summands">
                    {result.summands.map((s, i) => (
                      <li
                        key={s.name}
                        className="tda-cl__summand"
                        data-focused={focusIdx === i}
                        onPointerEnter={() => setFocusIdx(i)}
                        onPointerLeave={() => setFocusIdx(null)}
                      >
                        <MiniLadder summand={s} dim={result.dim} />
                        <div className="tda-cl__summand-info">
                          <span className="tda-cl__summand-name">
                            {s.name} × <span className="num">{s.multiplicity}</span>
                          </span>
                          <span className="tda-cl__summand-kind">{summandKindLabel(s.kind)}</span>
                        </div>
                      </li>
                    ))}
                  </ul>
                  <p className="tda-cl__meta-line" data-testid="ladder-meta">
                    {STRINGS.metaLine(result.isIntervalDecomposable, result.filtration.lower.length)}
                  </p>
                </>
              )}
            </div>
          </div>

          <div className="tda-cl__panel tda-cl__panel--ladder">
            <p className="tda-cl__title">{STRINGS.ladderTitle}</p>
            {!result ? (
              <p className="tda-cl__placeholder">{STRINGS.ladderPlaceholder}</p>
            ) : (
              <LadderGrid result={result} focusedSummand={focusedSummand} />
            )}
          </div>

          {result ? (
            <details className="tda-cl__data" data-testid="ladder-table">
              <summary>{STRINGS.tableSummary}</summary>
              <div className="tda-cl__table-wrap">
                <table>
                  <caption>{STRINGS.tableCaption(result.dim)}</caption>
                  <thead>
                    <tr>
                      <th scope="col">{STRINGS.colName}</th>
                      <th scope="col">{STRINGS.colUpperSpan}</th>
                      <th scope="col">{STRINGS.colLowerSpan}</th>
                      <th scope="col">{STRINGS.colDimVec}</th>
                      <th scope="col">{STRINGS.colMult}</th>
                    </tr>
                  </thead>
                  <tbody>
                    {result.summands.map((s) => (
                      <tr key={s.name}>
                        <td>{s.name}</td>
                        <td className="num">{s.upper ? `[${s.upper[0]}, ${s.upper[1]}]` : STRINGS.none}</td>
                        <td className="num">{s.lower ? `[${s.lower[0]}, ${s.lower[1]}]` : STRINGS.none}</td>
                        <td className="num">{formatDimVector(s.dimensionVector, result.filtration.n)}</td>
                        <td className="num">{s.multiplicity}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </details>
          ) : null}

          <figcaption className="tda-cl__caption">{STRINGS.caption}</figcaption>

          <div className="tda-cl__run">
            <button
              type="button"
              onClick={() => void computeFor(withCenter, keep, dim)}
              disabled={run.status === "running"}
            >
              {run.status === "running" ? STRINGS.runRunning : run.status === "done" ? STRINGS.runAgain : STRINGS.runIdle}
            </button>
            <span role="status">{run.text ?? STRINGS.statusIdle}</span>
          </div>
        </>
      )}
    </figure>
  );
}

export default LadderExample;
