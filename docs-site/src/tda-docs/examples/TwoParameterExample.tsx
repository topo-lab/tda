import { memo, useEffect, useId, useMemo, useRef, useState, type ReactNode } from "react";
import {
  ANGLE_MAX,
  ANGLE_MIN,
  ANGLE_STEP,
  BIN_CHOICES,
  DEFAULT_BINS,
  DEFAULT_DEGREE,
  DEFAULT_K,
  DEFAULT_LINE,
  DEFAULT_N,
  EDGE_CAP,
  K_MAX,
  K_MIN,
  MAX_LANES,
  MAX_ROWS,
  N_MAX,
  N_MIN,
  N_STEP,
  POINT_SETS,
  RIVET_PRESETS,
  angleToward,
  barcodeRange,
  barsOf,
  clampToView,
  clipLine,
  cloudView,
  codensityRank,
  complexAt,
  dimensionAt,
  fmt,
  gradeGroups,
  heatRects,
  lanes,
  lineLiteral,
  makePoints,
  moduleView,
  niceTicks,
  nudgePoint,
  pointAt,
  rectsPath,
  type Bar,
  type Line,
  type PointSetKind,
  type View,
  describeRivetInput,
} from "./two-parameter-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./two-parameter-example.css";
import { AutoRunSwitch, TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

/**
 * Interactive figure for the Two-parameter persistence guide. First tab: a point cloud with a function on
 * its points (the rank of each point's distance to its k-th nearest neighbour), the minimal presentation of
 * its function-Rips module from `functionRipsPresentation` (coarsened by `coarsenPresentation`), the Hilbert
 * function and the bigraded Betti numbers from `bigradedBetti` over the plane, a line the reader moves, and
 * the barcode along it from the augmented arrangement or from `fiberedBarcode`. Second tab: a RIVET input
 * file, the data `parseRivetInput` reads from it, its module from `rivetPresentation`, and a refusal as its
 * message. Theme variables only.
 */

const STRINGS = {
  /** Header prefix before the package function name. */
  headerPrefix: "live: ",
  /** Package function shown in the header, per tab. */
  headerFn: { cloud: "functionRipsPresentation", rivet: "parseRivetInput, rivetPresentation" },
  /** Accessible name of the tab list. */
  tabsAria: "What the figure computes from",
  /** Tab labels. */
  tabCloud: "Point cloud",
  tabRivet: "RIVET file",
  /** Title of the plane panel. */
  planeTitle: (degree: number) => `Dimension of H${degree} over the plane`,
  /** Readout of the dimension under the pointer. */
  hoverReadout: (dim: number, a: number, r: number) => `${dim} at (${fmt(a, 2)}, ${fmt(r, 2)})`,
  /** Accessible label of the plane. */
  planeAria: (degree: number, line: Line) =>
    `The plane of the two parameters: function value a across, distance r up. Shading: the dimension of H${degree} at each point. Dots: generators; squares: relations; crosses: relations among relations. The line ${lineLiteral(line)} with its barcode beside it. Arrow keys move the line's point (Shift: larger steps).`,
  /** Placeholder inside the plane before the module is computed. */
  pendingPlane: "The module appears after computation.",
  /** Axis labels of the plane. */
  axisA: "function value a",
  axisR: "distance r",
  /** Title of the points panel. */
  pointsTitle: "The complex at the square handle",
  /** Readout of the complex next to the points panel title. */
  complexInline: (points: number, edges: number) =>
    `${points} points, ${edges.toLocaleString("en")} edges`,
  /** Accessible label of the points panel. */
  pointsAria: (n: number, a: number, r: number, points: number, edges: number) =>
    `${n} points. Solid: the ${points} points with function value at most ${fmt(a)}; lines: the ${edges} edges among them of length at most ${fmt(r)}.`,
  /** Shown in the points panel when the edges are too many to draw. */
  edgesNotDrawn: (count: number) => `${count.toLocaleString("en")} edges: drawn up to ${EDGE_CAP.toLocaleString("en")}`,
  /** Title of the barcode panel. */
  barcodeTitle: "Barcode along the line",
  /** Readout of the number of bars. */
  barsInline: (count: number, drawn: number) =>
    count > drawn ? `${count} bars, the ${drawn} longest drawn` : `${count} ${count === 1 ? "bar" : "bars"}`,
  /** Accessible label of the barcode panel. */
  barcodeAria: (count: number) =>
    `The barcode of the module along the line: ${count} bars, from birth to death in the line's parameter t. The dashed line is t = 0, the square handle.`,
  /** Axis label of the barcode panel. */
  axisT: "t along the line (point + t · direction)",
  /** Placeholder inside the barcode panel. */
  pendingBarcode: "The barcode appears after computation.",
  /** Shown when the line has no bar. */
  noBars: "No bar along this line.",
  /** Control labels. */
  pointsLabel: "Points",
  nLabel: "Number of points",
  kLabel: "k of the k-th neighbour",
  degreeLabel: "Homology degree",
  angleLabel: "Angle of the line θ",
  angleReadout: (deg: number) => `θ = ${deg}°`,
  binsLabel: "Bins per axis",
  binsNone: "None",
  sourceLabel: "Barcodes from",
  sourceArrangement: "Augmented arrangement",
  sourceReduction: "A reduction per line",
  anchorsLabel: "Anchors",
  anchorsButton: "Show the anchors",
  /** Legend. */
  legendAria: "Figure legend",
  legendShade: (max: number) => `shade: dimension, 1 to ${max}`,
  legendXi0: "ξ₀ generators",
  legendXi1: "ξ₁ relations",
  legendXi2: "ξ₂ relations among relations",
  legendLine: "line; square: its point, round: turns it",
  legendBars: "bars along the line",
  legendAnchors: "anchors",
  /** Summary items. */
  summaryPresentationLabel: (generators: number, relations: number) =>
    `Presentation · ${generators} generators, ${relations} relations`,
  summaryPresentationValue: (nx: number, ny: number, bins: number) =>
    `grades on a ${nx} × ${ny} grid${bins ? `, coarsened to ${bins} bins per axis` : ""}`,
  summaryLineLabel: "Line",
  summaryHandleLabel: (a: number, r: number) => `At the square handle (${fmt(a)}, ${fmt(r)})`,
  summaryHandleValue: (dim: number, bars: number) =>
    `dimension ${dim}: ${bars} ${bars === 1 ? "bar contains" : "bars contain"} t = 0`,
  summaryArrangementLabel: "Augmented arrangement",
  summaryArrangementValue: (anchors: number, cells: number, templates: number) =>
    `${anchors.toLocaleString("en")} anchors, ${cells.toLocaleString("en")} cells, ${templates.toLocaleString("en")} templates`,
  arrangementNoBins: "not built without bins (a module this fine can have millions of cells); barcodes by a reduction per line",
  arrangementOff: "not built; barcodes by a reduction per line",
  /** Data tables. */
  barsTableSummary: "Data table: the barcode along the line",
  barsTableCaption: (line: Line) =>
    `The bars of fiberedBarcode(p, ${lineLiteral(line)}), in its order. A bar is created at the point of the line at its birth and destroyed at the point at its death. Values are rounded to three decimals.`,
  colBirth: "Birth t",
  colDeath: "Death t",
  colCreated: "Created at (a, r)",
  colDestroyed: "Destroyed at (a, r)",
  persists: "persists",
  bettiTableSummary: "Data table: bigraded Betti numbers",
  bettiTableCaption:
    "The grades of the generators (ξ₀), the relations (ξ₁) and the relations among relations (ξ₂), with their multiplicity. Values are rounded to three decimals.",
  colKind: "Kind",
  colGrade: "Grade (a, r)",
  colGradeRivet: "Grade (x, y)",
  colCount: "Multiplicity",
  kind: ["ξ₀", "ξ₁", "ξ₂"] as const,
  /** Figure caption of the first tab. */
  caption:
    "Each point's function value is the rank of its distance to its k-th nearest neighbour, divided by the number of points: small where the cloud is dense, 1 at its sparsest point. The simplex on a set of points is present at (a, r) when every point has value at most a and every pair is at distance at most r. The plane shows the dimension of the homology at every (a, r) and the grades of the minimal presentation. Along the line the module is a one-parameter module; its barcode is drawn beside the line and below it, in the line's parameter t, with t = 0 at the square handle. The bars that contain t = 0 are the classes at the square handle, and the panel on the right draws the complex there. Drag the line, or its round handle to turn it; with the plane focused, the arrow keys move it. Values are rounded to three decimals.",
  /** RIVET tab. */
  presetLabel: "Example file",
  rivetTextLabel: "RIVET input file",
  rivetPlaneTitle: (degree: number) => `Dimension of H${degree} over the plane`,
  rivetPlaneAria: (degree: number) =>
    `The module of the file in degree ${degree}: shading, the dimension at each grade; dots, generators; squares, relations; crosses, relations among relations.`,
  axisX: "x",
  axisY: "y",
  rivetBetti: (b0: number, b1: number, b2: number) => `ξ₀: ${b0} · ξ₁: ${b1} · ξ₂: ${b2}`,
  rivetRefusal: (name: string, message: string) => `Refused (${name}): ${message}`,
  /** The data parseRivetInput read from the file. */
  rivetParsed: (summary: string) => `parseRivetInput: ${summary}`,
  rivetPending: "The module of the file appears after computation.",
  rivetCaption:
    "parseRivetInput(text) reads the file's data, described under it; rivetPresentation(text, { degree }) builds its module as RIVET builds it: a points file with --function balldensity[] gives the function-Rips bifiltration by decreasing ball density, so its first coordinate is minus the density; a bifiltration lists each simplex with its grades; a FIRep is a chain complex whose homology at the middle is the module, whatever the degree. Edit the file: it is read again as you type, and a refusal shows its message, which names the line. Values are rounded to three decimals.",
  /** Run bar. */
  btnCompute: "Compute the module",
  btnRunning: "Computing…",
  btnAgain: "Compute again",
  statusIdle:
    "The first run loads the WebAssembly module (about 0.8 MB gzipped). The browser reuses it across pages.",
  statusDone: (msPresentation: number, msArrangement: number | null, degree: number, n: number) =>
    `Computed in the browser: the presentation in ${msPresentation.toFixed(1)} ms${
      msArrangement === null ? "" : `, the augmented arrangement in ${msArrangement.toFixed(1)} ms`
    } (H${degree}, ${n} points).`,
  statusRivet: (ms: number) => `Computed in the browser: the file's module in ${ms.toFixed(1)} ms.`,
  statusRefused: "The file was refused: its message is under the plane.",
};

type TdaModule = typeof import("@topolab/tda");
type Experimental = typeof import("@topolab/tda/experimental");
type Presentation = ReturnType<TdaModule["functionRipsPresentation"]>;
type Betti = ReturnType<TdaModule["bigradedBetti"]>;
type Arrangement = ReturnType<Experimental["augmentedArrangement"]>;
type Source = "arrangement" | "reduction";

interface Settings {
  kind: PointSetKind;
  n: number;
  k: number;
  degree: 0 | 1;
  bins: number;
  source: Source;
}

interface Computed {
  settings: Settings;
  presentation: Presentation;
  betti: Betti;
  view: View;
  /** The handle, held until the next module replaces it or the figure goes away. */
  arrangement: Arrangement | null;
  ms: { presentation: number; arrangement: number | null };
}

type RivetResult = (
  | { ok: true; betti: Betti; view: View; degree: number; ms: number }
  | { ok: false; name: string; message: string }
) & {
  /** The data parseRivetInput read, described; null when it refused the file. */
  parsed: string | null;
};

const DEFAULT_SETTINGS: Settings = {
  kind: "circle",
  n: DEFAULT_N,
  k: DEFAULT_K,
  degree: DEFAULT_DEGREE,
  bins: DEFAULT_BINS,
  source: "arrangement",
};

/** The plane before any module: function values 0 to 1, distances 0 to 2. */
const EMPTY_VIEW: View = { x0: 0, x1: 1, y0: 0, y1: 2 };

const W = 360;
const H = 300;
const PAD = { l: 42, r: 10, t: 10, b: 36 } as const;
/** The barcode panel spans both columns: drawn at its measured width, so its text keeps its size on a phone. */
const BW = 740;
const BAR_PITCH = 9;
const BAR_TOP = 14;
const BAR_LEFT = 42;
/** Pixels from the square handle to the round one. */
const TURN_DIST = 64;

function linear(d0: number, d1: number, r0: number, r1: number) {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}

function planeScales(view: View) {
  return {
    sx: linear(view.x0, view.x1, PAD.l, W - PAD.r),
    sy: linear(view.y0, view.y1, H - PAD.b, PAD.t),
  };
}

/** Opacity of a cell of dimension `v` when the largest dimension is `max`. */
const shade = (v: number, max: number) => 0.08 + (0.3 * Math.log1p(v)) / Math.log1p(Math.max(max, 1));

const tickText = (v: number) => (Number.isInteger(v) ? String(v) : String(Number(v.toPrecision(3))));

/**
 * The plane under a module: the Hilbert function, the grades of ξ₀, ξ₁ and ξ₂, the axes. Memoised: it
 * changes with the module, not with the line.
 */
const ModuleLayer = memo(function ModuleLayer({
  view,
  betti,
  xLabel,
  yLabel,
  pending,
}: {
  view: View;
  betti: Betti | null;
  xLabel: string;
  yLabel: string;
  pending: string;
}) {
  const clipId = useId();
  const { sx, sy } = planeScales(view);
  const heat = useMemo(
    () => (betti ? heatRects(betti.xs, betti.ys, betti.hilbert, view) : []),
    [betti, view],
  );
  const max = heat.length ? heat[heat.length - 1]!.value : 1;
  const marks = useMemo(
    () =>
      betti
        ? { xi0: gradeGroups(betti.b0), xi1: gradeGroups(betti.b1), xi2: gradeGroups(betti.b2) }
        : { xi0: [], xi1: [], xi2: [] },
    [betti],
  );
  const inView = (g: { x: number; y: number }) =>
    g.x >= view.x0 && g.x <= view.x1 && g.y >= view.y0 && g.y <= view.y1;
  const size = (count: number) => 2.4 + 0.9 * Math.sqrt(count - 1);
  return (
    <g>
      <defs>
        <clipPath id={clipId}>
          <rect x={PAD.l} y={PAD.t} width={W - PAD.l - PAD.r} height={H - PAD.t - PAD.b} />
        </clipPath>
      </defs>
      <g clipPath={`url(#${clipId})`}>
        {heat.map((g) => (
          <path
            key={g.value}
            d={rectsPath(g.rects, sx, sy)}
            className="tda-tp__heat"
            style={{ fillOpacity: shade(g.value, max) }}
          />
        ))}
      </g>
      {niceTicks(view.x0, view.x1, 4).map((v) => (
        <g key={`x${v}`}>
          <line x1={sx(v)} x2={sx(v)} y1={H - PAD.b} y2={H - PAD.b + 4} className="tda-tp__axis" />
          <text x={sx(v)} y={H - PAD.b + 15} className="tda-tp__tick" textAnchor="middle">
            {tickText(v)}
          </text>
        </g>
      ))}
      {niceTicks(view.y0, view.y1, 4).map((v) => (
        <g key={`y${v}`}>
          <line x1={PAD.l - 4} x2={PAD.l} y1={sy(v)} y2={sy(v)} className="tda-tp__axis" />
          <text x={PAD.l - 7} y={sy(v)} className="tda-tp__tick" textAnchor="end" dominantBaseline="middle">
            {tickText(v)}
          </text>
        </g>
      ))}
      <rect x={PAD.l} y={PAD.t} width={W - PAD.l - PAD.r} height={H - PAD.t - PAD.b} className="tda-tp__frame" />
      <text x={(PAD.l + W - PAD.r) / 2} y={H - 4} className="tda-tp__label" textAnchor="middle">
        {xLabel}
      </text>
      <text
        x={12}
        y={(PAD.t + H - PAD.b) / 2}
        className="tda-tp__label"
        textAnchor="middle"
        transform={`rotate(-90 12 ${(PAD.t + H - PAD.b) / 2})`}
      >
        {yLabel}
      </text>
      {betti ? null : (
        <text x={(PAD.l + W - PAD.r) / 2} y={(PAD.t + H - PAD.b) / 2} className="tda-tp__label" textAnchor="middle">
          {pending}
        </text>
      )}
      <g clipPath={`url(#${clipId})`}>
        {marks.xi2.filter(inView).map((g) => {
          const s = size(g.count);
          const x = sx(g.x);
          const y = sy(g.y);
          return (
            <path
              key={`c${g.x},${g.y}`}
              d={`M${x - s},${y - s}L${x + s},${y + s}M${x - s},${y + s}L${x + s},${y - s}`}
              className="tda-tp__xi2"
            />
          );
        })}
        {marks.xi1.filter(inView).map((g) => {
          const s = size(g.count);
          return (
            <rect
              key={`s${g.x},${g.y}`}
              x={sx(g.x) - s}
              y={sy(g.y) - s}
              width={2 * s}
              height={2 * s}
              className="tda-tp__xi1"
            />
          );
        })}
        {marks.xi0.filter(inView).map((g) => (
          <circle key={`d${g.x},${g.y}`} cx={sx(g.x)} cy={sy(g.y)} r={size(g.count)} className="tda-tp__xi0" />
        ))}
      </g>
    </g>
  );
});

/** The plane with the line: the reader drags it, turns it by its round handle, or moves it with the keys. */
function LinePlane({
  view,
  betti,
  line,
  direction,
  bars,
  degree,
  anchors,
  ariaLabel,
  onLine,
  onHover,
}: {
  view: View;
  betti: Betti | null;
  line: Line;
  direction: [number, number];
  bars: Bar[] | null;
  degree: number;
  anchors: Float64Array | null;
  ariaLabel: string;
  onLine: (line: Line) => void;
  onHover: (p: [number, number] | null) => void;
}) {
  const svgRef = useRef<SVGSVGElement>(null);
  const clipId = useId();
  const drag = useRef<{ kind: "move"; dx: number; dy: number } | { kind: "turn" } | null>(null);
  const { sx, sy } = planeScales(view);
  const invX = linear(PAD.l, W - PAD.r, view.x0, view.x1);
  const invY = linear(H - PAD.b, PAD.t, view.y0, view.y1);

  // The line on screen: its direction in pixels, and its normal towards the upper left.
  const px = sx(line.point[0]);
  const py = sy(line.point[1]);
  const ddx = sx(line.point[0] + direction[0]) - px;
  const ddy = sy(line.point[1] + direction[1]) - py;
  const pixelsPerT = Math.hypot(ddx, ddy) || 1;
  const ux = ddx / pixelsPerT;
  const uy = ddy / pixelsPerT;
  const nx = uy;
  const ny = -ux;
  const segment = clipLine(line.point, direction, view);
  const at = (t: number) => {
    const [a, r] = pointAt(line.point, direction, t);
    return [sx(a), sy(r)] as const;
  };
  // The round handle sits along the line, on whichever side stays inside the plot.
  const inside = (x: number, y: number) => x >= PAD.l && x <= W - PAD.r && y >= PAD.t && y <= H - PAD.b;
  const side = inside(px + TURN_DIST * ux, py + TURN_DIST * uy) ? 1 : -1;
  const tx = px + side * TURN_DIST * ux;
  const ty = py + side * TURN_DIST * uy;

  const placed = bars && segment ? lanes(bars, segment, 3 / pixelsPerT, MAX_LANES) : null;

  function toSvg(e: { clientX: number; clientY: number }): [number, number] | null {
    const svg = svgRef.current;
    if (!svg) return null;
    const rect = svg.getBoundingClientRect();
    if (rect.width <= 0 || rect.height <= 0) return null;
    return [((e.clientX - rect.left) / rect.width) * W, ((e.clientY - rect.top) / rect.height) * H];
  }

  return (
    <svg
      ref={svgRef}
      viewBox={`0 0 ${W} ${H}`}
      className="tda-tp__svg tda-tp__plane"
      role="img"
      tabIndex={0}
      aria-label={ariaLabel}
      data-testid="tp-plane"
      onPointerDown={(e) => {
        if (e.button !== 0 && e.pointerType === "mouse") return;
        const p = toSvg(e);
        if (!p) return;
        e.preventDefault();
        e.currentTarget.setPointerCapture(e.pointerId);
        drag.current =
          Math.hypot(p[0] - tx, p[1] - ty) < 14
            ? { kind: "turn" }
            : { kind: "move", dx: line.point[0] - invX(p[0]), dy: line.point[1] - invY(p[1]) };
      }}
      onPointerMove={(e) => {
        const p = toSvg(e);
        if (!p) return;
        const data: [number, number] = [invX(p[0]), invY(p[1])];
        const d = drag.current;
        if (d?.kind === "turn") {
          const angle = angleToward(line.point, data);
          if (angle !== null && angle !== line.angle) onLine({ point: line.point, angle });
        } else if (d?.kind === "move") {
          const point = clampToView([data[0] + d.dx, data[1] + d.dy], view);
          if (point[0] !== line.point[0] || point[1] !== line.point[1]) onLine({ point, angle: line.angle });
        }
        onHover(inside(p[0], p[1]) ? data : null);
      }}
      onPointerUp={() => {
        drag.current = null;
      }}
      onPointerCancel={() => {
        drag.current = null;
      }}
      onPointerLeave={() => onHover(null)}
      onKeyDown={(e) => {
        const point = nudgePoint(line.point, e.key, e.shiftKey, view);
        if (!point) return;
        e.preventDefault();
        onLine({ point, angle: line.angle });
      }}
    >
      <ModuleLayer view={view} betti={betti} xLabel={STRINGS.axisA} yLabel={STRINGS.axisR} pending={STRINGS.pendingPlane} />
      <defs>
        <clipPath id={clipId}>
          <rect x={PAD.l} y={PAD.t} width={W - PAD.l - PAD.r} height={H - PAD.t - PAD.b} />
        </clipPath>
      </defs>
      <g clipPath={`url(#${clipId})`}>
        {anchors
          ? Array.from({ length: anchors.length / 2 }, (_, i) => {
              const x = sx(anchors[2 * i]!);
              const y = sy(anchors[2 * i + 1]!);
              return <path key={i} d={`M${x - 2.5},${y}H${x + 2.5}M${x},${y - 2.5}V${y + 2.5}`} className="tda-tp__anchor" />;
            })
          : null}
        {segment ? (
          <line x1={at(segment[0])[0]} y1={at(segment[0])[1]} x2={at(segment[1])[0]} y2={at(segment[1])[1]} className="tda-tp__line" />
        ) : null}
        {placed
          ? placed.placed.map((b) => {
              const off = 6 + 4 * b.lane;
              const [x1, y1] = at(b.from);
              const [x2, y2] = at(b.to);
              return (
                <line
                  key={b.index}
                  x1={x1 + off * nx}
                  y1={y1 + off * ny}
                  x2={x2 + off * nx}
                  y2={y2 + off * ny}
                  className={`tda-tp__lane tda-tp__lane--h${degree}`}
                />
              );
            })
          : null}
      </g>
      <rect x={px - 5} y={py - 5} width={10} height={10} className="tda-tp__handle" data-testid="tp-handle-move" />
      <circle cx={tx} cy={ty} r={6} className="tda-tp__handle" data-testid="tp-handle-turn" />
    </svg>
  );
}

/** The complex at the square handle: the points with value at most a, the edges of length at most r. */
function PointsPanel({
  coords,
  admitted,
  edges,
  ariaLabel,
  note,
}: {
  coords: Float64Array;
  admitted: Uint8Array;
  edges: Uint32Array | null;
  ariaLabel: string;
  note: string | null;
}) {
  const scale = (H - 24) / 3;
  const x = (v: number) => W / 2 + v * scale;
  const y = (v: number) => H / 2 - v * scale;
  let d = "";
  if (edges) {
    const parts: string[] = [];
    for (let e = 0; e < edges.length; e += 2) {
      const i = edges[e]!;
      const j = edges[e + 1]!;
      parts.push(
        `M${x(coords[2 * i]!).toFixed(1)},${y(coords[2 * i + 1]!).toFixed(1)}L${x(coords[2 * j]!).toFixed(1)},${y(coords[2 * j + 1]!).toFixed(1)}`,
      );
    }
    d = parts.join("");
  }
  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="tda-tp__svg" role="img" aria-label={ariaLabel} data-testid="tp-points">
      {d ? <path d={d} className="tda-tp__edge" /> : null}
      {Array.from({ length: coords.length / 2 }, (_, i) => (
        <circle
          key={i}
          cx={x(coords[2 * i]!)}
          cy={y(coords[2 * i + 1]!)}
          r={admitted[i] ? 2.4 : 1.8}
          className={admitted[i] ? "tda-tp__point" : "tda-tp__point tda-tp__point--out"}
        />
      ))}
      {note ? (
        <text x={W / 2} y={H - 6} className="tda-tp__label" textAnchor="middle">
          {note}
        </text>
      ) : null}
      <rect x={0.5} y={0.5} width={W - 1} height={H - 1} rx={3} className="tda-tp__frame" />
    </svg>
  );
}

/** The barcode along the line, in the line's parameter, with t = 0 (the square handle) marked. */
function BarcodePanel({
  bars,
  segment,
  degree,
  ariaLabel,
  pending,
}: {
  bars: Bar[] | null;
  segment: [number, number] | null;
  degree: number;
  ariaLabel: string;
  pending: boolean;
}) {
  const wrap = useRef<HTMLDivElement>(null);
  const [bw, setBw] = useState(BW);
  useEffect(() => {
    const el = wrap.current;
    if (!el || typeof ResizeObserver === "undefined") return;
    const ro = new ResizeObserver(([entry]) => {
      const width = Math.round(entry!.contentRect.width);
      if (width > 0) setBw(Math.max(280, width));
    });
    ro.observe(el);
    return () => ro.disconnect();
  }, []);
  const BAR_RIGHT = bw - 14;
  const list = bars ?? [];
  // The longest MAX_ROWS bars, kept in fiberedBarcode's order.
  const shown =
    list.length > MAX_ROWS
      ? list
          .map((b, i) => ({ b, i }))
          .sort((p, q) => q.b.death - q.b.birth - (p.b.death - p.b.birth) || p.i - q.i)
          .slice(0, MAX_ROWS)
          .sort((p, q) => p.i - q.i)
          .map((x) => x.b)
      : list;
  const [t0, t1] = barcodeRange(list, segment);
  const span = t1 - t0;
  const lo = t0 - 0.02 * span;
  const hi = t1 + 0.04 * span;
  const sx = linear(lo, hi, BAR_LEFT, BAR_RIGHT);
  const rows = Math.max(shown.length, 1);
  const bottom = BAR_TOP + rows * BAR_PITCH + 6;
  const height = bottom + 34;
  return (
    <div ref={wrap}>
    <svg viewBox={`0 0 ${bw} ${height}`} className="tda-tp__svg" role="img" aria-label={ariaLabel} data-testid="tp-barcode">
      {niceTicks(lo, hi, bw > 520 ? 8 : 4).map((v) => (
        <g key={v}>
          <line x1={sx(v)} x2={sx(v)} y1={BAR_TOP - 6} y2={bottom} className="tda-tp__grid" />
          <text x={sx(v)} y={bottom + 14} className="tda-tp__tick" textAnchor="middle">
            {tickText(v)}
          </text>
        </g>
      ))}
      <line x1={BAR_LEFT} x2={BAR_RIGHT} y1={bottom} y2={bottom} className="tda-tp__axis" />
      <text x={(BAR_LEFT + BAR_RIGHT) / 2} y={height - 4} className="tda-tp__label" textAnchor="middle">
        {STRINGS.axisT}
      </text>
      {lo <= 0 && 0 <= hi ? <line x1={sx(0)} x2={sx(0)} y1={BAR_TOP - 8} y2={bottom} className="tda-tp__cursor" /> : null}
      {pending ? (
        <text x={(BAR_LEFT + BAR_RIGHT) / 2} y={BAR_TOP + 6} className="tda-tp__label" textAnchor="middle">
          {STRINGS.pendingBarcode}
        </text>
      ) : list.length === 0 ? (
        <text x={(BAR_LEFT + BAR_RIGHT) / 2} y={BAR_TOP + 6} className="tda-tp__label" textAnchor="middle">
          {STRINGS.noBars}
        </text>
      ) : (
        shown.map((b, i) => {
          const y = BAR_TOP + i * BAR_PITCH + BAR_PITCH / 2;
          const x1 = sx(b.birth);
          const x2 = b.death === Infinity ? BAR_RIGHT : sx(b.death);
          const here = b.birth <= 0 && 0 < b.death;
          return (
            <g key={i} className={`tda-tp__bar tda-tp__bar--h${degree}`} opacity={here ? 1 : 0.4}>
              <line x1={x1} x2={x2} y1={y} y2={y} />
              {b.death === Infinity ? <path d={`M${BAR_RIGHT - 5},${y - 3}L${BAR_RIGHT},${y}L${BAR_RIGHT - 5},${y + 3}`} /> : null}
            </g>
          );
        })
      )}
    </svg>
    </div>
  );
}

function BarsTable({ bars, line, direction }: { bars: Bar[]; line: Line; direction: [number, number] }) {
  const where = (t: number) => {
    const [a, r] = pointAt(line.point, direction, t);
    return `(${fmt(a)}, ${fmt(r)})`;
  };
  return (
    <div className="tda-tp__table-wrap">
      <table>
        <caption>{STRINGS.barsTableCaption(line)}</caption>
        <thead>
          <tr>
            <th scope="col">{STRINGS.colBirth}</th>
            <th scope="col">{STRINGS.colDeath}</th>
            <th scope="col">{STRINGS.colCreated}</th>
            <th scope="col">{STRINGS.colDestroyed}</th>
          </tr>
        </thead>
        <tbody>
          {bars.map((b, i) => (
            <tr key={i}>
              <td>{fmt(b.birth)}</td>
              <td>{fmt(b.death)}</td>
              <td>{where(b.birth)}</td>
              <td>{b.death === Infinity ? STRINGS.persists : where(b.death)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

function BettiTable({ betti, gradeHeader }: { betti: Betti; gradeHeader: string }) {
  const rows = [betti.b0, betti.b1, betti.b2].flatMap((grades, kind) =>
    gradeGroups(grades).map((g) => ({ kind, ...g })),
  );
  return (
    <div className="tda-tp__table-wrap">
      <table>
        <caption>{STRINGS.bettiTableCaption}</caption>
        <thead>
          <tr>
            <th scope="col">{STRINGS.colKind}</th>
            <th scope="col">{gradeHeader}</th>
            <th scope="col">{STRINGS.colCount}</th>
          </tr>
        </thead>
        <tbody>
          {rows.map((r, i) => (
            <tr key={i}>
              <td>{STRINGS.kind[r.kind]}</td>
              <td>
                ({fmt(r.x)}, {fmt(r.y)})
              </td>
              <td>{r.count}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

/** Segmented buttons: one choice among a few, each a button with aria-pressed. */
function Choice<T extends string | number>({
  label,
  options,
  value,
  onChange,
  testid,
}: {
  label: string;
  options: readonly { value: T; label: ReactNode }[];
  value: T;
  onChange: (v: T) => void;
  testid: string;
}) {
  return (
    <div className="tda-tp__group" role="group" aria-label={label}>
      <span className="tda-tp__control-label">{label}</span>
      <div className="tda-tp__buttons">
        {options.map((o) => (
          <button
            key={String(o.value)}
            type="button"
            className="tda-tp__btn"
            aria-pressed={o.value === value}
            data-testid={`${testid}-${o.value}`}
            onClick={() => onChange(o.value)}
          >
            {o.label}
          </button>
        ))}
      </div>
    </div>
  );
}

export function TwoParameterExample() {
  const figure = useRef<HTMLElement>(null);
  const tdaRef = useRef<TdaModule | null>(null);
  const expRef = useRef<Experimental | null>(null);
  const rafRef = useRef(0);
  const rivetRaf = useRef(0);
  const settingsRef = useRef<Settings>(DEFAULT_SETTINGS);
  const computedRef = useRef<Computed | null>(null);
  const rivetRef = useRef<{ text: string; degree: 0 | 1 }>({
    text: RIVET_PRESETS[0]!.text,
    degree: RIVET_PRESETS[0]!.degree,
  });
  const ids = { tabCloud: useId(), tabRivet: useId(), panelCloud: useId(), panelRivet: useId(), select: useId(), text: useId() };

  const [settings, setSettings] = useState<Settings>(DEFAULT_SETTINGS);
  const [line, setLine] = useState<Line>(DEFAULT_LINE);
  const [computed, setComputed] = useState<Computed | null>(null);
  const [showAnchors, setShowAnchors] = useState(false);
  const [hover, setHover] = useState<[number, number] | null>(null);
  const [tab, setTab] = useState<"cloud" | "rivet">("cloud");
  const [rivetText, setRivetText] = useState(RIVET_PRESETS[0]!.text);
  const [rivetDegree, setRivetDegree] = useState<0 | 1>(RIVET_PRESETS[0]!.degree);
  const [rivet, setRivet] = useState<RivetResult | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({
    status: "idle",
  });
  const [collapsed, setCollapsed] = useState(false);

  // Restore the reader's last Hide/Show choice after hydration (SSR renders open).
  useEffect(() => setCollapsed(figuresCollapsed()), []);

  // The cloud and its function values need no WebAssembly: drawn at once, before any computation.
  const cloud = useMemo(() => {
    const coords = makePoints(settings.kind, settings.n);
    return { coords, values: codensityRank(coords, settings.k) };
  }, [settings.kind, settings.n, settings.k]);

  function computeModule(tda: TdaModule, exp: Experimental, s: Settings): Computed {
    const coords = makePoints(s.kind, s.n);
    const values = codensityRank(coords, s.k);
    const start = performance.now();
    const full = tda.functionRipsPresentation({ coords, d: 2 }, values, { degree: s.degree });
    const presentation = s.bins ? tda.coarsenPresentation(full, { xbins: s.bins, ybins: s.bins }) : full;
    const betti = tda.bigradedBetti(presentation);
    const msPresentation = performance.now() - start;
    let arrangement: Arrangement | null = null;
    let msArrangement: number | null = null;
    if (s.source === "arrangement" && s.bins > 0) {
      const t = performance.now();
      arrangement = exp.augmentedArrangement(presentation);
      msArrangement = performance.now() - t;
    }
    return {
      settings: s,
      presentation,
      betti,
      view: cloudView(presentation.ys),
      arrangement,
      ms: { presentation: msPresentation, arrangement: msArrangement },
    };
  }

  /** Replaces the module, releasing the previous arrangement, and keeps the line's point in the new plane. */
  function commit(fresh: Computed) {
    const old = computedRef.current;
    if (old?.arrangement && old.arrangement !== fresh.arrangement) old.arrangement.dispose();
    computedRef.current = fresh;
    setComputed(fresh);
    setLine((l) => ({ point: clampToView(l.point, fresh.view), angle: l.angle }));
    setRun({
      status: "done",
      text: STRINGS.statusDone(fresh.ms.presentation, fresh.ms.arrangement, fresh.settings.degree, fresh.settings.n),
    });
  }

  function computeRivet(tda: TdaModule, text: string, degree: 0 | 1): RivetResult {
    let parsed: string | null = null;
    try {
      parsed = describeRivetInput(tda.parseRivetInput(text));
    } catch {
      // The refusal is shown from rivetPresentation below, which reads the file the same way.
    }
    try {
      const start = performance.now();
      const p = tda.rivetPresentation(text, { degree });
      const betti = tda.bigradedBetti(p);
      return { ok: true, betti, view: moduleView(p.xs, p.ys), degree, ms: performance.now() - start, parsed };
    } catch (e) {
      const err = e instanceof Error ? e : new Error(String(e));
      return { ok: false, name: err.name, message: err.message, parsed };
    }
  }

  async function compute() {
    setRun({ status: "running" });
    try {
      const tda = tdaRef.current ?? (await import("@topolab/tda"));
      await tda.load();
      const exp = expRef.current ?? (await import("@topolab/tda/experimental"));
      tdaRef.current = tda;
      expRef.current = exp;
      const r = computeRivet(tda, rivetRef.current.text, rivetRef.current.degree);
      setRivet(r);
      commit(computeModule(tda, exp, settingsRef.current));
    } catch (e) {
      setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
    }
  }

  /** New settings: the controls move at once; once a module exists, it is computed again on the next frame. */
  function change(next: Partial<Settings>) {
    const s = { ...settingsRef.current, ...next };
    settingsRef.current = s;
    setSettings(s);
    if (!tdaRef.current || !expRef.current || !computedRef.current) return;
    cancelAnimationFrame(rafRef.current);
    rafRef.current = requestAnimationFrame(() => {
      try {
        commit(computeModule(tdaRef.current!, expRef.current!, settingsRef.current));
      } catch (e) {
        setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
      }
    });
  }

  function changeRivet(text: string, degree: 0 | 1) {
    rivetRef.current = { text, degree };
    setRivetText(text);
    setRivetDegree(degree);
    if (!tdaRef.current) return;
    cancelAnimationFrame(rivetRaf.current);
    rivetRaf.current = requestAnimationFrame(() => {
      setRivet(computeRivet(tdaRef.current!, rivetRef.current.text, rivetRef.current.degree));
    });
  }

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
      cancelAnimationFrame(rivetRaf.current);
      computedRef.current?.arrangement?.dispose();
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  // The barcode along the line: from the arrangement's template, or a reduction of the presentation.
  const barcode = useMemo(() => {
    if (!computed || !tdaRef.current) return null;
    const l = { point: line.point, angle: line.angle };
    return computed.arrangement && !computed.arrangement.disposed
      ? computed.arrangement.fiberedBarcode(l)
      : tdaRef.current.fiberedBarcode(computed.presentation, l);
  }, [computed, line]);
  const bars = barcode ? barsOf(barcode.pairs) : null;
  const rad = (line.angle * Math.PI) / 180;
  // Before the first computation the line is drawn with JavaScript's cosine and sine; after it, as the
  // module built it.
  const direction: [number, number] = barcode
    ? [barcode.direction[0], barcode.direction[1]]
    : [line.angle === 90 ? 0 : Math.cos(rad), line.angle === 0 ? 0 : Math.sin(rad)];
  const view = computed?.view ?? EMPTY_VIEW;
  const segment = clipLine(line.point, direction, view);
  const complex = useMemo(
    () => complexAt(cloud.coords, cloud.values, line.point[0], line.point[1]),
    [cloud, line.point],
  );
  const betti = computed?.betti ?? null;
  const dimension = betti ? dimensionAt(betti.xs, betti.ys, betti.hilbert, line.point[0], line.point[1]) : null;
  const atZero = bars ? bars.filter((b) => b.birth <= 0 && 0 < b.death).length : 0;
  const maxDim = betti ? Math.max(1, ...Array.from(betti.hilbert)) : 1;
  const hoverDim = betti && hover ? dimensionAt(betti.xs, betti.ys, betti.hilbert, hover[0], hover[1]) : null;
  const degree = computed?.settings.degree ?? settings.degree;
  const arrangementValue = !computed
    ? null
    : computed.arrangement
      ? STRINGS.summaryArrangementValue(
          computed.arrangement.anchors.length / 2,
          computed.arrangement.cells,
          computed.arrangement.templates,
        )
      : computed.settings.source === "arrangement"
        ? STRINGS.arrangementNoBins
        : STRINGS.arrangementOff;
  const rivetOk = rivet && rivet.ok ? rivet : null;

  const selectTab = (next: "cloud" | "rivet") => {
    setTab(next);
    const id = next === "cloud" ? ids.tabCloud : ids.tabRivet;
    requestAnimationFrame(() => document.getElementById(id)?.focus());
  };

  return (
    <figure className="tda-tp not-content" data-testid="two-parameter-example" data-collapsed={collapsed} ref={figure}>
      <div className="tda-tp__head">
        <span>
          {STRINGS.headerPrefix}
          <span className="tda-tp__id">{STRINGS.headerFn[tab]}</span>
        </span>
        <AutoRunSwitch />
        <button
          type="button"
          className="tda-tp__toggle"
          aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          onClick={() => {
            const next = !collapsed;
            setCollapsed(next);
            setFiguresCollapsed(next);
            if (!next && !computedRef.current && liveMode() === "auto") void compute();
          }}
        >
          <ToggleIcon collapsed={collapsed} />
        </button>
      </div>
      {collapsed ? null : (
        <>
          <div
            className="tda-tp__tabs"
            role="tablist"
            aria-label={STRINGS.tabsAria}
            onKeyDown={(e) => {
              if (e.key === "ArrowRight" || e.key === "ArrowLeft" || e.key === "Home" || e.key === "End") {
                e.preventDefault();
                const next =
                  e.key === "Home" ? "cloud" : e.key === "End" ? "rivet" : tab === "cloud" ? "rivet" : "cloud";
                selectTab(next);
              }
            }}
          >
            {(["cloud", "rivet"] as const).map((t) => (
              <button
                key={t}
                id={t === "cloud" ? ids.tabCloud : ids.tabRivet}
                type="button"
                role="tab"
                className="tda-tp__tab"
                aria-selected={tab === t}
                aria-controls={t === "cloud" ? ids.panelCloud : ids.panelRivet}
                tabIndex={tab === t ? 0 : -1}
                data-testid={`tp-tab-${t}`}
                onClick={() => setTab(t)}
              >
                {t === "cloud" ? STRINGS.tabCloud : STRINGS.tabRivet}
              </button>
            ))}
          </div>

          <div id={ids.panelCloud} role="tabpanel" aria-labelledby={ids.tabCloud} hidden={tab !== "cloud"}>
            <div className="tda-tp__panels">
              <div className="tda-tp__panel">
                <div className="tda-tp__title-row">
                  <p className="tda-tp__title">{STRINGS.planeTitle(degree)}</p>
                  {hoverDim !== null && hover ? (
                    <span className="tda-tp__readout">{STRINGS.hoverReadout(hoverDim, hover[0], hover[1])}</span>
                  ) : null}
                </div>
                <LinePlane
                  view={view}
                  betti={betti}
                  line={line}
                  direction={direction}
                  bars={bars}
                  degree={degree}
                  anchors={showAnchors && computed?.arrangement ? computed.arrangement.anchors : null}
                  ariaLabel={STRINGS.planeAria(degree, line)}
                  onLine={setLine}
                  onHover={setHover}
                />
              </div>
              <div className="tda-tp__panel">
                <div className="tda-tp__title-row">
                  <p className="tda-tp__title">{STRINGS.pointsTitle}</p>
                  <span className="tda-tp__readout" data-testid="tp-complex">
                    {STRINGS.complexInline(complex.points, complex.edgeCount)}
                  </span>
                </div>
                <PointsPanel
                  coords={cloud.coords}
                  admitted={complex.admitted}
                  edges={complex.edges}
                  ariaLabel={STRINGS.pointsAria(settings.n, line.point[0], line.point[1], complex.points, complex.edgeCount)}
                  note={complex.edges ? null : STRINGS.edgesNotDrawn(complex.edgeCount)}
                />
              </div>
            </div>

            <div className="tda-tp__panel tda-tp__panel--wide">
              <div className="tda-tp__title-row">
                <p className="tda-tp__title">{STRINGS.barcodeTitle}</p>
                {bars ? (
                  <span className="tda-tp__readout" data-testid="tp-bars">
                    {STRINGS.barsInline(bars.length, Math.min(bars.length, MAX_ROWS))}
                  </span>
                ) : null}
              </div>
              <BarcodePanel
                bars={bars}
                segment={segment}
                degree={degree}
                ariaLabel={STRINGS.barcodeAria(bars?.length ?? 0)}
                pending={!bars}
              />
            </div>

            <div className="tda-tp__controls">
              <div className="tda-tp__field">
                <label htmlFor={ids.select} className="tda-tp__control-label">
                  {STRINGS.pointsLabel}
                </label>
                <select
                  id={ids.select}
                  className="tda-tp__select"
                  value={settings.kind}
                  data-testid="tp-points-select"
                  onChange={(e) => change({ kind: e.target.value as PointSetKind })}
                >
                  {POINT_SETS.map((s) => (
                    <option key={s.id} value={s.id}>
                      {s.label}
                    </option>
                  ))}
                </select>
              </div>
              <Choice
                label={STRINGS.degreeLabel}
                options={[
                  { value: 0, label: "H0" },
                  { value: 1, label: "H1" },
                ]}
                value={settings.degree}
                onChange={(degree) => change({ degree: degree as 0 | 1 })}
                testid="tp-degree"
              />
              <label className="tda-tp__slider">
                <span className="tda-tp__slider-head">
                  <span>{STRINGS.nLabel}</span>
                  <span className="tda-tp__slider-val">{settings.n}</span>
                </span>
                <input
                  type="range"
                  min={N_MIN}
                  max={N_MAX}
                  step={N_STEP}
                  value={settings.n}
                  data-testid="tp-n-slider"
                  onChange={(e) => change({ n: Number(e.target.value) })}
                />
              </label>
              <label className="tda-tp__slider">
                <span className="tda-tp__slider-head">
                  <span>{STRINGS.kLabel}</span>
                  <span className="tda-tp__slider-val">{settings.k}</span>
                </span>
                <input
                  type="range"
                  min={K_MIN}
                  max={K_MAX}
                  step={1}
                  value={settings.k}
                  data-testid="tp-k-slider"
                  onChange={(e) => change({ k: Number(e.target.value) })}
                />
              </label>
              <label className="tda-tp__slider">
                <span className="tda-tp__slider-head">
                  <span>{STRINGS.angleLabel}</span>
                  <span className="tda-tp__slider-val">{STRINGS.angleReadout(line.angle)}</span>
                </span>
                <input
                  type="range"
                  min={ANGLE_MIN}
                  max={ANGLE_MAX}
                  step={ANGLE_STEP}
                  value={line.angle}
                  data-testid="tp-angle-slider"
                  onChange={(e) => setLine({ point: line.point, angle: Number(e.target.value) })}
                />
              </label>
              <Choice
                label={STRINGS.binsLabel}
                options={BIN_CHOICES.map((b) => ({ value: b as number, label: b ? String(b) : STRINGS.binsNone }))}
                value={settings.bins}
                onChange={(bins) => change({ bins })}
                testid="tp-bins"
              />
              <div className="tda-tp__wide">
              <Choice
                label={STRINGS.sourceLabel}
                options={[
                  { value: "arrangement" as Source, label: STRINGS.sourceArrangement },
                  { value: "reduction" as Source, label: STRINGS.sourceReduction },
                ]}
                value={settings.source}
                onChange={(source) => change({ source })}
                testid="tp-source"
              />
              <div className="tda-tp__group" role="group" aria-label={STRINGS.anchorsLabel}>
                <span className="tda-tp__control-label">{STRINGS.anchorsLabel}</span>
                <div className="tda-tp__buttons">
                  <button
                    type="button"
                    className="tda-tp__btn"
                    aria-pressed={showAnchors}
                    data-testid="tp-anchors"
                    onClick={() => setShowAnchors(!showAnchors)}
                  >
                    {STRINGS.anchorsButton}
                  </button>
                </div>
              </div>
              </div>
            </div>

            <ul className="tda-tp__legend" aria-label={STRINGS.legendAria}>
              <li>
                <span className="tda-tp__swatch tda-tp__swatch--shade" aria-hidden="true" />
                <span>{STRINGS.legendShade(maxDim)}</span>
              </li>
              <li>
                <span className="tda-tp__swatch tda-tp__swatch--xi0" aria-hidden="true" />
                <span>{STRINGS.legendXi0}</span>
              </li>
              <li>
                <span className="tda-tp__swatch tda-tp__swatch--xi1" aria-hidden="true" />
                <span>{STRINGS.legendXi1}</span>
              </li>
              <li>
                <span className="tda-tp__swatch tda-tp__swatch--xi2" aria-hidden="true">
                  ×
                </span>
                <span>{STRINGS.legendXi2}</span>
              </li>
              <li>
                <span className="tda-tp__swatch tda-tp__swatch--line" aria-hidden="true" />
                <span>{STRINGS.legendLine}</span>
              </li>
              <li>
                <span className={`tda-tp__swatch tda-tp__swatch--bar tda-tp__swatch--h${degree}`} aria-hidden="true" />
                <span>{STRINGS.legendBars}</span>
              </li>
              {showAnchors ? (
                <li>
                  <span className="tda-tp__swatch tda-tp__swatch--anchor" aria-hidden="true">
                    +
                  </span>
                  <span>{STRINGS.legendAnchors}</span>
                </li>
              ) : null}
            </ul>

            {computed && betti && bars ? (
              <div className="tda-tp__summary" data-testid="tp-summary">
                <p className="tda-tp__summary-item" data-testid="tp-presentation">
                  <span className="tda-tp__summary-label">
                    {STRINGS.summaryPresentationLabel(betti.b0.length / 2, betti.b1.length / 2)}
                  </span>
                  <span>{STRINGS.summaryPresentationValue(betti.xs.length, betti.ys.length, computed.settings.bins)}</span>
                </p>
                <p className="tda-tp__summary-item" data-testid="tp-line">
                  <span className="tda-tp__summary-label">{STRINGS.summaryLineLabel}</span>
                  <code>{lineLiteral(line)}</code>
                </p>
                <p className="tda-tp__summary-item" data-testid="tp-dimension">
                  <span className="tda-tp__summary-label">{STRINGS.summaryHandleLabel(line.point[0], line.point[1])}</span>
                  <span>{STRINGS.summaryHandleValue(dimension ?? 0, atZero)}</span>
                </p>
                <p className="tda-tp__summary-item" data-testid="tp-arrangement">
                  <span className="tda-tp__summary-label">{STRINGS.summaryArrangementLabel}</span>
                  <span>{arrangementValue}</span>
                </p>
              </div>
            ) : null}

            {computed && betti && bars ? (
              <div className="tda-tp__tables">
                <details className="tda-tp__data">
                  <summary>{STRINGS.barsTableSummary}</summary>
                  <BarsTable bars={bars} line={line} direction={direction} />
                </details>
                <details className="tda-tp__data">
                  <summary>{STRINGS.bettiTableSummary}</summary>
                  <BettiTable betti={betti} gradeHeader={STRINGS.colGrade} />
                </details>
              </div>
            ) : null}

            <p className="tda-tp__caption">{STRINGS.caption}</p>
          </div>

          <div id={ids.panelRivet} role="tabpanel" aria-labelledby={ids.tabRivet} hidden={tab !== "rivet"}>
            <div className="tda-tp__controls tda-tp__controls--rivet">
              <Choice
                label={STRINGS.presetLabel}
                options={RIVET_PRESETS.map((p) => ({ value: p.id as string, label: p.label }))}
                value={RIVET_PRESETS.find((p) => p.text === rivetText)?.id ?? ""}
                onChange={(id) => {
                  const p = RIVET_PRESETS.find((x) => x.id === id)!;
                  changeRivet(p.text, p.degree);
                }}
                testid="tp-rivet-preset"
              />
              <Choice
                label={STRINGS.degreeLabel}
                options={[
                  { value: 0, label: "H0" },
                  { value: 1, label: "H1" },
                ]}
                value={rivetDegree}
                onChange={(d) => changeRivet(rivetText, d as 0 | 1)}
                testid="tp-rivet-degree"
              />
            </div>
            <div className="tda-tp__panels">
              <div className="tda-tp__panel">
                <label htmlFor={ids.text} className="tda-tp__title">
                  {STRINGS.rivetTextLabel}
                </label>
                <textarea
                  id={ids.text}
                  className="tda-tp__textarea"
                  value={rivetText}
                  spellCheck={false}
                  autoCapitalize="off"
                  autoComplete="off"
                  rows={16}
                  data-testid="tp-rivet-text"
                  onChange={(e) => changeRivet(e.target.value, rivetDegree)}
                />
                {rivet?.parsed ? (
                  <p className="tda-tp__parsed" data-testid="tp-rivet-parsed">
                    {STRINGS.rivetParsed(rivet.parsed)}
                  </p>
                ) : null}
              </div>
              <div className="tda-tp__panel">
                <div className="tda-tp__title-row">
                  <p className="tda-tp__title">{STRINGS.rivetPlaneTitle(rivetOk?.degree ?? rivetDegree)}</p>
                  {rivetOk ? (
                    <span className="tda-tp__readout" data-testid="tp-rivet-betti">
                      {STRINGS.rivetBetti(rivetOk.betti.b0.length / 2, rivetOk.betti.b1.length / 2, rivetOk.betti.b2.length / 2)}
                    </span>
                  ) : null}
                </div>
                <svg
                  viewBox={`0 0 ${W} ${H}`}
                  className="tda-tp__svg"
                  role="img"
                  aria-label={STRINGS.rivetPlaneAria(rivetOk?.degree ?? rivetDegree)}
                  data-testid="tp-rivet-plane"
                >
                  <ModuleLayer
                    view={rivetOk?.view ?? EMPTY_VIEW}
                    betti={rivetOk?.betti ?? null}
                    xLabel={STRINGS.axisX}
                    yLabel={STRINGS.axisY}
                    pending={rivet ? "" : STRINGS.rivetPending}
                  />
                </svg>
                <div aria-live="polite">
                  {rivet && !rivet.ok ? (
                    <p className="tda-tp__refusal" data-testid="tp-rivet-refusal">
                      {STRINGS.rivetRefusal(rivet.name, rivet.message)}
                    </p>
                  ) : null}
                </div>
              </div>
            </div>
            {rivetOk ? (
              <div className="tda-tp__tables">
                <details className="tda-tp__data">
                  <summary>{STRINGS.bettiTableSummary}</summary>
                  <BettiTable betti={rivetOk.betti} gradeHeader={STRINGS.colGradeRivet} />
                </details>
              </div>
            ) : null}
            <p className="tda-tp__caption">{STRINGS.rivetCaption}</p>
          </div>

          <div className="tda-tp__run">
            <button type="button" onClick={() => void compute()} disabled={run.status === "running"}>
              {run.status === "running" ? STRINGS.btnRunning : run.status === "done" ? STRINGS.btnAgain : STRINGS.btnCompute}
            </button>
            <span role="status">
              {tab === "rivet" && rivet
                ? rivet.ok
                  ? STRINGS.statusRivet(rivet.ms)
                  : STRINGS.statusRefused
                : (run.text ?? STRINGS.statusIdle)}
            </span>
          </div>
        </>
      )}
    </figure>
  );
}

export default TwoParameterExample;
