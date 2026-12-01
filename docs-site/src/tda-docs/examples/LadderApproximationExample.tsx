import { useState, type KeyboardEvent } from "react";
import {
  DEFAULT_DIM,
  DEFAULT_KEEP_STEP,
  DEFAULT_N,
  KEEP_STEPS,
  N_MAX,
  N_MIN,
  clampPick,
  computeLadderApproximation,
  courseOf,
  edgeLengths,
  keepEvery,
  nextPick,
  vertexText,
  type LadderApproximationResult,
  type Vertex,
} from "./ladder-approximation-example";
import { fmtMs, linear } from "./live-figure";
import { Choice, FigureShell, Slider, useComputed, useLiveModule } from "./LiveFigure";
import "./ladder-figures.css";

/**
 * The figure of the interval approximation: the Rips thinning ladder CL(n) of sixteen points near a circle, the
 * dimension of H_q at every vertex and the `courseRank` of the course the reader picks on the ladder, and the
 * connected persistence diagram that `connectedPersistenceDiagram` writes from `intervalApproximation`.
 */

export const LADDER_IDLE = "The first run loads @topolab/tda/ladder (about 0.19 MB WebAssembly).";

const LW = 300;
const LH = 200;
const PW = 300;
const PH = 230;
const PAD = { l: 40, r: 14, t: 24, b: 34 };

type Pick = { from: Vertex; to: Vertex | null };

function LadderPanel({
  n,
  dim,
  res,
  pick,
  onPick,
}: {
  n: number;
  dim: number;
  res: LadderApproximationResult | null;
  pick: Pick;
  onPick: (v: Vertex) => void;
}) {
  const lengths = edgeLengths(n);
  const x = (c: number) => (n === 1 ? LW / 2 : linear(1, n, 56, LW - 24)(c));
  const y = (r: number) => (r === 2 ? 62 : 150);
  const R = Math.min(13, (LW - 80) / Math.max(1, n - 1) / 2 - 3);
  const to = pick.to ?? pick.from;
  const picked = (v: Vertex) =>
    (v[0] === pick.from[0] && v[1] === pick.from[1]) || (pick.to !== null && v[0] === to[0] && v[1] === to[1]);
  const vertices: Vertex[] = [];
  for (const r of [2, 1]) for (let c = 1; c <= n; c++) vertices.push([c, r]);
  const key = (v: Vertex) => (e: KeyboardEvent) => {
    if (e.key === "Enter" || e.key === " ") {
      e.preventDefault();
      onPick(v);
    }
  };
  return (
    <svg
      viewBox={`0 0 ${LW} ${LH}`}
      className="tda-lf__svg"
      role="group"
      aria-label={`The ladder CL(${n}): row 2 all sixteen points, row 1 the points kept, at edge lengths ${lengths.join(", ")}. Activate a vertex to pick a course.`}
    >
      <text x={4} y={y(2)} className="tda-lf__label" dominantBaseline="middle">
        row 2
      </text>
      <text x={4} y={y(1)} className="tda-lf__label" dominantBaseline="middle">
        row 1
      </text>
      {lengths.map((l, i) => (
        <text key={`h${i}`} x={x(i + 1)} y={18} className="tda-lf__tick" textAnchor="middle">
          {n <= 6 ? `ℓ ${l}` : l}
        </text>
      ))}
      {lengths.map((_, i) =>
        i + 1 < n ? (
          <g key={`a${i}`}>
            <line x1={x(i + 1) + R + 2} x2={x(i + 2) - R - 2} y1={y(2)} y2={y(2)} className="tda-la__arrow" />
            <line x1={x(i + 1) + R + 2} x2={x(i + 2) - R - 2} y1={y(1)} y2={y(1)} className="tda-la__arrow" />
          </g>
        ) : null,
      )}
      {lengths.map((_, i) => (
        <line key={`u${i}`} x1={x(i + 1)} x2={x(i + 1)} y1={y(1) - R - 2} y2={y(2) + R + 2} className="tda-la__arrow" />
      ))}
      {res ? (
        <line
          x1={x(pick.from[0])}
          y1={y(pick.from[1])}
          x2={x(to[0])}
          y2={y(to[1])}
          className="tda-la__course"
          data-testid="ladder-approximation-course-line"
        />
      ) : null}
      {vertices.map((v) => {
        const d = res ? res.dims[v[1] - 1]![v[0] - 1]! : null;
        return (
          <g
            key={`v${v[0]}-${v[1]}`}
            role="button"
            tabIndex={0}
            className="tda-la__vertex"
            aria-pressed={picked(v)}
            aria-label={`Vertex ${vertexText(v)}${d === null ? "" : `, dimension ${d}`}`}
            data-testid={`ladder-vertex-${v[0]}-${v[1]}`}
            onClick={() => onPick(v)}
            onKeyDown={key(v)}
          >
            <circle cx={x(v[0])} cy={y(v[1])} r={R} className={picked(v) ? "tda-la__dot tda-la__dot--on" : "tda-la__dot"} />
            <text x={x(v[0])} y={y(v[1])} className="tda-la__dim" textAnchor="middle" dominantBaseline="central">
              {d === null ? "" : d}
            </text>
          </g>
        );
      })}
      <text x={LW / 2} y={LH - 6} className="tda-lf__label" textAnchor="middle">
        dimension of H{dim} at each vertex
      </text>
    </svg>
  );
}

function CpdPlot({ n, res }: { n: number; res: LadderApproximationResult | null }) {
  const x = linear(0.5, n + 1, PAD.l, PW - PAD.r);
  const y = linear(1, n + 1, PH - PAD.b, PAD.t);
  const ticks = Array.from({ length: n + 1 }, (_, i) => i + 1);
  const label = (m: number) => (m === 1 ? null : `×${m}`);
  return (
    <svg
      viewBox={`0 0 ${PW} ${PH}`}
      className="tda-lf__svg"
      role="img"
      aria-label={
        res
          ? `Connected persistence diagram on CL(${n}): ${res.upper.length} upper-row points, ${res.lower.length} lower-row points, ${res.couplings.length} couplings.`
          : `Connected persistence diagram on CL(${n}), computed when the figure runs.`
      }
    >
      {ticks.map((t) => (
        <g key={t}>
          <line x1={PAD.l} x2={PW - PAD.r} y1={y(t)} y2={y(t)} className="tda-lf__grid" />
          <line x1={x(t)} x2={x(t)} y1={PAD.t} y2={PH - PAD.b} className="tda-lf__grid" />
          <text x={PAD.l - 6} y={y(t)} className="tda-lf__tick" textAnchor="end" dominantBaseline="middle">
            {t}
          </text>
          <text x={x(t)} y={PH - PAD.b + 14} className="tda-lf__tick" textAnchor="middle">
            {t}
          </text>
        </g>
      ))}
      <line x1={x(1)} y1={y(1)} x2={x(n + 1)} y2={y(n + 1)} className="tda-lf__diag" />
      <line x1={PAD.l} x2={PAD.l} y1={PAD.t} y2={PH - PAD.b} className="tda-lf__grid" />
      {res?.couplings.map((c, i) => (
        <line
          key={`k${i}`}
          x1={x(c.upper.birth) - 4}
          y1={y(c.upper.death)}
          x2={x(c.lower.birth) + 4}
          y2={y(c.lower.death)}
          className={c.multiplicity < 0 ? "tda-la__coupling tda-la__coupling--neg" : "tda-la__coupling"}
        />
      ))}
      {res?.upper.map((p, i) => (
        <g key={`u${i}`}>
          <circle cx={x(p.birth) - 4} cy={y(p.death)} r={4.2} className="tda-lf__dot tda-lf__dot--h1" />
          {label(p.multiplicity) ? (
            <text x={x(p.birth) + 2} y={y(p.death) - 8} className="tda-lf__tick">
              {label(p.multiplicity)}
            </text>
          ) : null}
        </g>
      ))}
      {res?.lower.map((p, i) => (
        <g key={`l${i}`}>
          <circle cx={x(p.birth) + 4} cy={y(p.death)} r={3.4} className="tda-lf__dot tda-lf__dot--h0" />
          {label(p.multiplicity) ? (
            <text x={x(p.birth) + 10} y={y(p.death) + 12} className="tda-lf__tick">
              {label(p.multiplicity)}
            </text>
          ) : null}
        </g>
      ))}
      <text x={(PAD.l + PW - PAD.r) / 2} y={PH - 4} className="tda-lf__label" textAnchor="middle">
        birth (column)
      </text>
      <text x={PAD.l - 6} y={10} className="tda-lf__label" textAnchor="end">
        death
      </text>
    </svg>
  );
}

export function LadderApproximationExample() {
  const live = useLiveModule(async () => {
    const [tda, ladder] = await Promise.all([import("@topolab/tda"), import("@topolab/tda/ladder")]);
    await ladder.load();
    return { tda, ladder };
  });
  const [n, setN] = useState(DEFAULT_N);
  const [step, setStep] = useState<number>(DEFAULT_KEEP_STEP);
  const [dim, setDim] = useState(DEFAULT_DIM);
  const [pick, setPick] = useState<Pick>({ from: [3, 1], to: [4, 2] });
  const shown = clampPick(pick, n);
  const course = courseOf(shown.from, shown.to ?? shown.from);
  const out = useComputed(
    live.mod,
    ({ tda, ladder }) => computeLadderApproximation(tda, ladder, n, step, dim, course),
    [n, step, dim, course.map(vertexText).join(" ")],
  );
  const res = out?.ok ? out.value : null;
  const courseText = course.map(vertexText).join(" → ");

  return (
    <FigureShell
      live={live}
      testId="ladder-approximation-example"
      fns="intervalApproximation, connectedPersistenceDiagram, courseRank"
      runLabel="Compute the approximation"
      idle={LADDER_IDLE}
      status={
        res && out?.ok
          ? `Computed in ${fmtMs(out.ms)} ms: ${res.simplices} simplices, ${res.intervals} intervals of CL(${res.n}).`
          : null
      }
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          Row 2 holds the Rips complexes of sixteen points near a circle at n edge lengths from 0.3 to 1.9, row 1
          those of the points kept. Left: the dimension of H<sub>q</sub> at each vertex, which is{" "}
          <code>courseRank</code> of the one-vertex course; pick a vertex, then one it maps to, for the rank of that
          map. Right: the connected persistence diagram, in columns with exclusive deaths: the points of each row are
          its persistence diagram, and a coupling joins the two parts of a two-row interval of the approximation.
        </>
      }
    >
      <div className="tda-lf__columns">
        <div className="tda-lf__panel">
          <p className="tda-lf__title">Ladder CL({n})</p>
          <p className="tda-lf__sub num" data-testid="ladder-approximation-rank">
            {res ? `courseRank(${courseText}) = ${res.rank}` : `course ${courseText}`}
          </p>
          <LadderPanel n={n} dim={dim} res={res} pick={shown} onPick={(v) => setPick((p) => nextPick(clampPick(p, n), v))} />
        </div>
        <div className="tda-lf__panel">
          <p className="tda-lf__title">Connected persistence diagram</p>
          <p className="tda-lf__sub num">H{dim} over GF(2)</p>
          <CpdPlot n={n} res={res} />
          <ul className="tda-lf__legend">
            <li>
              <span className="tda-lf__swatch tda-lf__swatch--h1" aria-hidden="true" />
              <span>row 2</span>
            </li>
            <li>
              <span className="tda-lf__swatch tda-lf__swatch--h0" aria-hidden="true" />
              <span>row 1</span>
            </li>
            <li>
              <span className="tda-la__swatch-line" aria-hidden="true" />
              <span>coupling</span>
            </li>
          </ul>
        </div>
      </div>

      <div className="tda-lf__controls">
        <Slider
          label="Ladder length n"
          valueText={`CL(${n})`}
          testId="ladder-approximation-n"
          min={N_MIN}
          max={N_MAX}
          step={1}
          value={n}
          onChange={setN}
        />
        <Choice
          label="Row 1 keeps every"
          options={KEEP_STEPS.map((k) => ({ value: k as number, label: `${k}${k === 2 ? "nd" : k === 3 ? "rd" : "th"} point (${keepEvery(k).filter(Boolean).length})` }))}
          value={step}
          onChange={setStep}
          testId="ladder-approximation-keep"
        />
        <Choice
          label="dim"
          options={[
            { value: 0, label: "H0" },
            { value: 1, label: "H1" },
          ]}
          value={dim}
          onChange={setDim}
          testId="ladder-approximation-dim"
        />
      </div>

      {res ? (
        <ul className="tda-lf__readout" data-testid="ladder-approximation-readout">
          <li>
            <span className="tda-lf__readout-key">intervalApproximation: </span>
            {res.intervals} intervals of CL({res.n}), δ non-zero on {res.nonZero}, hasNegative {String(res.hasNegative)}
          </li>
          <li>
            <span className="tda-lf__readout-key">connectedPersistenceDiagram: </span>
            {res.upper.length} upper, {res.lower.length} lower, {res.couplings.length}{" "}
            {res.couplings.length === 1 ? "coupling" : "couplings"}
          </li>
        </ul>
      ) : null}
    </FigureShell>
  );
}

export default LadderApproximationExample;
