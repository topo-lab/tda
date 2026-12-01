import { useState } from "react";
import {
  DEFAULT_FIRST,
  DEFAULT_SECOND,
  FORMS,
  GRADE_MAX,
  PLANE,
  computeTriangleModule,
  gradesText,
  inputText,
  sameModule,
  type Form,
  type Grade,
} from "./bifiltration-firep-example";
import { fmtMs, linear } from "./live-figure";
import { Choice, FigureShell, Slider, useComputed, useLiveModule } from "./LiveFigure";
import { gradeGroups, heatRects } from "./two-parameter-example";
import "./two-parameter-figures.css";

/**
 * The figure of the "Any bifiltered complex" section: a triangle's boundary present from (0, 0) and filled in at
 * two grades the reader sets, given to `bifiltrationPresentation` as a bifiltered complex or to
 * `firepPresentation` as a FIRep. Left: the argument as passed. Right: the Hilbert function of H1 and the
 * bigraded Betti numbers from `bigradedBetti`. Both forms are computed; the readout says whether they agree.
 */

const PW = 300;
const PH = 260;
const PAD = { l: 34, r: 12, t: 22, b: 34 };
const sx = linear(PLANE.x0, PLANE.x1, PAD.l, PW - PAD.r);
const sy = linear(PLANE.y0, PLANE.y1, PH - PAD.b, PAD.t);
const TICKS = Array.from({ length: GRADE_MAX + 2 }, (_, i) => i);

export function BifiltrationFirepExample() {
  const live = useLiveModule(async () => {
    const tda = await import("@topolab/tda");
    await tda.load();
    return tda;
  });
  const [form, setForm] = useState<Form>("bifiltration");
  const [first, setFirst] = useState<Grade>(DEFAULT_FIRST);
  const [second, setSecond] = useState<Grade>(DEFAULT_SECOND);
  const out = useComputed(
    live.mod,
    (tda) => {
      const other: Form = form === "bifiltration" ? "firep" : "bifiltration";
      const shown = computeTriangleModule(tda, form, first, second);
      return { shown, same: sameModule(shown, computeTriangleModule(tda, other, first, second)) };
    },
    [form, first[0], first[1], second[0], second[1]],
  );
  const res = out?.ok ? out.value : null;
  const betti = res?.shown.betti ?? null;
  const shades = betti ? heatRects(betti.xs, betti.ys, betti.hilbert, PLANE) : [];
  const fn = form === "bifiltration" ? "bifiltrationPresentation" : "firepPresentation";

  const slider = (label: string, value: number, set: (v: number) => void, testId: string) => (
    <Slider label={label} valueText={String(value)} testId={testId} min={0} max={GRADE_MAX} step={1} value={value} onChange={set} />
  );

  return (
    <FigureShell
      live={live}
      testId="bifiltration-firep-example"
      fns="bifiltrationPresentation, firepPresentation, bigradedBetti"
      runLabel="Compute the module"
      status={res && out?.ok ? `Both forms computed in ${fmtMs(out.ms)} ms.` : null}
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          A triangle&apos;s boundary, three vertices and three edges at (0, 0), and the triangle filled in from two
          grades: given to <code>bifiltrationPresentation</code> as a bifiltered complex whose triangle has two grades
          (<code>gradeOffsets</code>), or to <code>firepPresentation</code> as a FIRep with one generator of C2 per
          grade. H1 is 1 where the boundary is present and neither filling is, 0 elsewhere. With the two grades
          incomparable the loop has two relations, at the grades, and one relation among them, at their join; when
          one grade is below the other, the other adds nothing.
        </>
      }
    >
      <div className="tda-lf__columns">
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">{fn}(…)</p>
          <pre className="tda-2p__input" data-testid="bifiltration-firep-input">
            {inputText(form, first, second).join("\n")}
          </pre>
        </div>
        <div className="tda-lf__panel">
          <p className="tda-lf__title">Dimension of H1 over the plane</p>
          <svg
            viewBox={`0 0 ${PW} ${PH}`}
            className="tda-lf__svg"
            role="img"
            aria-label={`H1 of the triangle filled in at (${first.join(", ")}) and (${second.join(", ")}): shaded where its dimension is 1. Dots: generators; squares: relations; crosses: relations among relations.`}
          >
            {TICKS.map((v) => (
              <g key={v}>
                <line x1={sx(v)} x2={sx(v)} y1={PAD.t} y2={PH - PAD.b} className="tda-lf__grid" />
                <line x1={PAD.l} x2={PW - PAD.r} y1={sy(v)} y2={sy(v)} className="tda-lf__grid" />
                <text x={sx(v)} y={PH - PAD.b + 14} className="tda-lf__tick" textAnchor="middle">
                  {v}
                </text>
                <text x={PAD.l - 6} y={sy(v)} className="tda-lf__tick" textAnchor="end" dominantBaseline="middle">
                  {v}
                </text>
              </g>
            ))}
            {shades.map((s) => (
              <path
                key={s.value}
                d={s.rects.map(([x0, y0, x1, y1]) => `M${sx(x0)},${sy(y0)}H${sx(x1)}V${sy(y1)}H${sx(x0)}Z`).join("")}
                style={{ fill: "var(--h1)", fillOpacity: 0.22 }}
              />
            ))}
            <rect x={PAD.l} y={PAD.t} width={PW - PAD.l - PAD.r} height={PH - PAD.t - PAD.b} className="tda-lf__frame" />
            {betti
              ? gradeGroups(betti.b0).map((g) => <circle key={`g${g.x},${g.y}`} cx={sx(g.x)} cy={sy(g.y)} r={3.4} className="tda-2p__xi0" />)
              : null}
            {betti
              ? gradeGroups(betti.b1).map((g) => (
                  <rect key={`r${g.x},${g.y}`} x={sx(g.x) - 3.4} y={sy(g.y) - 3.4} width={6.8} height={6.8} className="tda-2p__xi1" />
                ))
              : null}
            {betti
              ? gradeGroups(betti.b2).map((g) => (
                  <path
                    key={`x${g.x},${g.y}`}
                    d={`M${sx(g.x) - 3.6},${sy(g.y) - 3.6}l7.2,7.2M${sx(g.x) - 3.6},${sy(g.y) + 3.6}l7.2,-7.2`}
                    className="tda-2p__xi2"
                  />
                ))
              : null}
            {[first, second].map((g, i) => (
              <circle key={`m${i}`} cx={sx(g[0])} cy={sy(g[1])} r={6.5} className="tda-2p__mark" />
            ))}
            {[first, second].map((g, i) => (
              <text key={i} x={sx(g[0]) + 6} y={sy(g[1]) - 6 - (i === 1 && g[0] === first[0] && g[1] === first[1] ? 11 : 0)} className="tda-2p__grade-label">
                {`filling ${i + 1}`}
              </text>
            ))}
            <text x={(PAD.l + PW - PAD.r) / 2} y={PH - 4} className="tda-lf__label" textAnchor="middle">
              x
            </text>
            <text x={PAD.l} y={PAD.t - 8} className="tda-lf__label">
              y
            </text>
          </svg>
        </div>
      </div>

      <div className="tda-lf__controls">
        <div className="tda-2p__wide">
          <Choice label="Input form" options={FORMS} value={form} onChange={setForm} testId="bifiltration-firep-form" />
        </div>
        {slider("Filling 1: x", first[0], (v) => setFirst([v, first[1]]), "bifiltration-firep-x1")}
        {slider("Filling 1: y", first[1], (v) => setFirst([first[0], v]), "bifiltration-firep-y1")}
        {slider("Filling 2: x", second[0], (v) => setSecond([v, second[1]]), "bifiltration-firep-x2")}
        {slider("Filling 2: y", second[1], (v) => setSecond([second[0], v]), "bifiltration-firep-y2")}
      </div>

      {res && betti ? (
        <ul className="tda-lf__readout" data-testid="bifiltration-firep-readout">
          <li>
            <span className="tda-lf__readout-key">ξ₀ generators: </span>
            {gradesText(betti.b0)}
          </li>
          <li>
            <span className="tda-lf__readout-key">ξ₁ relations: </span>
            {gradesText(betti.b1)}
          </li>
          <li>
            <span className="tda-lf__readout-key">ξ₂ relations among relations: </span>
            {gradesText(betti.b2)}
          </li>
          <li data-testid="bifiltration-firep-same">
            <span className="tda-lf__readout-key">The other form: </span>
            {res.same ? "the same Betti numbers and Hilbert function" : "a different module"}
          </li>
        </ul>
      ) : null}
    </FigureShell>
  );
}

export default BifiltrationFirepExample;
