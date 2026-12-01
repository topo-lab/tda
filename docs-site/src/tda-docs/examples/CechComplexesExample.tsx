import { useState } from "react";
import {
  BUILDERS,
  CC_POINTS,
  DEFAULT_RADIUS,
  DEFAULT_SIMPLEX_DIM,
  DIAGRAM_MAX,
  RADIUS_MAX,
  RADIUS_MIN,
  RADIUS_STEP,
  SIMPLEX_DIMS,
  computeCechComplexes,
  countsText,
  total,
  type Builder,
} from "./cech-complexes-example";
import { fmt, fmtMs, longest, planarView, type Pair } from "./live-figure";
import { Choice, DiagramPlot, FigureShell, Legend, Slider, useComputed, useLiveModule } from "./LiveFigure";

/**
 * The figure of the Čech and Delaunay–Čech section: twelve points near a circle, the complex `cechComplex` or
 * `delaunayCechComplex` builds at the reader's `maxRadius` and `maxSimplexDim`, the simplex counts of both, and
 * the diagram `persistence` computes from the complex shown.
 */

const GW = 300;
const GH = 260;
const view = planarView(CC_POINTS, GW, GH, 14, 0.15);
const P = CC_POINTS.map(([x, y]) => [view.x(x), view.y(y)] as const);

const pairText = (p: Pair) => `(${fmt(p.birth)}, ${fmt(p.death)})`;

export function CechComplexesExample() {
  const live = useLiveModule(async () => {
    const tda = await import("@topolab/tda");
    await tda.load();
    return tda;
  });
  const [builder, setBuilder] = useState<Builder>("cech");
  const [radius, setRadius] = useState(DEFAULT_RADIUS);
  const [simplexDim, setSimplexDim] = useState<number>(DEFAULT_SIMPLEX_DIM);
  const out = useComputed(
    live.mod,
    (tda) => computeCechComplexes(tda, builder, radius, simplexDim),
    [builder, radius, simplexDim],
  );
  const res = out?.ok ? out.value : null;
  const name = builder === "cech" ? "cechComplex" : "delaunayCechComplex";
  const h1 = res ? longest(res.pairs, 1) : [];

  return (
    <FigureShell
      live={live}
      testId="cech-complexes-example"
      fns="cechComplex, delaunayCechComplex, persistence"
      runLabel="Compute the complexes"
      status={
        res && out?.ok
          ? `Computed in ${fmtMs(out.ms)} ms: ${total(res.counts.cech)} simplices in cechComplex, ${total(res.counts.delaunayCech)} in delaunayCechComplex.`
          : null
      }
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          Twelve points near a circle and their balls of radius <code>maxRadius</code>. Both complexes are computed
          with the options below; the one chosen is drawn, and <code>persistence</code> computes its diagram (a class
          that persists past <code>maxRadius</code> is drawn at ∞). As the radius grows, <code>cechComplex</code> takes
          every set of points that fits in a ball, up to 66 edges and 220 triangles; <code>delaunayCechComplex</code>{" "}
          stops at the 21 edges and 10 triangles of one triangulation, with the same H1 pairs. With{" "}
          <code>maxSimplexDim</code> 1 no triangle fills a cycle.
        </>
      }
    >
      <div className="tda-lf__columns">
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">{name}</p>
          <p className="tda-lf__sub num" data-testid="cech-complexes-shown">
            {res ? countsText(res.counts[builder]) : `${CC_POINTS.length} points`}
          </p>
          <svg
            viewBox={`0 0 ${GW} ${GH}`}
            className="tda-lf__svg"
            role="img"
            aria-label={`Twelve points near a circle with balls of radius ${fmt(radius, 2)} and the ${name} at that radius.`}
          >
            <defs>
              <clipPath id="tda-cc-clip">
                <rect x={4} y={4} width={GW - 8} height={GH - 8} rx={2} />
              </clipPath>
            </defs>
            <rect x={4} y={4} width={GW - 8} height={GH - 8} rx={2} className="tda-lf__frame" />
            <g clipPath="url(#tda-cc-clip)">
              {P.map(([x, y], i) => (
                <circle key={`b${i}`} cx={x} cy={y} r={radius * view.k} className="tda-lf__shape" />
              ))}
            </g>
            {res?.cells[2]?.map((c, i) => (
              <polygon
                key={`t${i}`}
                points={c.vertices.map((v) => `${P[v]![0].toFixed(1)},${P[v]![1].toFixed(1)}`).join(" ")}
                className="tda-lf__tri"
              />
            ))}
            {res?.cells[1]?.map((c, i) => (
              <line
                key={`e${i}`}
                x1={P[c.vertices[0]!]![0]}
                y1={P[c.vertices[0]!]![1]}
                x2={P[c.vertices[1]!]![0]}
                y2={P[c.vertices[1]!]![1]}
                className="tda-lf__edge"
              />
            ))}
            {P.map(([x, y], i) => (
              <circle key={`p${i}`} cx={x} cy={y} r={2.8} className="tda-lf__point" />
            ))}
          </svg>
        </div>
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">persistence({name})</p>
          <p className="tda-lf__sub num">scale: radius</p>
          <DiagramPlot
            pairs={res ? res.pairs : null}
            max={DIAGRAM_MAX}
            ticks={[0, 0.3, 0.6, 0.9, 1.2]}
            axis="birth (radius)"
            aria={`Persistence diagram of the ${name} at maxRadius ${fmt(radius, 2)}: ${h1.length} H1 classes.`}
            pending="Computed when the figure runs."
          />
          <Legend dims={[0, 1]} />
        </div>
      </div>

      <div className="tda-lf__controls">
        <Choice label="Complex drawn" options={BUILDERS} value={builder} onChange={setBuilder} testId="cech-complexes-builder" />
        <Choice
          label="maxSimplexDim"
          options={SIMPLEX_DIMS.map((d) => ({ value: d as number, label: String(d) }))}
          value={simplexDim}
          onChange={setSimplexDim}
          testId="cech-complexes-dim"
        />
        <Slider
          label="maxRadius"
          valueText={fmt(radius, 2)}
          testId="cech-complexes-radius"
          min={RADIUS_MIN}
          max={RADIUS_MAX}
          step={RADIUS_STEP}
          value={radius}
          onChange={setRadius}
        />
      </div>

      {res ? (
        <ul className="tda-lf__readout" data-testid="cech-complexes-readout">
          <li>
            <span className="tda-lf__readout-key">cechComplex: </span>
            {countsText(res.counts.cech)} ({total(res.counts.cech)} simplices)
          </li>
          <li>
            <span className="tda-lf__readout-key">delaunayCechComplex: </span>
            {countsText(res.counts.delaunayCech)} ({total(res.counts.delaunayCech)} simplices)
          </li>
          <li data-testid="cech-complexes-h1">
            <span className="tda-lf__readout-key">H1 of {name}: </span>
            {h1.length === 0 ? "none" : h1.slice(0, 3).map(pairText).join(", ") + (h1.length > 3 ? ` and ${h1.length - 3} more` : "")}
          </li>
        </ul>
      ) : null}
    </FigureShell>
  );
}

export default CechComplexesExample;
