import { useState } from "react";
import {
  AXES_CHOICES,
  DEFAULT_AXES,
  DEFAULT_MIN_PERSISTENCE,
  DEFAULT_RADIUS,
  DIAGRAM_MAX,
  EC_POINTS,
  MIN_PERSISTENCE_CHOICES,
  RADIUS_MAX,
  RADIUS_MIN,
  RADIUS_STEP,
  computeEllipsoidCech,
  edgeTriangleText,
} from "./ellipsoid-cech-example";
import { fmt, fmtMs, longest, planarView } from "./live-figure";
import { Choice, DiagramPlot, FigureShell, Legend, Slider, useComputed, useLiveModule } from "./LiveFigure";
import "./ellipsoid-cech-example.css";

/**
 * The figure of the "Čech (a nerve)" section of the Ellipsoid complexes guide: the guide's twelve points and their
 * ellipses at radius r, the nerve `ellipsoidCechComplex` at r drawn over the flag complex `ellipsoidRipsComplex` at
 * edge length 2r, the flag complex's triangles that the nerve lacks marked, and the diagram of
 * `ellipsoidCechPersistence`.
 */

const GW = 320;
const GH = 220;
const view = planarView(EC_POINTS, GW, GH, 12, 0.55);
const P = EC_POINTS.map(([x, y]) => [view.x(x), view.y(y)] as const);
const poly = (vs: number[]) => vs.map((v) => `${P[v]![0].toFixed(1)},${P[v]![1].toFixed(1)}`).join(" ");

export function EllipsoidCechExample() {
  const live = useLiveModule(async () => {
    const tda = await import("@topolab/tda");
    await tda.load();
    return tda;
  });
  const [radius, setRadius] = useState(DEFAULT_RADIUS);
  const [axes, setAxes] = useState<number>(DEFAULT_AXES);
  const [minPersistence, setMinPersistence] = useState<number>(DEFAULT_MIN_PERSISTENCE);
  const out = useComputed(live.mod, (tda) => computeEllipsoidCech(tda, radius, axes, minPersistence), [
    radius,
    axes,
    minPersistence,
  ]);
  const res = out?.ok ? out.value : null;
  const h1 = res ? longest(res.pairs, 1) : [];
  const marked = new Set(res?.flagOnly[0]?.vertices ?? []);
  const loopsText = (n: number) => (n === 0 ? "no open loop" : n === 1 ? "1 open loop" : `${n} open loops`);

  return (
    <FigureShell
      live={live}
      testId="ellipsoid-cech-example"
      fns="ellipsoidCechComplex, ellipsoidRipsComplex, ellipsoidCechPersistence"
      runLabel="Compute the complexes"
      status={
        res && out?.ok
          ? `Computed in ${fmtMs(out.ms)} ms: nerve ${edgeTriangleText(res.nerve)}, flag complex ${edgeTriangleText(res.flag)}.`
          : null
      }
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          The guide&apos;s twelve points (<code>neighbors</code> 4) and their ellipses at radius r. Edges and
          shaded triangles: the nerve, <code>ellipsoidCechComplex</code> with <code>maxRadius</code> r; it has
          the same edges as the flag complex, <code>ellipsoidRipsComplex</code> with{" "}
          <code>maxEdgeLength</code> 2r. Dashed: the flag complex&apos;s triangles that the nerve lacks, whose
          three ellipses meet in pairs but share no point; the ellipses of the first are drawn more opaque. At{" "}
          <code>axes</code> 2, from r = 1.84 the flag complex fills the loop with such a triangle, the nerve
          only at 2.11. The diagram is <code>ellipsoidCechPersistence</code> with <code>maxRadius</code> 3; at{" "}
          <code>minPersistence</code> 0 it holds 49 short H1 bars by the diagonal, which 0.01 leaves out.
        </>
      }
    >
      <div className="tda-lf__columns">
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">Ellipses at r = {fmt(radius, 2)}</p>
          <p className="tda-lf__sub num" data-testid="ellipsoid-cech-shown">
            {res
              ? `nerve: ${edgeTriangleText(res.nerve)}; ${res.flagOnly.length} more triangles in the flag complex`
              : `${EC_POINTS.length} points`}
          </p>
          <svg
            viewBox={`0 0 ${GW} ${GH}`}
            className="tda-lf__svg"
            role="img"
            aria-label={`Twelve points on an ellipse with their ellipses at radius ${fmt(radius, 2)}, the ellipsoidal Čech complex, and the triangles only the flag complex has.`}
          >
            <defs>
              <clipPath id="tda-ec-clip">
                <rect x={4} y={4} width={GW - 8} height={GH - 8} rx={2} />
              </clipPath>
            </defs>
            <rect x={4} y={4} width={GW - 8} height={GH - 8} rx={2} className="tda-lf__frame" />
            <g clipPath="url(#tda-ec-clip)">
              {res?.ellipses.map((e, i) => (
                <ellipse
                  key={`el${i}`}
                  cx={view.x(e.center[0])}
                  cy={view.y(e.center[1])}
                  rx={radius * e.semiAxes[0] * view.k}
                  ry={radius * e.semiAxes[1] * view.k}
                  transform={`rotate(${((-e.angle * 180) / Math.PI).toFixed(2)} ${view.x(e.center[0]).toFixed(2)} ${view.y(e.center[1]).toFixed(2)})`}
                  className={marked.has(i) ? "tda-ec__ellipse tda-ec__ellipse--mark" : "tda-ec__ellipse"}
                />
              ))}
            </g>
            {res?.nerve[2]?.map((c, i) => (
              <polygon key={`t${i}`} points={poly(c.vertices)} className="tda-lf__tri tda-ec__tri" />
            ))}
            {res?.nerve[1]?.map((c, i) => (
              <line
                key={`e${i}`}
                x1={P[c.vertices[0]!]![0]}
                y1={P[c.vertices[0]!]![1]}
                x2={P[c.vertices[1]!]![0]}
                y2={P[c.vertices[1]!]![1]}
                className="tda-lf__edge"
              />
            ))}
            {res?.flagOnly.map((c, i) => (
              <polygon key={`m${i}`} points={poly(c.vertices)} className="tda-lf__tri--mark tda-ec__mark" />
            ))}
            {P.map(([x, y], i) => (
              <circle key={`p${i}`} cx={x} cy={y} r={2.8} className="tda-lf__point" />
            ))}
          </svg>
        </div>
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">ellipsoidCechPersistence</p>
          <p className="tda-lf__sub num">scale: radius; shaded: present at r</p>
          <DiagramPlot
            pairs={res ? res.pairs : null}
            max={DIAGRAM_MAX}
            ticks={[0, 1, 2, 3]}
            at={radius}
            axis="birth (radius)"
            aria={`Persistence diagram of the ellipsoidal Čech complex with ${h1.length} H1 pairs.`}
            pending="Computed when the figure runs."
          />
          <Legend dims={[0, 1]} />
        </div>
      </div>

      <div className="tda-lf__controls">
        <Slider
          label="Radius r"
          valueText={`${fmt(radius, 2)} (edge length ${fmt(2 * radius, 2)})`}
          testId="ellipsoid-cech-radius"
          min={RADIUS_MIN}
          max={RADIUS_MAX}
          step={RADIUS_STEP}
          value={radius}
          onChange={setRadius}
        />
        <Choice
          label="axes"
          options={AXES_CHOICES.map((a) => ({ value: a as number, label: String(a) }))}
          value={axes}
          onChange={setAxes}
          testId="ellipsoid-cech-axes"
        />
        <Choice
          label="minPersistence"
          options={MIN_PERSISTENCE_CHOICES.map((m) => ({ value: m as number, label: String(m) }))}
          value={minPersistence}
          onChange={setMinPersistence}
          testId="ellipsoid-cech-min-persistence"
        />
      </div>

      {res ? (
        <ul className="tda-lf__readout" data-testid="ellipsoid-cech-readout">
          <li>
            <span className="tda-lf__readout-key">ellipsoidCechComplex at r: </span>
            {edgeTriangleText(res.nerve)}, {loopsText(res.loops.nerve)}
          </li>
          <li>
            <span className="tda-lf__readout-key">ellipsoidRipsComplex at 2r: </span>
            {edgeTriangleText(res.flag)}, {loopsText(res.loops.flag)}
          </li>
          <li data-testid="ellipsoid-cech-h1">
            <span className="tda-lf__readout-key">ellipsoidCechPersistence H1: </span>
            {h1.length} {h1.length === 1 ? "pair" : "pairs"}
            {h1[0] ? `, longest (${fmt(h1[0].birth)}, ${fmt(h1[0].death)})` : ""}
          </li>
        </ul>
      ) : null}
    </FigureShell>
  );
}

export default EllipsoidCechExample;
