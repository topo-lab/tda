import { useState } from "react";
import {
  DEFAULT_EPS,
  DEFAULT_NORMALS,
  EPS_MAX,
  EPS_MIN,
  EPS_STEP,
  NORMALS_CHOICES,
  WN_POINTS,
  computeWingNormals,
  wingPolygon,
  type NormalsChoice,
} from "./wing-normals-example";
import { fmt, fmtMs, planarView } from "./live-figure";
import { Choice, FigureShell, Slider, useComputed, useLiveModule } from "./LiveFigure";
import "./wing-normals-example.css";

/**
 * The figure of the Normals section of the Wing complex guide: the guide figure's twenty-four points, the wings
 * `wings` returns for the chosen normals (estimated from k neighbours, or the curve's outward normals supplied), and
 * the complex `wingComplex` builds with the same normals at the reader's `maxEpsilon`. Normals that point into the
 * curve are marked.
 */

const GW = 340;
const GH = 230;
const view = planarView(WN_POINTS, GW, GH, 16, 0.3);
const P = WN_POINTS.map(([x, y]) => [view.x(x), view.y(y)] as const);
const TICK = 0.22;

export function WingNormalsExample() {
  const live = useLiveModule(async () => {
    const tda = await import("@topolab/tda");
    await tda.load();
    return tda;
  });
  const [normals, setNormals] = useState<NormalsChoice>(DEFAULT_NORMALS);
  const [eps, setEps] = useState(DEFAULT_EPS);
  const out = useComputed(live.mod, (tda) => computeWingNormals(tda, normals, eps), [normals, eps]);
  const res = out?.ok ? out.value : null;
  const inward = new Set(res?.inward ?? []);
  const label = NORMALS_CHOICES.find((c) => c.value === normals)!.label;

  return (
    <FigureShell
      live={live}
      testId="wing-normals-example"
      fns="wingComplex, wings"
      runLabel="Compute the complex"
      status={
        res && out?.ok
          ? `Computed in ${fmtMs(out.ms)} ms: ${res.cells[1]?.length ?? 0} edges, ${res.cells[2]?.length ?? 0} triangles.`
          : null
      }
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          The twenty-four points of the figure above (<code>q</code> = 1/3, <code>θ</code> = 60°), each with
          its normal and its wing at scale ε, and <code>wingComplex</code> with <code>maxEpsilon</code> ε. The
          normals are estimated from k neighbours, or the curve&apos;s outward normals are supplied. Estimated
          normals turn into the curve where it is concave: at points 5, 6 and 7 for k = 4 and 6, at point 6
          for k = 10 (marked). The wings and the complex change with them: the loop is filled at ε = 1.190
          with k = 6, at 0.953 with the outward normals.
        </>
      }
    >
      <div className="tda-lf__columns tda-wn__columns">
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">
            normals: {label}, ε = {fmt(eps, 2)}
          </p>
          <p className="tda-lf__sub num" data-testid="wing-normals-counts">
            {res
              ? `${res.cells[1]?.length ?? 0} edges, ${res.cells[2]?.length ?? 0} triangles; ${res.loops} open ${res.loops === 1 ? "loop" : "loops"}`
              : `${WN_POINTS.length} points`}
          </p>
          <svg
            viewBox={`0 0 ${GW} ${GH}`}
            className="tda-lf__svg"
            role="img"
            aria-label={`Twenty-four points on a bean-shaped curve with their wings at scale ${fmt(eps, 2)} and the wing complex, normals ${label}.`}
          >
            <defs>
              <clipPath id="tda-wn-clip">
                <rect x={4} y={4} width={GW - 8} height={GH - 8} rx={2} />
              </clipPath>
            </defs>
            <rect x={4} y={4} width={GW - 8} height={GH - 8} rx={2} className="tda-lf__frame" />
            <g clipPath="url(#tda-wn-clip)">
              {res?.wings.map((w, i) => (
                <polygon
                  key={`w${i}`}
                  points={wingPolygon(i, w.outline, eps)
                    .map(([x, y]) => `${view.x(x).toFixed(1)},${view.y(y).toFixed(1)}`)
                    .join(" ")}
                  className="tda-lf__shape tda-wn__wing"
                />
              ))}
            </g>
            {res?.cells[2]?.map((c, i) => (
              <polygon
                key={`t${i}`}
                points={c.vertices.map((v) => `${P[v]![0].toFixed(1)},${P[v]![1].toFixed(1)}`).join(" ")}
                className="tda-lf__tri tda-wn__tri"
              />
            ))}
            {res?.cells[1]?.map((c, i) => (
              <line
                key={`e${i}`}
                x1={P[c.vertices[0]!]![0]}
                y1={P[c.vertices[0]!]![1]}
                x2={P[c.vertices[1]!]![0]}
                y2={P[c.vertices[1]!]![1]}
                className="tda-lf__edge tda-wn__edge"
              />
            ))}
            {res?.wings.map((w, i) => (
              <line
                key={`n${i}`}
                x1={P[i]![0]}
                y1={P[i]![1]}
                x2={P[i]![0] + w.normal[0] * TICK * view.k}
                y2={P[i]![1] - w.normal[1] * TICK * view.k}
                className={inward.has(i) ? "tda-wn__normal tda-wn__normal--in" : "tda-wn__normal"}
              />
            ))}
            {P.map(([x, y], i) => (
              <circle
                key={`p${i}`}
                cx={x}
                cy={y}
                r={inward.has(i) ? 3.6 : 2.6}
                className={inward.has(i) ? "tda-wn__point--in" : "tda-lf__point"}
              />
            ))}
          </svg>
        </div>

        <div className="tda-lf__panel">
          <div className="tda-lf__controls tda-wn__controls">
            <Choice
              label="normals"
              options={NORMALS_CHOICES}
              value={normals}
              onChange={setNormals}
              testId="wing-normals-choice"
            />
            <Slider
              label="maxEpsilon ε"
              valueText={fmt(eps, 2)}
              testId="wing-normals-eps"
              min={EPS_MIN}
              max={EPS_MAX}
              step={EPS_STEP}
              value={eps}
              onChange={setEps}
            />
          </div>

          {res ? (
            <ul className="tda-lf__readout" data-testid="wing-normals-readout">
              <li>
                <span className="tda-lf__readout-key">normals into the curve: </span>
                {res.inward.length === 0
                  ? "none"
                  : `${res.inward.length === 1 ? "point" : "points"} ${res.inward.join(", ")}`}
              </li>
              <li>
                <span className="tda-lf__readout-key">normalSource: </span>
                {[...new Set(res.wings.map((w) => w.source))].join(", ")}
              </li>
            </ul>
          ) : null}
        </div>
      </div>
    </FigureShell>
  );
}

export default WingNormalsExample;
