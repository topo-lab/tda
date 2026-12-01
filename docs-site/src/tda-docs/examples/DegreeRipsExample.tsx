import { useState } from "react";
import {
  DEFAULT_DEGREE,
  DEFAULT_K,
  DEFAULT_R,
  DEGREES,
  DR_POINTS,
  K_MAX,
  K_MIN,
  PLANE,
  R_MAX,
  R_MIN,
  R_STEP,
  complexAt,
  computeDegreeRips,
} from "./degree-rips-example";
import { fmt, fmtMs, linear, planarView } from "./live-figure";
import { Choice, FigureShell, Slider, useComputed, useLiveModule } from "./LiveFigure";
import { dimensionAt, gradeGroups, heatRects } from "./two-parameter-example";
import "./two-parameter-figures.css";

/**
 * The figure of the degree-Rips section: twenty points (a circle and four outliers), the module
 * `degreeRipsPresentation` computes in the degree chosen, its Hilbert function and bigraded Betti numbers from
 * `bigradedBetti` over the plane (−k, r), and at the point the reader picks the complex the module is the
 * homology of: the Rips complex at scale r on the points with at least k other points within r.
 */

const GW = 300;
const GH = 260;
const cloud = planarView(DR_POINTS, GW, GH, 14, 0.05);
const P = DR_POINTS.map(([x, y]) => [cloud.x(x), cloud.y(y)] as const);

const PW = 300;
const PH = 260;
const PAD = { l: 40, r: 12, t: 22, b: 36 };
/** Grades inside the part of the plane drawn (the module reaches k = 19 and r = 1.96). */
const inPlane = (g: { x: number; y: number }) => g.x >= PLANE.x0 && g.x <= PLANE.x1 && g.y <= PLANE.y1;
const minusK = (k: number) => (k === 0 ? "0" : `−${k}`);
const sx = linear(PLANE.x0, PLANE.x1, PAD.l, PW - PAD.r);
const sy = linear(PLANE.y0, PLANE.y1, PH - PAD.b, PAD.t);
const X_TICKS = [-8, -6, -4, -2, 0];
const Y_TICKS = [0, 0.5, 1, 1.5, 2];

export function DegreeRipsExample() {
  const live = useLiveModule(async () => {
    const tda = await import("@topolab/tda");
    await tda.load();
    return tda;
  });
  const [degree, setDegree] = useState<number>(DEFAULT_DEGREE);
  const [k, setK] = useState(DEFAULT_K);
  const [r, setR] = useState(DEFAULT_R);
  const out = useComputed(live.mod, (tda) => computeDegreeRips(tda, degree), [degree]);
  const res = out?.ok ? out.value : null;
  const at = complexAt(DR_POINTS, k, r);
  const kept = at.active.filter(Boolean).length;
  const dim = res ? dimensionAt(res.betti.xs, res.betti.ys, res.betti.hilbert, -k, r) : null;
  const shades = res ? heatRects(res.betti.xs, res.betti.ys, res.betti.hilbert, PLANE) : [];
  const top = shades.length ? shades[shades.length - 1]!.value : 1;
  const hue = degree === 0 ? "var(--h0)" : "var(--h1)";

  return (
    <FigureShell
      live={live}
      testId="degree-rips-example"
      fns="degreeRipsPresentation, bigradedBetti"
      runLabel="Compute the module"
      status={
        res && out?.ok
          ? `Computed in ${fmtMs(out.ms)} ms: H${degree}, ${res.generators} generators and ${res.relations} relations.`
          : null
      }
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          Sixteen points near a circle and four outliers. At (−k, r) the complex is the Rips complex at scale r on the
          points with at least k other points within r; the plane shows the dimension of its homology everywhere,
          from the module <code>degreeRipsPresentation</code> computes, and the grades of the generators, relations
          and relations among relations. Along k = 0 (the right edge) the module is the Rips module, and the four
          outliers are components of their own; at k = 1 they are left out until r reaches their nearest neighbour.
        </>
      }
    >
      <div className="tda-lf__columns">
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">The complex at (−k, r)</p>
          <p className="tda-lf__sub num" data-testid="degree-rips-complex">
            {kept} of {DR_POINTS.length} points, {at.edges.length} edges
          </p>
          <svg
            viewBox={`0 0 ${GW} ${GH}`}
            className="tda-lf__svg"
            role="img"
            aria-label={`Twenty points; solid: the ${kept} points with at least ${k} others within ${fmt(r, 2)}, and the ${at.edges.length} edges among them no longer than ${fmt(r, 2)}.`}
          >
            <rect x={4} y={4} width={GW - 8} height={GH - 8} rx={2} className="tda-lf__frame" />
            {at.edges.map(([i, j]) => (
              <line key={`${i}-${j}`} x1={P[i]![0]} y1={P[i]![1]} x2={P[j]![0]} y2={P[j]![1]} className="tda-lf__edge" />
            ))}
            {P.map(([x, y], i) => (
              <circle
                key={i}
                cx={x}
                cy={y}
                r={at.active[i] ? 3 : 2.4}
                className={at.active[i] ? "tda-lf__point" : "tda-lf__point tda-lf__point--muted"}
              />
            ))}
          </svg>
        </div>
        <div className="tda-lf__panel">
          <p className="tda-lf__title">Dimension of H{degree} over the plane</p>
          <p className="tda-lf__sub num" data-testid="degree-rips-dimension">
            {dim === null ? "Computed when the figure runs." : `${dim} at (${minusK(k)}, ${fmt(r, 2)})`}
          </p>
          <svg
            viewBox={`0 0 ${PW} ${PH}`}
            className="tda-lf__svg"
            role="img"
            aria-label={`The plane of minus the degree k and the scale r. Shading: the dimension of H${degree}; dots: generators; squares: relations; crosses: relations among relations. The point (${minusK(k)}, ${fmt(r, 2)}) is marked.`}
          >
            {shades.map((s) => (
              <path
                key={s.value}
                d={s.rects
                  .map(([x0, y0, x1, y1]) => `M${sx(x0)},${sy(y0)}H${sx(x1)}V${sy(y1)}H${sx(x0)}Z`)
                  .join("")}
                style={{ fill: hue, fillOpacity: 0.08 + (0.5 * s.value) / top }}
              />
            ))}
            {X_TICKS.map((v) => (
              <text key={`x${v}`} x={sx(v)} y={PH - PAD.b + 14} className="tda-lf__tick" textAnchor="middle">
                {v === 0 ? "0" : `−${-v}`}
              </text>
            ))}
            {Y_TICKS.map((v) => (
              <text key={`y${v}`} x={PAD.l - 6} y={sy(v)} className="tda-lf__tick" textAnchor="end" dominantBaseline="middle">
                {v}
              </text>
            ))}
            <rect
              x={PAD.l}
              y={PAD.t}
              width={PW - PAD.l - PAD.r}
              height={PH - PAD.t - PAD.b}
              className="tda-lf__frame"
            />
            {res
              ? gradeGroups(res.betti.b0).filter(inPlane).map((g) => (
                  <circle key={`g${g.x},${g.y}`} cx={sx(g.x)} cy={sy(g.y)} r={2.2} className="tda-2p__xi0" />
                ))
              : null}
            {res
              ? gradeGroups(res.betti.b1).filter(inPlane).map((g) => (
                  <rect key={`r${g.x},${g.y}`} x={sx(g.x) - 2.2} y={sy(g.y) - 2.2} width={4.4} height={4.4} className="tda-2p__xi1" />
                ))
              : null}
            {res
              ? gradeGroups(res.betti.b2).filter(inPlane).map((g) => (
                  <path
                    key={`x${g.x},${g.y}`}
                    d={`M${sx(g.x) - 2.6},${sy(g.y) - 2.6}l5.2,5.2M${sx(g.x) - 2.6},${sy(g.y) + 2.6}l5.2,-5.2`}
                    className="tda-2p__xi2"
                  />
                ))
              : null}
            <line x1={sx(-k)} x2={sx(-k)} y1={PAD.t} y2={PH - PAD.b} className="tda-lf__cursor" />
            <line x1={PAD.l} x2={PW - PAD.r} y1={sy(r)} y2={sy(r)} className="tda-lf__cursor" />
            <circle cx={sx(-k)} cy={sy(r)} r={4} className="tda-2p__mark" />
            <text x={(PAD.l + PW - PAD.r) / 2} y={PH - 4} className="tda-lf__label" textAnchor="middle">
              −k (minus the degree)
            </text>
            <text x={PAD.l} y={PAD.t - 8} className="tda-lf__label">
              r
            </text>
          </svg>
          <ul className="tda-lf__legend">
            <li>
              <svg width="10" height="10" aria-hidden="true">
                <circle cx="5" cy="5" r="2.6" className="tda-2p__xi0" />
              </svg>
              ξ₀ generators
            </li>
            <li>
              <svg width="10" height="10" aria-hidden="true">
                <rect x="2.4" y="2.4" width="5.2" height="5.2" className="tda-2p__xi1" />
              </svg>
              ξ₁ relations
            </li>
            <li>
              <svg width="10" height="10" aria-hidden="true">
                <path d="M2,2l6,6M2,8l6,-6" className="tda-2p__xi2" />
              </svg>
              ξ₂
            </li>
          </ul>
        </div>
      </div>

      <div className="tda-lf__controls">
        <div className="tda-2p__wide">
          <Choice
          label="Homology degree"
          options={DEGREES.map((d) => ({ value: d as number, label: `H${d}` }))}
          value={degree}
          onChange={setDegree}
          testId="degree-rips-degree"
        />
        </div>
        <Slider
          label="k (other points within r)"
          valueText={String(k)}
          testId="degree-rips-k"
          min={K_MIN}
          max={K_MAX}
          step={1}
          value={k}
          onChange={setK}
        />
        <Slider
          label="r"
          valueText={fmt(r, 2)}
          testId="degree-rips-r"
          min={R_MIN}
          max={R_MAX}
          step={R_STEP}
          value={r}
          onChange={setR}
        />
      </div>
    </FigureShell>
  );
}

export default DegreeRipsExample;
