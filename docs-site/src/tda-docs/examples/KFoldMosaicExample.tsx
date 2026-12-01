import { useEffect, useState, type MouseEvent } from "react";
import {
  DEFAULT_K,
  DEFAULT_T,
  KFOLD_POINTS,
  K_CHOICES,
  OUTLIER_INDEX,
  T_MAX,
  T_MIN,
  T_STEP,
  computeKFoldMosaic,
  countsText,
  defaultVertex,
  nearestVertex,
} from "./k-fold-mosaic-example";
import { fmt, fmtMs, planarView } from "./live-figure";
import { Choice, FigureShell, Slider, useComputed, useLiveModule } from "./LiveFigure";
import "./k-fold-mosaic-example.css";

/**
 * The figure of the k-fold cover guide's note on vertex ids: the complex `kFoldCoverComplex` builds at the reader's
 * k and `maxSquaredRadius`, each of its vertices drawn at the mean of the k input points it stands for
 * (`mosaicVertices`), and the k points of one vertex, chosen by a click, marked.
 */

const GW = 320;
const GH = 300;
const view = planarView(
  KFOLD_POINTS.map((p) => [p[0], p[1]]),
  GW,
  GH,
  14,
  0.08,
);
const sx = (x: number) => view.x(x);
const sy = (y: number) => view.y(y);

export function KFoldMosaicExample() {
  const live = useLiveModule(async () => {
    const tda = await import("@topolab/tda");
    await tda.load();
    return tda;
  });
  const [k, setK] = useState<number>(DEFAULT_K);
  const [t, setT] = useState(DEFAULT_T);
  const [picked, setPicked] = useState<number | null>(null);
  const out = useComputed(live.mod, (tda) => computeKFoldMosaic(tda, k, t), [k, t]);
  const res = out?.ok ? out.value : null;

  // A new k renumbers the vertices: point to the default vertex again.
  useEffect(() => setPicked(null), [k]);
  const present = new Set((res?.cells[0] ?? []).map((c) => c.vertices[0]!));
  const selected = res ? (picked !== null && present.has(picked) ? picked : defaultVertex(res)) : null;
  const subset = res && selected !== null ? res.mosaicVertices[selected]! : [];

  const onClick = (e: MouseEvent<SVGSVGElement>) => {
    if (!res) return;
    const svg = e.currentTarget;
    const box = svg.getBoundingClientRect();
    const px = ((e.clientX - box.left) / box.width) * GW;
    const py = ((e.clientY - box.top) / box.height) * GH;
    const wx = (px - view.x(0)) / view.k;
    const wy = (view.y(0) - py) / view.k;
    const v = nearestVertex(res, wx, wy);
    if (v !== null) setPicked(v);
  };

  const pos = (v: number) => res!.positions[v]!;

  return (
    <FigureShell
      live={live}
      testId="k-fold-mosaic-example"
      fns="kFoldCoverComplex"
      runLabel="Compute the complex"
      status={
        res && out?.ok
          ? `Computed in ${fmtMs(out.ms)} ms: ${res.mosaicVertices.length} mosaic vertices, ${res.octahedra} octahedra split.`
          : null
      }
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          The nineteen points of the figure above (grey), seen from above. The complex is{" "}
          <code>kFoldCoverComplex(points, {"{ k, maxSquaredRadius }"})</code>; each of its vertices stands for
          k input points, <code>mosaicVertices[i]</code>, and is drawn at their mean. Edges and shaded
          triangles are the complex&apos;s; its tetrahedra are counted, not drawn. A vertex whose set holds
          the interior point is marked first; click another to mark the k points it stands for. At k = 1 the
          vertices are the points themselves.
        </>
      }
    >
      <div className="tda-lf__columns">
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">
            k = {k}, maxSquaredRadius = {fmt(t, 2)}
          </p>
          <p className="tda-lf__sub num" data-testid="k-fold-mosaic-counts">
            {res ? countsText(res.counts) : `${KFOLD_POINTS.length} points`}
          </p>
          <svg
            viewBox={`0 0 ${GW} ${GH}`}
            className="tda-lf__svg tda-km__svg"
            role="img"
            aria-label={`The ${k}-fold cover complex at squared radius ${fmt(t, 2)}, its vertices drawn at the means of the ${k} points each stands for.`}
            onClick={onClick}
          >
            <rect x={4} y={4} width={GW - 8} height={GH - 8} rx={2} className="tda-lf__frame" />
            {KFOLD_POINTS.map((p, i) => (
              <circle
                key={`x${i}`}
                cx={sx(p[0])}
                cy={sy(p[1])}
                r={i === OUTLIER_INDEX ? 3 : 2.4}
                className="tda-lf__point--muted"
              />
            ))}
            {res?.cells[2]?.map((c, i) => (
              <polygon
                key={`t${i}`}
                points={c.vertices
                  .map((v) => `${sx(pos(v)[0]).toFixed(1)},${sy(pos(v)[1]).toFixed(1)}`)
                  .join(" ")}
                className="tda-lf__tri tda-km__tri"
              />
            ))}
            {res?.cells[1]?.map((c, i) => {
              const [a, b] = [pos(c.vertices[0]!), pos(c.vertices[1]!)];
              return (
                <line
                  key={`e${i}`}
                  x1={sx(a[0])}
                  y1={sy(a[1])}
                  x2={sx(b[0])}
                  y2={sy(b[1])}
                  className="tda-km__edge"
                />
              );
            })}
            {selected !== null
              ? subset.map((i) => (
                  <line
                    key={`s${i}`}
                    x1={sx(pos(selected)[0])}
                    y1={sy(pos(selected)[1])}
                    x2={sx(KFOLD_POINTS[i]![0])}
                    y2={sy(KFOLD_POINTS[i]![1])}
                    className="tda-km__link"
                  />
                ))
              : null}
            {[...present].map((v) => (
              <circle key={`v${v}`} cx={sx(pos(v)[0])} cy={sy(pos(v)[1])} r={2.6} className="tda-lf__point" />
            ))}
            {subset.map((i) => (
              <circle
                key={`m${i}`}
                cx={sx(KFOLD_POINTS[i]![0])}
                cy={sy(KFOLD_POINTS[i]![1])}
                r={4.2}
                className="tda-km__member"
              />
            ))}
            {selected !== null ? (
              <circle
                cx={sx(pos(selected)[0])}
                cy={sy(pos(selected)[1])}
                r={5.5}
                className="tda-km__selected"
              />
            ) : null}
          </svg>
        </div>
        <div className="tda-lf__panel">
          <div className="tda-lf__controls tda-km__controls">
            <Choice
              label="k"
              options={K_CHOICES.map((v) => ({ value: v as number, label: String(v) }))}
              value={k}
              onChange={setK}
              testId="k-fold-mosaic-k"
            />
            <Slider
              label="maxSquaredRadius"
              valueText={`${fmt(t, 2)} (radius ${fmt(Math.sqrt(t), 2)})`}
              testId="k-fold-mosaic-t"
              min={T_MIN}
              max={T_MAX}
              step={T_STEP}
              value={t}
              onChange={setT}
            />
          </div>
          {res ? (
            <ul className="tda-lf__readout" data-testid="k-fold-mosaic-readout">
              <li>
                <span className="tda-lf__readout-key">mosaicVertices.length: </span>
                {res.mosaicVertices.length}
              </li>
              <li>
                <span className="tda-lf__readout-key">in the complex at {fmt(t, 2)}: </span>
                {countsText(res.counts)}
              </li>
              <li data-testid="k-fold-mosaic-vertex">
                <span className="tda-lf__readout-key">marked vertex: </span>
                {selected === null
                  ? "none (no vertex at this radius)"
                  : `${selected}, mosaicVertices[${selected}] = [${subset.join(", ")}]`}
              </li>
              <li>
                <span className="tda-lf__readout-key">diagnostics.octahedra: </span>
                {res.octahedra}
              </li>
            </ul>
          ) : null}
        </div>
      </div>
    </FigureShell>
  );
}

export default KFoldMosaicExample;
