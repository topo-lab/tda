import { useEffect, useMemo, useState } from "react";
import type * as Tda from "@topolab/tda";
import type * as Experimental from "@topolab/tda/experimental";
import { fmt, planarView } from "./live-figure";
import { Choice, DiagramPlot, FigureShell, Legend, Slider, useComputed, useLiveModule } from "./LiveFigure";
import {
  COEFFS,
  DEFAULT_COEFF,
  DIAGRAM_MAX,
  MIN_PERSISTENCE_MAX,
  MIN_PERSISTENCE_STEP,
  RP2_INNER,
  RP2_OUTER,
  TIMING_BATCHES,
  TIMING_CALLS,
  queryPrepared,
  rp2Simplices,
} from "./prepared-complex-example";
import "./prepared-complex-example.css";

/**
 * The figure of the Prepared complexes guide: a filtered six-vertex projective plane prepared once with
 * `prepareComplex`; every change of `coeff` or `minPersistence` queries the handle and, for comparison, calls
 * `persistence` on the plain complex. The handle is disposed when the figure leaves the page.
 */

const GW = 300;
const GH = 260;
const ALL = [...RP2_INNER, ...RP2_OUTER.map((o) => o.at)];
const view = planarView(ALL, GW, GH, 22);
const at = (p: readonly [number, number]) => [view.x(p[0]), view.y(p[1])] as const;

/** The triangles of the disc picture, each as three drawn positions; the last one to enter, 2 4 5, flagged. */
const PICTURE: { pts: (readonly [number, number])[]; last: boolean }[] = [
  ...[1, 2, 3, 4, 5].map((k) => ({ pts: [RP2_INNER[0]!, RP2_INNER[k]!, RP2_INNER[(k % 5) + 1]!].map(at), last: false })),
  ...RP2_OUTER.map((o) => ({
    pts: [RP2_INNER[o.edge[0]]!, RP2_INNER[o.edge[1]]!, o.at].map(at),
    last: [...o.edge, o.vertex].sort().join() === "2,4,5",
  })),
];

/** Milliseconds to three decimals: these calls take a few microseconds. */
const fmtMs3 = (ms: number) => ms.toFixed(3);

type Mods = { tda: typeof Tda; experimental: typeof Experimental };

export function PreparedComplexExample() {
  const live = useLiveModule<Mods>(async () => {
    const [tda, experimental] = await Promise.all([import("@topolab/tda"), import("@topolab/tda/experimental")]);
    await tda.load();
    return { tda, experimental };
  });
  const complex = useMemo(() => (live.mod ? live.mod.tda.flatten(rp2Simplices()) : null), [live.mod]);
  const [prepared, setPrepared] = useState<Experimental.PreparedComplex | null>(null);
  useEffect(() => {
    if (!live.mod || !complex) return;
    const handle = live.mod.experimental.prepareComplex(complex);
    setPrepared(handle);
    return () => {
      handle.dispose();
      setPrepared(null);
    };
  }, [live.mod, complex]);

  const [coeff, setCoeff] = useState<number>(DEFAULT_COEFF);
  const [minPersistence, setMinPersistence] = useState(0);
  const target = useMemo(
    () => (prepared && live.mod && complex ? { tda: live.mod.tda, prepared, complex } : null),
    [prepared, live.mod, complex],
  );
  const out = useComputed(
    target,
    ({ tda, prepared: h, complex: c }) => queryPrepared(tda, h, c, coeff, minPersistence),
    [coeff, minPersistence],
  );
  const res = out?.ok ? out.value : null;
  const essential = (dim: number) => res?.pairs.filter((p) => p.dim === dim && p.death === Infinity).length ?? 0;

  return (
    <FigureShell
      live={live}
      testId="prepared-complex-example"
      fns="prepareComplex, PreparedComplex.persistence"
      runLabel="Prepare the complex"
      status={
        res
          ? `Per call in this browser (median of ${TIMING_BATCHES} batches of ${TIMING_CALLS}): handle query ${fmtMs3(res.preparedMs)} ms, persistence(complex) ${fmtMs3(res.plainMs)} ms.`
          : null
      }
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          The projective plane on six vertices: vertex 0 at the centre, 1 to 5 around it, and opposite points of the
          boundary are the same point. Vertices enter at 0 to 0.5, edges at 1 to 2.4, triangles at 3 to 5.25, the
          last one 2 4 5 (marked). The complex is prepared once; each choice of <code>coeff</code> and{" "}
          <code>minPersistence</code> is one query of the handle, timed beside <code>persistence</code> on the plain
          complex with the same options, each per call over 100 calls. Over GF(2) the last triangle creates an H2 class and one loop persists; over
          an odd prime the last triangle destroys that loop and there is no H2.
        </>
      }
    >
      <div className="tda-lf__columns">
        <div className="tda-lf__panel">
          <p className="tda-lf__title">The complex</p>
          <p className="tda-lf__sub num" data-testid="prepared-handle">
            {prepared ? `size ${prepared.size}, scale '${prepared.scale}'` : "6 vertices, 15 edges, 10 triangles"}
          </p>
          <svg
            viewBox={`0 0 ${GW} ${GH}`}
            className="tda-lf__svg"
            role="img"
            aria-label="The six-vertex projective plane drawn as a disc whose opposite boundary points are identified; the last triangle, 2 4 5, is marked."
          >
            {PICTURE.map((t, i) => (
              <polygon
                key={i}
                points={t.pts.map(([x, y]) => `${x.toFixed(1)},${y.toFixed(1)}`).join(" ")}
                className={t.last ? "tda-lf__tri--mark" : "tda-pc__tri"}
              />
            ))}
            {RP2_INNER.map((p, i) => {
              const [x, y] = at(p);
              return (
                <g key={`v${i}`}>
                  <circle cx={x} cy={y} r={2.8} className="tda-lf__point" />
                  <text
                    x={i === 0 ? x + 7 : x + 11 * p[0]}
                    y={i === 0 ? y - 7 : y - 11 * p[1]}
                    className="tda-lf__tick tda-pc__label"
                    textAnchor="middle"
                    dominantBaseline="central"
                  >
                    {i}
                  </text>
                </g>
              );
            })}
            {RP2_OUTER.map((o, i) => {
              const [x, y] = at(o.at);
              return (
                <g key={`o${i}`}>
                  <circle cx={x} cy={y} r={2.8} className="tda-lf__point tda-lf__point--muted" />
                  <text x={x} y={y + (y > GH / 2 ? 14 : -7)} className="tda-lf__tick" textAnchor="middle">
                    {o.vertex}
                  </text>
                </g>
              );
            })}
          </svg>
        </div>
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">prepared.persistence(opts)</p>
          <p className="tda-lf__sub num">
            GF({coeff}), minPersistence {fmt(minPersistence, 2)}
          </p>
          <DiagramPlot
            pairs={res ? res.pairs : null}
            max={DIAGRAM_MAX}
            ticks={[0, 1.5, 3, 4.5, 6]}
            axis="birth (value)"
            aria={
              res
                ? `Persistence diagram over GF(${coeff}): ${res.counts[0]} H0, ${res.counts[1]} H1 and ${res.counts[2]} H2 pairs.`
                : "Persistence diagram, computed when the figure runs."
            }
            pending="Computed when the figure runs."
          />
          <Legend dims={[0, 1, 2]} />
        </div>
      </div>

      <div className="tda-lf__controls">
        <Choice
          label="coeff"
          options={COEFFS.map((p) => ({ value: p as number, label: String(p) }))}
          value={coeff}
          onChange={setCoeff}
          testId="prepared-coeff"
        />
        <Slider
          label="minPersistence"
          valueText={fmt(minPersistence, 2)}
          testId="prepared-min-persistence"
          min={0}
          max={MIN_PERSISTENCE_MAX}
          step={MIN_PERSISTENCE_STEP}
          value={minPersistence}
          onChange={setMinPersistence}
        />
      </div>

      {res ? (
        <ul className="tda-lf__readout" data-testid="prepared-readout">
          <li>
            <span className="tda-lf__readout-key">pairs: </span>
            H0 {res.counts[0]}, H1 {res.counts[1]} ({essential(1)} essential), H2 {res.counts[2]}
          </li>
          <li>
            <span className="tda-lf__readout-key">same pairs as persistence(complex): </span>
            {res.same ? "yes" : "no"}
          </li>
        </ul>
      ) : null}
    </FigureShell>
  );
}

export default PreparedComplexExample;
