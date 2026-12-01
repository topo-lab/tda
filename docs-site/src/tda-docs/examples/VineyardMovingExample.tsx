import { useState } from "react";
import {
  BUILDERS,
  DEFAULT_STRETCH,
  DIAGRAM_MAX,
  MV_POINTS,
  STRETCH_MAX,
  STRETCH_MIN,
  STRETCH_STEP,
  computeMovingVineyard,
  stretched,
  type Builder,
  type Vine,
} from "./vineyard-moving-example";
import { fmt, fmtMs, linear, planarView } from "./live-figure";
import { Choice, FigureShell, Legend, Slider, useComputed, useLiveModule } from "./LiveFigure";
import "./vineyard-moving-example.css";

/**
 * The figure of the vineyards guide's section on moving points: eight points near a circle stretched horizontally,
 * the vineyard of the motion from `ripsVineyard(clouds)` or from `vineyard(complex, frames)` on `ripsComplex` of
 * the first cloud with each simplex's longest edge in the second as the frame, and its H0 and H1 vines in the
 * persistence diagram.
 */

const GW = 300;
const GH = 140;
const VIEW = planarView(
  [
    [-STRETCH_MAX, -1],
    [STRETCH_MAX, 1],
  ],
  GW,
  GH,
  14,
  0.1,
);

const DW = 300;
const DH = 230;
const PAD = { l: 40, r: 14, t: 24, b: 34 };

const vineText = (v: Vine) =>
  `(${fmt(v.births[0]!)}, ${fmt(v.deaths[0]!)}) → (${fmt(v.births.at(-1)!)}, ${fmt(v.deaths.at(-1)!)})`;

function VinePlot({ vines, aria }: { vines: Vine[] | null; aria: string }) {
  const inf = DIAGRAM_MAX * 1.13;
  const x = linear(0, DIAGRAM_MAX, PAD.l, DW - PAD.r);
  const y = linear(0, inf, DH - PAD.b, PAD.t);
  const px = (b: number) => x(Math.min(b, DIAGRAM_MAX));
  const py = (d: number) => y(d === Infinity ? inf : Math.min(d, DIAGRAM_MAX));
  const ticks = [0, 1, 2, 3];
  return (
    <svg viewBox={`0 0 ${DW} ${DH}`} className="tda-lf__svg" role="img" aria-label={aria}>
      {ticks.map((v) => (
        <g key={v}>
          <line x1={PAD.l} x2={DW - PAD.r} y1={y(v)} y2={y(v)} className="tda-lf__grid" />
          <line x1={x(v)} x2={x(v)} y1={PAD.t} y2={DH - PAD.b} className="tda-lf__grid" />
          <text x={PAD.l - 6} y={y(v)} className="tda-lf__tick" textAnchor="end" dominantBaseline="middle">
            {v}
          </text>
          <text x={x(v)} y={DH - PAD.b + 14} className="tda-lf__tick" textAnchor="middle">
            {v}
          </text>
        </g>
      ))}
      <line x1={PAD.l} x2={DW - PAD.r} y1={y(inf)} y2={y(inf)} className="tda-lf__grid" />
      <text x={PAD.l - 6} y={y(inf)} className="tda-lf__tick tda-lf__inf" textAnchor="end" dominantBaseline="middle">
        ∞
      </text>
      <line x1={x(0)} y1={y(0)} x2={x(DIAGRAM_MAX)} y2={y(DIAGRAM_MAX)} className="tda-lf__diag" />
      {vines === null ? (
        <text x={(PAD.l + DW - PAD.r) / 2} y={(PAD.t + DH - PAD.b) / 2} className="tda-lf__label" textAnchor="middle">
          Computed when the figure runs.
        </text>
      ) : null}
      {(vines ?? []).map((v, i) => (
        <g key={i} className={`tda-mv__vine tda-mv__vine--h${v.dim}`} data-dim={v.dim}>
          <polyline
            points={v.births.map((b, k) => `${px(b).toFixed(1)},${py(v.deaths[k]!).toFixed(1)}`).join(" ")}
            className="tda-mv__path"
          />
          <circle cx={px(v.births[0]!)} cy={py(v.deaths[0]!)} r={3} className="tda-mv__start" />
          <circle cx={px(v.births.at(-1)!)} cy={py(v.deaths.at(-1)!)} r={v.dim === 0 ? 3.2 : 4.2} className="tda-mv__end" />
        </g>
      ))}
      <text x={(PAD.l + DW - PAD.r) / 2} y={DH - 4} className="tda-lf__label" textAnchor="middle">
        birth (edge length)
      </text>
      <text x={PAD.l - 6} y={10} className="tda-lf__label" textAnchor="end">
        death
      </text>
    </svg>
  );
}

export function VineyardMovingExample() {
  const live = useLiveModule(async () => {
    const tda = await import("@topolab/tda");
    await tda.load();
    return tda;
  });
  const [builder, setBuilder] = useState<Builder>("rips");
  const [stretch, setStretch] = useState(DEFAULT_STRETCH);
  const out = useComputed(live.mod, (tda) => computeMovingVineyard(tda, builder, stretch), [builder, stretch]);
  const res = out?.ok ? out.value : null;
  const second = stretched(stretch);
  const h1 = res ? res.vines.filter((v) => v.dim === 1) : [];
  const name = builder === "rips" ? "ripsVineyard" : "vineyard";

  return (
    <FigureShell
      live={live}
      testId="vineyard-moving-example"
      fns="ripsVineyard, vineyard, ripsComplex"
      runLabel="Compute the vineyard"
      status={
        res && out?.ok
          ? `Computed in ${fmtMs(out.ms)} ms: ${res.simplices} simplices, ${res.transpositions} transpositions.`
          : null
      }
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          Eight points near a circle (dots) move to the same points stretched horizontally (circles); between the
          two clouds every simplex&apos;s value moves on a straight line. Each class traces a vine from time 0 (open
          circle) to time 1 (dot). <code>ripsVineyard(clouds)</code> builds one complex for both clouds;{" "}
          <code>vineyard(complex, frames)</code> takes <code>ripsComplex</code> of the first cloud and, as its one
          frame, each simplex&apos;s longest edge in the second: their H0 and H1 vines are the same, and{" "}
          <code>vineyard</code> also returns the H2 classes of the 2-skeleton, not drawn. From a stretch of 1.8 the
          stretched cloud has a second loop: its vine starts on the diagonal at time 0 and leaves it.
        </>
      }
    >
      <div className="tda-lf__columns">
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">clouds[0] → clouds[1]</p>
          <p className="tda-lf__sub num">{`${MV_POINTS.length} points, x × ${fmt(stretch, 1)}`}</p>
          <svg
            viewBox={`0 0 ${GW} ${GH}`}
            className="tda-lf__svg"
            role="img"
            aria-label={`Eight points near a circle and the same points with x stretched by ${fmt(stretch, 1)}.`}
          >
            <rect x={4} y={4} width={GW - 8} height={GH - 8} rx={2} className="tda-lf__frame" />
            {MV_POINTS.map(([x0, y0], i) => (
              <line
                key={`m${i}`}
                x1={VIEW.x(x0)}
                y1={VIEW.y(y0)}
                x2={VIEW.x(second[i]![0])}
                y2={VIEW.y(second[i]![1])}
                className="tda-mv__move"
              />
            ))}
            {second.map(([x1, y1], i) => (
              <circle key={`b${i}`} cx={VIEW.x(x1)} cy={VIEW.y(y1)} r={3.4} className="tda-mv__later" />
            ))}
            {MV_POINTS.map(([x0, y0], i) => (
              <circle key={`a${i}`} cx={VIEW.x(x0)} cy={VIEW.y(y0)} r={2.8} className="tda-lf__point" />
            ))}
          </svg>
        </div>
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">{name}</p>
          <p className="tda-lf__sub num">scale: edgeLength</p>
          <VinePlot
            vines={res ? res.vines : null}
            aria={
              res
                ? `Vines of the ${name}: ${res.vines.length - h1.length} in H0 and ${h1.length} in H1, from time 0 to time 1.`
                : "The vines, computed when the figure runs."
            }
          />
          <Legend dims={[0, 1]} />
        </div>
      </div>

      <div className="tda-lf__controls">
        <Choice label="Computed by" options={BUILDERS} value={builder} onChange={setBuilder} testId="vineyard-moving-builder" />
        <Slider
          label="Stretch of x"
          valueText={`× ${fmt(stretch, 1)}`}
          testId="vineyard-moving-stretch"
          min={STRETCH_MIN}
          max={STRETCH_MAX}
          step={STRETCH_STEP}
          value={stretch}
          onChange={setStretch}
        />
      </div>

      {res ? (
        <ul className="tda-lf__readout" data-testid="vineyard-moving-readout">
          <li>
            <span className="tda-lf__readout-key">{name}: </span>
            {res.vines.length - h1.length} H0 and {h1.length} H1 vines
            {res.higher > 0 ? `, ${res.higher} H2 vines not drawn` : ""}; {res.transpositions} transpositions,{" "}
            {res.switches} switches
          </li>
          <li data-testid="vineyard-moving-h1">
            <span className="tda-lf__readout-key">H1, time 0 → 1: </span>
            {h1.length === 0 ? "none" : h1.map(vineText).join("; ")}
          </li>
        </ul>
      ) : null}
    </FigureShell>
  );
}

export default VineyardMovingExample;
