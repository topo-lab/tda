import { useState } from "react";
import {
  BOX_POINTS,
  DEFAULT_GROWTH,
  DEFAULT_STEP_SIZE,
  DIAGRAM_MAX,
  GROWTH_MAX,
  GROWTH_MIN,
  GROWTH_STEP,
  MAX_STEPS,
  STEP_SIZES,
  computeBoxResult,
  cumulative,
  staircasePath,
  labelSteps,
} from "./box-result-example";
import { fmt, fmtMs, linear, longest, type Pair } from "./live-figure";
import { Choice, DiagramPlot, FigureShell, Legend, Slider, useComputed, useLiveModule } from "./LiveFigure";
import "./box-result-example.css";

/**
 * The figure of the box filtration guide's section on the result: `boxFiltration` of the twelve points of the
 * guide's first figure at the reader's `stepSize`, `growth` and `maxSteps`; the edges entered by each step on the
 * grid of multiples of `stepSize`, the result's fields, and the diagram `persistence` computes from it.
 */

const W = 300;
const H = 230;
const PAD = { l: 38, r: 14, t: 24, b: 34 };
const MAX_EDGES = (BOX_POINTS.length * (BOX_POINTS.length - 1)) / 2;

const pairText = (p: Pair) => `(${fmt(p.birth, 2)}, ${fmt(p.death, 2)})`;

function StepChart({
  edgesByStep,
  stepSize,
  maxBirthStep,
}: {
  edgesByStep: number[] | null;
  stepSize: number;
  maxBirthStep: number;
}) {
  const steps = edgesByStep ? edgesByStep.length - 1 : 1;
  const x = linear(0, Math.max(steps, 1), PAD.l, W - PAD.r);
  const y = linear(0, MAX_EDGES, H - PAD.b, PAD.t);
  const labelEvery = labelSteps(steps);
  const total = edgesByStep ? (cumulative(edgesByStep).at(-1) ?? 0) : 0;
  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      className="tda-lf__svg"
      role="img"
      aria-label={
        edgesByStep
          ? `Edges entered by each step: ${total} edges by step ${steps}, the last at step ${maxBirthStep}.`
          : "Edges entered by each step, computed when the figure runs."
      }
    >
      {edgesByStep
        ? edgesByStep.map((_, j) => (
            <line
              key={j}
              x1={x(j)}
              x2={x(j)}
              y1={PAD.t}
              y2={H - PAD.b}
              className="tda-lf__grid"
              data-step={j}
              opacity={j % labelEvery === 0 ? 1 : 0.5}
            />
          ))
        : null}
      {[0, 22, 44, 66].map((c) => (
        <g key={c}>
          <line x1={PAD.l} x2={W - PAD.r} y1={y(c)} y2={y(c)} className="tda-lf__grid" />
          <text x={PAD.l - 6} y={y(c)} className="tda-lf__tick" textAnchor="end" dominantBaseline="middle">
            {c}
          </text>
        </g>
      ))}
      {edgesByStep
        ? edgesByStep.map((_, j) =>
            j % labelEvery === 0 ? (
              <text key={`l${j}`} x={x(j)} y={H - PAD.b + 14} className="tda-lf__tick" textAnchor="middle">
                {fmt(j * stepSize, 2).replace(/\.?0+$/, "")}
              </text>
            ) : null,
          )
        : null}
      {edgesByStep && maxBirthStep > 0 ? (
        <g>
          <line x1={x(maxBirthStep)} x2={x(maxBirthStep)} y1={PAD.t} y2={H - PAD.b} className="tda-lf__cursor" />
          <text
            x={x(maxBirthStep) - 4}
            y={PAD.t - 6}
            className="tda-lf__tick"
            textAnchor={maxBirthStep > steps / 2 ? "end" : "start"}
          >
            maxBirthStep {maxBirthStep}
          </text>
        </g>
      ) : null}
      {edgesByStep ? <path d={staircasePath(edgesByStep, x, y)} className="tda-bx__stair" /> : null}
      <text x={(PAD.l + W - PAD.r) / 2} y={H - 4} className="tda-lf__label" textAnchor="middle">
        j · stepSize (growthRadius)
      </text>
      <text x={PAD.l - 6} y={10} className="tda-lf__label" textAnchor="end">
        edges
      </text>
    </svg>
  );
}

export function BoxResultExample() {
  const live = useLiveModule(async () => {
    const tda = await import("@topolab/tda");
    await tda.load();
    return tda;
  });
  const [stepSize, setStepSize] = useState<number>(DEFAULT_STEP_SIZE);
  const [growth, setGrowth] = useState(DEFAULT_GROWTH);
  const [maxSteps, setMaxSteps] = useState<number>(0);
  const out = useComputed(
    live.mod,
    (tda) => computeBoxResult(tda, stepSize, growth, maxSteps),
    [stepSize, growth, maxSteps],
  );
  const res = out?.ok ? out.value : null;
  const h1 = res ? longest(res.pairs, 1) : [];

  return (
    <FigureShell
      live={live}
      testId="box-result-example"
      fns="boxFiltration, persistence"
      runLabel="Compute the filtration"
      status={res && out?.ok ? `Computed in ${fmtMs(out.ms)} ms: ${res.simplices} simplices.` : null}
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          The twelve points the figure above starts from. The chart counts the edges of the filtration by the step at which they enter,
          one grid line per step, up to <code>numSteps</code>; the dashed line is <code>maxBirthStep</code>, the last
          step at which an edge entered. In the diagram of the filtration every value is a whole number of steps.
          At <code>growth</code> 0 the boxes never grow and no edge enters; a smaller <code>stepSize</code> takes
          more steps and solves more growth subproblems (<code>expansions</code>, 12 per step); a{" "}
          <code>maxSteps</code> below the default stops the growth early, and the classes still present are drawn at
          ∞.
        </>
      }
    >
      <div className="tda-lf__columns">
        <div className="tda-lf__panel">
          <p className="tda-lf__title">Edges entered by step</p>
          <p className="tda-lf__sub num" data-testid="box-result-steps">
            {res ? `numSteps ${res.numSteps}, numEdges ${res.numEdges}` : `${BOX_POINTS.length} points`}
          </p>
          <StepChart
            edgesByStep={res ? res.edgesByStep : null}
            stepSize={res ? res.stepSize : stepSize}
            maxBirthStep={res ? res.maxBirthStep : 0}
          />
        </div>
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">persistence(boxFiltration)</p>
          <p className="tda-lf__sub num">scale: growthRadius</p>
          <DiagramPlot
            pairs={res ? res.pairs : null}
            max={DIAGRAM_MAX}
            ticks={[0, 0.5, 1, 1.5, 2]}
            axis="birth (growthRadius)"
            aria={`Persistence diagram of the box filtration at stepSize ${stepSize} and growth ${fmt(growth, 2)}: ${h1.length} H1 classes.`}
            pending="Computed when the figure runs."
          />
          <Legend dims={[0, 1]} />
        </div>
      </div>

      <div className="tda-lf__controls">
        <Choice
          label="stepSize"
          options={STEP_SIZES.map((s) => ({ value: s as number, label: String(s) }))}
          value={stepSize}
          onChange={setStepSize}
          testId="box-result-step-size"
        />
        <Choice
          label="maxSteps"
          options={MAX_STEPS.map((m) => ({ value: m as number, label: m === 0 ? "default (m)" : String(m) }))}
          value={maxSteps}
          onChange={setMaxSteps}
          testId="box-result-max-steps"
        />
        <Slider
          label="growth"
          valueText={fmt(growth, 2)}
          testId="box-result-growth"
          min={GROWTH_MIN}
          max={GROWTH_MAX}
          step={GROWTH_STEP}
          value={growth}
          onChange={setGrowth}
        />
      </div>

      {res ? (
        <ul className="tda-lf__readout" data-testid="box-result-readout">
          <li>
            <span className="tda-lf__readout-key">numSteps </span>
            {res.numSteps}
            <span className="tda-lf__readout-key">, maxBirthStep </span>
            {res.maxBirthStep}
            <span className="tda-lf__readout-key">, numEdges </span>
            {res.numEdges}
          </li>
          <li>
            <span className="tda-lf__readout-key">diagnostics: expansions </span>
            {res.expansions}
            <span className="tda-lf__readout-key">, descentSteps </span>
            {res.descentSteps}
            <span className="tda-lf__readout-key">, iterationCapHits </span>
            {res.iterationCapHits}
          </li>
          <li data-testid="box-result-h1">
            <span className="tda-lf__readout-key">H1: </span>
            {h1.length === 0 ? "none" : h1.map(pairText).join(", ")}
          </li>
        </ul>
      ) : null}
    </FigureShell>
  );
}

export default BoxResultExample;
