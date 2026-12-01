import { useState } from "react";
import { LADDER_IDLE } from "./LadderApproximationExample";
import { CATALOGUE_NS, DEFAULT_CATALOGUE_N, computeCatalogue, totalDim } from "./ladder-catalogue-example";
import { fmtMs } from "./live-figure";
import { Choice, FigureShell, useComputed, useLiveModule } from "./LiveFigure";
import "./ladder-figures.css";

/**
 * The figure of the catalogues: the indecomposables of CL(n) that `clnCatalogue(n)` lists, each drawn by its
 * dimension vector, and the one the reader picks beside its extension by zero in CL(4) from `cl4Catalogue()`.
 */

const C = 16;

/** A dimension vector on CL(n) as 2 × n cells, row 2 on top: empty for 0, shaded for 1, solid with "2" for 2. */
function DimLadder({ dims, label, size = C }: { dims: number[][]; label: string; size?: number }) {
  const n = dims[0]!.length;
  return (
    <svg
      viewBox={`0 0 ${n * size + 2} ${2 * size + 2}`}
      role="img"
      aria-label={label}
      className={size === C ? undefined : "tda-lf__svg"}
      style={{ maxWidth: `${n * (size === C ? 1.4 : 2.25)}rem` }}
    >
      {[2, 1].map((row, j) =>
        dims[row - 1]!.map((d, c) => (
          <g key={`${row}-${c}`}>
            <rect
              x={1 + c * size + 1.5}
              y={1 + j * size + 1.5}
              width={size - 3}
              height={size - 3}
              rx={2}
              className={`tda-la__cell tda-la__cell--${Math.min(d, 2)}`}
            />
            {d >= 2 ? (
              <text
                x={1 + c * size + size / 2}
                y={1 + j * size + size / 2}
                className="tda-la__cell-text"
                textAnchor="middle"
                dominantBaseline="central"
              >
                {d}
              </text>
            ) : null}
          </g>
        )),
      )}
    </svg>
  );
}

const dimsText = (dims: number[][]) => `${dims[1]!.join("")}/${dims[0]!.join("")}`;

export function LadderCatalogueExample() {
  const live = useLiveModule(async () => {
    const ladder = await import("@topolab/tda/ladder");
    await ladder.load();
    return ladder;
  });
  const [n, setN] = useState<number>(DEFAULT_CATALOGUE_N);
  const [picked, setPicked] = useState<Record<number, number>>({ 1: 0, 2: 8, 3: 27, 4: 55 });
  const out = useComputed(live.mod, (ladder) => computeCatalogue(ladder, n), [n]);
  const res = out?.ok ? out.value : null;
  const index = Math.min(picked[n] ?? 0, (res?.items.length ?? 1) - 1);
  const item = res ? res.items[index]! : null;

  return (
    <FigureShell
      live={live}
      testId="ladder-catalogue-example"
      fns="clnCatalogue, cl4Catalogue"
      runLabel="List the indecomposables"
      idle={LADDER_IDLE}
      status={
        res && out?.ok
          ? `Computed in ${fmtMs(out.ms)} ms: ${res.items.length} indecomposables of CL(${res.n}).`
          : null
      }
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          Each indecomposable of CL(n) drawn by its dimension vector, row 2 above row 1: an empty cell is 0, a shaded
          one 1, a solid one the number it shows. Names in red are the non-intervals. The one picked is drawn
          beside its extension by zero in CL(4), which leaves the first 4 − n columns at 0; <code>decomposeCL4</code>{" "}
          decomposes a ladder shorter than 4 through this embedding.
        </>
      }
    >
      <div className="tda-lf__columns">
        <div className="tda-lf__panel">
          <p className="tda-lf__title">On CL({n})</p>
          <p className="tda-lf__sub num" data-testid="ladder-catalogue-name">
            {item ? `${item.name} (dimension ${totalDim(item.dims)})` : "computed when the figure runs"}
          </p>
          {item ? <DimLadder dims={item.dims} size={28} label={`${item.name}: dimensions ${dimsText(item.dims)}`} /> : null}
        </div>
        <div className="tda-lf__panel">
          <p className="tda-lf__title">Extension by zero on CL(4)</p>
          <p className="tda-lf__sub num" data-testid="ladder-catalogue-cl4">
            {item ? `${item.cl4Name}, cl4Catalogue index ${item.cl4Index}` : " "}
          </p>
          {item ? (
            <DimLadder dims={item.cl4Dims} size={28} label={`${item.cl4Name}: dimensions ${dimsText(item.cl4Dims)}`} />
          ) : null}
        </div>
      </div>

      <div className="tda-lf__controls">
        <Choice
          label="Ladder length"
          options={CATALOGUE_NS.map((k) => ({ value: k as number, label: `CL(${k})` }))}
          value={n}
          onChange={setN}
          testId="ladder-catalogue-n"
        />
      </div>

      {res ? (
        <>
          <ul className="tda-lf__readout" data-testid="ladder-catalogue-readout">
            <li>
              <span className="tda-lf__readout-key">clnCatalogue({res.n}): </span>
              {res.items.length} indecomposables, {res.intervals} intervals, {res.nonIntervals} non-intervals
            </li>
            <li>
              <span className="tda-lf__readout-key">cl4Catalogue(): </span>
              {res.cl4Indecomposables} indecomposables, {res.cl4Courses} courses
            </li>
          </ul>
          <div className="tda-la__catalogue" style={{ marginTop: "0.75rem" }}>
            <ul className="tda-la__grid" data-testid="ladder-catalogue-grid">
              {res.items.map((x, i) => (
                <li key={x.name}>
                  <button
                    type="button"
                    className={x.isInterval ? "tda-la__item" : "tda-la__item tda-la__item--n"}
                    aria-pressed={i === index}
                    onClick={() => setPicked((p) => ({ ...p, [n]: i }))}
                  >
                    <DimLadder dims={x.dims} label={`dimensions ${dimsText(x.dims)}`} />
                    <span>{x.name}</span>
                  </button>
                </li>
              ))}
            </ul>
          </div>
        </>
      ) : null}
    </FigureShell>
  );
}

export default LadderCatalogueExample;
