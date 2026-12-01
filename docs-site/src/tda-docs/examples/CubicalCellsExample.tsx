import { useState } from "react";
import {
  LEVELS,
  PRESETS,
  PRESET_OPTIONS,
  byValue,
  cellText,
  computeCubicalCells,
  cycled,
  extent,
  span,
  type Image,
  type PlacedCell,
  type Preset,
} from "./cubical-cells-example";
import { fmtMs } from "./live-figure";
import { Choice, FigureShell, useComputed, useLiveModule } from "./LiveFigure";
import "./cubical-cells-example.css";

/**
 * The figure of the cubical guide's section on the cells: a small image of values 0 to 3, which the reader edits
 * pixel by pixel, and every cell `cubicalComplex` returns for it, drawn at its bitmap position and shaded by its
 * value: vertices and edges take the smallest value of the pixels containing them.
 */

const PAD = 4;

export function CubicalCellsExample() {
  const live = useLiveModule(async () => {
    const tda = await import("@topolab/tda");
    await tda.load();
    return tda;
  });
  const [preset, setPreset] = useState<Preset>("ring");
  const [image, setImage] = useState<Image>(PRESETS.ring);
  const [hoverAt, setHover] = useState<[number, number] | null>(null);
  const out = useComputed(live.mod, (tda) => computeCubicalCells(tda, image), [image]);
  const res = out?.ok ? out.value : null;
  // The cell under the pointer, looked up in the current result so that an edit shows its new value.
  const hover: PlacedCell | null = (hoverAt && res?.cells.find((x) => x.r === hoverAt[0] && x.c === hoverAt[1])) || null;

  const [rows, cols] = image.shape;
  const w = extent(cols) + 2 * PAD;
  const h = extent(rows) + 2 * PAD;

  const choose = (p: Preset) => {
    setPreset(p);
    setImage(PRESETS[p]);
    setHover(null);
  };

  return (
    <FigureShell
      live={live}
      testId="cubical-cells-example"
      fns="cubicalComplex"
      runLabel="Compute the cells"
      status={
        res && out?.ok
          ? `Computed in ${fmtMs(out.ms)} ms: ${res.cells.length} cells on ${2 * rows + 1} × ${2 * cols + 1} bitmap positions.`
          : null
      }
      error={out && !out.ok ? out.error : null}
      caption={
        <>
          Every cell of the T-construction at its bitmap position: pixels as the large squares, edges as the bars
          between them, vertices as the small squares at the corners. Each cell is shaded by its value, the smallest
          value of the pixels containing it, so a vertex or edge on the border of a pixel at 0 enters at 0. Click a
          pixel to raise its value by one (3 goes back to 0); the complex is computed again. Cells are listed in the
          order (value, dimension, bitmap position).
        </>
      }
    >
      <div className="tda-cc">
        <div className="tda-lf__panel">
          <p className="tda-lf__title tda-lf__title--fn">cubicalComplex</p>
          <p className="tda-lf__sub num" data-testid="cubical-cells-counts">
            {res
              ? `${res.counts[0]} vertices, ${res.counts[1]} edges, ${res.counts[2]} squares`
              : `${rows} × ${cols} pixels`}
          </p>
          <svg
            viewBox={`0 0 ${w} ${h}`}
            className="tda-lf__svg tda-cc__svg"
            style={{ maxWidth: `${Math.round(w * 1.45)}px` }}
            role="group"
            aria-label={`A ${rows} by ${cols} image and the cells of its cubical complex, shaded by value. Each pixel is a button that raises its value.`}
            onMouseLeave={() => setHover(null)}
          >
            {res
              ? res.cells.map((cell) => {
                  const [x, cw] = span(cell.c);
                  const [y, ch] = span(cell.r);
                  return (
                    <rect
                      key={cell.order}
                      x={PAD + x}
                      y={PAD + y}
                      width={cw}
                      height={ch}
                      className={`tda-cc__cell tda-cc__v${Math.max(0, Math.min(LEVELS - 1, cell.value))}`}
                      data-dim={cell.dim}
                      data-value={cell.value}
                      onMouseEnter={() => setHover([cell.r, cell.c])}
                    />
                  );
                })
              : null}
            {image.values.map((v, i) => {
              const r = Math.floor(i / cols);
              const c = i % cols;
              const [x, cw] = span(2 * c + 1);
              const [y, ch] = span(2 * r + 1);
              return (
                <g key={`p${i}`}>
                  {res ? null : (
                    <rect
                      x={PAD + x}
                      y={PAD + y}
                      width={cw}
                      height={ch}
                      className={`tda-cc__cell tda-cc__v${v}`}
                    />
                  )}
                  <text x={PAD + x + cw / 2} y={PAD + y + ch / 2} className="tda-cc__value" dominantBaseline="central">
                    {v}
                  </text>
                  <rect
                    x={PAD + x}
                    y={PAD + y}
                    width={cw}
                    height={ch}
                    className="tda-cc__hit"
                    role="button"
                    tabIndex={0}
                    aria-label={`Pixel (${r}, ${c}) at ${v}: raise its value`}
                    data-testid={`cubical-cells-pixel-${i}`}
                    onClick={() => setImage((im) => cycled(im, i))}
                    onKeyDown={(e) => {
                      if (e.key === "Enter" || e.key === " ") {
                        e.preventDefault();
                        setImage((im) => cycled(im, i));
                      }
                    }}
                    onMouseEnter={() => setHover([2 * r + 1, 2 * c + 1])}
                    onFocus={() => setHover([2 * r + 1, 2 * c + 1])}
                  />
                </g>
              );
            })}
          </svg>
          <ul className="tda-lf__legend tda-cc__legend" aria-label="Values">
            {Array.from({ length: LEVELS }, (_, v) => (
              <li key={v}>
                <span className={`tda-cc__swatch tda-cc__v${v}`} aria-hidden="true" />
                <span>{v}</span>
              </li>
            ))}
          </ul>
        </div>
        <div className="tda-lf__panel">
          <p className="tda-lf__title">Cells by value</p>
          {res ? (
            <div className="tda-lf__table-wrap" tabIndex={0} aria-label="Cells by value: counts by dimension and indices in the complex's order">
              <table className="tda-lf__table" data-testid="cubical-cells-order">
                                <thead>
                  <tr>
                    <th scope="col">Value</th>
                    <th scope="col" className="num">
                      Vertices
                    </th>
                    <th scope="col" className="num">
                      Edges
                    </th>
                    <th scope="col" className="num">
                      Squares
                    </th>
                    <th scope="col" className="num">
                      Indices
                    </th>
                  </tr>
                </thead>
                <tbody>
                  {byValue(res.cells).map((row) => (
                    <tr key={row.value} data-hover={hover?.value === row.value || undefined}>
                      <th scope="row">
                        <span className={`tda-cc__swatch tda-cc__v${row.value}`} aria-hidden="true" /> {row.value}
                      </th>
                      {row.counts.map((c, k) => (
                        <td key={k} className="num">
                          {c}
                        </td>
                      ))}
                      <td className="num">
                        {row.first}–{row.last}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          ) : null}
          <p className="tda-lf__sub num tda-cc__hover" data-testid="cubical-cells-hover" aria-live="polite">
            {hover ? `${hover.order}: ${cellText(hover)}` : res ? "Point at a cell to see its index, position and value." : ""}
          </p>
        </div>
      </div>

      <div className="tda-lf__controls">
        <Choice label="Image" options={PRESET_OPTIONS} value={preset} onChange={choose} testId="cubical-cells-preset" />
      </div>
    </FigureShell>
  );
}

export default CubicalCellsExample;
