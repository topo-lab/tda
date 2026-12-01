import { useEffect, useRef, useState, useSyncExternalStore } from "react";
import {
  CLOUD_SIZE,
  EXAMPLE_ROWS,
  INITIAL_T,
  barsOf,
  cloudScale,
  exampleRows,
  fmt,
  niceTicks,
  persistenceOf,
  rowsForTable,
  tMaxFor,
  type Bar,
  type CloudScale,
} from "./alpha-example";
import { figuresCollapsed, liveMode, onLiveMode, setFiguresCollapsed, whenVisible } from "./live-setting";
import "./alpha-example.css";
import { AutoRunSwitch, TOGGLE_LABEL, ToggleIcon } from "./toggle-icon";

export {
  EXAMPLE_ROWS,
  barsOf,
  cloudScale,
  exampleRows,
  fmt,
  niceTicks,
  persistenceOf,
  rowsForTable,
  tMaxFor,
  type Bar,
  type CloudScale,
};

/**
 * The live example of the Getting started page: runs the code printed above it with the package's
 * WebAssembly module, in this page, then draws the cloud with its balls of radius √t and the barcode,
 * and reads the Betti numbers at t with `bettiNumbers`. Shared by both documentation sites; it imports
 * `@topolab/tda` from the site that renders it. No colour literal: theme variables only.
 */

type Result = {
  version: string;
  scale: string;
  bars: Bar[];
  ms: number;
  betti: (t: number) => number[];
};

/** The scale fits the cloud (radius up to 1.143) with its balls up to the slider's end, so no ball is cut. */
function Cloud({ rows, t, tMax }: { rows: number[][]; t: number; tMax: number }) {
  const { radius, x, y } = cloudScale(tMax);
  const r = radius(t);
  return (
    <svg viewBox={`0 0 ${CLOUD_SIZE} ${CLOUD_SIZE}`} className="tda-ex__cloud" aria-hidden="true">
      {rows.map((p, i) => (
        <circle key={`b${i}`} cx={x(p[0]!)} cy={y(p[1]!)} r={r} className="tda-ex__ball" />
      ))}
      {rows.map((p, i) => (
        <circle key={`p${i}`} cx={x(p[0]!)} cy={y(p[1]!)} r={3} className="tda-ex__point" />
      ))}
    </svg>
  );
}

function Barcode({ bars, t, tMax }: { bars: Bar[]; t: number; tMax: number }) {
  const rowH = 9;
  const top = 8;
  const height = top + bars.length * rowH + 22;
  const width = 560;
  const left = 34;
  const right = width - 14;
  const sx = (v: number) => left + (Math.min(v, tMax) / tMax) * (right - left);
  const ticks = niceTicks(tMax);
  return (
    <svg viewBox={`0 0 ${width} ${height}`} className="tda-ex__barcode" aria-hidden="true">
      {bars.map((bar, i) => {
        const yy = top + i * rowH + rowH / 2;
        const label = i === 0 || bars[i - 1]!.dim !== bar.dim ? `H${bar.dim}` : null;
        return (
          <g key={i}>
            {label ? (
              <text x={4} y={yy + 4} className="tda-ex__axis">
                {label}
              </text>
            ) : null}
            <line
              x1={sx(Math.max(bar.birth, 0))}
              x2={bar.death === Infinity ? right : sx(bar.death)}
              y1={yy}
              y2={yy}
              className={`tda-ex__bar tda-ex__bar--h${bar.dim}`}
            />
            {bar.death === Infinity ? (
              <path d={`M ${right - 5} ${yy - 3} L ${right} ${yy} L ${right - 5} ${yy + 3}`} className={`tda-ex__bar tda-ex__bar--h${bar.dim}`} />
            ) : null}
          </g>
        );
      })}
      <line x1={sx(t)} x2={sx(t)} y1={2} y2={height - 18} className="tda-ex__sweep" />
      {ticks.map((v) => (
        <text key={v} x={sx(v)} y={height - 4} textAnchor="middle" className="tda-ex__axis">
          {fmt(v)}
        </text>
      ))}
    </svg>
  );
}

function PointTable({ rows, t }: { rows: number[][]; t: number }) {
  const radius = Math.sqrt(Math.max(t, 0));
  return (
    <table>
      <caption>
        {rows.length} points in the example point cloud. Squared radius t = {fmt(t)} (balls of radius {fmt(radius)}).
      </caption>
      <thead>
        <tr>
          <th scope="col">Point</th>
          <th scope="col">x</th>
          <th scope="col">y</th>
          <th scope="col">z</th>
        </tr>
      </thead>
      <tbody>
        {rows.map((point, index) => (
          <tr key={index}>
            <th scope="row">{index + 1}</th>
            <td>{fmt(point[0]!)}</td>
            <td>{fmt(point[1]!)}</td>
            <td>{fmt(point[2]!)}</td>
          </tr>
        ))}
      </tbody>
    </table>
  );
}

function BarcodeTable({ bars, t }: { bars: Bar[]; t: number }) {
  const shown = rowsForTable(bars);
  const caption =
    bars.length > shown.length
      ? `Persistence pairs of the alpha filtration, showing the ${shown.length} longest of ${bars.length} bars. Squared radius t = ${fmt(t)}.`
      : `Persistence pairs of the alpha filtration, ${bars.length} bars. Squared radius t = ${fmt(t)}.`;
  return (
    <table>
      <caption>{caption}</caption>
      <thead>
        <tr>
          <th scope="col">Bar</th>
          <th scope="col">Dimension</th>
          <th scope="col">Birth</th>
          <th scope="col">Death</th>
        </tr>
      </thead>
      <tbody>
        {shown.map((bar, index) => (
          <tr key={index}>
            <th scope="row">{index + 1}</th>
            <td>H{bar.dim}</td>
            <td>{fmt(bar.birth)}</td>
            <td>{fmt(bar.death)}</td>
          </tr>
        ))}
      </tbody>
    </table>
  );
}

const noSubscribe = () => () => {};

/** False in the server's HTML and until the island hydrates; a click before that would be lost. */
function useHydrated(): boolean {
  return useSyncExternalStore(
    noSubscribe,
    () => true,
    () => false,
  );
}

export function AlphaExample() {
  const hydrated = useHydrated();
  const [status, setStatus] = useState<"idle" | "running" | "done" | "error">("idle");
  const [result, setResult] = useState<Result | null>(null);
  const [error, setError] = useState("");
  const [t, setT] = useState(INITIAL_T);
  const rows = exampleRows();
  const root = useRef<HTMLDivElement>(null);
  const [collapsed, setCollapsed] = useState(false);
  useEffect(() => setCollapsed(figuresCollapsed()), []);

  // Runs by itself when it scrolls into view if the reader runs examples automatically (live-setting.ts).
  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel = mode === "auto" && root.current && !figuresCollapsed() ? whenVisible(root.current, run) : () => {};
    };
    arm(liveMode());
    const off = onLiveMode(arm);
    return () => {
      cancel();
      off();
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  async function run() {
    setStatus("running");
    setError("");
    try {
      const tda = await import("@topolab/tda");
      await tda.load();
      const start = performance.now();
      const diagram = tda.alphaPersistence(tda.pointCloud(rows));
      const ms = performance.now() - start;
      setResult({
        version: tda.version(),
        scale: diagram.scale,
        bars: barsOf(diagram.pairs),
        ms,
        betti: (x: number) => Array.from(tda.bettiNumbers(diagram, x)),
      });
      setStatus("done");
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
      setStatus("error");
    }
  }

  const tMax = result ? tMaxFor(result.bars) : 1;
  const betti = result ? result.betti(t) : [];
  const h1 = result ? result.bars.filter((b) => b.dim === 1) : [];
  const h0 = result ? result.bars.filter((b) => b.dim === 0) : [];

  return (
    <div className="tda-ex not-content" data-testid="alpha-example" ref={root}>
      <div className="tda-ex__bar-top">
        <span>
          live: <span className="tda-ex__id">alphaPersistence</span>
        </span>
        <span className="tda-ex__right">
          <span className="tda-ex__id">{result ? `@topolab/tda ${result.version}` : "@topolab/tda"}</span>
          <AutoRunSwitch variant="dark" />
          <button
            type="button"
            className="tda-ex__toggle"
            aria-expanded={!collapsed}
          aria-label={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
          title={collapsed ? TOGGLE_LABEL.show : TOGGLE_LABEL.hide}
            onClick={() => {
              const next = !collapsed;
              setCollapsed(next);
              setFiguresCollapsed(next);
              if (!next && status === "idle" && liveMode() === "auto") void run();
            }}
          >
            <ToggleIcon collapsed={collapsed} />
          </button>
        </span>
      </div>
      <div className="tda-ex__body" hidden={collapsed}>
        <div className="tda-ex__actions">
          <button type="button" className="tda-ex__run" onClick={run} disabled={!hydrated || status === "running"}>
            {status === "running" ? "Running…" : status === "done" ? "Run again" : "Run example"}
          </button>
          <p className="tda-ex__status" role="status">
            {status === "running"
              ? "Loading the module and computing…"
              : status === "done" && result
                ? `Computed in ${result.ms.toFixed(1)} ms (after load). Scale: ${result.scale}.`
                : status === "error"
                  ? "The example could not run."
                  : "Loads the module (about 0.8 MB gzipped) on the first run."}
          </p>
        </div>
        {status === "error" ? (
          <pre className="tda-ex__pre" role="alert" tabIndex={0}>
            {error}
          </pre>
        ) : null}
        {result ? (
          <div className="tda-ex__output" data-testid="alpha-example-output">
            <div className="tda-ex__figures">
              <figure
                className="tda-ex__figure"
                aria-label={`The twelve points with balls of radius ${fmt(Math.sqrt(Math.max(t, 0)))}`}
              >
                <Cloud rows={rows} t={t} tMax={tMax} />
                <details className="tda-ex__data">
                  <summary>
                    Data table
                    <span className="sr-only"> of the point cloud</span>
                  </summary>
                  <PointTable rows={rows} t={t} />
                </details>
              </figure>
              <figure
                className="tda-ex__figure"
                aria-label="Barcode of the alpha filtration, squared radius on the horizontal axis"
              >
                <Barcode bars={result.bars} t={t} tMax={tMax} />
                <details className="tda-ex__data">
                  <summary>
                    Data table
                    <span className="sr-only"> of the barcode</span>
                  </summary>
                  <BarcodeTable bars={result.bars} t={t} />
                </details>
              </figure>
            </div>
            <label className="tda-ex__slider">
              <span>
                squared radius t = <span className="num">{fmt(t)}</span> (balls of radius √t ={" "}
                <span className="num">{fmt(Math.sqrt(t))}</span>)
              </span>
              <input
                type="range"
                min={0}
                max={tMax}
                step={tMax / 400}
                value={t}
                onChange={(e) => setT(Number(e.target.value))}
              />
            </label>
            <p className="tda-ex__betti">
              <code>bettiNumbers(diagram, {fmt(t)})</code> = <span className="num">[{betti.join(", ")}]</span>
            </p>
            <pre
              className="tda-ex__pre"
              tabIndex={0}
              role="region"
              aria-label="Persistence pairs from the example"
              data-testid="alpha-example-pairs"
            >
              {`H0: ${h0.filter((b) => b.death !== Infinity).length} finite pairs created at 0, ${h0.filter((b) => b.death === Infinity).length} essential\n`}
              {`H1: ${h1.map((b) => `[${b.birth}, ${b.death})`).join(" ")}`}
            </pre>
          </div>
        ) : null}
      </div>
    </div>
  );
}

export default AlphaExample;
