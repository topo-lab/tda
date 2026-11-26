import { useEffect, useRef, useState } from "react";
import {
  FRAMES,
  MIN_PERSISTENCE,
  SAMPLES,
  cellX,
  exampleImages,
  plainVines,
  signal,
  signalAt,
  vineAt,
  type VinePoint,
  type Vines,
} from "./vineyard-example";
import { liveMode, onLiveMode, whenVisible } from "./live-setting";
import "./vineyard-example.css";

/**
 * The figure of the Vineyards guide. The signal needs no computation and is drawn at once; the vines are
 * computed in this browser with `cubicalVineyard`, when the figure scrolls into view if the reader runs
 * examples automatically (live-setting.ts), otherwise on the button. Left: the signal at time t, each class drawn at the minimum
 * that creates it, from its birth up to its death. Right: the persistence diagram, every vine's whole path
 * faint and its point at t solid. Theme variables only.
 */

const COLOURS = ["var(--chart-1)", "var(--chart-2)", "var(--chart-3)", "var(--chart-4)", "var(--chart-5)"];
const colour = (v: number) => COLOURS[v % COLOURS.length]!;

/** A value as the figure prints it: three decimals. */
const fmt = (x: number) => (x === Infinity ? "∞" : x.toFixed(3));

const W = 360;
const H = 240;
const PAD = { l: 34, r: 10, t: 24, b: 34 };

function scale(d0: number, d1: number, r0: number, r1: number) {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}

function SignalPanel({ frames, points, t, lo, hi, focus }: {
  frames: number[][];
  points: VinePoint[];
  t: number;
  lo: number;
  hi: number;
  focus: number | null;
}) {
  const x = scale(0, SAMPLES, PAD.l, W - PAD.r);
  const y = scale(lo, hi, H - PAD.b, PAD.t);
  const f = signalAt(frames, t);
  // Each sample is a pixel of the cubical complex: its value holds over [i, i + 1].
  const path = f.map((v, i) => `${i ? "L" : "M"}${x(i).toFixed(1)},${y(v).toFixed(1)}H${x(i + 1).toFixed(1)}`).join("");
  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="tda-vy__svg" role="img" aria-label={`The signal at time ${t.toFixed(2)}`}>
      {[lo, (lo + hi) / 2, hi].map((v) => (
        <g key={v}>
          <line x1={PAD.l} x2={W - PAD.r} y1={y(v)} y2={y(v)} className="tda-vy__grid" />
          <text x={PAD.l - 6} y={y(v)} className="tda-vy__tick" textAnchor="end" dominantBaseline="middle">
            {v.toFixed(1)}
          </text>
        </g>
      ))}
      <path d={path} className="tda-vy__signal" />
      {points.map((p) => {
        const cx = x(cellX(p.birthCell));
        const top = p.death === Infinity ? PAD.t : y(p.death);
        const dim = focus !== null && focus !== p.vine;
        return (
          <g key={p.vine} style={{ color: colour(p.vine) }} opacity={dim ? 0.25 : 1}>
            <line x1={cx} x2={cx} y1={y(p.birth)} y2={top} className="tda-vy__bar" />
            {p.death === Infinity ? <path d={`M${cx - 4},${top + 6}L${cx},${top}L${cx + 4},${top + 6}`} className="tda-vy__bar" /> : null}
            <circle cx={cx} cy={y(p.birth)} r={4} className="tda-vy__dot" />
          </g>
        );
      })}
    </svg>
  );
}

function DiagramPanel({ V, points, lo, hi, focus, setFocus }: {
  V: Vines;
  points: VinePoint[];
  lo: number;
  hi: number;
  focus: number | null;
  setFocus: (v: number | null) => void;
}) {
  const inf = hi + (hi - lo) * 0.12;
  const x = scale(lo, hi, PAD.l, W - PAD.r);
  const y = scale(lo, inf, H - PAD.b, PAD.t);
  const trail = (v: number) => {
    const pts: string[] = [];
    for (let k = V.offsets[v]!; k < V.offsets[v + 1]!; k++) {
      const d = V.deaths[k] ?? Infinity;
      pts.push(`${x(V.births[k]!).toFixed(1)},${y(d === Infinity ? inf : d).toFixed(1)}`);
    }
    return `M${pts.join("L")}`;
  };
  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="tda-vy__svg" role="img" aria-label="Persistence diagram with the path of every vine">
      <line x1={x(lo)} y1={y(lo)} x2={x(hi)} y2={y(hi)} className="tda-vy__diag" />
      <line x1={PAD.l} x2={W - PAD.r} y1={y(inf)} y2={y(inf)} className="tda-vy__grid" />
      <text x={PAD.l - 6} y={y(inf)} className="tda-vy__tick tda-vy__inf" textAnchor="end" dominantBaseline="middle">
        ∞
      </text>
      {[lo, (lo + hi) / 2, hi].map((v) => (
        <g key={v}>
          <text x={PAD.l - 6} y={y(v)} className="tda-vy__tick" textAnchor="end" dominantBaseline="middle">
            {v.toFixed(1)}
          </text>
          <text x={x(v)} y={H - PAD.b + 14} className="tda-vy__tick" textAnchor="middle">
            {v.toFixed(1)}
          </text>
        </g>
      ))}
      {V.dims.length === 0 ? (
        <text x={(PAD.l + W - PAD.r) / 2} y={(PAD.t + H - PAD.b) / 2} className="tda-vy__label" textAnchor="middle">
          DRAFT The vines appear once they are computed.
        </text>
      ) : null}
      {V.dims.map((_, v) => (
        <path
          key={v}
          d={trail(v)}
          className="tda-vy__trail"
          style={{ color: colour(v) }}
          opacity={focus !== null && focus !== v ? 0.15 : 0.45}
          onPointerEnter={() => setFocus(v)}
          onPointerLeave={() => setFocus(null)}
        />
      ))}
      {points.map((p) => (
        <circle
          key={p.vine}
          cx={x(p.birth)}
          cy={y(p.death === Infinity ? inf : p.death)}
          r={5}
          className="tda-vy__dot"
          style={{ color: colour(p.vine) }}
          opacity={focus !== null && focus !== p.vine ? 0.25 : 1}
        />
      ))}
      <text x={(PAD.l + W - PAD.r) / 2} y={H - 4} className="tda-vy__label" textAnchor="middle">
        birth
      </text>
      <text x={PAD.l - 6} y={8} className="tda-vy__label" textAnchor="end">
        death
      </text>
    </svg>
  );
}

const FRAMES_DATA = Array.from({ length: FRAMES }, (_, m) => signal(m));
const NO_VINES: Vines = { dims: [], offsets: [0], times: [], births: [], deaths: [], birthCells: [], deathCells: [], transpositions: 0, switches: 0 };

export function VineyardExample() {
  const frames = FRAMES_DATA;
  const [V, setV] = useState<Vines>(NO_VINES);
  const figure = useRef<HTMLElement>(null);
  const [t, setT] = useState(0);
  const [playing, setPlaying] = useState(false);
  const [focus, setFocus] = useState<number | null>(null);
  const [run, setRun] = useState<{ status: "idle" | "running" | "done" | "error"; text?: string }>({ status: "idle" });
  const raf = useRef(0);

  useEffect(() => {
    if (!playing) return;
    let last = performance.now();
    const step = (now: number) => {
      const dt = (now - last) / 1000;
      last = now;
      setT((cur) => {
        const next = cur + dt * ((FRAMES - 1) / 8);
        if (next >= FRAMES - 1) {
          setPlaying(false);
          return FRAMES - 1;
        }
        return next;
      });
      raf.current = requestAnimationFrame(step);
    };
    raf.current = requestAnimationFrame(step);
    return () => cancelAnimationFrame(raf.current);
  }, [playing]);

  const all = frames.flat();
  const lo = Math.floor(Math.min(...all) * 10) / 10;
  const hi = Math.ceil(Math.max(...all) * 10) / 10;
  const points = V.dims
    .map((_, v) => vineAt(V, v, t))
    .filter((p) => p.death === Infinity || p.death - p.birth > 1e-9);

  async function compute() {
    setRun({ status: "running" });
    try {
      const tda = await import("@topolab/tda");
      await tda.load();
      const start = performance.now();
      const fresh = tda.cubicalVineyard(exampleImages(), { minPersistence: MIN_PERSISTENCE });
      const ms = performance.now() - start;
      setV(plainVines(fresh));
      setRun({
        status: "done",
        text: `DRAFT Computed in this browser in ${ms.toFixed(1)} ms: ${fresh.transpositions} transpositions, ${fresh.switches} switches.`,
      });
    } catch (e) {
      setRun({ status: "error", text: String(e instanceof Error ? e.message : e) });
    }
  }

  useEffect(() => {
    let cancel = () => {};
    const arm = (mode: string) => {
      cancel();
      cancel = mode === "auto" && figure.current ? whenVisible(figure.current, compute) : () => {};
    };
    arm(liveMode());
    const off = onLiveMode((mode) => {
      if (V === NO_VINES) arm(mode);
    });
    return () => {
      cancel();
      off();
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  return (
    <figure className="tda-vy not-content" data-testid="vineyard-example" ref={figure}>
      <div className="tda-vy__panels">
        <div className="tda-vy__panel">
          <p className="tda-vy__title">Signal at time t</p>
          <SignalPanel frames={frames} points={points} t={t} lo={lo} hi={hi} focus={focus} />
        </div>
        <div className="tda-vy__panel">
          <p className="tda-vy__title">Persistence diagram (H0)</p>
          <DiagramPanel V={V} points={points} lo={lo} hi={hi} focus={focus} setFocus={setFocus} />
        </div>
      </div>
      <div className="tda-vy__controls">
        <button
          type="button"
          className="tda-vy__play"
          aria-label={playing ? "Pause" : "Play"}
          onClick={() => {
            if (!playing && t >= FRAMES - 1) setT(0);
            setPlaying(!playing);
          }}
        >
          {playing ? (
            <svg viewBox="0 0 16 16" aria-hidden="true"><path d="M4 3h3v10H4zM9 3h3v10H9z" /></svg>
          ) : (
            <svg viewBox="0 0 16 16" aria-hidden="true"><path d="M4 2.5l9 5.5-9 5.5z" /></svg>
          )}
        </button>
        <label className="tda-vy__slider">
          <span className="sr-only">Time</span>
          <input
            type="range"
            min={0}
            max={FRAMES - 1}
            step={0.01}
            value={t}
            onChange={(e) => {
              setPlaying(false);
              setT(Number(e.target.value));
            }}
          />
        </label>
        <span className="tda-vy__time">
          t = <span className="num">{t.toFixed(2)}</span> / {FRAMES - 1}
        </span>
      </div>
      <ul className="tda-vy__legend" aria-label="The vines at time t">
        {points.map((p) => (
          <li key={p.vine} style={{ color: colour(p.vine) }} onPointerEnter={() => setFocus(p.vine)} onPointerLeave={() => setFocus(null)}>
            <span className="tda-vy__swatch" aria-hidden="true" />
            <span className="tda-vy__pair">
              ({fmt(p.birth)}, {fmt(p.death)})
            </span>
          </li>
        ))}
      </ul>
      <figcaption className="tda-vy__caption">
        DRAFT A signal of 48 samples over 25 frames: the left well keeps its depth, the middle one deepens, the
        right one fills up. Left, each class in H0 is a bar from its birth to its death at the minimum that
        creates it, the essential class an arrow; right, each vine's whole path is faint and its point at t solid.
      </figcaption>
      <div className="tda-vy__run">
        <button type="button" onClick={compute} disabled={run.status === "running"}>
          {run.status === "running" ? "Computing…" : run.status === "done" ? "Compute again" : "Compute the vines"}
        </button>
        <span role="status">
          {run.text ?? "DRAFT The first run loads the WebAssembly module (about 0.6 MB gzipped); the browser keeps it for every page."}
        </span>
      </div>
    </figure>
  );
}

export default VineyardExample;
