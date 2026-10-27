import { useState, useEffect, useMemo } from 'react';
import { AlphaComplexCanvas } from './components/AlphaComplexCanvas';
import { useAlphaComplex } from './hooks/useAlphaComplex';
import './App.css';

interface Point3D {
  x: number;
  y: number;
  z: number;
  weight: number;
}

const PRESET_EXAMPLES = {
  tetrahedron: [
    { x: 1, y: 1, z: 1, weight: 0.5 },
    { x: -1, y: -1, z: 1, weight: 0.5 },
    { x: -1, y: 1, z: -1, weight: 0.5 },
    { x: 1, y: -1, z: -1, weight: 0.5 }
  ],
  cube: [
    { x: 1, y: 1, z: 1, weight: 0.3 },
    { x: 1, y: 1, z: -1, weight: 0.3 },
    { x: 1, y: -1, z: 1, weight: 0.3 },
    { x: 1, y: -1, z: -1, weight: 0.3 },
    { x: -1, y: 1, z: 1, weight: 0.3 },
    { x: -1, y: 1, z: -1, weight: 0.3 },
    { x: -1, y: -1, z: 1, weight: 0.3 },
    { x: -1, y: -1, z: -1, weight: 0.3 }
  ],
  weighted: [
    { x: 0, y: 0, z: 0, weight: 1.5 },
    { x: 2, y: 0, z: 0, weight: 0.5 },
    { x: 1, y: 1.7, z: 0, weight: 0.5 },
    { x: 1, y: 0.6, z: 1.4, weight: 0.8 }
  ],
  random: [] as Point3D[]
};

function App() {
  const [points, setPoints] = useState<Point3D[]>(PRESET_EXAMPLES.tetrahedron);
  const [selectedPreset, setSelectedPreset] = useState<keyof typeof PRESET_EXAMPLES | null>('tetrahedron');
  const [showVertices, setShowVertices] = useState(true);
  const [showEdges, setShowEdges] = useState(true);
  const [showTriangles, setShowTriangles] = useState(true);
  const [filtrationThreshold, setFiltrationThreshold] = useState(Infinity);

  const { simplices, persistence, isLoading, error, computeComplex, stats, persistenceStats } = useAlphaComplex(points);

  // Compute on points change
  useEffect(() => {
    computeComplex(points);
  }, [points, computeComplex]);

  const loadPreset = (preset: keyof typeof PRESET_EXAMPLES) => {
    setSelectedPreset(preset);
    setFiltrationThreshold(Infinity);
    if (preset === 'random') {
      const count = 6;
      const randomPoints: Point3D[] = [];
      for (let i = 0; i < count; i++) {
        randomPoints.push({
          x: (Math.random() - 0.5) * 4,
          y: (Math.random() - 0.5) * 4,
          z: (Math.random() - 0.5) * 4,
          weight: Math.random() * 1 + 0.2
        });
      }
      setPoints(randomPoints);
    } else {
      setPoints(PRESET_EXAMPLES[preset]);
    }
  };

  const addRandomPoint = () => {
    setSelectedPreset(null);
    setFiltrationThreshold(Infinity);
    setPoints(prev => [
      ...prev,
      {
        x: (Math.random() - 0.5) * 4,
        y: (Math.random() - 0.5) * 4,
        z: (Math.random() - 0.5) * 4,
        weight: Math.random() * 1 + 0.2
      }
    ]);
  };

  const clearPoints = () => {
    setSelectedPreset(null);
    setFiltrationThreshold(Infinity);
    setPoints([]);
  };

  // Only changes with the simplices, not with every toggle or slider move.
  const [minFiltration, maxFiltration] = useMemo(() => {
    if (simplices.length === 0) return [0, 1];
    let lo = Infinity;
    let hi = -Infinity;
    for (const s of simplices) {
      if (s.filtration < lo) lo = s.filtration;
      if (s.filtration > hi) hi = s.filtration;
    }
    return [lo, hi];
  }, [simplices]);

  return (
    <div className="app">
      <header className="header">
        <h1>Alpha complex visualizer</h1>
        <p className="subtitle">Weighted alpha complexes of 3D points and their persistence diagrams</p>
      </header>

      <div className="container">
        <div className="main-content">
          <div className="canvas-section">
            {isLoading && (
              <div className="loading" role="status">
                <div className="spinner"></div>
                <p>Loading the computation engine…</p>
              </div>
            )}

            {error && (
              <div className="error" role="alert">
                <strong>Error:</strong> {error}
              </div>
            )}

            {!isLoading && !error && (
              <AlphaComplexCanvas
                points={points}
                simplices={simplices}
                showVertices={showVertices}
                showEdges={showEdges}
                showTriangles={showTriangles}
                filtrationThreshold={filtrationThreshold}
              />
            )}

            <div className="canvas-hint">
              Drag or focus the view and use arrow keys to rotate
            </div>
          </div>

          <div className="stats-section">
            <h3>Simplicial complex</h3>
            <div className="stats-grid">
              <div className="stat-card">
                <div className="stat-value">{stats.vertices}</div>
                <div className="stat-label">Vertices</div>
              </div>
              <div className="stat-card">
                <div className="stat-value">{stats.edges}</div>
                <div className="stat-label">Edges</div>
              </div>
              <div className="stat-card">
                <div className="stat-value">{stats.triangles}</div>
                <div className="stat-label">Triangles</div>
              </div>
              <div className="stat-card">
                <div className="stat-value">{stats.tetrahedra}</div>
                <div className="stat-label">Tetrahedra</div>
              </div>
            </div>

            <h3>Persistent homology</h3>
            <p className="info-text">Interval counts across the whole filtration.</p>
            <div className="stats-grid">
              <div className="stat-card persistence">
                <div className="stat-value">{persistenceStats.h0}</div>
                <div className="stat-label">H₀ (Components)</div>
              </div>
              <div className="stat-card persistence">
                <div className="stat-value">{persistenceStats.h1}</div>
                <div className="stat-label">H₁ (Loops)</div>
              </div>
              <div className="stat-card persistence">
                <div className="stat-value">{persistenceStats.h2}</div>
                <div className="stat-label">H₂ (Voids)</div>
              </div>
            </div>

            {persistence.length > 0 && (
              <div className="persistence-details">
                <h4>Persistence Pairs ({persistence.length} total)</h4>
                <div className="persistence-list">
                  {persistence.slice(0, 10).map((pair, i) => (
                    <div key={i} className="persistence-pair">
                      <span className={`dim dim-${pair.dim}`}>H{pair.dim}</span>
                      <span className="birth">{pair.birth.toFixed(3)}</span>
                      <span className="arrow">→</span>
                      <span className="death">{pair.death === Infinity ? '∞' : pair.death.toFixed(3)}</span>
                    </div>
                  ))}
                  {persistence.length > 10 && (
                    <div className="persistence-more">... and {persistence.length - 10} more</div>
                  )}
                </div>
              </div>
            )}
          </div>
        </div>

        <aside className="controls">
          <section className="control-section">
            <h3>Presets</h3>
            <div className="button-group" role="group" aria-label="Point presets">
              <button type="button" aria-pressed={selectedPreset === 'tetrahedron'} onClick={() => loadPreset('tetrahedron')}>Tetrahedron</button>
              <button type="button" aria-pressed={selectedPreset === 'cube'} onClick={() => loadPreset('cube')}>Cube</button>
              <button type="button" aria-pressed={selectedPreset === 'weighted'} onClick={() => loadPreset('weighted')}>Weighted</button>
              <button type="button" aria-pressed={selectedPreset === 'random'} onClick={() => loadPreset('random')}>Random</button>
            </div>
          </section>

          <section className="control-section">
            <h3>Points</h3>
            <div className="button-group">
              <button onClick={addRandomPoint} className="btn-primary">
                + Add Random Point
              </button>
              <button onClick={clearPoints} className="btn-danger" disabled={points.length === 0}>
                Clear All
              </button>
            </div>
            <div className="info-text">
              {points.length} point{points.length !== 1 ? 's' : ''}
            </div>
          </section>

          <section className="control-section">
            <h3>Display options</h3>
            <label className="checkbox-label">
              <input
                type="checkbox"
                checked={showVertices}
                onChange={(e) => setShowVertices(e.target.checked)}
              />
              <span>Show Vertices</span>
            </label>
            <label className="checkbox-label">
              <input
                type="checkbox"
                checked={showEdges}
                onChange={(e) => setShowEdges(e.target.checked)}
              />
              <span>Show Edges</span>
            </label>
            <label className="checkbox-label">
              <input
                type="checkbox"
                checked={showTriangles}
                onChange={(e) => setShowTriangles(e.target.checked)}
              />
              <span>Show Triangles</span>
            </label>
          </section>

          <section className="control-section">
            <h3>Filtration</h3>
            <label className="slider-label">
              <span>
                Threshold: {filtrationThreshold === Infinity ? '∞' : filtrationThreshold.toFixed(2)}
              </span>
              <input
                type="range"
                min={minFiltration}
                max={maxFiltration}
                step={(maxFiltration - minFiltration) / 100 || 0.01}
                disabled={simplices.length === 0}
                value={filtrationThreshold === Infinity ? maxFiltration : filtrationThreshold}
                onChange={(e) => {
                  const val = parseFloat(e.target.value);
                  setFiltrationThreshold(val >= maxFiltration ? Infinity : val);
                }}
                className="slider"
              />
            </label>
            <button
              onClick={() => setFiltrationThreshold(Infinity)}
              className="btn-secondary"
            >
              Reset Threshold
            </button>
          </section>

          <section className="control-section">
            <h3>About</h3>
            <p className="info-text">
              Computed live in your browser by @topolab/tda-wasm. Filtration values are squared
              radii; a vertex enters at minus its weight.
            </p>
            <p className="info-text">
              The Betti numbers <strong>β₀</strong>, <strong>β₁</strong> and <strong>β₂</strong> count
              connected components, independent loops and cavities at the selected scale.
            </p>
          </section>
        </aside>
      </div>
    </div>
  );
}

export default App;
